//! 端到端流水线编排：建图 → 加读段路径 → 滑窗覆盖度 → 最优路径 →
//! 选终点 → 回溯解码 → 输出（对应 C++ `sparc.cpp:SparcConsensus`）。
//!
//! 本模块只做编排，不做具体计算；各阶段分别位于
//! [`crate::graph`]、[`crate::best_path`] 等模块。

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::best_path::{compute_window_max_coverage, find_best_path};
use crate::config::DebugConfig;
use crate::encoding::decode_kmer_to_string;
use crate::error::SparcError;
use crate::graph::KmerGraph;
use crate::{Consensus, Query, SparcConfig};

/// 前置条件：输入已由 `validate_inputs` 校验通过。
pub(crate) fn compute_consensus(
    backbone: &str,
    queries: &[Query],
    config: &SparcConfig,
) -> Result<Consensus, SparcError> {
    let kmer_size = usize::from(config.kmer);

    // 1. backbone 主链
    let mut graph = KmerGraph::build_backbone_chain(backbone, kmer_size);

    // debug 模式：align_profile.txt 在 C++ 中于建图前创建（可能最终为空文件）
    let debug_config = config.debug_output.as_ref();
    let mut align_profile = match debug_config {
        Some(debug_config) => Some(BufWriter::new(create_debug_file(
            &debug_config.output_dir,
            "align_profile.txt",
        )?)),
        None => None,
    };

    // 2. 逐条读段加入分支路径
    for query in queries {
        graph.add_path_to_backbone(query, kmer_size);
    }

    // 3. 滑动窗口最大覆盖度（半径两段 clamp，与 C++ 一致）
    let mut radius = config.cov_radius;
    if radius > backbone.len() {
        radius = backbone.len() - 1;
    }
    if radius > graph.backbone_node_count {
        radius = graph.backbone_node_count;
    }
    // C++ 的 cov_vec 只覆盖 backbone 节点（`node_vec` 是主链下标数组，
    // 分支/孤儿节点不进入其中）。滑窗必须限制在 backbone 前缀内：arena 里
    // 分支节点排在其后，若把 `graph.nodes` 整个传进去，末尾位置的右半窗口
    // 会滑到分支节点，用分支覆盖度抬高自适应阈值，从而改变末节点得分与终点。
    let window_max_coverage =
        compute_window_max_coverage(&graph.nodes[..graph.backbone_node_count], radius);

    // 4. 最优路径
    find_best_path(&mut graph, config, &window_max_coverage);

    // debug：subgraph.dot 在找路之后、终点选择之前输出
    if let Some(debug_config) = debug_config {
        write_subgraph_dot(&graph, debug_config, "subgraph.dot")?;
    }

    // 5. 终点选择：backbone 节点中第一个得分最大者（严格大于）
    let backbone_node_count = graph.backbone_node_count;
    let mut max_score: i64 = 0;
    let mut end_position_inclusive: usize = 0;
    for (index, node) in graph.nodes.iter().enumerate().take(backbone_node_count) {
        if node.score > max_score {
            max_score = node.score;
            end_position_inclusive = index;
        }
    }

    // fallback：无可信路径，原样返回 backbone
    if max_score == 0 {
        return Ok(Consensus {
            seq: backbone.to_string(),
            start: None,
            end: 0,
        });
    }

    // 6. 回溯解码（C++ 逐行对应）：
    //    末节点解码整串后先反转，前驱节点各贡献解码串首字符，最后整体反转
    let mut consensus_bytes: Vec<u8> = Vec::new();
    let mut start_node: Option<usize> = None;
    {
        let end_node = &graph.nodes[end_position_inclusive];
        let decoded = decode_kmer_to_string(end_node.kmer, kmer_size);
        consensus_bytes.extend(decoded.iter().rev());
        let mut cursor = end_node.best_predecessor;
        while let Some(node_index) = cursor {
            let node = &graph.nodes[node_index];
            let decoded = decode_kmer_to_string(node.kmer, kmer_size);
            consensus_bytes.push(decoded[0]);
            if node.best_predecessor.is_none() {
                start_node = Some(node_index);
            }
            cursor = node.best_predecessor;
        }
    }
    consensus_bytes.reverse();

    // 路径头是 backbone 节点时其下标即 start，否则（孤儿链首）为 None
    let start_position = start_node.filter(|&node_index| node_index < backbone_node_count);

    // 7. debug 输出
    if let Some(debug_config) = debug_config {
        write_debug_consensus(&consensus_bytes, &debug_config.output_dir)?;
        mark_selected_path(&mut graph, end_position_inclusive);
        write_subgraph_dot(&graph, debug_config, "subgraph_cns.dot")?;
        if let Some(profile) = align_profile.as_mut() {
            for (index, node) in graph.nodes.iter().enumerate().take(backbone_node_count) {
                let _ = write!(profile, "{index} {}", node.score);
                if node.backbone_position > 0 {
                    let _ = write!(profile, " bb_coord: {}", node.backbone_position);
                }
                let _ = writeln!(profile, " cns_coord: 0");
            }
        }
    }

    Ok(Consensus {
        seq: String::from_utf8(consensus_bytes).expect("k-mer 解码结果必为 ASCII"),
        start: start_position,
        end: end_position_inclusive + 1,
    })
}

/// 在 debug 输出目录下创建文件；目录不存在等创建失败返回
/// [`SparcError::DebugWrite`]（创建成功后的写入失败被忽略）。
fn create_debug_file(output_dir: &Path, filename: &str) -> Result<File, SparcError> {
    File::create(output_dir.join(filename))
        .map_err(|e| SparcError::DebugWrite(format!("{filename}: {e}")))
}

/// debug 模式：沿 best_predecessor 标记共识路径上的节点。
fn mark_selected_path(graph: &mut KmerGraph, end_position_inclusive: usize) {
    let mut cursor = Some(end_position_inclusive);
    while let Some(node_index) = cursor {
        let node = &mut graph.nodes[node_index];
        node.selected = true;
        cursor = node.best_predecessor;
    }
}

/// debug 模式：输出 DEBUG.consensus.fasta（格式与 C++ 一致）。
fn write_debug_consensus(consensus_bytes: &[u8], output_dir: &Path) -> Result<(), SparcError> {
    let consensus = String::from_utf8_lossy(consensus_bytes);
    let mut output = BufWriter::new(create_debug_file(output_dir, "DEBUG.consensus.fasta")?);
    let _ = writeln!(output, ">Debug");
    let _ = writeln!(output, "{consensus}");
    Ok(())
}

/// debug 模式：输出子图 dot 文件（C++ 用指针地址作节点 id，这里用节点
/// 下标 `n{index}`，拓扑内容一致；区间越界端点裁剪到有效范围，
/// `end <= begin` 时不出文件）。
fn write_subgraph_dot(
    graph: &KmerGraph,
    debug_config: &DebugConfig,
    filename: &str,
) -> Result<(), SparcError> {
    let begin = debug_config.subgraph_begin.min(graph.nodes.len());
    let end = debug_config.subgraph_end.min(graph.nodes.len());
    if begin >= end {
        return Ok(());
    }
    let output = create_debug_file(&debug_config.output_dir, filename)?;
    let mut output = BufWriter::new(output);
    let _ = writeln!(output, "digraph G {{");

    for index in begin..end {
        let node = &graph.nodes[index];
        for edge in &node.right_edges {
            let target = &graph.nodes[edge.target_node];
            let _ = writeln!(
                output,
                "\"n{index}\" -> \"n{}\" [label=\"{}\"];",
                edge.target_node, edge.coverage
            );
            let base = crate::encoding::two_bit_code_to_base((target.kmer & 3) as u64) as char;
            let backbone_flag = if target.in_backbone { ":B" } else { "" };
            let selected_flag = if target.selected { "color=red," } else { "" };
            let _ = writeln!(
                output,
                "\"n{}\" [{selected_flag}label=\"{base}[{}][{}]{}\"];",
                edge.target_node, target.backbone_position, target.coverage, backbone_flag,
            );
        }
    }
    let _ = writeln!(output, "}}");
    Ok(())
}
