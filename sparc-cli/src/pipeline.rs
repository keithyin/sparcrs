//! The sparc consensus pipeline, mirroring smicing's sparc draft stage
//! (`crates/smicing/src/sparc_draft/mod.rs` + `poa_draft::filter_subreads_and_sort`):
//!
//! 1. filter & sort reads by length-deviation from the median
//!    (`filter_subreads_and_sort`: median over cx==3 reads passing `min_rq`,
//!    max-length cap, status marking and the distance + status-bonus sort);
//! 2. pick the **initial backbone**: the first read after sorting
//!    (smicing: `sbrs4draft_gen[0]`);
//! 3. align every remaining read against the backbone with the same bandmap
//!    aligner configuration smicing uses (`poa_draft::build_aligner` + the
//!    EQX/cigar overrides in `sparc_draft::sparc_consensus`);
//! 4. convert each primary alignment into a [`sparc::Query`] via
//!    `aligned_2_str` (gap columns, reverse-strand handling) and run
//!    [`sparc::sparc_consensus`];
//! 5. on failure (no valid subreads, too few passes, no primary alignment,
//!    sparc error) fall back to emitting a raw subread as the consensus —
//!    smicing does the same via `set_cons_seq_according_to_subreads` (the
//!    longest read of the highest `cx/3` group after sorting).
//!
//! Note: smicing's optional end repair (xpoa-based head/tail consensus) is not
//! ported; the reported `start`/`end` region shows which backbone span the
//! consensus covers.

use bandmap::align::map::AlignFlags;
use bandmap::{Aligner, CigarOp, Mapping, Preset, Strand};
use sparc::{Consensus, Query, SparcConfig};

use crate::fastx::FastxRecord;

/// per-read filter status (smicing `SbrStatus`, minus unused variants)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SbrStatus {
    #[default]
    Good,
    FilteredByMinRq,
    FilteredByMaxLength,
}

/// a single input read/subread.
///
/// FASTA/FASTQ inputs have no SMRT tags: `cx` defaults to 3 (full-length
/// pass) and `rq` is `None` (always passes the min-rq filter). BAM input
/// carries both from the record's aux tags, exactly like smicing's
/// `Subread`.
#[derive(Debug, Clone)]
pub struct Read {
    pub name: String,
    pub seq: String,
    /// raw phred+33 quality (kept for parity with smicing's `Subread::qual`;
    /// the pipeline itself is quality-agnostic)
    #[allow(dead_code)]
    pub qual: Option<Vec<u8>>,
    /// SMRT subread context; 3 = full-length pass
    pub cx: usize,
    /// read quality (predicted accuracy), if present
    pub rq: Option<f32>,
    pub status: SbrStatus,
}

impl Read {
    pub fn is_good(&self) -> bool {
        self.status == SbrStatus::Good
    }

    pub fn is_good_full_pass(&self) -> bool {
        self.is_good() && self.cx == 3
    }
}

impl From<FastxRecord> for Read {
    fn from(rec: FastxRecord) -> Self {
        Self {
            name: rec.name,
            seq: rec.seq,
            qual: rec.qual,
            cx: 3,
            rq: None,
            status: SbrStatus::Good,
        }
    }
}

#[derive(Debug, Clone)]
pub struct PipelineSetting {
    pub min_np: usize,
    pub min_identity: f32,
    pub min_rq: f32,
    pub min_length: usize,
    pub max_length: usize,
    pub sparc: SparcConfig,
}

impl Default for PipelineSetting {
    fn default() -> Self {
        // defaults mirror smicing's `PoaSetting::default()`; the sparc config
        // mirrors the original Sparc CLI (threshold -0.1, cov_radius 200)
        Self {
            min_np: 3,
            min_identity: 0.72,
            min_rq: 0.0,
            min_length: 10,
            max_length: 10_000_000,
            sparc: SparcConfig {
                threshold: -0.1,
                cov_radius: 200,
                ..SparcConfig::default()
            },
        }
    }
}

/// Pipeline result: either a sparc consensus or a subread fallback.
#[derive(Debug, Clone)]
pub struct Outcome {
    /// consensus record name: the backbone read name for FASTA/FASTQ input,
    /// the channel name (`{rg_name}/{ch}`) for BAM input
    pub output_name: String,
    pub consensus: Consensus,
    /// reads with a primary alignment that entered the consensus
    pub n_aligned: usize,
    /// full-pass reads whose alignment identity passed `min_identity`
    /// (smicing's `np`)
    pub np: usize,
    /// set when the pipeline fell back to a raw subread instead of producing
    /// a sparc consensus
    pub fallback_reason: Option<String>,
}

#[derive(Debug, thiserror::Error)]
pub enum PipelineError {
    #[error("no reads in input")]
    NoReads,
}

pub fn run_consensus(
    reads: Vec<Read>,
    setting: &PipelineSetting,
) -> Result<Outcome, PipelineError> {
    if reads.is_empty() {
        return Err(PipelineError::NoReads);
    }

    // --- 1. filter & sort (filter_subreads_and_sort) ------------------------
    // median over cx==3 reads passing min_rq; fall back to the longest read
    let full_pass_lengths: Vec<usize> = reads
        .iter()
        .filter(|r| r.cx == 3 && rq_passes(r, setting))
        .map(|r| r.seq.len())
        .collect();
    let median = if full_pass_lengths.is_empty() {
        reads.iter().map(|r| r.seq.len()).max().unwrap()
    } else {
        compute_median(full_pass_lengths)
    };

    // smicing sets a channel status here and emits a subread-derived
    // consensus; we mirror that with a fallback outcome instead of aborting
    if median < setting.min_length {
        return Ok(fallback_outcome(
            &reads,
            "median",
            format!(
                "median read length {median} < min-length {}",
                setting.min_length
            ),
        ));
    }
    if median >= setting.max_length {
        return Ok(fallback_outcome(
            &reads,
            "median",
            format!(
                "median read length {median} >= max-length {}",
                setting.max_length
            ),
        ));
    }

    let max_len = setting.max_length.min(2 * median);
    let mut reads = reads;
    for read in &mut reads {
        if !rq_passes(read, setting) {
            // smicing: FilteredByMinRq
            read.status = SbrStatus::FilteredByMinRq;
        } else if read.seq.len() > max_len {
            // smicing: FilteredByMaxLength
            read.status = SbrStatus::FilteredByMaxLength;
        }
    }

    // smicing sorts by -(distance + status-bonus), status bonus +100 for
    // Good && cx==3 reads, +10 for other Good reads, so the read closest to
    // the median length among full passes sorts first ("bigger, better").
    // `distance` is in (0, 1]; 1 == exactly median length.
    reads.sort_by(|a, b| sort_key(a, median).total_cmp(&sort_key(b, median)));

    let good: Vec<&Read> = reads.iter().filter(|r| r.is_good()).collect();
    if good.is_empty() {
        return Ok(fallback_outcome(
            &reads,
            "median",
            "no valid subreads left after filtering".into(),
        ));
    }

    // try_set_channel_status_too_few_passes: full passes only
    let np_candidate_cnt = reads.iter().filter(|r| r.is_good_full_pass()).count();
    if np_candidate_cnt < setting.min_np {
        return Ok(fallback_outcome(
            &reads,
            "median",
            format!(
                "too few passes: {np_candidate_cnt} full-pass read(s), min-np {}",
                setting.min_np
            ),
        ));
    }

    // --- 2. initial backbone: the first read after sorting ------------------
    let backbone = good[0].clone();
    let backbone_seq = backbone.seq.clone();

    // --- 3. build the bandmap aligner (poa_draft::build_aligner + sparc_draft
    //        overrides: `.with_cigar()`-equivalent EQX output) ---------------
    let aligner = build_aligner(backbone_seq.as_bytes(), "backbone");

    // --- 4. map every remaining read against the backbone -------------------
    let mut queries: Vec<Query> = vec![];
    let mut np = 0usize;
    for (idx, read) in good.iter().enumerate().skip(1) {
        let qname = (idx + 1).to_string();
        let mut query = None;
        for hit in aligner.map_seq(&qname, read.seq.as_bytes()).mappings {
            if hit.is_primary && !hit.is_supplementary {
                let identity = mapping_identity(&hit);
                if let Some((target_aligned, query_aligned)) =
                    aligned_2_str(&hit, backbone_seq.as_bytes(), read.seq.as_bytes())
                {
                    query = Some(Query::new(
                        target_aligned,
                        query_aligned,
                        hit.target_start,
                        hit.target_end,
                    ));
                }
                if read.cx == 3 && identity > setting.min_identity {
                    np += 1;
                }
                break;
            }
        }
        if let Some(query) = query {
            queries.push(query);
        }
    }

    if queries.is_empty() {
        return Ok(fallback_outcome(
            &reads,
            &backbone.name,
            "no read has a primary alignment against the backbone".into(),
        ));
    }

    // --- 5. sparc consensus -------------------------------------------------
    let consensus = match sparc::sparc_consensus(&backbone_seq, &queries, &setting.sparc) {
        Ok(consensus) => consensus,
        Err(err) => {
            return Ok(fallback_outcome(
                &reads,
                &backbone.name,
                format!("sparc consensus failed: {err}"),
            ));
        }
    };

    Ok(Outcome {
        output_name: backbone.name.clone(),
        consensus,
        n_aligned: queries.len(),
        np,
        fallback_reason: None,
    })
}

/// `set_cons_seq_according_to_subreads` replica: sort by (cx/3, len)
/// ascending (stable) and take the last read — the longest read of the
/// highest cx/3 group.
fn fallback_outcome(reads: &[Read], output_name: &str, reason: String) -> Outcome {
    // max_by keeps the last maximum on ties (std guarantee), matching the
    // stable-sort + last() semantics of set_cons_seq_according_to_subreads
    let fallback_read = reads.iter().max_by(|a, b| {
        (a.cx / 3, a.seq.len())
            .cmp(&(b.cx / 3, b.seq.len()))
            .then_with(|| std::cmp::Ordering::Greater) // ties: keep input order
    });
    let fallback_read = fallback_read.cloned().unwrap_or_else(|| Read {
        name: String::new(),
        seq: String::new(),
        qual: None,
        cx: 3,
        rq: None,
        status: SbrStatus::Good,
    });

    Outcome {
        output_name: output_name.to_string(),
        consensus: Consensus {
            seq: fallback_read.seq,
            start: None,
            end: 0,
        },
        n_aligned: 0,
        np: 0,
        fallback_reason: Some(reason),
    }
}

/// rq must be absent or >= min_rq
fn rq_passes(read: &Read, setting: &PipelineSetting) -> bool {
    read.rq.is_none_or(|rq| rq >= setting.min_rq)
}

/// sort key: -(distance + status-bonus); lower key sorts first
fn sort_key(read: &Read, median: usize) -> f32 {
    let distance = length_distance(read.seq.len(), median);
    let bonus = if read.is_good_full_pass() {
        100.
    } else if read.is_good() {
        10.
    } else {
        0.
    };
    -(distance + bonus)
}

/// deviation of `len` from `median` in (0, 1]; 1 == exactly median length
fn length_distance(len: usize, median: usize) -> f32 {
    let len = len as f32;
    let median = median as f32;
    (len / median).min(median / len)
}

/// smicing `utils::compute_median` equivalent (rounded)
fn compute_median(mut lengths: Vec<usize>) -> usize {
    assert!(!lengths.is_empty());
    lengths.sort_unstable();
    let mid = lengths.len() / 2;
    if lengths.len() % 2 == 1 {
        lengths[mid]
    } else {
        ((lengths[mid - 1] + lengths[mid]) as f32 / 2.).round() as usize
    }
}

/// replica of smicing `poa_draft::build_aligner` for the sparc pipeline, with
/// the EQX CIGAR output that `sparc_draft::sparc_consensus` enables on top
/// (`.with_cigar()` in the old builder: CIGAR + CS, per-call EQX flag).
fn build_aligner(anchor_seq: &[u8], name: &str) -> Aligner {
    let (k, w, short_insert) = match anchor_seq.len() {
        0..100 => (3, 1, true),
        100..200 => (4, 2, true),
        200..500 => (5, 3, false),
        500..1000 => (6, 4, false),
        1000..2000 => (7, 5, false),
        2000..5000 => (8, 6, false),
        5000..10000 => (9, 7, false),
        _ => (10, 8, false),
    };

    let mut aligner = Aligner::builder(Preset::MapOnt)
        .k(k)
        .w(w)
        .hpc(true)
        .mid_occ(1000)
        .from_seqs(vec![(name.to_string(), anchor_seq.to_vec())])
        .expect("bandmap preset defaults are always valid");

    aligner.options_mut().filtering.best_n = 1;
    if short_insert {
        aligner.options_mut().chaining.min_cnt = 2;
        aligner.options_mut().alignment.min_dp_max = 10; // min dp score
        aligner.options_mut().chaining.min_chain_score = 10; // important for short insert
        aligner.options_mut().alignment.min_dp_len = 0;
    }
    aligner.options_mut().flags.insert(AlignFlags::SAM_HIT_ONLY);
    aligner.options_mut().flags.insert(AlignFlags::OUT_CIGAR);
    aligner.options_mut().flags.insert(AlignFlags::EQX);
    aligner.output_config_mut().do_cigar = true;
    aligner.output_config_mut().do_cs = true;
    aligner.output_config_mut().eqx = true;
    aligner
}

/// identity over the aligned block (smicing `MappingExt::identity` +
/// `num_matched`; EQX ops only, so `op == 7` counts as matched)
fn mapping_identity(hit: &Mapping) -> f32 {
    match hit.cigar_ops.as_deref() {
        Some(ops) => {
            let matched: u32 = ops.iter().filter(|op| op.op == 7).map(|op| op.len).sum();
            let tot: u32 = ops.iter().map(|op| op.len).sum();
            matched as f32 / tot as f32
        }
        None => 0.0,
    }
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            _ => b'N',
        })
        .collect()
}

/// replica of smicing `align_ext::mapping_ext::aligned_2_str`: build the
/// m5-style gap-column aligned strings for one mapping.
///
/// For reverse-strand hits, `query_start`/`query_end` are on the original
/// query and the query slice is reverse-complemented so both aligned strings
/// run in the backbone direction; the resulting [`Query`] is then a plain
/// forward-strand alignment (smicing does not call `Query::reverse_strand`).
///
/// Returns `None` for unexpected CIGAR ops (soft/hard clips, splices), which
/// must not occur for EQX output without clips.
fn aligned_2_str(hit: &Mapping, target: &[u8], query: &[u8]) -> Option<(String, String)> {
    let ops = hit.cigar_ops.as_deref()?;
    let sbr_target = std::str::from_utf8(&target[hit.target_start..hit.target_end]).ok()?;

    let sbr_query = &query[hit.query_start..hit.query_end];
    let sbr_query: &str = if hit.strand == Strand::Reverse {
        &String::from_utf8(reverse_complement(sbr_query)).ok()?
    } else {
        std::str::from_utf8(sbr_query).ok()?
    };

    let mut aligned_target = String::new();
    let mut aligned_query = String::new();
    let mut target_cursor = 0usize;
    let mut query_cursor = 0usize;

    for &CigarOp { len, op } in ops {
        let cnt = len as usize;
        match op {
            0 | 7 | 8 => {
                aligned_target.push_str(&sbr_target[target_cursor..target_cursor + cnt]);
                aligned_query.push_str(&sbr_query[query_cursor..query_cursor + cnt]);
                target_cursor += cnt;
                query_cursor += cnt;
            }
            1 => {
                aligned_target.push_str(&"-".repeat(cnt));
                aligned_query.push_str(&sbr_query[query_cursor..query_cursor + cnt]);
                query_cursor += cnt;
            }
            2 => {
                aligned_target.push_str(&sbr_target[target_cursor..target_cursor + cnt]);
                aligned_query.push_str(&"-".repeat(cnt));
                target_cursor += cnt;
            }
            _ => return None,
        }
    }

    Some((aligned_target, aligned_query))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(name: &str, seq: &str) -> Read {
        Read {
            name: name.to_string(),
            seq: seq.to_string(),
            qual: None,
            cx: 3,
            rq: None,
            status: SbrStatus::Good,
        }
    }

    fn setting() -> PipelineSetting {
        PipelineSetting::default()
    }

    #[test]
    fn test_compute_median() {
        assert_eq!(compute_median(vec![3, 1, 2]), 2);
        assert_eq!(compute_median(vec![1, 2, 3, 4]), 3);
        assert_eq!(compute_median(vec![1, 2, 4, 5]), 3);
    }

    #[test]
    fn test_length_filters() {
        // median 4 < min-length 10: smicing marks the channel and emits a
        // subread-derived consensus (the longest read of the highest cx/3 group)
        let reads = vec![rec("a", "ACGT"), rec("b", "ACG")];
        let out = run_consensus(reads, &setting()).unwrap();
        assert_eq!(
            out.fallback_reason.as_deref().unwrap(),
            "median read length 4 < min-length 10"
        );
        assert_eq!(out.consensus.seq, "ACGT");
        assert_eq!(out.consensus.region(), sparc::PathRegion::Fallback);

        let reads = vec![
            rec("a", "ACGTACGTACGTACGTACGT"),
            rec("b", "ACGTACGTACGTACGTACGT"),
        ];
        let out = run_consensus(reads, &setting()).unwrap();
        assert_eq!(
            out.fallback_reason.as_deref().unwrap(),
            "too few passes: 2 full-pass read(s), min-np 3"
        );
        assert_eq!(out.consensus.seq, "ACGTACGTACGTACGTACGT"); // fallback emits a subread
    }

    /// rq filtering: subreads below min-rq are excluded from the backbone
    /// pick and from np (smicing: FilteredByMinRq)
    #[test]
    fn test_min_rq_filter() {
        let truth = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG";
        let mut reads = vec![
            rec("bb", truth),
            rec("r0", truth),
            rec("r1", truth),
            rec("r2", truth),
        ];
        reads[0].rq = Some(0.5); // below min_rq: must not become the backbone
        let setting = PipelineSetting {
            min_rq: 0.9,
            ..setting()
        };
        let out = run_consensus(reads, &setting).unwrap();
        assert!(out.fallback_reason.is_none());
        assert_eq!(out.output_name, "r0"); // first good read after sorting
        assert_eq!(out.consensus.seq, truth);
    }

    /// perfect reads: consensus should reproduce the true sequence, all reads
    /// aligned, np == read count
    #[test]
    fn test_consensus_perfect_reads() {
        let truth = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG";
        let reads = vec![rec("bb", truth)]
            .into_iter()
            .chain((0..5).map(|i| rec(&format!("r{i}"), truth)))
            .collect();
        let out = run_consensus(reads, &setting()).unwrap();
        assert!(out.fallback_reason.is_none());
        assert_eq!(out.n_aligned, 5);
        assert_eq!(out.np, 5);
        assert_eq!(out.consensus.seq, truth);
    }

    /// erroneous reads around a homopolymer: sparc must still produce a
    /// consensus and never panic
    #[test]
    fn test_consensus_with_errors() {
        let backbone = "ACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT";
        let variants = [
            "ACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
            "ACGTAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
            "ACGTAAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
            "ACGTAAAAACGTACGTAAAAACGTACGAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
            "ACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
            "ACGTAAAAACGTACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
            "ACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGTAAAAACGTACGT",
        ];
        let reads = std::iter::once(rec("bb", backbone))
            .chain(
                variants
                    .iter()
                    .enumerate()
                    .map(|(i, s)| rec(&format!("r{i}"), s)),
            )
            .collect();
        let out = run_consensus(reads, &setting()).unwrap();
        assert!(out.fallback_reason.is_none(), "unexpected fallback");
        assert_eq!(out.consensus.seq, backbone);
    }

    /// reverse-strand reads must contribute, mirroring smicing's strand
    /// handling inside `aligned_2_str`
    #[test]
    fn test_consensus_with_reverse_reads() {
        let truth = "GATCGGGCTAAGATCGGGCTAAGATCGGGCTAAGATCGGGCTAAGATCGGGCTAAGATCGGGCTAA";
        let rc = |seq: &str| -> String {
            seq.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => b'T',
                    b'T' => b'A',
                    b'C' => b'G',
                    _ => b'C',
                })
                .map(|b| b as char)
                .collect()
        };
        let mut reads = vec![rec("bb", truth)];
        for i in 0..4 {
            reads.push(rec(&format!("r{i}"), &rc(truth)));
        }
        let out = run_consensus(reads, &setting()).unwrap();
        assert!(out.fallback_reason.is_none());
        assert_eq!(out.consensus.seq, truth);
        assert_eq!(out.n_aligned, 4);
    }

    /// non-full-pass reads (cx != 3) can become the backbone but don't count
    /// towards np
    #[test]
    fn test_non_full_pass_reads() {
        let truth = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG";
        let mut reads = vec![rec("bb", truth)];
        for i in 0..2 {
            let mut r = rec(&format!("p{i}"), truth);
            r.cx = 1; // partial pass
            reads.push(r);
        }
        for i in 0..2 {
            reads.push(rec(&format!("f{i}"), truth)); // full pass
        }
        let out = run_consensus(reads, &setting()).unwrap();
        assert!(out.fallback_reason.is_none());
        assert_eq!(out.consensus.seq, truth);
        assert_eq!(out.n_aligned, 4);
        assert_eq!(out.np, 2); // only the cx==3 aligned reads count
    }

    #[test]
    fn test_backbone_is_closest_to_median() {
        // median is 20; the exact-median read must be picked as backbone even
        // though it appears last
        let reads = vec![
            rec("short", "ACGTACGTACGTACGTACG"), // len 19
            rec("long", "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG"), // len 42
            rec("bb", "ACGTACGTACGTACGTACGT"),   // len 20
        ]
        .into_iter()
        .chain((0..3).map(|i| rec(&format!("r{i}"), "ACGTACGTACGTACGTACGT")))
        .collect();
        let out = run_consensus(reads, &setting()).unwrap();
        assert_eq!(out.output_name, "bb");
    }
}
