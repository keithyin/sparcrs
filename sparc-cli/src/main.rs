//! `sparc-cli`: backbone selection, bandmap alignment and sparc consensus
//! generation, mirroring smicing's sparc draft stage.

mod bam_reader;
mod cli;
mod fastx;
mod pipeline;

use std::fs::File;
use std::io::{BufWriter, Write};

use clap::Parser;
use cli::{BamArgs, Commands, ConsensusArgs, M5Args};
use sparc::SparcConfig;

fn main() {
    let cli = cli::Cli::parse();

    match cli.command {
        Commands::Consensus(args) => run_consensus_command(args),
        Commands::M5(args) => run_m5_command(args),
        Commands::Bam(args) => run_bam_command(args),
    }
}

fn run_consensus_command(args: ConsensusArgs) {
    args.check_file_exists();

    let records = fastx::read_fastx(&args.inp).expect("read input fastx failed");
    eprintln!(
        "[sparc-cli] loaded {} read(s) from {}",
        records.len(),
        args.inp
    );

    let setting = pipeline_setting(&args.sparc, &args.pipeline);
    let reads: Vec<pipeline::Read> = records.into_iter().map(pipeline::Read::from).collect();

    let outcome = match pipeline::run_consensus(reads, &setting) {
        Ok(outcome) => outcome,
        Err(err) => {
            eprintln!("[sparc-cli] error: {err}");
            std::process::exit(1);
        }
    };

    report_outcome(&outcome);
    write_consensus_fasta(&args.out, &outcome);
    eprintln!("[sparc-cli] consensus written to {}", args.out);
}

fn run_m5_command(args: M5Args) {
    args.check_file_exists();

    // first record of the backbone fasta is the backbone
    let records = fastx::read_fastx(&args.backbone).expect("read backbone fasta failed");
    assert!(
        !records.is_empty(),
        "backbone fasta is empty: {}",
        args.backbone
    );
    let backbone = &records[0].seq;

    let f = File::open(&args.m5).expect("open m5 failed");
    let queries = sparc::parse_m5(std::io::BufReader::new(f)).expect("parse m5 failed");
    eprintln!(
        "[sparc-cli] loaded {} m5 alignment(s) from {}",
        queries.len(),
        args.m5
    );

    let config: SparcConfig = args.sparc.to_sparc_config();
    let consensus = match sparc::sparc_consensus(backbone, &queries, &config) {
        Ok(consensus) => consensus,
        Err(err) => {
            eprintln!("[sparc-cli] sparc consensus failed: {err}");
            std::process::exit(1);
        }
    };

    let outcome = pipeline::Outcome {
        output_name: records[0].name.clone(),
        consensus,
        n_aligned: queries.len(),
        np: queries.len(),
        fallback_reason: None,
    };
    report_outcome(&outcome);
    write_consensus_fasta(&args.out, &outcome);
    eprintln!("[sparc-cli] consensus written to {}", args.out);
}

/// BAM mode: one consensus per ZMW channel, exactly like smicing's consensus
/// pipeline. Channels are streamed one at a time; every channel produces an
/// output record (a sparc consensus or a subread fallback, like smicing's
/// final record), written as `{rg_name}/{ch}`.
fn run_bam_command(args: BamArgs) {
    args.check_file_exists();
    let out_path = args.get_out_path();

    let reader =
        bam_reader::open_bam_channel_reader(&args.inp, args.max_passes).expect("open bam failed");
    let setting = pipeline_setting(&args.sparc, &args.pipeline);

    let file = File::create(&out_path).expect("create output file failed");
    let mut writer = BufWriter::new(file);

    let mut n_channels = 0usize;
    let mut n_consensus = 0usize;
    for channel in reader {
        let channel = match channel {
            Ok(channel) => channel,
            Err(err) => {
                eprintln!("[sparc-cli] bam read error: {err}");
                std::process::exit(1);
            }
        };
        n_channels += 1;

        let outcome = match pipeline::run_consensus(channel.subreads, &setting) {
            Ok(outcome) => outcome,
            Err(err) => {
                eprintln!("[sparc-cli] error for channel {}: {err}", channel.name);
                std::process::exit(1);
            }
        };

        if outcome.fallback_reason.is_none() {
            n_consensus += 1;
        }
        eprintln!(
            "[sparc-cli] {}: aligned: {}, np: {}{}",
            channel.name,
            outcome.n_aligned,
            outcome.np,
            outcome
                .fallback_reason
                .as_ref()
                .map(|r| format!(", fallback: {r}"))
                .unwrap_or_default()
        );

        write_outcome_record(&mut writer, &channel.name, &outcome);
    }
    writer.flush().expect("flush output failed");

    eprintln!(
        "[sparc-cli] processed {} channel(s) ({} sparc consensus, {} fallback); output written to {}",
        n_channels,
        n_consensus,
        n_channels - n_consensus,
        out_path
    );
}

fn pipeline_setting(
    sparc_args: &cli::SparcArgs,
    pipeline_args: &cli::PipelineArgs,
) -> pipeline::PipelineSetting {
    pipeline::PipelineSetting {
        min_np: pipeline_args.min_np,
        min_identity: pipeline_args.min_identity,
        min_rq: pipeline_args.min_rq,
        min_length: pipeline_args.min_length,
        max_length: pipeline_args.max_length,
        sparc: sparc_args.to_sparc_config(),
    }
}

fn report_outcome(outcome: &pipeline::Outcome) {
    match (&outcome.fallback_reason, outcome.consensus.region()) {
        (Some(reason), _) => {
            eprintln!(
                "[sparc-cli] fallback (no sparc consensus): {reason}; emitting a subread as-is"
            );
        }
        (None, sparc::PathRegion::Backbone { start, end }) => {
            eprintln!(
                "[sparc-cli] sparc consensus over backbone [{start}, {end}); aligned reads: {}, np: {}",
                outcome.n_aligned, outcome.np
            );
        }
        (None, sparc::PathRegion::OrphanHead { end }) => {
            eprintln!(
                "[sparc-cli] sparc consensus path head is off-backbone, end = {end}; aligned reads: {}, np: {}",
                outcome.n_aligned, outcome.np
            );
        }
        (None, sparc::PathRegion::Fallback) => {
            eprintln!("[sparc-cli] sparc returned no trusted path; emitting the backbone as-is");
        }
    }
}

fn write_consensus_fasta(path: &str, outcome: &pipeline::Outcome) {
    let file = File::create(path).expect("create output file failed");
    let mut writer = BufWriter::new(file);
    write_outcome_record(&mut writer, &outcome.output_name, outcome);
    writer.flush().expect("flush output failed");
}

fn write_outcome_record<W: Write>(writer: &mut W, name: &str, outcome: &pipeline::Outcome) {
    let desc = match &outcome.fallback_reason {
        Some(reason) => format!("sparc-fallback reason=\"{}\"", reason.replace('"', "'")),
        None => "sparc-consensus".to_string(),
    };
    let header = format!(
        ">{} {} start={} end={}",
        name,
        desc,
        outcome
            .consensus
            .start
            .map(|v| v.to_string())
            .unwrap_or_else(|| "-".into()),
        outcome.consensus.end
    );

    writeln!(writer, "{header}").expect("write output failed");
    for chunk in outcome.consensus.seq.as_bytes().chunks(60) {
        writeln!(writer, "{}", String::from_utf8_lossy(chunk)).expect("write output failed");
    }
}
