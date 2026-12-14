//! Command-line definition. Parameter naming follows the original Sparc CLI
//! heritage documented in the `sparc` crate (`k`/`c`/`t`), while the
//! pipeline-level knobs (`min-np`, `min-length`, ...) mirror smicing's
//! `PoaSetting` (crates/smicing/src/poa_draft).

use std::path::Path;

use clap::{Args, Parser, Subcommand};

#[derive(Debug, Parser)]
#[command(
    name = "sparc-cli",
    about = "sparc consensus: backbone selection, read alignment and consensus generation",
    version
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Commands,
}

#[derive(Debug, Subcommand)]
pub enum Commands {
    /// Pick a backbone from the input reads (smicing-style), align the
    /// remaining reads against it with bandmap and run the sparc consensus.
    ///
    /// The input is one FASTA/FASTQ file holding the reads of a single
    /// molecule (a SMRT-cell "channel" in smicing terms).
    Consensus(ConsensusArgs),

    /// Run the sparc consensus from an explicit backbone FASTA plus a blasr
    /// m5 alignment file (original Sparc CLI style).
    M5(M5Args),

    /// Run the sparc consensus over a SMRT subread BAM, one consensus per
    /// ZMW channel (`ch` tag), exactly like smicing's consensus pipeline:
    /// subreads are grouped by channel, filtered by rq/cx/length and the
    /// per-channel consensus is emitted as `{rg_name}/{ch}`.
    Bam(BamArgs),
}

/// k / c / t mirror the original Sparc CLI bindings; defaults reproduce the
/// original CLI behavior (adaptive threshold disabled, sliding-window radius
/// 200).
#[derive(Debug, Args, Clone)]
pub struct SparcArgs {
    #[arg(
        short = 'k',
        long = "kmer",
        default_value_t = 1,
        help = "k-mer size, range [1, 16], suggested [1, 2]"
    )]
    pub kmer: u8,

    #[arg(
        short = 'c',
        long = "coverage-threshold",
        default_value_t = 2,
        help = "coverage threshold, suggested [1, 5]"
    )]
    pub coverage_threshold: u32,

    #[arg(
        short = 't',
        long = "threshold",
        default_value_t = -0.1,
        help = "adaptive threshold, [0.0, 0.3]; < 0 disables adaptivity (original CLI default)"
    )]
    pub threshold: f64,

    #[arg(
        long = "cov-radius",
        default_value_t = 200,
        help = "coverage sliding-window radius (original CLI: 200)"
    )]
    pub cov_radius: usize,
}

impl SparcArgs {
    pub fn to_sparc_config(&self) -> sparc::SparcConfig {
        sparc::SparcConfig {
            kmer: self.kmer,
            coverage_threshold: self.coverage_threshold,
            threshold: self.threshold,
            cov_radius: self.cov_radius,
            ..sparc::SparcConfig::default()
        }
    }
}

/// Pipeline-level filters, mirroring smicing's `PoaSetting` defaults.
#[derive(Debug, Args, Clone)]
pub struct PipelineArgs {
    #[arg(
        long = "min-np",
        default_value_t = 3,
        help = "minimum number of well-aligned reads (identity above min-identity); below this the longest read is emitted as fallback"
    )]
    pub min_np: usize,

    #[arg(
        long = "min-identity",
        default_value_t = 0.72,
        help = "alignment identity threshold for a read to count towards min-np (smicing: 0.72)"
    )]
    pub min_identity: f32,

    #[arg(
        long = "min-rq",
        default_value_t = 0.0,
        help = "minimum read quality (rq tag) for a full-pass subread to count (smicing: FilteredByMinRq)"
    )]
    pub min_rq: f32,

    #[arg(
        long = "min-length",
        default_value_t = 10,
        help = "median read length must be >= this, else the run aborts (smicing: FilteredByMinLength)"
    )]
    pub min_length: usize,

    #[arg(
        long = "max-length",
        default_value_t = 10_000_000,
        help = "median read length must be < this, else the run aborts (smicing: FilteredByMaxLength)"
    )]
    pub max_length: usize,
}

#[derive(Debug, Args, Clone)]
pub struct ConsensusArgs {
    #[arg(
        short = 'i',
        long = "inp",
        help = "input reads, FASTA or FASTQ (single molecule / channel)"
    )]
    pub inp: String,

    #[arg(
        short = 'o',
        long = "out",
        default_value = "out.consensus.fasta",
        help = "output consensus FASTA"
    )]
    pub out: String,

    #[command(flatten)]
    pub sparc: SparcArgs,

    #[command(flatten)]
    pub pipeline: PipelineArgs,
}

impl ConsensusArgs {
    /// smicing-style upfront input validation (`ConsensusArgs::check_file_exists`).
    pub fn check_file_exists(&self) {
        assert!(
            Path::new(&self.inp).exists(),
            "input file not found: {}",
            self.inp
        );
    }
}

#[derive(Debug, Args, Clone)]
pub struct M5Args {
    #[arg(
        short = 'b',
        long = "backbone",
        help = "backbone FASTA (first record is used)"
    )]
    pub backbone: String,

    #[arg(
        short = 'm',
        long = "m5",
        help = "blasr m5 alignment file (one row per read)"
    )]
    pub m5: String,

    #[arg(
        short = 'o',
        long = "out",
        default_value = "out.consensus.fasta",
        help = "output consensus FASTA"
    )]
    pub out: String,

    #[command(flatten)]
    pub sparc: SparcArgs,
}

impl M5Args {
    pub fn check_file_exists(&self) {
        for path in [&self.backbone, &self.m5] {
            assert!(Path::new(path).exists(), "input file not found: {path}");
        }
    }
}

#[derive(Debug, Args, Clone)]
pub struct BamArgs {
    #[arg(
        short = 'i',
        long = "inp",
        help = "input SMRT subread BAM (records grouped by ch)"
    )]
    pub inp: String,

    #[arg(
        short = 'o',
        long = "out",
        help = "output consensus FASTA; defaults to `<inp without .bam>.consensus.fasta`"
    )]
    pub out: Option<String>,

    #[arg(
        long = "max-passes",
        help = "cap the number of subreads used per channel (smicing maxPasses)"
    )]
    pub max_passes: Option<usize>,

    #[command(flatten)]
    pub sparc: SparcArgs,

    #[command(flatten)]
    pub pipeline: PipelineArgs,
}

impl BamArgs {
    pub fn check_file_exists(&self) {
        assert!(
            Path::new(&self.inp).exists(),
            "input file not found: {}",
            self.inp
        );
    }

    pub fn get_out_path(&self) -> String {
        self.out.clone().unwrap_or_else(|| {
            let stem = self.inp.strip_suffix(".bam").unwrap_or(&self.inp);
            format!("{stem}.consensus.fasta")
        })
    }
}
