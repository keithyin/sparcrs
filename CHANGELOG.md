# Changelog

All notable changes to the `sparc` and `sparc-cli` crates are documented here.

## 0.7.1 (2026-12-14)

### Fixed

- Sliding-window max coverage (`cov_vec`) is now computed over the
  backbone prefix only, matching the C++ implementation where `node_vec`
  holds backbone nodes and branch/orphan nodes are not part of the
  window. Previously the whole arena was passed in, so for positions
  within `cov_radius` of the backbone end the right half of the window
  picked up branch-node coverage. That inflated the adaptive threshold
  (`round(max_cov * threshold)`) by one and lowered the last backbone
  node's score, flipping endpoint selection and truncating the 3' end of
  the consensus by 1–5 bases on affected inputs. Regression test:
  `test_tail_branch_node_must_not_broaden_coverage_window`.

## sparc-cli 0.1.0 (2026-12-14)

### Added

- `sparc-cli` crate (binary `sparc-cli`) driving the consensus pipeline
  end-to-end, mirroring smicing's sparc draft stage
  (`crates/smicing/src/sparc_draft`): read filtering/sorting by
  length-deviation from the median (`filter_subreads_and_sort`), initial
  backbone selection (first read after sorting), bandmap alignment of the
  remaining reads against the backbone (same `build_aligner` k/w table,
  hpc, EQX CIGAR output), `aligned_2_str` gap-column conversion (with
  reverse-strand handling) and `sparc_consensus` generation. Falls back to
  the backbone on too-few-passes / no-alignment / sparc errors, like
  smicing's `set_cons_seq_according_to_subreads`. Subcommands:
  - `consensus`: reads FASTA/FASTQ -> backbone selection + alignment +
    consensus (CLI flags `k`/`c`/`t`/`--cov-radius` keep the original Sparc
    CLI heritage; `--min-np`/`--min-identity`/`--min-length`/`--max-length`
    mirror smicing's `PoaSetting`). smicing's xpoa end repair is not ported.
  - `m5`: explicit backbone FASTA + blasr m5 alignments -> consensus
    (original Sparc CLI style); reproduces `sparc/testdata2/out.consensus.fasta`.
  - `bam`: SMRT subread BAM input (noodles-bam, no rust-htslib), mirroring
    smicing's `io::sbr_reader`: records grouped by the `ch` tag into
    channels, `cx`/`rq` aux tags drive the full-pass and min-rq filters
    (`filter_subreads_and_sort`), channels named `{rg_name}/{ch}` via the
    header's @RG `ID` -> `RN` mapping; one consensus per channel, falling
    back to a raw subread when the channel fails (too few passes, no valid
    subreads, length outliers) like `set_cons_seq_according_to_subreads`.
    Channels are streamed one at a time.

## 0.7.0 (2026-10-06)

Breaking changes — API types and validation only; the computation itself is
unchanged and remains byte-identical to the C++ implementation across the
3860+ differential parity scenarios.

### Changed

- `SparcConfig` field types are now precise, making invalid states
  unrepresentable: `kmer: u8`, `coverage_threshold: u32`, `cov_radius: usize`.
  `SparcError::InvalidCovRadius` is gone (negative radius can no longer be
  expressed).
- `threshold = +inf` is rejected (`SparcError::InvalidThreshold`, message now
  "must not be NaN or +infinity"); negative values including `-inf` keep the
  "disable adaptive threshold" semantics.
- `debug: bool` is replaced by `debug_output: Option<DebugConfig>`. Debug
  artifacts (`align_profile.txt`, `subgraph.dot`, `subgraph_cns.dot`,
  `DEBUG.consensus.fasta`) are written into `DebugConfig::output_dir` instead
  of the process CWD, and file-creation failures now return the new
  `SparcError::DebugWrite` instead of panicking. The `subgraph_begin` /
  `subgraph_end` parameters moved into `DebugConfig` (as `usize`).
- `SparcError::M5Parse(String)` became `M5Parse { line, message }` with a
  1-based line number; parse errors now tell you which line failed.
- `SparcConfig` is no longer `Copy` (it holds `Option<DebugConfig>`); it
  remains `Clone`.

### Added

- `M5Reader<R: BufRead>` — an `Iterator<Item = Result<Query, SparcError>>`
  for streaming m5 files; `parse_m5` is now a thin wrapper over it.
- `Query::new` accepts `impl Into<String>`; read-only accessors for all
  `Query` fields (`query_aligned_sequence()`, `target_start()`, ...).
  `query_start`/`query_end` are documented as informational only (the
  algorithm does not use them).
- `Consensus::region() -> PathRegion` (`Backbone { start, end }` /
  `OrphanHead { end }` / `Fallback`) replaces manual decoding of the
  `start`/`end` sentinel encoding (which is kept for compatibility).
- `serde` feature (off by default) implementing `Serialize`/`Deserialize`
  for the public types.
- `#[must_use]` on `Query::reverse_strand`; `#![warn(missing_docs)]`;
  doctests for `Query`, `M5Reader`.
- CI: MSRV job (1.85), rustdoc with `-D warnings`, cargo-semver-checks,
  macOS build, `--features serde` test run, clippy over all targets.

## 0.6.0

- Idiomatic API: `ScoringMethod` enum, `usize` node indices, dropped reserved
  config fields; thiserror-based `SparcError`. (See git history.)
