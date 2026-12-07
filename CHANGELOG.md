# Changelog

## 0.2.0

* Require Rust 1.100.0 and test the minimum toolchain and stable in CI.
* Accept 4DN chromosome column aliases and signed integer sort keys. Preserve
  orientation, sorting metadata, and contigs when transforming pairs.
* Fix duplicate routing, pairsam duplicate flags, alignment input validation,
  and coordinate and reference validation during binning.
* Bound BGZF read-ahead, concurrent merge buffers, and spilled pixel merges.
  Stage output files and validate statistics before merging them.
* Add compatibility checks for Pairix, Cooler, and samtools, and extend the
  differential checks against pairtools.
* Update JSON and YAML dependencies to resolve RustSec findings. Audit the
  locked dependency graph in CI and publish tagged releases to crates.io.

## 0.1.0 (2026-09-10)

First release.

* `.pairs` reader/writer with header preservation, `#columns:`-driven column
  maps, plain/gzip/BGZF/LZ4 input by magic bytes, parallel BGZF output.
* `sort`: parallel external merge sort with pairtools block-sort semantics
  and stable tie-breaking; LZ4-compressed private run files; loser-tree
  k-way merge with parallel intermediate passes.
* `dedup`: pairtools-compatible duplicate detection (`max`/`sum` metrics,
  transitive or greedy clustering, `--extra-col-pair`, `--keep-parent-id`,
  output routing, embedded stats).
* `stats`: streaming pairtools-compatible statistics (TSV, YAML, JSON),
  merging of stats files.
* `flip`, `select` (safe expression engine), `bin` (COO/BG2, multi-resolution,
  bounded memory).
* `parse`: standard paired-end Hi-C SAM/BAM parsing (walk rescue, walks
  policies, extra columns, pairsam output).
* `process`: fused parse → flip → sort → dedup → stats/bin pipeline.
* `generate`: deterministic synthetic datasets for benchmarks.
