# Changelog

All notable changes to this project are documented here. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions: [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Fixed
- Composition: propeller `PropRatio` / `Tstatistic` were `group_b` vs `group_a` (opposite to pseudobulk DE); now `group_a` vs `group_b`.
  propeller now requires >= 2 samples in each group instead of >= 4 samples in total.
- QC with `--qc_filter false`: the cell funnel no longer reports flagged cells as removed; a sample with < 2 passing cells stops with a clear message.
- Merge order (and the `-resume` cache key) no longer depends on task completion order.
- Pseudobulk metadata no longer breaks when a cell-type label contains `|`.
- Container: GitHub-installed presto and DoubletFinder pinned to commit SHAs.

## [0.9.0] - 2026-11-13

### Added
- Initial pipeline: samplesheet validation; loading of 10x (h5 / mtx) and Parse Biosciences matrices with optional barcode whitelists;
  optional SoupX ambient RNA correction; per-sample MAD-based QC with species-aware (human / mouse / rat) mitochondrial, ribosomal
  and haemoglobin gene sets and a flag-only mode; per-sample doublet detection (scDblFinder, DoubletFinder fallback);
  LogNormalize / SCTransform v2 normalisation with batch-aware HVGs; Harmony / CCA / RPCA integration with a batch-mixing
  diagnostic; multi-resolution clustering with subsampling stability; markers; SingleR (celldex or custom reference) and
  marker-set annotation; pseudobulk DESeq2 / edgeR per cell type with IPA-ready and GSEA `.rnk` exports; composition tables with
  optional propeller; Seurat `.rds`, AnnData-compatible mtx export and `.h5ad`; self-contained HTML report with a per-sample cell funnel.
- Platform profiles (Pegasus, Bridges-2, Jetstream2, Docker, Singularity, conda, local), test profile on public 10x PBMC data, R unit tests and CI.
- Documentation for running nf-core/scrnaseq upstream on the same platforms (`docs/upstream.md`).
