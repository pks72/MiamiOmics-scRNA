# MiamiOmics-scRNA

**Downstream single-cell and single-nucleus RNA-seq analysis, from count matrices to annotated clusters, pseudobulk differential expression and cell-type composition. Built with Nextflow and R/Seurat; runs the same way on a laptop, an HPC cluster or a cloud VM.**

[![CI](https://github.com/pks72/MiamiOmics-scRNA/actions/workflows/ci.yml/badge.svg)](https://github.com/pks72/MiamiOmics-scRNA/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?logo=docker)](https://www.docker.com/)
[![run with apptainer](https://img.shields.io/badge/run%20with-apptainer-1d355c.svg)](https://apptainer.org/)

## Overview

MiamiOmics-scRNA starts from the count matrices produced by Cell Ranger, STARsolo, alevin-fry or Parse Biosciences
and runs a reviewed, parameter-driven Seurat analysis. Upstream alignment is **not** reimplemented here; use
[nf-core/scrnaseq](https://nf-co.re/scrnaseq) with this repository's platform profiles ([docs/upstream.md](docs/upstream.md)).

The method choices follow *Single-cell best practices* (Heumos et al., *Nat Rev Genet* 2023; [sc-best-practices.org](https://www.sc-best-practices.org)):
QC thresholds are adaptive and set per sample, doublets are called per sample, the sample (not the cell) is the
replicate for differential expression, and each step logs what it removed and why.

```
samplesheet.csv ──► SAMPLESHEET_CHECK
                       │
                       ▼  (per sample)
                  LOAD_SAMPLE ──► [AMBIENT_SOUPX] ──► QC_SAMPLE ──► DOUBLETS
                  10x h5 / mtx    if raw matrix      MAD-based,     scDblFinder
                  Parse           given              species-aware  (DoubletFinder fallback)
                       │
                       ▼  (all samples)
                  MERGE_INTEGRATE ──► CLUSTER ──► MARKERS
                  LogNormalize/SCT     multi-resolution, UMAP,
                  HVG, PCA, Harmony    stability (subsampling ARI)
                  (CCA / RPCA / none)
                       │
                       ▼
                  ANNOTATE ──► PSEUDOBULK_DE ──► IPA upload + GSEA .rnk
                  SingleR /     DESeq2 or edgeR
                  marker sets   per cell type
                       │
                       ├──► COMPOSITION (counts, proportions, propeller)
                       ├──► EXPORT (Seurat .rds, AnnData-compatible mtx + obs, .h5ad)
                       └──► REPORT (self-contained HTML, cell funnel, software versions)
```

| Step | What it does | Tool |
|---|---|---|
| Load | 10x `filtered_feature_bc_matrix` (`.h5` or directory), Parse Biosciences DGE; optional barcode whitelist per sample | Seurat |
| Ambient RNA (optional) | Per-sample soup estimate from the raw droplet matrix | SoupX |
| QC | Per-sample thresholds: 5 MAD on log counts and log genes, mitochondrial % (3 MAD, capped at 20 % for cells or 5 % for nuclei), ribosomal and haemoglobin % reported; species-aware gene sets for human, mouse and rat; flag-only mode | Seurat |
| Doublets | Per sample, seeded; calls kept as flags | scDblFinder (DoubletFinder fallback) |
| Normalisation | Shifted log (LogNormalize) or SCTransform v2; batch-aware HVGs with mito/ribo/Hb genes excluded | Seurat, glmGamPoi |
| Integration | Harmony (default), CCA, RPCA or none, plus a batch-mixing entropy diagnostic before and after integration | harmony, Seurat |
| Clustering | Louvain at several resolutions, UMAP, ARI between resolutions, subsampling stability | Seurat |
| Markers | One-vs-rest Wilcoxon for annotation | Seurat / presto |
| Annotation (optional) | SingleR at cell and cluster level (celldex or your own reference); marker-set module scores | SingleR, celldex |
| Pseudobulk DE | Counts summed per sample × cell type; DESeq2 or edgeR QL; covariates; checks for collinear covariates | DESeq2, edgeR |
| Exports | IPA-ready tables (gene, log2FC, p, padj) and GSEA pre-ranked `.rnk` | — |
| Composition | Counts and proportions per sample; propeller test when replicates allow | speckle |
| Outputs | Seurat `.rds`, AnnData-compatible export, `.h5ad` (zellkonverter), HTML report | zellkonverter |

## Quick start

Requirements: Nextflow ≥ 24.04 (Java 17+), plus Docker, Apptainer/Singularity or a local R installation.

```bash
# built-in test: public 10x PBMC 1k v3 data split into 4 pseudo-samples (a few minutes)
nextflow run pks72/MiamiOmics-scRNA -profile test,docker

# your data
nextflow run pks72/MiamiOmics-scRNA -profile docker \
    --input samplesheet.csv --species mouse --assay_type nucleus \
    --batch_key batch --contrasts contrasts.tsv \
    --singler_reference celldex::MouseRNAseqData --outdir results
```

## Input

**Samplesheet** (CSV). The columns `sample` and `path` are required. Every column not listed below is treated as sample-level metadata.

| Column | Required | Description |
|---|---|---|
| `sample` | yes | Unique sample ID (letters, digits, `.`, `_`, `-`) |
| `path` | yes | `filtered_feature_bc_matrix.h5`, a 10x matrix directory, or a Parse DGE directory (local path, URL or cloud URI) |
| `raw_path` | no | Raw (all-droplet) 10x matrix; enables SoupX for this sample |
| `barcodes` | no | Text file of barcodes to keep (e.g. after demultiplexing hashed pools) |
| `format` | no | `auto` (default), `10x_h5`, `10x_mtx`, `parse` |
| *any other* | no | Metadata such as `condition`, `batch`, `sex`, `age`, used in contrasts and plots |

Relative paths are resolved against the samplesheet's directory. Examples:
[`assets/samplesheet_example.csv`](assets/samplesheet_example.csv) and [`tests/data/samplesheet_test.csv`](tests/data/samplesheet_test.csv).

**Contrasts** (TSV, optional; enables pseudobulk DE): `contrast_id`, `variable`, `group_a`, `group_b`, optional `covariates` (comma-separated).
log2FC is reported as `group_a` relative to `group_b`. See [`assets/contrasts_example.tsv`](assets/contrasts_example.tsv).

**Marker sets** (TSV, optional): `set`, `gene`. See [`assets/marker_sets_pbmc_human.tsv`](assets/marker_sets_pbmc_human.tsv).

Full details: [docs/usage.md](docs/usage.md).

## Usage on platforms

Only the `-profile` changes between platforms; software versions and parameters stay the same. See [docs/platforms.md](docs/platforms.md).

| Platform | Profile |
|---|---|
| University of Miami Pegasus (LSF + Apptainer) | `-profile pegasus --lsf_project <project>` |
| PSC Bridges-2, NSF ACCESS (Slurm + Singularity) | `-profile bridges2 --slurm_account <allocation>` |
| Indiana Jetstream2, NSF ACCESS (cloud VM + Docker) | `-profile jetstream2 --max_cpus 32 --max_memory 120.GB` |
| Workstation (Docker / Singularity / conda / local R) | `-profile docker` · `singularity` · `conda` · `local` |

## Outputs

| Path | Contents |
|---|---|
| `miamiomics_scrna_report.html` | Self-contained run summary (funnel, QC thresholds, integration, clusters, annotation, DE, composition, versions) |
| `qc/` | Per-sample load stats, QC thresholds, per-cell QC flags, doublet calls, SoupX stats, `cell_funnel.tsv` |
| `integration/` | Merge summary, batch-mixing entropy, PCA / integration plots |
| `clustering/` | Resolution sweep with stability, cluster sizes per sample, UMAPs |
| `markers/` | All markers and top markers per cluster, dot plot |
| `annotation/` | Cluster and cell annotations, SingleR labels, module-score heatmap |
| `pseudobulk_de/` | `de/` tables, `ipa/` IPA uploads, `gsea/` `.rnk` files, `de_summary.tsv`, pseudobulk counts and PCA |
| `composition/` | Counts and proportions per sample × cell type, propeller results, bar plot |
| `objects/` | `<prefix>.seurat.rds`, `anndata_export/` (mtx + obs + embeddings), `<prefix>.h5ad` |
| `pipeline_info/` | `software_versions.yml`, `params.json`, validated samplesheet, Nextflow timeline / report / trace / DAG |

Details: [docs/output.md](docs/output.md).

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | — | Samplesheet CSV |
| `--contrasts` | `null` | Contrasts TSV; enables pseudobulk DE |
| `--outdir` | `results` | Output directory |
| `--species` | `human` | `human`, `mouse` or `rat` (sets mito/ribo/Hb gene patterns) |
| `--assay_type` | `cell` | `cell` or `nucleus` (mito cap 20 % or 5 %) |
| `--ambient_method` | `soupx` | `soupx` (only for rows with `raw_path`) or `none` |
| `--soupx_contamination` | `auto` | `auto` or a fixed fraction |
| `--qc_nmads` | `5` | MADs on log counts / log genes |
| `--qc_mito_nmads` | `3` | MADs (upper) on percent mito |
| `--qc_mito_max` | `null` | Mito cap (default 20 for cells, 5 for nuclei) |
| `--qc_ribo_max`, `--qc_hb_max` | `null` | Optional caps (otherwise reported only) |
| `--qc_min_features`, `--qc_min_counts` | `200`, `500` | Absolute floors |
| `--qc_filter` | `true` | `false` flags failing cells without removing them |
| `--mito_genes`, `--ribo_genes` | `null` | Gene-list files (rat defaults in `assets/genesets/`) |
| `--doublet_method` | `auto` | `auto`, `scdblfinder`, `doubletfinder`, `none` |
| `--doublet_remove` | `true` | `false` keeps doublets as flags |
| `--normalization` | `lognormalize` | `lognormalize` or `sctransform` |
| `--n_hvg`, `--n_pcs` | `2000`, `30` | HVGs and PCs |
| `--integration` | `harmony` | `harmony`, `cca`, `rpca`, `none` |
| `--batch_key` | `sample` | Metadata column treated as batch (never the biological variable of interest) |
| `--cluster_resolutions` | `0.2,0.5,0.8,1.2` | Resolutions to compute |
| `--cluster_resolution` | `0.5` | Resolution used downstream |
| `--cluster_stability_iter` | `5` | Subsampling iterations for stability (0 = off) |
| `--singler_reference` | `null` | `celldex::<Dataset>`, a reference `.rds`, or a `.tsv(.gz)` matrix |
| `--singler_label_column` | `label.main` | Label column of the reference |
| `--marker_sets` | `null` | Marker-set TSV for module scores |
| `--annotation_label_source` | `auto` | `auto` (SingleR > marker sets > cluster), `singler`, `module`, `cluster` |
| `--celltype_column` | `null` | Use an existing metadata column as `celltype` |
| `--de_method` | `deseq2` | `deseq2` or `edger` |
| `--pb_min_cells`, `--pb_min_reps` | `10`, `2` | Minimum cells per pseudobulk; minimum pseudobulks per group |
| `--de_fdr`, `--de_lfc` | `0.05`, `0` | Thresholds used in the DE summary counts (tables contain all genes) |
| `--export_h5ad` | `true` | Also write `.h5ad` via zellkonverter |
| `--seed` | `42` | Random seed used by every stochastic step |

## Reproducibility

- **Containers.** Every process runs in `ghcr.io/pks72/miamiomics-scrna:<version>`, built from [`containers/Dockerfile`](containers/Dockerfile)
  on the official Bioconductor image. [`containers/environment.yml`](containers/environment.yml) is the equivalent conda specification, and
  [`containers/Singularity.def`](containers/Singularity.def) is provided for sites without registry access.
- **Versions.** Each process writes `versions.yml`. These are collected into `pipeline_info/software_versions.yml` and printed in the HTML report,
  next to the full parameter set (`pipeline_info/params.json`).
- **Determinism.** A single `--seed` is passed to SoupX clustering, scDblFinder, PCA, Harmony, clustering, UMAP, stability subsampling and module scores.
- **Testing.** CI runs a stub run (workflow wiring) and R unit tests (`tests/testthat`). The test profile runs the full analysis on public data.

## Publications using this pipeline

<!-- VERIFY: Kerr NA, et al. Single cell RNA sequencing after moderate traumatic brain injury: effects of therapeutic hypothermia. J Neuroinflammation 2025;22(1):110. -->
<!-- VERIFY: Carney BN, et al. Brain Behav Immun 2025;129:757-777. -->

*(The list will be added after verification.)*

## Citations

If you use MiamiOmics-scRNA, please also cite the tools it wraps:

- **Nextflow**: Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol* 2017;35:316–319.
- **Seurat v5**: Hao Y, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nat Biotechnol* 2024;42:293–304.
- **SCTransform v2**: Choudhary S, Satija R. Comparison and evaluation of statistical error models for scRNA-seq. *Genome Biol* 2022;23:27.
- **glmGamPoi**: Ahlmann-Eltze C, Huber W. glmGamPoi: fitting Gamma-Poisson generalized linear models on single cell count data. *Bioinformatics* 2021;36:5701–5702.
- **SoupX**: Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience* 2020;9:giaa151.
- **scDblFinder**: Germain PL, et al. Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research* 2021;10:979.
- **DoubletFinder**: McGinnis CS, et al. DoubletFinder: doublet detection in single-cell RNA sequencing data using artificial nearest neighbors. *Cell Syst* 2019;8:329–337.
- **Harmony**: Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods* 2019;16:1289–1296.
- **SingleR / celldex**: Aran D, et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nat Immunol* 2019;20:163–172.
- **DESeq2**: Love MI, et al. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014;15:550.
- **edgeR**: Chen Y, et al. edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets. *Nucleic Acids Res* 2025;53:gkaf018.
- **speckle / propeller**: Phipson B, et al. propeller: testing for differences in cell type proportions in single cell data. *Bioinformatics* 2022;38:4720–4726.
- **presto**: Korsunsky I, et al. Presto scales Wilcoxon and auROC analyses to millions of observations. *bioRxiv* 2019. doi:10.1101/653253.
- **zellkonverter**: Zappia L, Lun A. zellkonverter: Conversion between scRNA-seq objects. Bioconductor package.
- **Best practices**: Heumos L, et al. Best practices for single-cell analysis across modalities. *Nat Rev Genet* 2023;24:550–572.
- **Test data**: 10x Genomics, "1k PBMCs from a Healthy Donor (v3 chemistry)", CC BY 4.0. Reference subset from Monaco G, et al. *Cell Rep* 2019;26:1627–1640 (via celldex).

## How to cite

See [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button reads it). A Zenodo DOI will be added at the first release.

## License

[MIT](LICENSE) © 2026 Praveen Kumar Singh, The Miami Project to Cure Paralysis, University of Miami Miller School of Medicine.

## Contact

Please open a [GitHub issue](https://github.com/pks72/MiamiOmics-scRNA/issues) for questions, bug reports or feature requests.
