# Outputs

All paths are relative to `--outdir`.

## Report

`miamiomics_scrna_report.html` is a single, self-contained HTML file with no external dependencies. It contains:
the input and cell funnel per sample, QC thresholds and plots, normalisation / integration summary with batch-mixing
diagnostics, the resolution sweep and UMAPs, annotation tables, the pseudobulk DE summary and PCA, composition, all parameters and
all software versions.

## qc/

| File | Description |
|---|---|
| `load/<sample>.load_stats.tsv` | Format, barcodes in matrix, barcodes listed / not found, cells loaded, median counts and genes |
| `ambient/<sample>.soupx_stats.tsv` | SoupX status and estimated contamination fraction (rho) |
| `cells/<sample>.qc_thresholds.tsv` | Per-sample lower/upper bounds and the rule used for each metric |
| `cells/<sample>.qc_cells.tsv.gz` | Every input cell with its metrics and `qc_fail_*` / `qc_pass` flags |
| `cells/<sample>.qc_funnel.tsv` | Cells before / removed / after each QC step |
| `cells/<sample>.qc_violin.png`, `.qc_scatter.png` | Metric distributions with thresholds |
| `doublets/<sample>.doublets.tsv.gz` | Doublet score and class per cell |
| `cell_funnel.tsv` | All funnel steps for all samples, from loading to the final cell count (written by the report step) |

## integration/

`merge_summary.tsv` (cells, genes, samples, batches, normalisation, integration, HVGs, PCs);
`integration_batch_mixing.tsv` (mean normalised Shannon entropy of batch labels among each cell's 30 nearest neighbours, and the fraction of cells below 0.5,
for PCA and for the integrated reduction; 1 = fully mixed, 0 = neighbours all from one batch);
`integration_pca.png` (embedding coloured by batch, before and after integration) and `pca_elbow.png`.

## clustering/

`cluster_resolution_summary.tsv`: number of clusters, smallest cluster, ARI to the next resolution and subsampling stability per resolution;
`cluster_sizes_by_sample.tsv`; UMAPs coloured by cluster, sample, each categorical metadata column and QC metrics
(`umap_qc_metrics.png`, to check whether clusters are driven by depth, mitochondrial fraction or doublets).

## markers/

`markers_all.tsv.gz` (one-vs-rest Wilcoxon, positive markers), `markers_top.tsv` (top 10 per cluster with padj < 0.05) and
`markers_dotplot.png`. These tables are for annotation only. The clusters were defined from the same data, so the p-values are not evidence
that the clusters differ.

## annotation/

`cluster_annotation.tsv` (per cluster: size, SingleR label and the fraction of cells whose cell-level label agrees,
marker-set label and score, final `celltype`), `cell_annotation.tsv.gz`, `singler_cell_labels.tsv.gz` (pruned labels, delta),
`marker_set_genes_found.tsv` (genes found per set; small sets flagged), UMAPs and `module_scores_heatmap.png`.

## pseudobulk_de/

| File | Description |
|---|---|
| `pseudobulk_counts.tsv.gz` | Summed raw counts, genes × (celltype \| sample) |
| `pseudobulk_samples.tsv` | One row per pseudobulk with cell count and sample metadata |
| `de_summary.tsv` | One row per contrast × celltype: samples per group, covariates used/dropped, genes tested, up/down at `--de_fdr`/`--de_lfc`, or why a test was skipped |
| `de/<contrast>__<celltype>.tsv` | Full results: gene, baseMean (DESeq2) or logCPM (edgeR), log2FC, stat, pvalue, padj |
| `ipa/<contrast>__<celltype>_ipa.txt` | IPA upload: `gene_symbol`, `log2FC`, `pvalue`, `padj` for **all** tested genes (so the dataset itself can serve as IPA's reference set); set the cutoff inside IPA |
| `gsea/<contrast>__<celltype>.rnk` | GSEA pre-ranked list (`sign(log2FC) × −log10 p`), usable with GSEA, fgsea or clusterProfiler |
| `pseudobulk_pca_<contrast>.png` | PCA of pseudobulks per cell type, to check for outlier samples and covariate structure |

## composition/

`composition_long.tsv`, `composition_counts_wide.tsv`, `composition_proportions_wide.tsv`, `composition_barplot.png` and, when
`speckle` is installed and both groups of a contrast have at least 2 samples, `composition_propeller.tsv`. `PropRatio` and
`Tstatistic` are `group_a` relative to `group_b` (the same direction as pseudobulk DE). propeller tests each cell type separately.
Confirm results with a compositional model (scCODA) or a cluster-free test (Milo).

## objects/

| File | Description |
|---|---|
| `<prefix>.seurat.rds` | Final Seurat v5 object: raw counts and log-normalised data in `RNA`, `SCT` if used, reductions `pca`, `harmony`/`integrated`, `umap`, all QC / doublet / cluster / annotation metadata; settings in `obj@misc$miamiomics` |
| `anndata_export/` | AnnData-compatible files, no Python needed: `matrix.mtx.gz` (raw counts, genes × cells), `features.tsv.gz`, `barcodes.tsv.gz`, `obs.tsv.gz`, `obsm_<reduction>.tsv.gz`, `var_hvg.tsv` |
| `<prefix>.h5ad` | AnnData file written by zellkonverter (`X` = counts, `layers['logcounts']`, `obsm['X_UMAP']`, …), if `--export_h5ad true` and the export succeeded (status in `export_summary.tsv`) |

To rebuild an AnnData object from `anndata_export/` in Python:

```python
import scanpy as sc, pandas as pd, scipy.io
X = scipy.io.mmread("anndata_export/matrix.mtx.gz").T.tocsr()
obs = pd.read_csv("anndata_export/obs.tsv.gz", sep="\t", index_col="cell")
var = pd.DataFrame(index=pd.read_csv("anndata_export/features.tsv.gz", header=None)[0].values)
adata = sc.AnnData(X=X, obs=obs, var=var)
adata.obsm["X_umap"] = pd.read_csv("anndata_export/obsm_umap.tsv.gz", sep="\t", index_col="cell").loc[obs.index].values
```

## pipeline_info/

`software_versions.yml` (tool versions from every process), `params.json`, `samplesheet.valid.csv`, and Nextflow's
`execution_report_*.html`, `execution_timeline_*.html`, `execution_trace_*.txt` and `pipeline_dag_*.html`.
