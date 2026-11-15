# Usage

## 1. Prepare count matrices

MiamiOmics-scRNA starts from gene × cell count matrices. To go from FASTQ files to matrices, run
[nf-core/scrnaseq](https://nf-co.re/scrnaseq) (STARsolo, Cell Ranger, alevin-fry or kallisto|bustools) with this
repository's platform profiles, as described in [upstream.md](upstream.md).

Supported inputs per sample:

| Format | `path` points to | Auto-detected by |
|---|---|---|
| `10x_h5` | `filtered_feature_bc_matrix.h5` | `.h5` extension |
| `10x_mtx` | directory with `matrix.mtx(.gz)`, `features.tsv(.gz)`/`genes.tsv`, `barcodes.tsv(.gz)`, or its parent containing `filtered_feature_bc_matrix/` | `matrix.mtx` |
| `parse` | Parse Biosciences directory with `DGE.mtx` or `count_matrix.mtx(.gz)`, `all_genes.csv`, `cell_metadata.csv` | `DGE.mtx` / `count_matrix.mtx` |

STARsolo `Solo.out/Gene/filtered/` and alevin-fry/simpleaf outputs converted to 10x mtx (as written by nf-core/scrnaseq)
use the `10x_mtx` format. For multi-modal 10x files (for example CITE-seq), only the *Gene Expression* matrix is used.

## 2. Samplesheet

```csv
sample,path,raw_path,barcodes,format,condition,batch,sex
ctrl_1,/data/ctrl_1/outs/filtered_feature_bc_matrix.h5,/data/ctrl_1/outs/raw_feature_bc_matrix.h5,,10x_h5,control,run1,F
treat_1,/data/treat_1/outs/filtered_feature_bc_matrix.h5,/data/treat_1/outs/raw_feature_bc_matrix.h5,,auto,treated,run1,F
```

- `raw_path` (optional) enables SoupX for that sample. Rows without it are not corrected, and the report shows which samples were corrected.
- `barcodes` (optional) keeps only the listed barcodes. Use it for demultiplexed hashing pools, or to split a library into several samples.
- Metadata columns (here `condition`, `batch`, `sex`) are copied to every cell and can be used as `--batch_key`, as contrast variables
  and as covariates. They must be constant within a sample.

The samplesheet is validated before anything runs (unique sample names, known formats, the batch key and contrast columns exist),
and the validated copy is saved to `pipeline_info/samplesheet.valid.csv`.

## 3. Choosing key options

**Cells or nuclei.** Use `--assay_type nucleus` for snRNA-seq. Nuclei have little mitochondrial RNA, so the mito cap drops
from 20 % to 5 %, and a 3-MAD rule on a near-zero distribution would remove too many nuclei; if the MAD is 0, only the cap is applied.

**Species.** Mitochondrial, ribosomal and haemoglobin genes are matched by species-specific patterns:

| Species | mito | ribo | Hb |
|---|---|---|---|
| human | `^MT-` | `RPL*/RPS*` (strict, excludes e.g. RPS6KA1) | `HBA*/HBB/...` (excludes HBEGF, HBP1) |
| mouse | `^mt-` | `Rpl*/Rps*` | `Hba-*/Hbb-*` |
| rat | `^Mt-` / `^mt-` **plus** `assets/genesets/rat_mt_encoded_genes.txt` | pattern **plus** `assets/genesets/rat_ribosomal_genes.txt` | `Hba*/Hbb*` |

Rat annotations differ in how mitochondrial genes are named (`Mt-co1`, `COX1`, …), so the gene lists are matched case-insensitively
in addition to the pattern. To use your own lists, pass `--mito_genes` / `--ribo_genes`. Broad mitochondria-associated gene lists
(nuclear- and mtDNA-encoded, about 1,140 symbols) for rat and mouse are in `assets/genesets/*_mitochondrial_genes_broad.txt`. They are
**not** the standard "percent mito" definition; use them only if that is what you intend to measure.

**QC: flag or filter.** By default, failing cells are removed. `--qc_filter false` and `--doublet_remove false` keep every cell with
its flags (`qc_pass`, `qc_fail_*`, `doublet_class`), so that you can check after clustering whether the flagged cells form a real
population before deciding. Flagged cells stay in every downstream step (clustering, pseudobulk DE, composition) until you remove
them, and the cell funnel then reports them as flagged, not removed.

**Batch key.** Set `--batch_key` to the technical batch (library prep run, chip, sequencing lane), **not** to the biological variable you
want to compare. If condition and batch are confounded (for example one library per condition), no integration method can separate
them. Look at the "before / after" panel in `integration/integration_pca.png` and the batch-mixing entropy table before relying
on the integrated embedding.

**Resolution.** The pipeline computes all resolutions in `--cluster_resolutions` and uses `--cluster_resolution` downstream.
`clustering/cluster_resolution_summary.tsv` reports the number of clusters, the ARI between consecutive resolutions and subsampling
stability (median ARI over `--cluster_stability_iter` re-clusterings of 80 % of the cells). Decide the stability rule before you look
at biology, then re-run with `-resume --cluster_resolution <r>`. Only the downstream steps are recomputed.

**Annotation.** Choose any combination:

- `--singler_reference celldex::MonacoImmuneData` (human immune), `celldex::HumanPrimaryCellAtlasData`, `celldex::MouseRNAseqData`,
  `celldex::ImmGenData`, … These are downloaded on first use and need internet access on the compute node, or a pre-populated
  `EXPERIMENT_HUB_CACHE`.
- `--singler_reference my_ref.rds`: a `SummarizedExperiment` (log-expression in `logcounts`) or a Seurat object, with labels in
  `--singler_label_column`.
- `--singler_reference my_ref.tsv.gz`: gene × profile matrix of log-expression; first column = gene, column names = labels (repeats allowed).
- `--marker_sets markers.tsv` (`set`, `gene`): module scores per cell, and a label per cluster from the highest mean score.

`celltype`, which pseudobulk DE and composition use, comes from SingleR's cluster-level label, then marker sets, then the cluster id
(`--annotation_label_source auto`), or from any metadata column via `--celltype_column`. Labels are hypotheses. Check them against
`markers/markers_top.tsv` and compare SingleR with marker-set labels (`annotation/cluster_annotation.tsv`).

**Pseudobulk DE.** Provide `--contrasts`:

```tsv
contrast_id	variable	group_a	group_b	covariates
treated_vs_control	condition	treated	control	batch,sex
```

For each contrast and cell type, counts are summed per sample. Pseudobulks with fewer than `--pb_min_cells` cells are dropped,
and each group needs at least `--pb_min_reps` samples, otherwise the test is skipped and the reason is written to `de_summary.tsv`.
A covariate that makes the design rank-deficient (for example batch identical to condition) is dropped and reported.
Covariates whose values are all numbers (for example `age`) are modelled as continuous; give batches text labels (`b1`, `b2`) so that
they are modelled as factors.
With 2–3 replicates per group, few or no significant genes does not show that the groups are the same. Report the number of replicates
alongside the results.

## 4. Running

```bash
nextflow run pks72/MiamiOmics-scRNA -r 0.9.0 -profile <platform> \
    --input samplesheet.csv --contrasts contrasts.tsv --species human --batch_key batch \
    --singler_reference celldex::MonacoImmuneData --outdir results
```

Use `-resume` after changing downstream parameters. Unchanged per-sample steps are reused from cache.
Resources per process label are in `conf/base.config`. Override them with `-c my.config`, for example:

```groovy
process { withName: 'MERGE_INTEGRATE|CLUSTER' { memory = 128.GB; cpus = 8 } }
```

For more than about 200,000 cells, raise memory for `MERGE_INTEGRATE`, `CLUSTER`, `MARKERS` and `ANNOTATE`, and consider
`--cluster_stability_iter 0`.

## 5. Running a single step by hand

Every step is a standalone, documented R script in `bin/`:

```bash
Rscript bin/qc_sample.R --help
Rscript bin/pseudobulk_de.R --input annotated.rds --contrasts contrasts.tsv --method edger
```
