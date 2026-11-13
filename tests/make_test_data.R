#!/usr/bin/env Rscript
## =============================================================================
## make_test_data.R - regenerate the small files in tests/data/ (run once; the
## outputs are committed). Inputs are public:
##   * 10x Genomics "1k PBMCs from a Healthy Donor (v3 chemistry)",
##     pbmc_1k_v3_filtered_feature_bc_matrix.h5 (CC BY 4.0):
##     https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.h5
##   * celldex::MonacoImmuneData() (Monaco et al. 2019, Cell Reports), via ExperimentHub.
## Outputs:
##   tests/data/pbmc1k_part{1..4}_barcodes.txt  random, disjoint split of the barcodes
##       into 4 pseudo-samples (seeded) so that the pipeline can exercise integration,
##       pseudobulk DE and composition. The split is random: no real DE is expected.
##   tests/data/monaco_subset_reference.tsv.gz  Monaco logcounts restricted to the
##       union of SingleR classic markers (de.n = 30), all 114 profiles; column names
##       are the label.main labels.
## Usage: Rscript tests/make_test_data.R --h5 <filtered.h5> --outdir tests/data
## =============================================================================
suppressPackageStartupMessages(library(optparse))
opt <- parse_args(OptionParser(
  description = "Regenerate tests/data from public PBMC 1k v3 data and celldex::MonacoImmuneData.",
  option_list = list(
    make_option("--h5", type = "character", help = "pbmc_1k_v3_filtered_feature_bc_matrix.h5 [required]"),
    make_option("--outdir", type = "character", default = "tests/data", help = "Output directory [default %default]"),
    make_option("--seed", type = "integer", default = 1, help = "Seed for the barcode split [default %default]")
  )))
if (is.null(opt$h5)) stop("--h5 is required")
suppressPackageStartupMessages({ library(Seurat); library(celldex); library(SingleR) })
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

bc <- colnames(Read10X_h5(opt$h5))
set.seed(opt$seed)
part <- sample(rep(1:4, length.out = length(bc)))
for (k in 1:4) writeLines(sort(bc[part == k]), file.path(opt$outdir, sprintf("pbmc1k_part%d_barcodes.txt", k)))

ref <- MonacoImmuneData()
lab <- ref$label.main
mk <- getClassicMarkers(SummarizedExperiment::assay(ref, "logcounts"), lab, de.n = 30)
genes <- sort(unique(unlist(mk)))
mat <- round(SummarizedExperiment::assay(ref, "logcounts")[genes, ], 3)
colnames(mat) <- lab
con <- gzfile(file.path(opt$outdir, "monaco_subset_reference.tsv.gz"), "w")
utils::write.table(data.frame(gene = genes, mat, check.names = FALSE), con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
message(sprintf("wrote 4 barcode lists (%d barcodes) and a %d-gene x %d-profile reference", length(bc), length(genes), ncol(mat)))
