#!/usr/bin/env Rscript
## =============================================================================
## export_anndata.R - final Seurat object + AnnData-compatible export
##
## Always writes (no Python needed):
##   anndata_export/matrix.mtx.gz      raw counts, genes x cells (10x orientation)
##   anndata_export/features.tsv.gz    gene symbols
##   anndata_export/barcodes.tsv.gz    cell names
##   anndata_export/obs.tsv.gz         cell metadata
##   anndata_export/obsm_<reduction>.tsv.gz  embeddings (pca, harmony/integrated, umap)
##   anndata_export/var_hvg.tsv        HVGs used for PCA
## and, with --h5ad true and zellkonverter installed, <prefix>.h5ad
## (zellkonverter::writeH5AD; counts in X, log-normalised data in layers).
## See docs/output.md for a 6-line scanpy snippet that rebuilds the AnnData.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Save the final Seurat object and an AnnData-compatible export.",
  option_list = list(
    make_option("--input", type = "character", help = "Annotated .rds [required]"),
    make_option("--prefix", type = "character", default = "miamiomics_scrna", help = "Output prefix [default %default]"),
    make_option("--h5ad", type = "character", default = "true", help = "Also write .h5ad via zellkonverter if installed [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "EXPORT", help = "Process name for versions.yml")
  )))
if (!is_set(opt$input)) die("--input is required")

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
obj <- readRDS(opt$input)
DefaultAssay(obj) <- "RNA"
saveRDS(obj, paste0(opt$prefix, ".seurat.rds"))

d <- "anndata_export"; dir.create(d, showWarnings = FALSE)
counts <- LayerData(obj, assay = "RNA", layer = "counts")
mtx <- file.path(d, "matrix.mtx")
Matrix::writeMM(counts, mtx)
if (system2("gzip", c("-f", mtx)) != 0) die("gzip failed")
writeLines(rownames(counts), gzfile(file.path(d, "features.tsv.gz")))
writeLines(colnames(counts), gzfile(file.path(d, "barcodes.tsv.gz")))
obs <- data.frame(cell = colnames(obj), obj@meta.data, check.names = FALSE)
write_tsv(obs, file.path(d, "obs.tsv.gz"))
for (r in Reductions(obj)) {
  e <- Embeddings(obj, r)
  write_tsv(data.frame(cell = rownames(e), e, check.names = FALSE), file.path(d, paste0("obsm_", r, ".tsv.gz")))
}
hvg <- obj@misc$miamiomics$hvg
writeLines(if (is.null(hvg)) character(0) else hvg, file.path(d, "var_hvg.tsv"))

pkgs <- c("Seurat", "Matrix")
h5ad_status <- "not requested"
if (as_flag(opt$h5ad)) {
  if (requireNamespace("zellkonverter", quietly = TRUE)) {
    pkgs <- c(pkgs, "zellkonverter")
    h5ad_status <- tryCatch({
      sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(X = counts, logcounts = LayerData(obj, assay = "RNA", layer = "data")),
        colData = S4Vectors::DataFrame(obj@meta.data, check.names = FALSE))
      for (r in Reductions(obj)) SingleCellExperiment::reducedDim(sce, toupper(r)) <- Embeddings(obj, r)
      zellkonverter::writeH5AD(sce, paste0(opt$prefix, ".h5ad"), X_name = "X", compression = "gzip")
      "written"
    }, error = function(e) paste("failed:", conditionMessage(e)))
  } else {
    h5ad_status <- "zellkonverter not installed (mtx export written)"
  }
}
log_msg("h5ad: ", h5ad_status)
write_tsv(data.frame(n_cells = ncol(obj), n_genes = nrow(obj), reductions = paste(Reductions(obj), collapse = ","),
                     h5ad = h5ad_status), "export_summary.tsv")
write_versions(opt$versions, opt$process_name, pkgs)
