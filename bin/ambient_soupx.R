#!/usr/bin/env Rscript
## =============================================================================
## ambient_soupx.R - per-sample ambient RNA correction with SoupX
##
## Requires the RAW (unfiltered, all droplets) matrix of the same sample. The
## soup profile is estimated from empty droplets; contamination (rho) is estimated
## automatically (SoupX::autoEstCont) from quick per-sample clusters, or fixed via
## --contamination. If automatic estimation fails the sample is passed through
## uncorrected and the failure is recorded (never silently).
## Note (sc-best-practices.org): ambient correction protects the embedding and
## clustering; gene-level DE remains sensitive to residual ambient signal.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Correct ambient RNA contamination of one sample with SoupX.",
  option_list = list(
    make_option("--sample", type = "character", help = "Sample name [required]"),
    make_option("--input", type = "character", help = "Loaded sample .rds (from load_sample.R) [required]"),
    make_option("--raw", type = "character", help = "Raw matrix: 10x raw_feature_bc_matrix .h5 or directory [required]"),
    make_option("--contamination", type = "character", default = "auto", help = "'auto' or a fixed fraction, e.g. 0.1 [default %default]"),
    make_option("--seed", type = "integer", default = 42, help = "Random seed [default %default]"),
    make_option("--output", type = "character", default = NULL, help = "Output .rds [default <sample>.soupx.rds]"),
    make_option("--stats", type = "character", default = NULL, help = "Output stats TSV [default <sample>.soupx_stats.tsv]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "AMBIENT_SOUPX", help = "Process name for versions.yml")
  )))
if (!is_set(opt$sample) || !is_set(opt$input) || !is_set(opt$raw)) die("--sample, --input and --raw are required")
if (!is_set(opt$output)) opt$output <- paste0(opt$sample, ".soupx.rds")
if (!is_set(opt$stats)) opt$stats <- paste0(opt$sample, ".soupx_stats.tsv")

suppressPackageStartupMessages({ library(Seurat); library(SoupX); library(Matrix) })
set.seed(opt$seed)

obj <- readRDS(opt$input)
toc <- LayerData(obj, assay = "RNA", layer = "counts")
colnames(toc) <- obj$barcode

raw <- if (dir.exists(opt$raw)) Read10X(opt$raw) else Read10X_h5(opt$raw)
if (is.list(raw)) raw <- raw[["Gene Expression"]]
common <- intersect(rownames(toc), rownames(raw))
if (length(common) < 0.9 * nrow(toc)) die("raw and filtered matrices share only ", length(common), " of ", nrow(toc), " genes")
toc <- toc[common, ]; raw <- raw[common, ]

## quick per-sample clustering for autoEstCont
tmp <- CreateSeuratObject(toc)
tmp <- NormalizeData(tmp, verbose = FALSE)
tmp <- FindVariableFeatures(tmp, nfeatures = 2000, verbose = FALSE)
tmp <- ScaleData(tmp, verbose = FALSE)
tmp <- RunPCA(tmp, npcs = min(30, ncol(tmp) - 1), verbose = FALSE, seed.use = opt$seed)
tmp <- FindNeighbors(tmp, dims = 1:min(20, ncol(tmp) - 1), verbose = FALSE)
tmp <- FindClusters(tmp, resolution = 0.8, verbose = FALSE, random.seed = opt$seed)

sc <- SoupChannel(tod = raw, toc = toc, calcSoupProfile = TRUE)
sc <- setClusters(sc, stats::setNames(as.character(tmp$seurat_clusters), colnames(tmp)))
status <- "corrected"; rho <- NA_real_
if (tolower(opt$contamination) == "auto") {
  sc <- tryCatch(autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE),
                 error = function(e) { log_msg("WARNING: autoEstCont failed (", conditionMessage(e), ")"); NULL })
  if (is.null(sc)) status <- "auto_estimation_failed_uncorrected"
} else {
  sc <- setContaminationFraction(sc, as.numeric(opt$contamination))
}

if (!is.null(sc)) {
  rho <- mean(sc$metaData$rho)
  adj <- adjustCounts(sc, roundToInt = TRUE)
  colnames(adj) <- paste(opt$sample, colnames(adj), sep = "_")
  adj <- adj[, colnames(obj)]
  meta <- obj@meta.data[, c("sample", "barcode"), drop = FALSE]
  obj <- CreateSeuratObject(counts = adj, project = opt$sample, meta.data = meta)
}
obj$soupx_rho <- rho
saveRDS(obj, opt$output)
write_tsv(data.frame(sample = opt$sample, status = status, contamination_rho = rho,
                     n_cells = ncol(obj), n_genes = nrow(obj)), opt$stats)
log_msg(sprintf("sample %s: SoupX %s (rho = %s)", opt$sample, status, format(rho, digits = 3)))
write_versions(opt$versions, opt$process_name, c("Seurat", "SoupX"))
