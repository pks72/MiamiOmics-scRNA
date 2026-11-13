#!/usr/bin/env Rscript
## =============================================================================
## load_sample.R - read one sample's count matrix into a Seurat object
##
## Supported inputs (auto-detected unless --format is given):
##   10x_h5   Cell Ranger / STARsolo-style filtered_feature_bc_matrix.h5
##   10x_mtx  directory with matrix.mtx(.gz), features.tsv(.gz)/genes.tsv, barcodes.tsv(.gz)
##   parse    Parse Biosciences directory with DGE.mtx or count_matrix.mtx(.gz),
##            all_genes.csv and cell_metadata.csv
## Multi-modal 10x files: only the "Gene Expression" modality is kept.
## Cell names become <sample>_<barcode> so that merged objects stay unique.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Load one sample (10x h5 / 10x mtx / Parse) into a Seurat object.",
  option_list = list(
    make_option("--sample", type = "character", help = "Sample name [required]"),
    make_option("--input", type = "character", help = "Path to .h5 file or matrix directory [required]"),
    make_option("--format", type = "character", default = "auto", help = "auto | 10x_h5 | 10x_mtx | parse [default %default]"),
    make_option("--barcodes", type = "character", default = NULL, help = "Optional file with barcodes to keep (one per line)"),
    make_option("--output", type = "character", default = NULL, help = "Output .rds [default <sample>.loaded.rds]"),
    make_option("--stats", type = "character", default = NULL, help = "Output stats TSV [default <sample>.load_stats.tsv]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path [default %default]"),
    make_option("--process_name", type = "character", default = "LOAD_SAMPLE", help = "Process name for versions.yml")
  )))
if (!is_set(opt$sample) || !is_set(opt$input)) die("--sample and --input are required")
if (!is_set(opt$output)) opt$output <- paste0(opt$sample, ".loaded.rds")
if (!is_set(opt$stats)) opt$stats <- paste0(opt$sample, ".load_stats.tsv")

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

find_first <- function(dir, names) {
  for (n in names) { f <- file.path(dir, n); if (file.exists(f)) return(f) }
  NULL
}

detect_format <- function(path) {
  if (!dir.exists(path)) {
    if (grepl("\\.h5$", path, ignore.case = TRUE)) return("10x_h5")
    die("cannot detect format of file: ", path)
  }
  if (!is.null(find_first(path, c("matrix.mtx", "matrix.mtx.gz")))) return("10x_mtx")
  if (!is.null(find_first(path, c("DGE.mtx", "DGE.mtx.gz", "count_matrix.mtx", "count_matrix.mtx.gz")))) return("parse")
  if (dir.exists(file.path(path, "filtered_feature_bc_matrix"))) return("10x_mtx")
  die("cannot detect format of directory: ", path)
}

read_parse <- function(dir) {
  mtx <- find_first(dir, c("DGE.mtx", "DGE.mtx.gz", "count_matrix.mtx", "count_matrix.mtx.gz"))
  genes <- utils::read.csv(find_first(dir, c("all_genes.csv", "all_genes.csv.gz")))
  cells <- utils::read.csv(find_first(dir, c("cell_metadata.csv", "cell_metadata.csv.gz")))
  m <- Matrix::readMM(mtx)
  if (nrow(m) == nrow(cells) && ncol(m) == nrow(genes)) m <- Matrix::t(m)   # Parse writes cells x genes
  gname <- if ("gene_name" %in% names(genes)) genes$gene_name else genes[[1]]
  rownames(m) <- make.unique(as.character(gname))
  colnames(m) <- as.character(if ("bc_wells" %in% names(cells)) cells$bc_wells else cells[[1]])
  methods::as(m, "CsparseMatrix")
}

fmt <- if (opt$format == "auto") detect_format(opt$input) else opt$format
log_msg("sample ", opt$sample, ": reading ", fmt, " from ", opt$input)
counts <- switch(fmt,
  "10x_h5"  = Read10X_h5(opt$input),
  "10x_mtx" = Read10X(if (dir.exists(file.path(opt$input, "filtered_feature_bc_matrix"))) file.path(opt$input, "filtered_feature_bc_matrix") else opt$input),
  "parse"   = read_parse(opt$input),
  die("unknown format: ", fmt))
if (is.list(counts)) {
  if (!"Gene Expression" %in% names(counts)) die("multi-modal input without a 'Gene Expression' matrix")
  log_msg("multi-modal input; keeping 'Gene Expression' (dropping: ", paste(setdiff(names(counts), "Gene Expression"), collapse = ", "), ")")
  counts <- counts[["Gene Expression"]]
}
n_input <- ncol(counts)

n_listed <- NA_integer_; n_missing <- NA_integer_
if (is_set(opt$barcodes)) {
  keep <- read_gene_list(opt$barcodes)
  n_listed <- length(keep)
  n_missing <- sum(!keep %in% colnames(counts))
  if (n_missing == n_listed) die("none of the ", n_listed, " barcodes in ", opt$barcodes, " were found in the matrix")
  if (n_missing > 0) log_msg("WARNING: ", n_missing, " of ", n_listed, " listed barcodes are absent from the matrix")
  counts <- counts[, colnames(counts) %in% keep, drop = FALSE]
}

colnames(counts) <- paste(opt$sample, colnames(counts), sep = "_")
obj <- CreateSeuratObject(counts = counts, project = opt$sample, min.cells = 0, min.features = 0)
obj$sample <- opt$sample
obj$barcode <- sub(paste0("^", opt$sample, "_"), "", colnames(obj))
saveRDS(obj, opt$output)

stats <- data.frame(sample = opt$sample, format = fmt, n_genes = nrow(obj), n_barcodes_in_matrix = n_input,
                    n_barcodes_listed = n_listed, n_listed_not_found = n_missing, n_cells_loaded = ncol(obj),
                    median_counts = stats::median(obj$nCount_RNA), median_genes = stats::median(obj$nFeature_RNA))
write_tsv(stats, opt$stats)
log_msg(sprintf("sample %s: %d cells x %d genes", opt$sample, ncol(obj), nrow(obj)))
write_versions(opt$versions, opt$process_name, c("Seurat", "SeuratObject", "Matrix", "hdf5r"))
