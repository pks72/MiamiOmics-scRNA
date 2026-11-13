#!/usr/bin/env Rscript
## =============================================================================
## doublets.R - per-sample doublet detection
##
## Methods: scDblFinder (default; Germain et al. 2021, seeded) or DoubletFinder
## (McGinnis et al. 2019) as a fallback when scDblFinder is not installed
## ('auto'), or 'none'. Calls are stored as cell flags (doublet_class,
## doublet_score); --remove true drops called doublets, false keeps them flagged.
## Doublet callers agree poorly with each other, so calls should be read as
## flags to be revisited after clustering, not as ground truth.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Per-sample doublet detection (scDblFinder or DoubletFinder).",
  option_list = list(
    make_option("--sample", type = "character", help = "Sample name [required]"),
    make_option("--input", type = "character", help = "Input .rds (after QC) [required]"),
    make_option("--method", type = "character", default = "auto", help = "auto | scdblfinder | doubletfinder | none [default %default]"),
    make_option("--remove", type = "character", default = "true", help = "Remove called doublets (true) or only flag (false) [default %default]"),
    make_option("--rate_per_1k", type = "double", default = 0.008, help = "Expected doublet rate per 1,000 cells (DoubletFinder; 10x ~0.8%%) [default %default]"),
    make_option("--seed", type = "integer", default = 42, help = "Random seed [default %default]"),
    make_option("--outprefix", type = "character", default = NULL, help = "Output prefix [default <sample>]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "DOUBLETS", help = "Process name for versions.yml")
  )))
if (!is_set(opt$sample) || !is_set(opt$input)) die("--sample and --input are required")
pre <- if (is_set(opt$outprefix)) opt$outprefix else opt$sample

suppressPackageStartupMessages(library(Seurat))
set.seed(opt$seed)
obj <- readRDS(opt$input)
method <- tolower(opt$method)
if (method == "auto") {
  method <- if (requireNamespace("scDblFinder", quietly = TRUE)) "scdblfinder"
            else if (requireNamespace("DoubletFinder", quietly = TRUE)) "doubletfinder" else "none"
  log_msg("doublet method 'auto' resolved to: ", method)
}

n <- ncol(obj)
obj$doublet_score <- NA_real_
obj$doublet_class <- "singlet"
pkgs <- "Seurat"

if (method == "scdblfinder") {
  suppressPackageStartupMessages({ library(scDblFinder); library(SingleCellExperiment) })
  pkgs <- c(pkgs, "scDblFinder")
  sce <- SingleCellExperiment(list(counts = LayerData(obj, assay = "RNA", layer = "counts")))
  sce <- scDblFinder(sce, BPPARAM = BiocParallel::SerialParam(RNGseed = opt$seed), verbose = FALSE)
  obj$doublet_score <- sce$scDblFinder.score
  obj$doublet_class <- as.character(sce$scDblFinder.class)
} else if (method == "doubletfinder") {
  suppressPackageStartupMessages(library(DoubletFinder))
  pkgs <- c(pkgs, "DoubletFinder")
  npc <- min(20, n - 1)
  tmp <- NormalizeData(obj, verbose = FALSE)
  tmp <- FindVariableFeatures(tmp, verbose = FALSE)
  tmp <- ScaleData(tmp, verbose = FALSE)
  tmp <- RunPCA(tmp, npcs = npc, verbose = FALSE, seed.use = opt$seed)
  tmp <- FindNeighbors(tmp, dims = 1:npc, verbose = FALSE)
  tmp <- FindClusters(tmp, resolution = 0.5, verbose = FALSE, random.seed = opt$seed)
  sweep <- summarizeSweep(paramSweep(tmp, PCs = 1:npc, sct = FALSE), GT = FALSE)
  bc <- find.pK(sweep)
  pk <- as.numeric(as.character(bc$pK[which.max(bc$BCmetric)]))
  homotypic <- modelHomotypic(as.character(tmp$seurat_clusters))
  nexp <- round(opt$rate_per_1k * n / 1000 * n * (1 - homotypic))
  tmp <- doubletFinder(tmp, PCs = 1:npc, pN = 0.25, pK = pk, nExp = max(nexp, 1), sct = FALSE)
  sc_col <- grep("^pANN_", colnames(tmp@meta.data), value = TRUE)[1]
  cl_col <- grep("^DF.classifications_", colnames(tmp@meta.data), value = TRUE)[1]
  obj$doublet_score <- tmp@meta.data[[sc_col]]
  obj$doublet_class <- tolower(tmp@meta.data[[cl_col]])
} else if (method != "none") {
  die("unknown doublet method: ", method)
}
obj$doublet_method <- method

n_dbl <- sum(obj$doublet_class == "doublet")
write_tsv(data.frame(cell = colnames(obj), sample = opt$sample, doublet_method = method,
                     doublet_score = obj$doublet_score, doublet_class = obj$doublet_class),
          paste0(pre, ".doublets.tsv.gz"))
if (as_flag(opt$remove) && n_dbl > 0) obj <- subset(obj, cells = colnames(obj)[obj$doublet_class != "doublet"])
write_tsv(funnel_row(opt$sample, "6_doublets", n, ncol(obj),
                     sprintf("%s (%s)%s", method, if (as_flag(opt$remove)) "removed" else "flagged only",
                             if (method == "none") "" else sprintf("; %d called", n_dbl))),
          paste0(pre, ".doublet_funnel.tsv"))
saveRDS(obj, paste0(pre, ".doublets.rds"))
log_msg(sprintf("sample %s: %d doublets called by %s (%.1f%%)", opt$sample, n_dbl, method, 100 * n_dbl / max(n, 1)))
write_versions(opt$versions, opt$process_name, pkgs)
