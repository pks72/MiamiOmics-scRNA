#!/usr/bin/env Rscript
## =============================================================================
## merge_integrate.R - merge samples, normalise, select HVGs, PCA, integrate
##
## 1. merge per-sample objects, drop genes detected in < --min_cells_per_gene cells,
##    attach sample metadata from the validated samplesheet;
## 2. normalisation: LogNormalize (shifted log, default) or SCTransform v2
##    (RNA is always log-normalised as well, for markers / scores / plots);
## 3. HVGs selected per batch layer and combined (batch-aware); mitochondrial,
##    ribosomal and haemoglobin genes are excluded from the HVG set;
## 4. PCA, then integration on --batch_key: harmony (default) | cca | rpca | none;
## 5. batch-mixing diagnostic: normalised Shannon entropy of batch labels among
##    each cell's 30 nearest neighbours, before and after integration
##    (1 = perfectly mixed, 0 = neighbours all from one batch); mean per reduction
##    and fraction of poorly mixed cells (entropy < 0.5).
## Look at the unintegrated PCA before trusting any integration, and do not use
## the biological variable of interest as batch_key.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Merge samples, normalise, HVG, PCA and integrate.",
  option_list = list(
    make_option("--inputs", type = "character", help = "Comma-separated per-sample .rds files [required]"),
    make_option("--samplesheet", type = "character", help = "Validated samplesheet CSV [required]"),
    make_option("--species", type = "character", default = "human", help = "human | mouse | rat [default %default]"),
    make_option("--normalization", type = "character", default = "lognormalize", help = "lognormalize | sctransform [default %default]"),
    make_option("--n_hvg", type = "integer", default = 2000, help = "Number of HVGs [default %default]"),
    make_option("--n_pcs", type = "integer", default = 30, help = "Number of PCs [default %default]"),
    make_option("--integration", type = "character", default = "harmony", help = "harmony | cca | rpca | none [default %default]"),
    make_option("--batch_key", type = "character", default = "sample", help = "Metadata column to integrate over [default %default]"),
    make_option("--min_cells_per_gene", type = "integer", default = 3, help = "Keep genes detected in >= this many cells [default %default]"),
    make_option("--seed", type = "integer", default = 42, help = "Random seed [default %default]"),
    make_option("--output", type = "character", default = "merged.rds", help = "Output .rds [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "MERGE_INTEGRATE", help = "Process name for versions.yml")
  )))
if (!is_set(opt$inputs) || !is_set(opt$samplesheet)) die("--inputs and --samplesheet are required")
opt$normalization <- tolower(opt$normalization); opt$integration <- tolower(opt$integration)
if (!opt$normalization %in% c("lognormalize", "sctransform")) die("unknown --normalization: ", opt$normalization)
if (!opt$integration %in% c("harmony", "cca", "rpca", "none")) die("unknown --integration: ", opt$integration)

suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(Matrix) })
set.seed(opt$seed)
options(future.globals.maxSize = 8 * 1024^3)

files <- parse_chr_list(opt$inputs)
objs <- lapply(files, readRDS)
log_msg("merging ", length(objs), " samples")
obj <- if (length(objs) == 1) objs[[1]] else merge(objs[[1]], objs[-1])
rm(objs); invisible(gc())
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])

## sample metadata
ss <- utils::read.csv(opt$samplesheet, check.names = FALSE, colClasses = "character", na.strings = "")
meta_cols <- setdiff(names(ss), c("sample", "path", "raw_path", "barcodes", "format"))
for (col in meta_cols) obj[[col]] <- ss[[col]][match(obj$sample, ss$sample)]
if (!opt$batch_key %in% colnames(obj@meta.data)) die("batch_key '", opt$batch_key, "' not found in metadata")
obj$batch_key <- as.character(obj@meta.data[[opt$batch_key]])

## gene filter
counts <- LayerData(obj, assay = "RNA", layer = "counts")
keep_genes <- rownames(counts)[Matrix::rowSums(counts > 0) >= opt$min_cells_per_gene]
n_genes_before <- nrow(obj)
obj <- subset(obj, features = keep_genes)
log_msg(sprintf("genes: %d -> %d (detected in >= %d cells)", n_genes_before, nrow(obj), opt$min_cells_per_gene))

pat <- species_patterns(opt$species)
exclude_hvg <- function(g) g[!(grepl(pat$mito, g) | grepl(pat$ribo, g) | grepl(pat$hb, g))]
n_batches <- length(unique(obj$batch_key))
npc <- min(opt$n_pcs, ncol(obj) - 1)

## split by batch so that HVGs / SCT models / CCA anchors are per batch
if (n_batches > 1) obj[["RNA"]] <- split(obj[["RNA"]], f = obj$batch_key)
obj <- NormalizeData(obj, verbose = FALSE)
if (opt$normalization == "lognormalize") {
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = opt$n_hvg, verbose = FALSE)
  hvg <- exclude_hvg(VariableFeatures(obj))
  VariableFeatures(obj) <- hvg
  obj <- ScaleData(obj, features = hvg, verbose = FALSE)
} else {
  obj <- SCTransform(obj, vst.flavor = "v2", variable.features.n = opt$n_hvg, verbose = FALSE, seed.use = opt$seed)
  hvg <- exclude_hvg(VariableFeatures(obj))
  VariableFeatures(obj) <- hvg
}
log_msg(sprintf("%d HVGs after excluding mito/ribo/hb genes", length(hvg)))
obj <- RunPCA(obj, features = hvg, npcs = npc, verbose = FALSE, seed.use = opt$seed)

red <- "pca"
if (opt$integration != "none" && n_batches < 2) {
  log_msg("WARNING: only one batch in '", opt$batch_key, "'; integration skipped")
} else if (opt$integration == "harmony") {
  suppressPackageStartupMessages(library(harmony))
  obj <- RunHarmony(obj, group.by.vars = "batch_key", reduction.use = "pca", dims.use = 1:npc,
                    reduction.save = "harmony", verbose = FALSE)
  red <- "harmony"
} else if (opt$integration %in% c("cca", "rpca")) {
  meth <- if (opt$integration == "cca") CCAIntegration else RPCAIntegration
  kw <- max(10, min(100, floor(min(table(obj$batch_key)) / 2)))
  obj <- IntegrateLayers(obj, method = meth, orig.reduction = "pca", new.reduction = "integrated",
                         normalization.method = if (opt$normalization == "sctransform") "SCT" else "LogNormalize",
                         dims = 1:npc, k.weight = kw, verbose = FALSE)
  red <- "integrated"
}
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
DefaultAssay(obj) <- "RNA"
obj@misc$miamiomics <- list(reduction = red, n_pcs = npc, normalization = opt$normalization,
                            integration = opt$integration, batch_key = opt$batch_key, hvg = hvg)

## batch-mixing diagnostic
batch_entropy <- function(emb, batch, k = 30) {
  k <- min(k, nrow(emb) - 1)
  idx <- RANN::nn2(emb, k = k + 1)$nn.idx[, -1, drop = FALSE]
  lv <- unique(batch); b <- match(batch, lv)
  if (length(lv) < 2) return(rep(NA_real_, nrow(emb)))
  apply(matrix(b[idx], nrow = nrow(idx)), 1, function(v) {
    p <- tabulate(v, nbins = length(lv)) / length(v); p <- p[p > 0]
    -sum(p * log(p)) / log(length(lv))
  })
}
mix <- data.frame(reduction = unique(c("pca", red)), mean_batch_entropy = NA_real_, frac_cells_entropy_below_0.5 = NA_real_)
for (i in seq_len(nrow(mix))) {
  e <- batch_entropy(Embeddings(obj, mix$reduction[i])[, 1:npc], obj$batch_key)
  mix$mean_batch_entropy[i] <- mean(e)
  mix$frac_cells_entropy_below_0.5[i] <- mean(e < 0.5)
}
mix$batch_key <- opt$batch_key; mix$n_batches <- n_batches
write_tsv(mix, "integration_batch_mixing.tsv")

## plots: elbow, unintegrated vs integrated embedding coloured by batch
sd <- obj[["pca"]]@stdev
p_elbow <- ggplot(data.frame(PC = seq_along(sd), sd = sd), aes(PC, sd)) + geom_point() + geom_line() +
  geom_vline(xintercept = npc, linetype = 2) + labs(title = "PCA elbow", y = "standard deviation") + theme_bw()
save_plot(p_elbow, "pca_elbow.png", width = 5, height = 4)
emb_df <- function(r) data.frame(Embeddings(obj, r)[, 1:2], batch = obj$batch_key, reduction = r, check.names = FALSE) |>
  stats::setNames(c("dim1", "dim2", "batch", "reduction"))
pdat <- do.call(rbind, lapply(unique(c("pca", red)), emb_df))
p_pca <- ggplot(pdat, aes(dim1, dim2, colour = batch)) + geom_point(size = 0.3, alpha = 0.6) +
  facet_wrap(~reduction, scales = "free") + theme_bw() + labs(title = paste("Batch (", opt$batch_key, ") before / after integration"))
save_plot(p_pca, "integration_pca.png", width = 9, height = 4.2)

saveRDS(obj, opt$output)
write_tsv(data.frame(n_cells = ncol(obj), n_genes = nrow(obj), n_samples = length(unique(obj$sample)),
                     n_batches = n_batches, normalization = opt$normalization, integration = opt$integration,
                     reduction = red, n_hvg = length(hvg), n_pcs = npc), "merge_summary.tsv")
log_msg(sprintf("merged object: %d cells x %d genes; reduction for clustering: %s", ncol(obj), nrow(obj), red))
write_versions(opt$versions, opt$process_name, c("Seurat", "SeuratObject", "harmony", "sctransform", "glmGamPoi"))
