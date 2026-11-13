#!/usr/bin/env Rscript
## =============================================================================
## annotate.R - optional reference-based (SingleR) and marker-set annotation
##
## * SingleR (Aran et al. 2019) at cell level (pruned labels) AND cluster level
##   (clusters are annotated, not cells); reference = a celldex dataset
##   ("celldex::MonacoImmuneData"), a SummarizedExperiment / Seurat .rds, or a
##   TSV/CSV matrix (first column gene, other columns = reference profiles whose
##   column names are the labels).
## * Marker-set module scores (Seurat AddModuleScore) from a TSV with columns
##   `set`, `gene`; each cluster gets the set with the highest mean score.
## * `celltype` (used by pseudobulk DE and composition) is taken from
##   --celltype_column if given, else --label_source: auto = SingleR cluster
##   label > marker-set label > cluster id ("C<id>").
## A reference that lacks a cell state assigns those cells to the nearest
## reference class; report agreement between methods and treat labels as
## hypotheses until checked against markers.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Annotate clusters with SingleR and/or marker-set module scores.",
  option_list = list(
    make_option("--input", type = "character", help = "Clustered .rds [required]"),
    make_option("--reference", type = "character", default = NULL, help = "celldex::<Dataset> | reference .rds | .tsv(.gz)/.csv matrix"),
    make_option("--reference_label", type = "character", default = "label.main", help = "Label column in SE/Seurat reference [default %default]"),
    make_option("--marker_sets", type = "character", default = NULL, help = "TSV with columns set, gene"),
    make_option("--label_source", type = "character", default = "auto", help = "auto | singler | module | cluster [default %default]"),
    make_option("--celltype_column", type = "character", default = NULL, help = "Existing metadata column to use as celltype (overrides --label_source)"),
    make_option("--seed", type = "integer", default = 42, help = "Random seed [default %default]"),
    make_option("--output", type = "character", default = "annotated.rds", help = "Output .rds [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "ANNOTATE", help = "Process name for versions.yml")
  )))
if (!is_set(opt$input)) die("--input is required")

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
set.seed(opt$seed)
obj <- readRDS(opt$input)
DefaultAssay(obj) <- "RNA"
cl <- as.character(obj$seurat_clusters)
ann <- data.frame(cluster = sort(unique(obj$seurat_clusters)))
ann$cluster <- as.character(ann$cluster)
ann$n_cells <- as.integer(table(cl)[ann$cluster])
pkgs <- c("Seurat")

## ---- SingleR -------------------------------------------------------------------
load_reference <- function(ref, label_col) {
  if (startsWith(ref, "celldex::")) {
    suppressPackageStartupMessages(library(celldex))
    se <- getExportedValue("celldex", sub("^celldex::", "", ref))()
    return(list(mat = SummarizedExperiment::assay(se, "logcounts"), labels = se[[label_col]]))
  }
  if (grepl("\\.rds$", ref, ignore.case = TRUE)) {
    x <- readRDS(ref)
    if (inherits(x, "Seurat")) return(list(mat = LayerData(x, assay = DefaultAssay(x), layer = "data"), labels = x[[label_col, drop = TRUE]]))
    nm <- if ("logcounts" %in% SummarizedExperiment::assayNames(x)) "logcounts" else 1
    return(list(mat = SummarizedExperiment::assay(x, nm), labels = x[[label_col]]))
  }
  sep <- if (grepl("\\.csv(\\.gz)?$", ref, ignore.case = TRUE)) "," else "\t"
  ## read the header separately: label names repeat, and read.table would make them unique
  con <- if (grepl("\\.gz$", ref)) gzfile(ref) else file(ref)
  labels <- strsplit(readLines(con, n = 1L), sep, fixed = TRUE)[[1]][-1]
  close(con)
  df <- utils::read.table(if (grepl("\\.gz$", ref)) gzfile(ref) else ref, sep = sep, header = FALSE, skip = 1,
                          quote = "", comment.char = "")
  if (ncol(df) != length(labels) + 1L) die("reference matrix: header has ", length(labels), " labels but rows have ", ncol(df) - 1L, " values")
  mat <- as.matrix(df[, -1, drop = FALSE]); rownames(mat) <- df[[1]]; colnames(mat) <- labels
  list(mat = mat, labels = labels)
}

if (is_set(opt$reference)) {
  suppressPackageStartupMessages(library(SingleR))
  pkgs <- c(pkgs, "SingleR", "celldex")
  ref <- load_reference(opt$reference, opt$reference_label)
  test <- LayerData(obj, assay = "RNA", layer = "data")
  common <- intersect(rownames(test), rownames(ref$mat))
  log_msg(sprintf("SingleR: %d genes shared with reference (%d labels)", length(common), length(unique(ref$labels))))
  if (length(common) < 100) die("fewer than 100 genes shared with the reference - check species / gene symbols")
  bp <- BiocParallel::SerialParam()
  pc <- SingleR(test = test[common, ], ref = ref$mat[common, ], labels = ref$labels, BPPARAM = bp)
  obj$singler_label <- ifelse(is.na(pc$pruned.labels), "unassigned", pc$pruned.labels)
  pcl <- SingleR(test = test[common, ], ref = ref$mat[common, ], labels = ref$labels, clusters = cl, BPPARAM = bp)
  ann$singler_label <- pcl[ann$cluster, "labels"]
  ann$singler_cell_agreement <- vapply(ann$cluster, function(k) mean(obj$singler_label[cl == k] == ann$singler_label[ann$cluster == k]), numeric(1))
  obj$singler_cluster_label <- ann$singler_label[match(cl, ann$cluster)]
  write_tsv(data.frame(cell = colnames(obj), singler_label = obj$singler_label,
                       singler_delta = pc$delta.next), "singler_cell_labels.tsv.gz")
}

## ---- marker-set module scores --------------------------------------------------------
if (is_set(opt$marker_sets)) {
  ms <- utils::read.delim(opt$marker_sets, check.names = FALSE, comment.char = "#")
  if (!all(c("set", "gene") %in% names(ms))) die("--marker_sets needs columns 'set' and 'gene'")
  sets <- lapply(split(ms$gene, ms$set), function(g) intersect(unique(g), rownames(obj)))
  set_info <- data.frame(set = names(sets), n_genes_listed = as.integer(table(ms$set)[names(sets)]),
                         n_genes_found = lengths(sets))
  set_info$note <- ifelse(set_info$n_genes_found < 2, "skipped (< 2 genes found)",
                   ifelse(set_info$n_genes_found < 10, "small set (< 10 genes): score unstable", "ok"))
  write_tsv(set_info, "marker_set_genes_found.tsv")
  sets <- sets[lengths(sets) >= 2]
  if (length(sets)) {
    nm <- paste0("score_", safe_name(names(sets)))
    obj <- AddModuleScore(obj, features = unname(sets), name = "tmp_modscore_", seed = opt$seed,
                          ctrl = min(100, floor(nrow(obj) / 30)))
    old <- paste0("tmp_modscore_", seq_along(sets))
    for (i in seq_along(sets)) { obj[[nm[i]]] <- obj@meta.data[[old[i]]]; obj@meta.data[[old[i]]] <- NULL }
    means <- sapply(nm, function(s) tapply(obj@meta.data[[s]], cl, mean))
    means <- matrix(means, nrow = length(unique(cl)), dimnames = list(sort(unique(cl)), names(sets)))
    best <- apply(means, 1, function(v) if (max(v) > 0) names(v)[which.max(v)] else "unassigned")
    ann$module_label <- unname(best[ann$cluster])
    ann$module_top_score <- apply(means, 1, max)[ann$cluster]
    obj$module_cluster_label <- ann$module_label[match(cl, ann$cluster)]
    hm <- data.frame(cluster = rep(rownames(means), ncol(means)), set = rep(colnames(means), each = nrow(means)), score = as.vector(means))
    hm$cluster <- factor(hm$cluster, levels = levels(obj$seurat_clusters))
    p <- ggplot(hm, aes(set, cluster, fill = score)) + geom_tile() + scale_fill_gradient2(low = "#3B6FB6", high = "#B2182B") +
      theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(title = "Mean module score per cluster")
    save_plot(p, "module_scores_heatmap.png", width = 0.4 * length(sets) + 4, height = 0.25 * nrow(means) + 3)
  }
}

## ---- celltype ----------------------------------------------------------------------------
src <- tolower(opt$label_source)
if (is_set(opt$celltype_column)) {
  if (!opt$celltype_column %in% colnames(obj@meta.data)) die("--celltype_column '", opt$celltype_column, "' not in metadata")
  obj$celltype <- as.character(obj@meta.data[[opt$celltype_column]]); src <- paste0("column:", opt$celltype_column)
} else {
  if (src == "auto") src <- if ("singler_cluster_label" %in% colnames(obj@meta.data)) "singler" else
                             if ("module_cluster_label" %in% colnames(obj@meta.data)) "module" else "cluster"
  obj$celltype <- switch(src,
    singler = obj$singler_cluster_label,
    module  = obj$module_cluster_label,
    cluster = paste0("C", cl),
    die("unknown --label_source or label not available: ", src))
  if (is.null(obj$celltype)) die("label source '", src, "' requested but not computed")
}
obj@misc$miamiomics$celltype_source <- src
ann$celltype <- vapply(ann$cluster, function(k) names(sort(table(obj$celltype[cl == k]), decreasing = TRUE))[1], character(1))
write_tsv(ann, "cluster_annotation.tsv")
cell_cols <- intersect(c("sample", "seurat_clusters", "singler_label", "singler_cluster_label", "module_cluster_label", "celltype"),
                       colnames(obj@meta.data))
write_tsv(data.frame(cell = colnames(obj), obj@meta.data[, cell_cols, drop = FALSE]), "cell_annotation.tsv.gz")

for (col in intersect(c("celltype", "singler_label"), colnames(obj@meta.data))) {
  p <- DimPlot(obj, reduction = "umap", group.by = col, label = TRUE, repel = TRUE, label.size = 3) + ggtitle(col)
  save_plot(p, paste0("umap_", col, ".png"), width = 7.5, height = 5.5)
}
saveRDS(obj, opt$output)
log_msg(sprintf("celltype from '%s': %d labels", src, length(unique(obj$celltype))))
write_versions(opt$versions, opt$process_name, pkgs)
