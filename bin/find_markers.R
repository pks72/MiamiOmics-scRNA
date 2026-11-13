#!/usr/bin/env Rscript
## =============================================================================
## find_markers.R - cluster marker genes (one-vs-rest Wilcoxon on log-normalised RNA)
##
## Uses Seurat::FindAllMarkers (presto-accelerated when installed). Marker
## tables are for ANNOTATION. Their p-values are not evidence that clusters
## differ, because the same data defined the clusters ("double dipping");
## condition effects are tested by pseudobulk_de.R.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Find marker genes for each cluster.",
  option_list = list(
    make_option("--input", type = "character", help = "Clustered .rds [required]"),
    make_option("--group_by", type = "character", default = "seurat_clusters", help = "Metadata column to group by [default %default]"),
    make_option("--min_pct", type = "double", default = 0.1, help = "Minimum detection fraction [default %default]"),
    make_option("--logfc", type = "double", default = 0.25, help = "Minimum log2FC [default %default]"),
    make_option("--max_cells_per_ident", type = "integer", default = 1000, help = "Downsample each group to this many cells (speed) [default %default]"),
    make_option("--top_n", type = "integer", default = 10, help = "Top markers per group in the summary table [default %default]"),
    make_option("--seed", type = "integer", default = 42, help = "Random seed [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "MARKERS", help = "Process name for versions.yml")
  )))
if (!is_set(opt$input)) die("--input is required")

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
obj <- readRDS(opt$input)
DefaultAssay(obj) <- "RNA"
Idents(obj) <- opt$group_by
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = opt$min_pct, logfc.threshold = opt$logfc,
                     max.cells.per.ident = opt$max_cells_per_ident, random.seed = opt$seed, verbose = FALSE)
if (!nrow(mk)) {
  mk <- data.frame(p_val = numeric(0), avg_log2FC = numeric(0), pct.1 = numeric(0), pct.2 = numeric(0),
                   p_val_adj = numeric(0), cluster = character(0), gene = character(0))
}
mk <- mk[order(mk$cluster, mk$p_val_adj, -mk$avg_log2FC), c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val", "p_val_adj")]
write_tsv(mk, "markers_all.tsv.gz")
top <- do.call(rbind, lapply(split(mk, mk$cluster), function(d) utils::head(d[d$p_val_adj < 0.05, ], opt$top_n)))
if (is.null(top)) top <- mk[0, ]
write_tsv(top, "markers_top.tsv")

top3 <- unique(unlist(lapply(split(top, top$cluster), function(d) utils::head(d$gene, 3))))
if (length(top3)) {
  p <- DotPlot(obj, features = top3) + RotatedAxis() + ggtitle("Top 3 markers per cluster") +
    theme(axis.text.x = element_text(size = 7))
  save_plot(p, "markers_dotplot.png", width = max(7, 0.25 * length(top3) + 3), height = 0.3 * length(unique(Idents(obj))) + 3)
}
log_msg(sprintf("%d marker rows; %d clusters", nrow(mk), length(unique(Idents(obj)))))
write_versions(opt$versions, opt$process_name, c("Seurat", "presto"))
