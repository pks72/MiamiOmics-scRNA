#!/usr/bin/env Rscript
## =============================================================================
## cluster.R - graph clustering at several resolutions + UMAP
##
## Louvain clustering (Seurat FindClusters) on the integrated reduction at every
## resolution in --resolutions; columns cluster_res_<r>. The resolution used
## downstream (--resolution) is copied to `seurat_clusters`. Two diagnostics help
## choose a resolution with a rule fixed in advance rather than by eye:
##   * ARI between consecutive resolutions (how much the partition changes);
##   * subsampling stability: --stability_iter re-clusterings of 80 % of cells,
##     ARI against the full-data labels (median reported per resolution).
## Cluster ids are neutral numbers until reviewed.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Cluster at multiple resolutions and compute UMAP.",
  option_list = list(
    make_option("--input", type = "character", help = "Merged/integrated .rds [required]"),
    make_option("--resolutions", type = "character", default = "0.2,0.5,0.8,1.2", help = "Comma-separated resolutions [default %default]"),
    make_option("--resolution", type = "double", default = 0.5, help = "Resolution used downstream [default %default]"),
    make_option("--k_param", type = "integer", default = 20, help = "k for the kNN graph [default %default]"),
    make_option("--stability_iter", type = "integer", default = 5, help = "Subsampling iterations for stability (0 = off) [default %default]"),
    make_option("--seed", type = "integer", default = 42, help = "Random seed [default %default]"),
    make_option("--output", type = "character", default = "clustered.rds", help = "Output .rds [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "CLUSTER", help = "Process name for versions.yml")
  )))
if (!is_set(opt$input)) die("--input is required")

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
set.seed(opt$seed)
obj <- readRDS(opt$input)
info <- obj@misc$miamiomics
red <- info$reduction; dims <- seq_len(info$n_pcs)
res <- sort(unique(c(parse_num_list(opt$resolutions), opt$resolution)))

## explicit graph names: with SCTransform the reduction's assay (SCT) differs from the default assay (RNA)
obj <- FindNeighbors(obj, reduction = red, dims = dims, k.param = opt$k_param, graph.name = c("mo_nn", "mo_snn"), verbose = FALSE)
obj <- FindClusters(obj, graph.name = "mo_snn", resolution = res, random.seed = opt$seed, verbose = FALSE)
for (r in res) {
  src <- paste0("mo_snn_res.", r)
  obj[[paste0("cluster_res_", r)]] <- obj@meta.data[[src]]
  obj@meta.data[[src]] <- NULL
}
obj$seurat_clusters <- obj@meta.data[[paste0("cluster_res_", opt$resolution)]]
Idents(obj) <- "seurat_clusters"
obj <- RunUMAP(obj, reduction = red, dims = dims, seed.use = opt$seed, verbose = FALSE)
obj@misc$miamiomics$resolution <- opt$resolution
obj@misc$miamiomics$resolutions <- res

## diagnostics
emb <- Embeddings(obj, red)[, dims, drop = FALSE]
summ <- data.frame(resolution = res, n_clusters = NA_integer_, smallest_cluster = NA_integer_,
                   ari_to_next_resolution = NA_real_, stability_median_ari = NA_real_, stability_min_ari = NA_real_)
for (i in seq_along(res)) {
  lab <- obj@meta.data[[paste0("cluster_res_", res[i])]]
  summ$n_clusters[i] <- length(unique(lab)); summ$smallest_cluster[i] <- min(table(lab))
  if (i < length(res)) summ$ari_to_next_resolution[i] <- adjusted_rand_index(lab, obj@meta.data[[paste0("cluster_res_", res[i + 1])]])
  if (opt$stability_iter > 0) {
    aris <- vapply(seq_len(opt$stability_iter), function(it) {
      set.seed(opt$seed + it)
      sub <- sort(sample(nrow(emb), floor(0.8 * nrow(emb))))
      g <- FindNeighbors(emb[sub, , drop = FALSE], k.param = opt$k_param, verbose = FALSE)
      cl <- FindClusters(g$snn, resolution = res[i], random.seed = opt$seed, verbose = FALSE)[[1]]
      adjusted_rand_index(cl, lab[sub])
    }, numeric(1))
    summ$stability_median_ari[i] <- stats::median(aris); summ$stability_min_ari[i] <- min(aris)
  }
}
summ$used_downstream <- summ$resolution == opt$resolution
write_tsv(summ, "cluster_resolution_summary.tsv")
sizes <- as.data.frame(table(cluster = obj$seurat_clusters, sample = obj$sample))
write_tsv(sizes, "cluster_sizes_by_sample.tsv")

## figures
p <- DimPlot(obj, reduction = "umap", label = TRUE, repel = TRUE) + ggtitle(paste("Clusters, resolution", opt$resolution))
save_plot(p, "umap_clusters.png", width = 6.5, height = 5)
p <- DimPlot(obj, reduction = "umap", group.by = "sample", shuffle = TRUE) + ggtitle("Sample")
save_plot(p, "umap_sample.png", width = 6.5, height = 5)
meta_cols <- setdiff(colnames(obj@meta.data), c("orig.ident", "sample", "barcode", "batch_key", "seurat_clusters"))
cat_cols <- meta_cols[vapply(meta_cols, function(cn) {
  v <- obj@meta.data[[cn]]; (is.character(v) || is.factor(v)) && length(unique(v)) %in% 2:20 && !startsWith(cn, "cluster_res_") && !startsWith(cn, "doublet")
}, logical(1))]
for (cn in cat_cols) {
  p <- DimPlot(obj, reduction = "umap", group.by = cn, shuffle = TRUE) + ggtitle(cn)
  save_plot(p, paste0("umap_meta_", safe_name(cn), ".png"), width = 6.5, height = 5)
}
qc_feats <- intersect(c("nCount_RNA", "nFeature_RNA", "percent_mito", "doublet_score"), colnames(obj@meta.data))
qc_feats <- qc_feats[vapply(qc_feats, function(f) any(!is.na(obj@meta.data[[f]])), logical(1))]
p <- FeaturePlot(obj, features = qc_feats, reduction = "umap", ncol = 2, order = FALSE) & theme(legend.key.width = grid::unit(0.3, "cm"))
save_plot(p, "umap_qc_metrics.png", width = 9, height = 7.5)
p <- ggplot(summ, aes(resolution, n_clusters)) + geom_line() + geom_point(aes(colour = stability_median_ari), size = 3) +
  scale_colour_viridis_c(limits = c(0, 1)) + theme_bw() + labs(title = "Clusters per resolution", colour = "stability\n(median ARI)")
save_plot(p, "cluster_resolution_sweep.png", width = 5.5, height = 4)

saveRDS(obj, opt$output)
log_msg(sprintf("resolution %g: %d clusters", opt$resolution, length(unique(obj$seurat_clusters))))
write_versions(opt$versions, opt$process_name, c("Seurat", "uwot"))
