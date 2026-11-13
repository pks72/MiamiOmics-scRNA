#!/usr/bin/env Rscript
## =============================================================================
## composition.R - cell-type composition per sample
##
## Writes cell counts and proportions per sample x celltype (long and wide) and a
## stacked bar chart. If a contrasts file is given and the `speckle` package is
## installed, propeller (Phipson et al. 2022; logit transform, samples as
## replicates) is run for each two-group contrast. Univariate per-celltype tests
## ignore the sum-to-one constraint; treat results as exploratory and confirm with
## a compositional model (e.g. scCODA) or a cluster-free method (e.g. Milo).
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Cell-type composition tables (and propeller tests if speckle is installed).",
  option_list = list(
    make_option("--input", type = "character", help = "Annotated .rds [required]"),
    make_option("--group_by", type = "character", default = "celltype", help = "Cell grouping column [default %default]"),
    make_option("--contrasts", type = "character", default = NULL, help = "Optional contrasts TSV"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "COMPOSITION", help = "Process name for versions.yml")
  )))
if (!is_set(opt$input)) die("--input is required")

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
obj <- readRDS(opt$input)
md <- obj@meta.data
grp <- as.character(md[[opt$group_by]])
tab <- table(sample = md$sample, celltype = grp)
long <- as.data.frame(tab, responseName = "n_cells")
long$proportion <- long$n_cells / ave(long$n_cells, long$sample, FUN = sum)
write_tsv(long, "composition_long.tsv")
wide <- as.data.frame.matrix(tab); wide <- cbind(sample = rownames(wide), wide)
write_tsv(wide, "composition_counts_wide.tsv")
prop <- as.data.frame.matrix(prop.table(tab, 1)); prop <- cbind(sample = rownames(prop), round(prop, 6))
write_tsv(prop, "composition_proportions_wide.tsv")

p <- ggplot(long, aes(sample, proportion, fill = celltype)) + geom_col(width = 0.8) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(title = "Cell-type composition per sample", y = "proportion of cells")
save_plot(p, "composition_barplot.png", width = max(6, 0.4 * nrow(tab) + 4), height = 5)

pkgs <- "Seurat"
if (is_set(opt$contrasts) && requireNamespace("speckle", quietly = TRUE)) {
  pkgs <- c(pkgs, "speckle", "limma")
  ct <- utils::read.delim(opt$contrasts, check.names = FALSE, colClasses = "character")
  res_all <- list()
  for (i in seq_len(nrow(ct))) {
    v <- ct$variable[i]; keep <- md[[v]] %in% c(ct$group_a[i], ct$group_b[i])
    if (length(unique(md$sample[keep])) < 4) { log_msg("propeller skipped for ", ct$contrast_id[i], ": < 4 samples"); next }
    r <- tryCatch(speckle::propeller(clusters = grp[keep], sample = md$sample[keep],
                                     group = factor(md[[v]][keep], levels = c(ct$group_b[i], ct$group_a[i])), transform = "logit"),
                  error = function(e) { log_msg("propeller failed for ", ct$contrast_id[i], ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) res_all[[ct$contrast_id[i]]] <- data.frame(contrast_id = ct$contrast_id[i], celltype = rownames(r), r, check.names = FALSE)
  }
  if (length(res_all)) write_tsv(do.call(rbind, res_all), "composition_propeller.tsv")
} else if (is_set(opt$contrasts)) {
  log_msg("speckle not installed: composition tests skipped (tables only)")
}
log_msg(sprintf("%d samples x %d celltypes", nrow(tab), ncol(tab)))
write_versions(opt$versions, opt$process_name, pkgs)
