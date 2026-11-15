#!/usr/bin/env Rscript
## =============================================================================
## qc_sample.R - per-sample, MAD-based adaptive cell QC
##
## Metrics: nCount_RNA, nFeature_RNA, percent_mito, percent_ribo, percent_hb,
## log10 genes per UMI (complexity). Thresholds are computed PER SAMPLE:
##   * counts / genes: median +/- nmads * MAD on log1p scale (default 5 MAD,
##     permissive, sc-best-practices.org) plus absolute floors;
##   * mito: upper bound = min(median + mito_nmads * MAD, mito_max) where
##     mito_max defaults to 20 % for cells and 5 % for nuclei;
##   * ribo / hb: reported, applied only if a cap is given.
## Species-aware gene sets: human ^MT-, mouse ^mt-, rat ^Mt-/^mt- plus optional
## gene-list files (union of pattern and list, case-insensitive).
## Every cell keeps its flags (qc_table) whether or not it is removed.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Per-sample MAD-based QC of a Seurat object.",
  option_list = list(
    make_option("--sample", type = "character", help = "Sample name [required]"),
    make_option("--input", type = "character", help = "Input .rds [required]"),
    make_option("--species", type = "character", default = "human", help = "human | mouse | rat [default %default]"),
    make_option("--assay_type", type = "character", default = "cell", help = "cell | nucleus (sets default mito cap) [default %default]"),
    make_option("--mito_genes", type = "character", default = NULL, help = "Optional file of mitochondrial gene symbols (one per line)"),
    make_option("--ribo_genes", type = "character", default = NULL, help = "Optional file of ribosomal gene symbols (one per line)"),
    make_option("--nmads", type = "double", default = 5, help = "MADs for log counts / log genes [default %default]"),
    make_option("--mito_nmads", type = "double", default = 3, help = "MADs (upper) for percent mito [default %default]"),
    make_option("--mito_max", type = "double", default = NA, help = "Hard cap for percent mito [default 20 for cells, 5 for nuclei]"),
    make_option("--ribo_max", type = "double", default = NA, help = "Optional hard cap for percent ribo [default: report only]"),
    make_option("--hb_max", type = "double", default = NA, help = "Optional hard cap for percent haemoglobin [default: report only]"),
    make_option("--min_features", type = "integer", default = 200, help = "Absolute minimum genes per cell [default %default]"),
    make_option("--min_counts", type = "integer", default = 500, help = "Absolute minimum UMIs per cell [default %default]"),
    make_option("--filter", type = "character", default = "true", help = "true: remove failing cells; false: flag only [default %default]"),
    make_option("--outprefix", type = "character", default = NULL, help = "Output prefix [default <sample>]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "QC_SAMPLE", help = "Process name for versions.yml")
  )))
if (!is_set(opt$sample) || !is_set(opt$input)) die("--sample and --input are required")
pre <- if (is_set(opt$outprefix)) opt$outprefix else opt$sample
if (is.na(opt$mito_max)) opt$mito_max <- if (tolower(opt$assay_type) == "nucleus") 5 else 20

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

obj <- readRDS(opt$input)
genes <- rownames(obj)
pat <- species_patterns(opt$species)
is_mt <- match_gene_set(genes, pat$mito, read_gene_list(opt$mito_genes))
is_rb <- match_gene_set(genes, pat$ribo, read_gene_list(opt$ribo_genes))
is_hb <- match_gene_set(genes, pat$hb)
log_msg(sprintf("sample %s (%s): %d mito, %d ribo, %d hb genes matched", opt$sample, opt$species, sum(is_mt), sum(is_rb), sum(is_hb)))
if (sum(is_mt) == 0) log_msg("WARNING: no mitochondrial genes matched - check --species / --mito_genes")

counts <- LayerData(obj, assay = "RNA", layer = "counts")
tot <- Matrix::colSums(counts)
pct <- function(idx) if (any(idx)) 100 * Matrix::colSums(counts[idx, , drop = FALSE]) / pmax(tot, 1) else rep(0, ncol(counts))
obj$percent_mito <- pct(is_mt)
obj$percent_ribo <- pct(is_rb)
obj$percent_hb   <- pct(is_hb)
obj$log10_genes_per_umi <- log10(pmax(obj$nFeature_RNA, 1)) / log10(pmax(obj$nCount_RNA, 2))

bc <- mad_bounds(obj$nCount_RNA, opt$nmads, log = TRUE)
bg <- mad_bounds(obj$nFeature_RNA, opt$nmads, log = TRUE)
mt_hi <- pct_upper_bound(obj$percent_mito, opt$mito_nmads, opt$mito_max)
th <- data.frame(
  sample = opt$sample,
  metric = c("nCount_RNA", "nFeature_RNA", "percent_mito", "percent_ribo", "percent_hb"),
  lower  = c(max(bc[["lower"]], opt$min_counts), max(bg[["lower"]], opt$min_features), NA, NA, NA),
  upper  = c(bc[["upper"]], bg[["upper"]], mt_hi, opt$ribo_max, opt$hb_max),
  rule   = c(sprintf("%g MAD on log1p, floor %d", opt$nmads, opt$min_counts),
             sprintf("%g MAD on log1p, floor %d", opt$nmads, opt$min_features),
             sprintf("upper %g MAD, cap %g%%", opt$mito_nmads, opt$mito_max),
             if (is.na(opt$ribo_max)) "reported only" else sprintf("cap %g%%", opt$ribo_max),
             if (is.na(opt$hb_max)) "reported only" else sprintf("cap %g%%", opt$hb_max)))

flag_out <- function(x, lo, hi) (!is.na(lo) & x < lo) | (!is.na(hi) & x > hi)
obj$qc_fail_counts <- flag_out(obj$nCount_RNA, th$lower[1], th$upper[1])
obj$qc_fail_genes  <- flag_out(obj$nFeature_RNA, th$lower[2], th$upper[2])
obj$qc_fail_mito   <- flag_out(obj$percent_mito, NA, th$upper[3])
obj$qc_fail_ribo   <- flag_out(obj$percent_ribo, NA, th$upper[4])
obj$qc_fail_hb     <- flag_out(obj$percent_hb, NA, th$upper[5])
obj$qc_pass <- !(obj$qc_fail_counts | obj$qc_fail_genes | obj$qc_fail_mito | obj$qc_fail_ribo | obj$qc_fail_hb)

## funnel: sequential, so each step's removal is attributable
n0 <- ncol(obj)
s1 <- !obj$qc_fail_counts
s2 <- s1 & !obj$qc_fail_genes
s3 <- s2 & !obj$qc_fail_mito
s4 <- s3 & !obj$qc_fail_ribo & !obj$qc_fail_hb
do_filter <- as_flag(opt$filter)
## with --filter false nothing is removed: the funnel keeps every cell and records how many were flagged
qc_step <- function(step, before, after, rule) {
  if (do_filter) return(funnel_row(opt$sample, step, before, after, rule))
  funnel_row(opt$sample, step, n0, n0, sprintf("%s; flag only: %d flagged, kept", rule, before - after))
}
funnel <- rbind(
  funnel_row(opt$sample, "1_loaded", n0, n0, "cells in input matrix"),
  qc_step("2_qc_counts", n0, sum(s1), th$rule[1]),
  qc_step("3_qc_genes", sum(s1), sum(s2), th$rule[2]),
  qc_step("4_qc_mito", sum(s2), sum(s3), th$rule[3]),
  qc_step("5_qc_ribo_hb", sum(s3), sum(s4), paste(th$rule[4], th$rule[5], sep = "; ")))

qc_tab <- data.frame(cell = colnames(obj), obj@meta.data[, c("sample", "nCount_RNA", "nFeature_RNA", "percent_mito", "percent_ribo",
                                                             "percent_hb", "log10_genes_per_umi", "qc_fail_counts", "qc_fail_genes",
                                                             "qc_fail_mito", "qc_fail_ribo", "qc_fail_hb", "qc_pass")])
write_tsv(qc_tab, paste0(pre, ".qc_cells.tsv.gz"))
write_tsv(th, paste0(pre, ".qc_thresholds.tsv"))

## plots (before filtering, thresholds drawn)
long <- rbind(
  data.frame(metric = "nCount_RNA", value = obj$nCount_RNA, pass = obj$qc_pass),
  data.frame(metric = "nFeature_RNA", value = obj$nFeature_RNA, pass = obj$qc_pass),
  data.frame(metric = "percent_mito", value = obj$percent_mito, pass = obj$qc_pass),
  data.frame(metric = "percent_ribo", value = obj$percent_ribo, pass = obj$qc_pass))
lines <- th[th$metric %in% unique(long$metric), ]
lines <- rbind(data.frame(metric = lines$metric, y = lines$lower), data.frame(metric = lines$metric, y = lines$upper))
lines <- lines[!is.na(lines$y) & is.finite(lines$y), ]
p1 <- ggplot(long, aes(x = opt$sample, y = value)) +
  geom_violin(fill = "grey85", colour = NA) +
  geom_jitter(aes(colour = pass), width = 0.25, size = 0.3, alpha = 0.5) +
  geom_hline(data = lines, aes(yintercept = y), colour = "firebrick", linetype = 2) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = c(`TRUE` = "grey30", `FALSE` = "firebrick")) +
  labs(x = NULL, y = NULL, colour = "QC pass", title = paste("QC metrics:", opt$sample)) + theme_bw(base_size = 10)
save_plot(p1, paste0(pre, ".qc_violin.png"), width = 10, height = 3.5)
p2 <- ggplot(obj@meta.data, aes(nCount_RNA, nFeature_RNA, colour = percent_mito)) +
  geom_point(size = 0.4) + scale_x_log10() + scale_y_log10() + scale_colour_viridis_c() +
  geom_vline(xintercept = th$lower[1], linetype = 2, colour = "firebrick") +
  geom_hline(yintercept = th$lower[2], linetype = 2, colour = "firebrick") +
  labs(title = paste("Counts vs genes:", opt$sample)) + theme_bw(base_size = 10)
save_plot(p2, paste0(pre, ".qc_scatter.png"), width = 5.5, height = 4.5)

if (do_filter) {
  if (sum(obj$qc_pass) < 2) die("sample ", opt$sample, ": only ", sum(obj$qc_pass), " of ", n0, " cells pass QC; ",
                                 "check the thresholds in ", pre, ".qc_thresholds.tsv or drop the sample")
  obj <- subset(obj, cells = colnames(obj)[obj$qc_pass])
} else {
  log_msg("--filter false: cells failing QC are flagged (qc_pass = FALSE) but kept")
}
write_tsv(funnel, paste0(pre, ".qc_funnel.tsv"))
saveRDS(obj, paste0(pre, ".qc.rds"))
log_msg(sprintf("sample %s: %d -> %d cells pass QC (%s)", opt$sample, n0, sum(s4), if (do_filter) "filtered" else "flag only"))
write_versions(opt$versions, opt$process_name, c("Seurat", "ggplot2"))
