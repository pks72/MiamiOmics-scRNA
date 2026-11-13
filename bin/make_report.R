#!/usr/bin/env Rscript
## =============================================================================
## make_report.R - self-contained HTML summary of a MiamiOmics-scRNA run
##
## Collects the tables and figures written by the other steps (found by file
## name inside --input_dir), builds the per-sample cell funnel and writes one
## HTML file with embedded (base64) figures. No pandoc / rmarkdown needed.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Build the HTML run summary and the combined cell funnel table.",
  option_list = list(
    make_option("--input_dir", type = "character", default = "inputs", help = "Directory with staged tables/figures [default %default]"),
    make_option("--params", type = "character", default = NULL, help = "params.json of the run"),
    make_option("--software_versions", type = "character", default = NULL, help = "software_versions.yml"),
    make_option("--title", type = "character", default = "MiamiOmics-scRNA run summary", help = "Report title"),
    make_option("--pipeline_version", type = "character", default = "", help = "Pipeline version string"),
    make_option("--output", type = "character", default = "miamiomics_scrna_report.html", help = "Output HTML [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "REPORT", help = "Process name for versions.yml")
  )))

files <- list.files(opt$input_dir, recursive = TRUE, full.names = TRUE)
pick <- function(pattern) sort(files[grepl(pattern, basename(files))])
read_all <- function(pattern) {
  f <- pick(pattern); if (!length(f)) return(NULL)
  do.call(rbind, lapply(f, function(x) data.table::fread(x, sep = "\t", data.table = FALSE)))
}
esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
html_table <- function(df, max_rows = 60, digits = 3) {
  if (is.null(df) || !nrow(df)) return("<p><em>not available</em></p>")
  extra <- if (nrow(df) > max_rows) sprintf("<p><em>showing %d of %d rows; see the TSV for all</em></p>", max_rows, nrow(df)) else ""
  df <- utils::head(df, max_rows)
  for (j in seq_along(df)) if (is.numeric(df[[j]])) df[[j]] <- ifelse(is.na(df[[j]]), "NA", format(signif(df[[j]], digits), big.mark = ",", scientific = FALSE, trim = TRUE))
  head <- paste0("<tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>")
  body <- apply(df, 1, function(r) paste0("<tr>", paste0("<td>", esc(as.character(r)), "</td>", collapse = ""), "</tr>"))
  paste0(extra, "<table>", head, paste(body, collapse = ""), "</table>")
}
img <- function(f, width = "48%") {
  if (!length(f)) return("")
  paste(vapply(f, function(x) sprintf('<figure style="width:%s"><img src="data:image/png;base64,%s"/><figcaption>%s</figcaption></figure>',
                                      width, jsonlite::base64_enc(readBin(x, "raw", file.info(x)$size)), esc(basename(x))), character(1)), collapse = "\n")
}

## ---- cell funnel ----------------------------------------------------------------------
funnel <- rbind(read_all("\\.qc_funnel\\.tsv$"), read_all("\\.doublet_funnel\\.tsv$"))
if (!is.null(funnel)) {
  funnel <- funnel[order(funnel$sample, funnel$step), ]
  write_tsv(funnel, "cell_funnel.tsv")
  first <- funnel[funnel$step == "1_loaded", c("sample", "n_after")]
  last <- do.call(rbind, lapply(split(funnel, funnel$sample), function(d) d[nrow(d), c("sample", "n_after")]))
  funnel_wide <- merge(stats::setNames(first, c("sample", "cells_loaded")), stats::setNames(last, c("sample", "cells_retained")))
  funnel_wide$percent_retained <- round(100 * funnel_wide$cells_retained / funnel_wide$cells_loaded, 1)
} else funnel_wide <- NULL

params_tab <- NULL
if (is_set(opt$params) && file.exists(opt$params)) {
  p <- jsonlite::fromJSON(opt$params)
  p <- p[!vapply(p, function(x) is.null(x) || is.list(x), logical(1))]
  params_tab <- data.frame(parameter = names(p), value = vapply(p, function(x) paste(x, collapse = ","), character(1)))
}
vers <- if (is_set(opt$software_versions) && file.exists(opt$software_versions)) paste(readLines(opt$software_versions), collapse = "\n") else "not available"

sec <- function(title, ...) paste0("<h2>", esc(title), "</h2>\n", paste0(..., collapse = "\n"))
de_summ <- read_all("^de_summary\\.tsv$")
html <- c(
  "<!DOCTYPE html><html><head><meta charset='utf-8'><title>", esc(opt$title), "</title>",
  "<style>body{font-family:Helvetica,Arial,sans-serif;max-width:1200px;margin:auto;padding:1em;color:#222}",
  "table{border-collapse:collapse;font-size:12px;margin:0.5em 0}td,th{border:1px solid #ccc;padding:2px 6px}th{background:#f0f0f0}",
  "figure{display:inline-block;margin:0.5%;vertical-align:top}img{width:100%}figcaption{font-size:11px;color:#666}",
  "pre{background:#f7f7f7;padding:0.6em;font-size:11px;overflow-x:auto}.note{background:#fff8e1;padding:0.5em;border-left:4px solid #f0b400}</style></head><body>",
  sprintf("<h1>%s</h1><p>Pipeline version %s; generated %s.</p>", esc(opt$title), esc(opt$pipeline_version), format(Sys.time(), "%Y-%m-%d %H:%M")),
  "<p class='note'>Observations only. Thresholds, labels and DE results need review before interpretation: cluster labels are hypotheses; ",
  "marker p-values are circular; pseudobulk DE with few replicates has limited power.</p>",
  sec("1. Input and cell funnel", html_table(read_all("\\.load_stats\\.tsv$")), html_table(read_all("\\.soupx_stats\\.tsv$")),
      html_table(funnel_wide), "<details><summary>Per-step funnel</summary>", html_table(funnel, 200), "</details>"),
  sec("2. QC thresholds (per sample, MAD-based)", html_table(read_all("\\.qc_thresholds\\.tsv$"), 100),
      img(pick("\\.qc_violin\\.png$"), "98%"), img(pick("\\.qc_scatter\\.png$"), "32%")),
  sec("3. Normalisation, PCA and integration", html_table(read_all("^merge_summary\\.tsv$")),
      html_table(read_all("^integration_batch_mixing\\.tsv$")), img(pick("^integration_pca\\.png$"), "64%"), img(pick("^pca_elbow\\.png$"), "32%")),
  sec("4. Clustering", html_table(read_all("^cluster_resolution_summary\\.tsv$")),
      img(pick("^(umap_clusters|umap_sample|cluster_resolution_sweep|umap_meta_.*)\\.png$")), img(pick("^umap_qc_metrics\\.png$"), "70%")),
  sec("5. Markers and annotation", html_table(read_all("^cluster_annotation\\.tsv$")), html_table(read_all("^marker_set_genes_found\\.tsv$")),
      img(pick("^(umap_celltype|umap_singler_label)\\.png$")), img(pick("^(markers_dotplot|module_scores_heatmap)\\.png$"), "98%"),
      "<details><summary>Top markers</summary>", html_table(read_all("^markers_top\\.tsv$"), 300), "</details>"),
  sec("6. Pseudobulk differential expression", html_table(de_summ, 200), img(pick("^pseudobulk_pca_.*\\.png$"), "98%")),
  sec("7. Composition", html_table(read_all("^composition_proportions_wide\\.tsv$")), html_table(read_all("^composition_propeller\\.tsv$")),
      img(pick("^composition_barplot\\.png$"), "70%")),
  sec("8. Export", html_table(read_all("^export_summary\\.tsv$"))),
  sec("9. Parameters", html_table(params_tab, 200)),
  sec("10. Software versions", "<pre>", esc(vers), "</pre>"),
  "</body></html>")
writeLines(paste(html, collapse = "\n"), opt$output)
log_msg("report written: ", opt$output)
write_versions(opt$versions, opt$process_name, c("jsonlite", "data.table"))
