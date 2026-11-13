#!/usr/bin/env Rscript
## =============================================================================
## check_samplesheet.R - validate the input samplesheet (and optional contrasts)
##
## Samplesheet (CSV): required columns `sample`, `path`; optional `raw_path`,
## `barcodes`, `format` (10x_h5 | 10x_mtx | parse | auto); every other column is
## treated as sample-level metadata (e.g. condition, batch, sex).
## Contrasts (TSV): columns `contrast_id`, `variable`, `group_a`, `group_b`
## [, `covariates` (comma-separated)]; log2FC is reported as group_a vs group_b.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Validate a MiamiOmics-scRNA samplesheet (and contrasts file).",
  option_list = list(
    make_option("--samplesheet", type = "character", help = "Samplesheet CSV [required]"),
    make_option("--contrasts", type = "character", default = NULL, help = "Contrasts TSV [optional]"),
    make_option("--batch_key", type = "character", default = "sample", help = "Column used as batch for integration [default %default]"),
    make_option("--output", type = "character", default = "samplesheet.valid.csv", help = "Validated samplesheet [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path [default %default]"),
    make_option("--process_name", type = "character", default = "SAMPLESHEET_CHECK", help = "Process name for versions.yml")
  )))
if (!is_set(opt$samplesheet)) die("--samplesheet is required")

ss <- utils::read.csv(opt$samplesheet, check.names = FALSE, colClasses = "character", na.strings = "")
names(ss) <- trimws(names(ss))
errors <- character(0)
need <- c("sample", "path")
miss <- setdiff(need, names(ss))
if (length(miss)) die("samplesheet is missing required column(s): ", paste(miss, collapse = ", "))
for (col in c("raw_path", "barcodes", "format")) if (!col %in% names(ss)) ss[[col]] <- NA_character_

ss$sample <- trimws(ss$sample)
if (any(is.na(ss$sample) | !nzchar(ss$sample))) errors <- c(errors, "empty sample name(s)")
if (any(grepl("[^A-Za-z0-9._-]", ss$sample))) errors <- c(errors, "sample names may only contain letters, digits, '.', '_' and '-'")
if (anyDuplicated(ss$sample)) errors <- c(errors, paste("duplicated sample name(s):", paste(unique(ss$sample[duplicated(ss$sample)]), collapse = ", ")))
if (any(is.na(ss$path) | !nzchar(ss$path))) errors <- c(errors, "empty `path` value(s)")

fmt_ok <- c("auto", "10x_h5", "10x_mtx", "parse")
ss$format[is.na(ss$format) | !nzchar(ss$format)] <- "auto"
bad_fmt <- setdiff(unique(ss$format), fmt_ok)
if (length(bad_fmt)) errors <- c(errors, paste("unknown format(s):", paste(bad_fmt, collapse = ", "), "- use", paste(fmt_ok, collapse = "/")))

if (opt$batch_key != "sample" && !opt$batch_key %in% names(ss))
  errors <- c(errors, sprintf("batch_key '%s' is not a samplesheet column", opt$batch_key))

meta_cols <- setdiff(names(ss), c("sample", "path", "raw_path", "barcodes", "format"))

if (is_set(opt$contrasts)) {
  ct <- utils::read.delim(opt$contrasts, check.names = FALSE, colClasses = "character", na.strings = "")
  miss <- setdiff(c("contrast_id", "variable", "group_a", "group_b"), names(ct))
  if (length(miss)) {
    errors <- c(errors, paste("contrasts file is missing column(s):", paste(miss, collapse = ", ")))
  } else {
    if (anyDuplicated(ct$contrast_id)) errors <- c(errors, "duplicated contrast_id in contrasts file")
    for (i in seq_len(nrow(ct))) {
      v <- ct$variable[i]
      if (!v %in% meta_cols) { errors <- c(errors, sprintf("contrast '%s': variable '%s' is not a samplesheet metadata column", ct$contrast_id[i], v)); next }
      for (g in c(ct$group_a[i], ct$group_b[i]))
        if (!g %in% ss[[v]]) errors <- c(errors, sprintf("contrast '%s': level '%s' not found in column '%s'", ct$contrast_id[i], g, v))
      if ("covariates" %in% names(ct)) for (cv in parse_chr_list(ct$covariates[i]))
        if (!cv %in% meta_cols) errors <- c(errors, sprintf("contrast '%s': covariate '%s' is not a samplesheet column", ct$contrast_id[i], cv))
    }
  }
}

if (length(errors)) die("samplesheet validation failed:\n  - ", paste(errors, collapse = "\n  - "))

ss <- ss[, c("sample", "path", "raw_path", "barcodes", "format", meta_cols), drop = FALSE]
utils::write.csv(ss, opt$output, row.names = FALSE, na = "", quote = TRUE)
log_msg(sprintf("samplesheet OK: %d samples; metadata columns: %s", nrow(ss), if (length(meta_cols)) paste(meta_cols, collapse = ", ") else "none"))
write_versions(opt$versions, opt$process_name, c("optparse"))
