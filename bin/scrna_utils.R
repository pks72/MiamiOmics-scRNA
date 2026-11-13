#!/usr/bin/env Rscript
## =============================================================================
## scrna_utils.R - shared helper functions for the MiamiOmics-scRNA bin/ scripts
##
## This file is sourced by the other bin/*.R scripts (via source_utils()) and by
## the unit tests in tests/testthat/. Running it directly only prints this help.
## Functions are small and pure where possible so that they can be unit-tested.
## =============================================================================

if (sys.nframe() == 0L) {
  cat("scrna_utils.R: helper library for MiamiOmics-scRNA (sourced by bin/*.R).\n",
      "Usage: source('bin/scrna_utils.R') from R; there is nothing to run directly.\n", sep = "")
  quit(save = "no", status = 0)
}

options(stringsAsFactors = FALSE, warn = 1)

## ---- logging -----------------------------------------------------------------
log_msg <- function(...) {
  message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

die <- function(...) {
  message("ERROR: ", paste0(...))
  quit(save = "no", status = 1)
}

## ---- small parsers -------------------------------------------------------------
## "0.2, 0.5,1" -> c(0.2, 0.5, 1)
parse_num_list <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(trimws(x))) return(numeric(0))
  v <- suppressWarnings(as.numeric(trimws(strsplit(as.character(x), ",")[[1]])))
  if (anyNA(v)) stop("could not parse numeric list: ", x)
  v
}

## "a,b" -> c("a","b"); "" / NA / "null" -> character(0)
parse_chr_list <- function(x) {
  if (is.null(x) || is.na(x)) return(character(0))
  x <- trimws(as.character(x))
  if (!nzchar(x) || tolower(x) %in% c("null", "none", "na", "false")) return(character(0))
  trimws(strsplit(x, ",")[[1]])
}

is_set <- function(x) {
  !is.null(x) && length(x) == 1L && !is.na(x) && nzchar(x) && !tolower(x) %in% c("null", "none", "na", "false", "[]")
}

as_flag <- function(x) {
  if (is.logical(x)) return(isTRUE(x))
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

## ---- MAD-based adaptive thresholds ------------------------------------------------
## Returns lower/upper bounds of median +/- nmads * MAD (MAD with constant 1.4826,
## i.e. robust SD) computed on log1p(x) when log = TRUE, back-transformed to the
## original scale. Follows sc-best-practices.org (Heumos et al. 2023), chapter
## "Quality control": permissive 5-MAD bounds on log counts / log genes.
mad_bounds <- function(x, nmads = 5, log = TRUE) {
  x <- as.numeric(x)
  if (!length(x)) return(c(lower = NA_real_, upper = NA_real_))
  y <- if (log) log1p(x) else x
  m <- stats::median(y, na.rm = TRUE)
  s <- stats::mad(y, na.rm = TRUE)
  lo <- m - nmads * s
  hi <- m + nmads * s
  if (log) { lo <- expm1(lo); hi <- expm1(hi) }
  c(lower = max(lo, 0), upper = hi)
}

## Upper-only MAD bound for a percentage (e.g. percent mitochondrial), optionally
## capped by a fixed maximum. The effective cut is min(MAD bound, cap).
## If the MAD is 0 (e.g. nuclei with almost no mitochondrial reads) the MAD rule
## is undefined and only the cap is used.
pct_upper_bound <- function(pct, nmads = 3, cap = NA_real_) {
  pct <- as.numeric(pct)
  b <- if (isTRUE(stats::mad(pct, na.rm = TRUE) > 0)) mad_bounds(pct, nmads = nmads, log = FALSE)[["upper"]] else Inf
  if (!is.na(cap)) b <- min(b, cap)
  unname(b)
}

## ---- species-aware mitochondrial / ribosomal genes ----------------------------------
species_patterns <- function(species) {
  species <- tolower(species)
  switch(species,
    human = list(mito = "^MT-",      ribo = "^RP[SL][0-9]*[A-Z]?$|^RP[SL]P[0-9]$", hb = "^HB[ABDEGMQZ][0-9]?$"),
    mouse = list(mito = "^mt-",      ribo = "^Rp[sl][0-9]*[a-z]?$|^Rp[sl]p[0-9]$", hb = "^Hb[ab]-"),
    rat   = list(mito = "^Mt-|^mt-", ribo = "^Rp[sl][0-9]*[a-zA-Z]?$|^Rplp[0-9]$", hb = "^Hb[ab](-|$)"),
    stop("unsupported species '", species, "' (use human, mouse or rat)")
  )
}

## Read a one-column gene list; a header line is dropped if it is not a gene in `genes`.
read_gene_list <- function(file) {
  if (!is_set(file) || !file.exists(file)) return(character(0))
  x <- trimws(readLines(file, warn = FALSE))
  x <- x[nzchar(x) & !startsWith(x, "#")]
  if (length(x) && tolower(x[1]) %in% c("symbol", "gene", "genes", "gene_symbol", "ribo_gene", "mito_gene")) x <- x[-1]
  unique(x)
}

## Indices (logical) of mitochondrial / ribosomal genes among `genes`:
## pattern match UNION case-insensitive exact match to an optional list.
match_gene_set <- function(genes, pattern = NULL, list = character(0)) {
  hit <- rep(FALSE, length(genes))
  if (!is.null(pattern) && nzchar(pattern)) hit <- hit | grepl(pattern, genes)
  if (length(list)) hit <- hit | toupper(genes) %in% toupper(list)
  hit
}

## ---- funnel ledger ----------------------------------------------------------------
## One row per filtering step: how many cells went in, were removed, came out.
funnel_row <- function(sample, step, n_before, n_after, rule) {
  data.frame(sample = sample, step = step, n_before = as.integer(n_before),
             n_removed = as.integer(n_before - n_after), n_after = as.integer(n_after),
             rule = rule)
}

## ---- pseudobulk aggregation --------------------------------------------------------
## counts: genes x cells (sparse or dense); groups: factor/char of length ncol(counts).
## Returns genes x groups matrix of summed counts.
aggregate_counts <- function(counts, groups) {
  groups <- factor(groups)
  design <- Matrix::sparseMatrix(i = seq_along(groups), j = as.integer(groups), x = 1,
                                 dims = c(length(groups), nlevels(groups)),
                                 dimnames = list(NULL, levels(groups)))
  out <- counts %*% design
  as.matrix(out)
}

## ---- adjusted Rand index (no extra dependency) -------------------------------------------
adjusted_rand_index <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  if (n < 2) return(NA_real_)
  sum_comb <- function(x) sum(choose(x, 2))
  index <- sum_comb(tab)
  ea <- sum_comb(rowSums(tab)); eb <- sum_comb(colSums(tab))
  expected <- ea * eb / choose(n, 2)
  maxi <- (ea + eb) / 2
  if (maxi == expected) return(1)
  (index - expected) / (maxi - expected)
}

## ---- GSEA rank metric ---------------------------------------------------------------
## sign(log2FC) * -log10(p); ties broken by |log2FC|. NA p-values are dropped.
gsea_rank <- function(gene, log2fc, pvalue) {
  ok <- !is.na(pvalue) & !is.na(log2fc) & !is.na(gene) & nzchar(gene)
  p <- pmax(pvalue[ok], .Machine$double.xmin)
  score <- sign(log2fc[ok]) * -log10(p)
  df <- data.frame(gene = gene[ok], score = score, lfc = log2fc[ok])
  df <- df[order(-df$score, -df$lfc), ]
  df <- df[!duplicated(df$gene), ]
  df[, c("gene", "score")]
}

## ---- I/O helpers ------------------------------------------------------------------------
write_tsv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, file, sep = "\t", quote = FALSE, na = "NA")
}

safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

## A failed figure must not fail the analysis: retry larger, then warn and continue.
save_plot <- function(p, file, width = 7, height = 5, dpi = 120) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({ ggplot2::ggsave(file, p, width = width, height = height, dpi = dpi, bg = "white"); TRUE },
                 error = function(e) FALSE)
  if (!ok) ok <- tryCatch({ ggplot2::ggsave(file, p, width = width * 1.8, height = height * 1.8, dpi = dpi, bg = "white"); TRUE },
                          error = function(e) { message("WARNING: could not draw ", basename(file), ": ", conditionMessage(e)); FALSE })
  invisible(ok)
}

## ---- versions.yml -----------------------------------------------------------------------
write_versions <- function(file, process, packages) {
  if (!is_set(file)) return(invisible(NULL))
  pk <- vapply(packages, function(p) tryCatch(as.character(utils::packageVersion(p)),
                                              error = function(e) "not installed"), character(1))
  lines <- c(sprintf('"%s":', process), sprintf("    r-base: \"%s\"", paste(R.version$major, R.version$minor, sep = ".")))
  lines <- c(lines, sprintf("    r-%s: \"%s\"", tolower(packages), pk))
  writeLines(lines, file)
}
