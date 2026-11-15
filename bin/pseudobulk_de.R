#!/usr/bin/env Rscript
## =============================================================================
## pseudobulk_de.R - pseudobulk differential expression per cell type
##
## Raw counts are summed per sample x celltype (the sample, not the cell, is the
## replicate). For each contrast (TSV: contrast_id, variable, group_a, group_b
## [, covariates]) and each celltype:
##   * keep pseudobulks with >= --min_cells cells; require >= --min_reps samples
##     per group, otherwise the test is skipped and the reason recorded;
##   * genes filtered with edgeR::filterByExpr;
##   * DESeq2 (Wald) or edgeR (quasi-likelihood F-test), design ~ covariates + group;
##     covariates that make the design rank-deficient (collinear with the
##     contrast) are dropped and reported;
##   * log2FC is group_a relative to group_b.
## Exports per test: full table, IPA-ready upload (gene_symbol, log2FC, pvalue,
## padj; ALL tested genes so the dataset itself can serve as the IPA reference
## set) and a GSEA pre-ranked .rnk file (sign(log2FC) * -log10(p)).
## With few replicates per group, "no significant genes" is not evidence of no
## difference.
## =============================================================================
.script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(.script_dir, "scrna_utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(
  description = "Pseudobulk DE per cell type (DESeq2 or edgeR) with IPA and GSEA exports.",
  option_list = list(
    make_option("--input", type = "character", help = "Annotated .rds [required]"),
    make_option("--contrasts", type = "character", help = "Contrasts TSV [required]"),
    make_option("--group_by", type = "character", default = "celltype", help = "Cell grouping column [default %default]"),
    make_option("--method", type = "character", default = "deseq2", help = "deseq2 | edger [default %default]"),
    make_option("--min_cells", type = "integer", default = 10, help = "Minimum cells per pseudobulk [default %default]"),
    make_option("--min_reps", type = "integer", default = 2, help = "Minimum pseudobulks per group [default %default]"),
    make_option("--fdr", type = "double", default = 0.05, help = "FDR for summary counts [default %default]"),
    make_option("--lfc", type = "double", default = 0, help = "|log2FC| for summary counts [default %default]"),
    make_option("--versions", type = "character", default = "versions.yml", help = "versions.yml path"),
    make_option("--process_name", type = "character", default = "PSEUDOBULK_DE", help = "Process name for versions.yml")
  )))
if (!is_set(opt$input) || !is_set(opt$contrasts)) die("--input and --contrasts are required")
opt$method <- tolower(opt$method)
if (!opt$method %in% c("deseq2", "edger")) die("unknown --method: ", opt$method)

suppressPackageStartupMessages({ library(Seurat); library(edgeR); library(ggplot2) })
if (opt$method == "deseq2") suppressPackageStartupMessages(library(DESeq2))

obj <- readRDS(opt$input)
if (!opt$group_by %in% colnames(obj@meta.data)) die("--group_by column not found: ", opt$group_by)
counts <- LayerData(obj, assay = "RNA", layer = "counts")
md <- obj@meta.data
md$pb_group <- as.character(md[[opt$group_by]])
key <- paste(md$pb_group, md$sample, sep = "|")
pb <- aggregate_counts(counts, key)
## celltype / sample per pseudobulk from the metadata itself (not by splitting the key, which breaks
## when a label contains "|")
first <- !duplicated(key)
pb_info <- data.frame(pseudobulk = key[first], celltype = md$pb_group[first], sample = md$sample[first])
pb_info <- pb_info[match(colnames(pb), pb_info$pseudobulk), , drop = FALSE]
pb_info$n_cells <- as.integer(table(key)[pb_info$pseudobulk])
ss_cols <- setdiff(colnames(md), c("orig.ident", "nCount_RNA", "nFeature_RNA", "barcode", "pb_group"))
sample_meta <- md[!duplicated(md$sample), , drop = FALSE]
sample_cols <- ss_cols[vapply(ss_cols, function(cn) all(tapply(md[[cn]], md$sample, function(v) length(unique(v)) == 1)), logical(1))]
sample_cols <- setdiff(sample_cols, "sample")
pb_info <- cbind(pb_info, sample_meta[match(pb_info$sample, sample_meta$sample), sample_cols, drop = FALSE])
rownames(pb_info) <- NULL
write_tsv(pb_info, "pseudobulk_samples.tsv")
write_tsv(data.frame(gene = rownames(pb), pb, check.names = FALSE), "pseudobulk_counts.tsv.gz")

ct <- utils::read.delim(opt$contrasts, check.names = FALSE, colClasses = "character", na.strings = "")
if (!"covariates" %in% names(ct)) ct$covariates <- NA_character_
dir.create("de", showWarnings = FALSE); dir.create("ipa", showWarnings = FALSE); dir.create("gsea", showWarnings = FALSE)

run_test <- function(y, info, covars) {
  info$grp <- factor(info$grp, levels = c("ref", "test"))
  for (cv in covars) {
    num <- suppressWarnings(as.numeric(info[[cv]]))
    ## all-numeric covariates (e.g. age) are continuous; code batches as text (b1, b2) to get a factor
    info[[cv]] <- if (!anyNA(num)) num else factor(info[[cv]])
  }
  dropped <- character(0)
  repeat {
    f <- stats::as.formula(paste("~", paste(c(covars, "grp"), collapse = " + ")))
    X <- stats::model.matrix(f, info)
    if (qr(X)$rank == ncol(X) && nrow(X) > ncol(X)) break
    if (!length(covars)) stop("design is not estimable (too few samples)")
    dropped <- c(dropped, covars[length(covars)]); covars <- covars[-length(covars)]
  }
  keep <- filterByExpr(y, design = X)
  y <- y[keep, , drop = FALSE]
  if (nrow(y) < 10) stop("fewer than 10 genes pass filterByExpr")
  if (opt$method == "deseq2") {
    dds <- DESeqDataSetFromMatrix(round(y), colData = info, design = f)
    dds <- tryCatch(DESeq(dds, quiet = TRUE), error = function(e) DESeq(dds, quiet = TRUE, sfType = "poscounts"))
    r <- results(dds, contrast = c("grp", "test", "ref"))
    res <- data.frame(gene = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange, stat = r$stat,
                      pvalue = r$pvalue, padj = r$padj)
  } else {
    d <- DGEList(y); d <- calcNormFactors(d); d <- estimateDisp(d, X)
    fit <- glmQLFit(d, X); tt <- topTags(glmQLFTest(fit, coef = ncol(X)), n = Inf, sort.by = "none")$table
    res <- data.frame(gene = rownames(tt), logCPM = tt$logCPM, log2FC = tt$logFC, stat = tt$F,
                      pvalue = tt$PValue, padj = tt$FDR)
  }
  list(res = res, covariates_used = covars, covariates_dropped = dropped)
}

summary_rows <- list(); pca_rows <- list()
for (i in seq_len(nrow(ct))) {
  cid <- ct$contrast_id[i]; v <- ct$variable[i]; a <- ct$group_a[i]; b <- ct$group_b[i]
  covars <- parse_chr_list(ct$covariates[i])
  if (!v %in% colnames(pb_info)) die("contrast ", cid, ": variable '", v, "' is not a sample-level column")
  for (cell in sort(unique(pb_info$celltype))) {
    info <- pb_info[pb_info$celltype == cell & pb_info[[v]] %in% c(a, b), , drop = FALSE]
    n_small <- sum(info$n_cells < opt$min_cells)
    info <- info[info$n_cells >= opt$min_cells, , drop = FALSE]
    info$grp <- ifelse(info[[v]] == a, "test", "ref")
    na <- sum(info$grp == "test"); nb <- sum(info$grp == "ref")
    row <- data.frame(contrast_id = cid, celltype = cell, group_a = a, group_b = b, n_samples_a = na, n_samples_b = nb,
                      n_pseudobulks_below_min_cells = n_small, method = opt$method, covariates_used = "", covariates_dropped = "",
                      n_genes_tested = NA_integer_, n_up = NA_integer_, n_down = NA_integer_, status = "ok")
    if (na < opt$min_reps || nb < opt$min_reps) {
      row$status <- sprintf("skipped: < %d pseudobulks with >= %d cells in a group", opt$min_reps, opt$min_cells)
      summary_rows[[length(summary_rows) + 1]] <- row; next
    }
    y <- pb[, info$pseudobulk, drop = FALSE]
    out <- tryCatch(run_test(y, info, covars), error = function(e) e)
    if (inherits(out, "error")) {
      row$status <- paste("failed:", conditionMessage(out)); summary_rows[[length(summary_rows) + 1]] <- row; next
    }
    res <- out$res[order(out$res$pvalue), ]
    res$contrast_id <- cid; res$celltype <- cell
    fn <- paste0(safe_name(cid), "__", safe_name(cell))
    write_tsv(res, file.path("de", paste0(fn, ".tsv")))
    ipa <- data.frame(gene_symbol = res$gene, log2FC = signif(res$log2FC, 6), pvalue = res$pvalue, padj = res$padj)
    ipa <- ipa[!is.na(ipa$log2FC), ]
    write_tsv(ipa, file.path("ipa", paste0(fn, "_ipa.txt")))
    rnk <- gsea_rank(res$gene, res$log2FC, res$pvalue)
    writeLines(c(paste0("# GSEA pre-ranked list: sign(log2FC) * -log10(pvalue); ", cid, "; ", cell),
                 paste(rnk$gene, signif(rnk$score, 6), sep = "\t")), file.path("gsea", paste0(fn, ".rnk")))
    sig <- !is.na(res$padj) & res$padj < opt$fdr & abs(res$log2FC) >= opt$lfc
    row$n_genes_tested <- nrow(res); row$n_up <- sum(sig & res$log2FC > 0); row$n_down <- sum(sig & res$log2FC < 0)
    row$covariates_used <- paste(out$covariates_used, collapse = ","); row$covariates_dropped <- paste(out$covariates_dropped, collapse = ",")
    summary_rows[[length(summary_rows) + 1]] <- row
    ## pseudobulk PCA (logCPM, top-500 variable genes) for inspection
    lc <- cpm(y[filterByExpr(y, group = info$grp), , drop = FALSE], log = TRUE, prior.count = 2)
    if (ncol(lc) >= 3 && nrow(lc) >= 10) {
      top <- utils::head(order(apply(lc, 1, stats::var), decreasing = TRUE), 500)
      pc <- stats::prcomp(t(lc[top, , drop = FALSE]))
      ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
      pca_rows[[length(pca_rows) + 1]] <- data.frame(contrast_id = cid, celltype = sprintf("%s (PC1 %s%%, PC2 %s%%)", cell, ve[1], ve[2]),
                                                     sample = info$sample, group = info[[v]], PC1 = pc$x[, 1], PC2 = pc$x[, 2])
    }
  }
}
summ <- do.call(rbind, summary_rows)
write_tsv(summ, "de_summary.tsv")
if (length(pca_rows)) {
  pdat <- do.call(rbind, pca_rows)
  for (cid in unique(pdat$contrast_id)) {
    d <- pdat[pdat$contrast_id == cid, ]
    p <- ggplot(d, aes(PC1, PC2, colour = group, label = sample)) + geom_point(size = 2.5) +
      facet_wrap(~celltype, scales = "free") + theme_bw(base_size = 9) + labs(title = paste("Pseudobulk PCA:", cid))
    save_plot(p, paste0("pseudobulk_pca_", safe_name(cid), ".png"), width = 10, height = 7)
  }
}
log_msg(sprintf("%d tests run, %d skipped/failed", sum(summ$status == "ok"), sum(summ$status != "ok")))
write_versions(opt$versions, opt$process_name, c("Seurat", "DESeq2", "edgeR"))
