## Unit tests for bin/scrna_utils.R
## Run from the repository root:  Rscript -e 'testthat::test_dir("tests/testthat")'
library(testthat)
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
source(file.path(root, "bin", "scrna_utils.R"))

test_that("mad_bounds reproduces median +/- n * MAD on the log1p scale", {
  x <- c(100, 200, 300, 400, 500, 600, 10000)
  b <- mad_bounds(x, nmads = 3, log = TRUE)
  y <- log1p(x)
  expect_equal(unname(b["upper"]), expm1(median(y) + 3 * mad(y)))
  expect_equal(unname(b["lower"]), max(expm1(median(y) - 3 * mad(y)), 0))
  expect_true(b["lower"] >= 0)
})

test_that("pct_upper_bound applies the cap and handles MAD = 0", {
  expect_equal(pct_upper_bound(c(1, 2, 3, 4, 50), nmads = 3, cap = 20), min(mad_bounds(c(1, 2, 3, 4, 50), 3, FALSE)[["upper"]], 20))
  expect_equal(pct_upper_bound(rep(0, 10), nmads = 3, cap = 5), 5)
  expect_equal(pct_upper_bound(c(rep(0, 9), 100), nmads = 3, cap = 5), 5)
  expect_equal(pct_upper_bound(rep(0, 10), nmads = 3), Inf)
})

test_that("species patterns find mitochondrial and ribosomal genes and avoid look-alikes", {
  hs <- species_patterns("human")
  genes <- c("MT-CO1", "MT-ND4L", "MTOR", "RPL13A", "RPS4X", "RPLP0", "RPS6KA1", "HBB", "HBA2", "HBEGF", "HBP1")
  expect_equal(genes[grepl(hs$mito, genes)], c("MT-CO1", "MT-ND4L"))
  expect_equal(genes[grepl(hs$ribo, genes)], c("RPL13A", "RPS4X", "RPLP0"))
  expect_equal(genes[grepl(hs$hb, genes)], c("HBB", "HBA2"))
  mm <- species_patterns("mouse")
  expect_true(all(grepl(mm$mito, c("mt-Co1", "mt-Nd1"))))
  expect_false(grepl(mm$mito, "Mtor"))
  expect_true(all(grepl(mm$hb, c("Hba-a1", "Hbb-bs"))))
  expect_error(species_patterns("zebrafish"))
})

test_that("rat gene lists are matched case-insensitively and union with the pattern", {
  rat_list <- read_gene_list(file.path(root, "assets", "genesets", "rat_mt_encoded_genes.txt"))
  expect_true("Mt-co1" %in% rat_list)
  expect_false(any(startsWith(rat_list, "#")))
  genes <- c("Mt-co1", "COX1", "mt-Nd2", "Actb", "Cox4i1")
  hit <- match_gene_set(genes, species_patterns("rat")$mito, rat_list)
  expect_equal(genes[hit], c("Mt-co1", "COX1", "mt-Nd2"))
  ribo <- read_gene_list(file.path(root, "assets", "genesets", "rat_ribosomal_genes.txt"))
  expect_false("Ribo_gene" %in% ribo)
  expect_true(all(c("Rps2", "Rplp1", "Uba52") %in% ribo))
})

test_that("aggregate_counts sums cells per group", {
  m <- Matrix::sparseMatrix(i = c(1, 2, 1, 2), j = c(1, 2, 3, 4), x = c(1, 2, 3, 4), dims = c(2, 4))
  pb <- aggregate_counts(m, c("a", "a", "b", "b"))
  expect_equal(dim(pb), c(2L, 2L))
  expect_equal(unname(pb[, "a"]), c(1, 2))
  expect_equal(unname(pb[, "b"]), c(3, 4))
})

test_that("adjusted_rand_index is 1 for identical / relabelled partitions and ~0 for unrelated", {
  a <- rep(1:3, each = 20)
  expect_equal(adjusted_rand_index(a, a), 1)
  expect_equal(adjusted_rand_index(a, c(3, 1, 2)[a]), 1)
  set.seed(1)
  expect_lt(abs(adjusted_rand_index(sample(a), a)), 0.1)
})

test_that("gsea_rank orders by signed -log10 p and drops NA / duplicated genes", {
  r <- gsea_rank(c("g1", "g2", "g3", "g4", "g1"), c(1, -2, 0.5, NA, 3), c(0.01, 0.001, 0.5, 0.1, 0.2))
  expect_equal(r$gene, c("g1", "g3", "g2"))
  expect_equal(r$score[3], -3)
})

test_that("list parsers and flags", {
  expect_equal(parse_num_list("0.2, 0.5,1"), c(0.2, 0.5, 1))
  expect_equal(parse_chr_list("batch, sex"), c("batch", "sex"))
  expect_equal(parse_chr_list(NA), character(0))
  expect_true(as_flag("true")); expect_false(as_flag("false")); expect_true(as_flag(TRUE))
  expect_false(is_set("null")); expect_true(is_set("x"))
})

test_that("funnel_row computes removed cells", {
  f <- funnel_row("s1", "qc", 100, 80, "rule")
  expect_equal(f$n_removed, 20L)
})
