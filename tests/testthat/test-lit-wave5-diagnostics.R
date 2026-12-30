# =============================================================================
# test-lit-wave5-diagnostics.R — Targeted tests for LIT-Wave-5 (LIT-23..32)
# =============================================================================

local_root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
source(file.path(local_root, "tools", "pkg_skeleton", "R", "lit_wave5_diagnostics.R"))
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

testthat::test_that("LIT-23 ambient and doublet QC computes metrics and plots", {
  set.seed(1)
  n <- 60
  meta <- data.frame(
    nCount_RNA = round(rlnorm(n, 7, 0.5)),
    percent.mt = runif(n, 0, 15),
    decontX_contamination = runif(n, 0, 0.35),
    scDblFinder.score = c(runif(50, 0, 0.25), runif(10, 0.65, 0.95))
  )
  umap <- data.frame(UMAP_1 = rnorm(n), UMAP_2 = rnorm(n))
  res <- ts_compute_ambient_doublet_qc(meta, umap_df = umap)
  testthat::expect_true(res$has_soup)
  testthat::expect_true(res$has_doublet)
  testthat::expect_true(res$has_umap)
  p <- ts_plot_ambient_doublet_qc(res)
  testthat::expect_s3_class(p, "gg")
})

testthat::test_that("LIT-24 label transfer QC computes transitions and pruned rates", {
  set.seed(2)
  n <- 50
  res <- ts_compute_label_transfer_qc(
    labels = sample(c("T cell", "B cell", "Mono", NA), n, replace = TRUE, prob = c(0.4, 0.3, 0.2, 0.1)),
    delta_next = runif(n, 0.01, 0.5),
    max_score = runif(n, 0.3, 0.9),
    clusters = sample(paste0("C", 0:3), n, replace = TRUE)
  )
  testthat::expect_true(nrow(res$transitions) > 0L)
  testthat::expect_true(res$has_delta && res$has_score)
  p <- ts_plot_label_transfer_qc(res)
  testthat::expect_s3_class(p, "gg")
})

testthat::test_that("LIT-25 trajectory GAM and fate simplex plot cleanly", {
  set.seed(3)
  n <- 60
  pt <- seq(0, 1, length.out = n)
  y <- sin(2 * pi * pt) + rnorm(n, 0, 0.2)
  lw <- cbind(L1 = runif(n, 0.1, 1), L2 = runif(n, 0.1, 1))
  res <- ts_compute_trajectory_gam(y, pt, lineage_weights = lw)
  testthat::expect_true(nrow(res$curves) > 0L)
  testthat::expect_s3_class(ts_plot_trajectory_gam(res, "TEST"), "gg")

  fp3 <- matrix(runif(n * 3), ncol = 3)
  colnames(fp3) <- c("Ery", "Mye", "Lym")
  testthat::expect_s3_class(ts_plot_fate_simplex(fp3), "gg")
  fp4 <- matrix(runif(n * 4), ncol = 4)
  testthat::expect_s3_class(ts_plot_fate_simplex(fp4), "gg")
})

testthat::test_that("LIT-26 velocity fidelity computes CBDir and ICVCoh", {
  set.seed(4)
  n <- 45
  coords <- cbind(rnorm(n), rnorm(n))
  vel <- cbind(runif(n, -1, 1), runif(n, -1, 1))
  cl <- sample(c("A", "B", "C"), n, replace = TRUE)
  res <- ts_compute_velocity_fidelity(coords, vel, cl, k = 10L)
  testthat::expect_equal(nrow(res$cells), n)
  testthat::expect_s3_class(ts_plot_velocity_fidelity(res), "gg")
})

testthat::test_that("LIT-27 DTU quadrant and consequence lollipop work", {
  df <- data.frame(gene_id = paste0("G", 1:40), dIF = rnorm(40, 0, 0.2), gene_log2FC = rnorm(40, 0, 0.8))
  res <- ts_compute_dtu_quadrant(df)
  testthat::expect_equal(nrow(res$data), 40L)
  testthat::expect_s3_class(ts_plot_dtu_quadrant(res), "gg")
  cdf <- data.frame(consequence = c("Domain loss", "NMD sensitive", "ORF longer"), prop_gain = c(0.25, 0.72, 0.61))
  testthat::expect_s3_class(ts_plot_dtu_consequences(cdf), "gg")
})

testthat::test_that("LIT-28 WGCNA hub scatter and module preservation work", {
  set.seed(5)
  kme <- runif(50, 0.2, 0.98)
  gs <- 0.5 * kme + rnorm(50, 0, 0.12)
  res <- ts_compute_wgcna_hub_scatter(kme, gs)
  testthat::expect_true(is.finite(res$cor))
  testthat::expect_s3_class(ts_plot_wgcna_hub_scatter(res), "gg")
  pdf <- data.frame(module = c("blue", "brown", "turquoise"), module_size = c(120, 80, 250),
                    Zsummary = c(12.5, 5.2, 1.4), medianRank = c(1, 2, 3))
  testthat::expect_s3_class(ts_plot_module_preservation(pdf), "gg")
})

testthat::test_that("LIT-29 ChemRICH and mQACC pooled QC work", {
  set.seed(6)
  cls <- rep(c("Amino acid", "Lipid", "Sugar", "Nucleotide"), each = 10)
  pv <- c(runif(10, 0.001, 0.04), runif(30, 0.05, 0.95))
  fc <- rnorm(40)
  cr <- ts_compute_chemrich(cls, pv, fc)
  testthat::expect_true(nrow(cr) == 4L)
  testthat::expect_s3_class(ts_plot_chemrich(cr), "gg")

  qm <- matrix(abs(rnorm(20 * 6, 100, 12)), nrow = 20, ncol = 6)
  sm <- matrix(abs(rnorm(20 * 12, 100, 35)), nrow = 20, ncol = 12)
  mq <- ts_compute_mqacc_qc(qm, sample_mat = sm)
  testthat::expect_true(is.finite(mq$pct_below_20))
  testthat::expect_s3_class(ts_plot_mqacc_qc(mq), "gg")
})

testthat::test_that("LIT-30 BioPAN lipid reaction network computes Z-scores", {
  set.seed(7)
  rn <- c("PC 34:1", "PC 36:2", "PE 34:1", "LPC 16:0", "DAG 34:1", "Cer 18:1", "SM 18:1")
  m <- matrix(rlnorm(length(rn) * 8, 3, 0.3), nrow = length(rn), dimnames = list(rn, paste0("S", 1:8)))
  g <- rep(c("Ctrl", "Case"), each = 4)
  res <- ts_compute_biopan_reactions(m, g, ref_group = "Ctrl", case_group = "Case")
  testthat::expect_true(nrow(res$reactions) >= 3L)
  testthat::expect_s3_class(ts_plot_biopan_network(res), "gg")
})

testthat::test_that("LIT-31 mRNA vs Protein 9-zone buffering computes TLS slope", {
  set.seed(8)
  x <- rnorm(80)
  y <- 0.7 * x + rnorm(80, 0, 0.4)
  res <- ts_compute_mrna_protein_9zone(data.frame(gene = paste0("G", 1:80), mrna_log2FC = x, prot_log2FC = y))
  testthat::expect_true(is.finite(res$tls_slope))
  testthat::expect_s3_class(ts_plot_mrna_protein_9zone(res), "gg")
})

testthat::test_that("LIT-32 fuzzy temporal clustering and impulse fit work", {
  set.seed(9)
  m <- matrix(rnorm(24 * 5), nrow = 24, ncol = 5)
  colnames(m) <- paste0("T", 0:4)
  fz <- ts_compute_fuzzy_temporal(m, k = 3L, alpha = 0.35)
  testthat::expect_equal(nrow(fz$centers), 3L)
  testthat::expect_s3_class(ts_plot_fuzzy_temporal(fz), "gg")

  tt <- seq(0, 10, length.out = 8)
  yy <- c(1, 1.2, 4.5, 5.2, 4.9, 2.2, 1.3, 1.1)
  imp <- ts_compute_impulse_fit(tt, yy)
  testthat::expect_true(is.finite(imp$r2))
  testthat::expect_s3_class(ts_plot_impulse_fit(imp, "GENE1"), "gg")
})
