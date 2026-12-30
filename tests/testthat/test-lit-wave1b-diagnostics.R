library(testthat)

.w1b_root <- if (file.exists("tools/pkg_skeleton/R/lit_wave1b_diagnostics.R")) "." else file.path("..", "..")
source(file.path(.w1b_root, "tools/pkg_skeleton/R/lit_wave1b_diagnostics.R"))

test_that("LIT-05 computes intra-donor ICC and renders balance/ICC plot", {
  set.seed(1)
  m <- matrix(rnorm(30 * 40), nrow = 30, dimnames = list(paste0("G", 1:30), paste0("C", 1:40)))
  donors <- rep(paste0("D", 1:4), each = 10)
  # Add strong donor effect to G1
  m[1, ] <- m[1, ] + rep(c(-5, -1, 2, 5), each = 10)
  icc_df <- ts_compute_gene_icc(m, donors, max_genes = 30L)
  expect_true(is.data.frame(icc_df))
  expect_true(nrow(icc_df) == 30L)
  expect_equal(icc_df$gene[1L], "G1")
  expect_gt(icc_df$icc[1L], 0.8)

  pb_meta <- data.frame(
    sample = c("D1", "D2", "D3", "D4"),
    split = c("T", "T", "B", "B"),
    n_cells = c(30, 12, 25, 40),
    stringsAsFactors = FALSE
  )
  p <- ts_plot_pseudobulk_icc(pb_meta, expr_mat = m, donor_vec = donors, min_cells = 20L)
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("LIT-16 renders DIABLO and NEMO multi-block diagnostics", {
  diablo_res <- list(
    loadings = list(
      RNA = matrix(rnorm(20), nrow = 10, ncol = 2, dimnames = list(paste0("G", 1:10), c("C1", "C2"))),
      Prot = matrix(rnorm(20), nrow = 10, ncol = 2, dimnames = list(paste0("P", 1:10), c("C1", "C2")))
    )
  )
  p_d <- ts_plot_multiblock_diagnostics("diablo", diablo_res)
  expect_true(inherits(p_d, "ggplot") || inherits(p_d, "patchwork"))

  nemo_res <- list(
    block_coverage = matrix(c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE), nrow = 3,
                            dimnames = list(c("S1", "S2", "S3"), c("RNA", "Prot"))),
    clusters = stats::setNames(c(1L, 1L, 2L), c("S1", "S2", "S3")),
    silhouette_mean = 0.55
  )
  p_n <- ts_plot_multiblock_diagnostics("nemo", nemo_res)
  expect_true(inherits(p_n, "ggplot") || inherits(p_n, "patchwork"))
})

test_that("LIT-17 renders Schoenfeld PH, shaded RMST, and calibration", {
  set.seed(2)
  n <- 60
  x <- rnorm(n)
  t <- rexp(n, rate = 0.05 * exp(0.5 * x))
  s <- rbinom(n, 1, 0.75)
  df <- data.frame(time = t, status = s, TP53 = x)
  p <- ts_plot_survival_ph_rmst(df, time_col = "time", status_col = "status", predictor_col = "TP53")
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
})

test_that("LIT-18 renders confounder matrix and 2D iso-power contour", {
  design_df <- data.frame(
    condition = rep(c("Ctrl", "Treat"), each = 6),
    batch = rep(c("B1", "B2"), times = 6),
    rin = seq(7.0, 9.2, length.out = 12),
    stringsAsFactors = FALSE
  )
  p_c <- ts_plot_preseq_confounder_heatmap(design_df)
  expect_s3_class(p_c, "ggplot")

  preseq_path <- file.path(.w1b_root, "tools/pkg_skeleton/R/preseq_clinic.R")
  if (file.exists(preseq_path)) {
    source(preseq_path)
    p_iso <- ts_plot_preseq_isopower(n_grid = 3:8, depth_grid = c(10, 40, 100))
    expect_s3_class(p_iso, "ggplot")
  }
})

test_that("LIT-19 renders drug reversal barcode and TF perturbation lollipop", {
  sig_df <- data.frame(gene = c("IL6", "TNF", "TP53", "BAX"), score = c(2.0, 1.5, -1.8, -1.2))
  lib_df <- data.frame(
    drug_id = rep("D1", 4),
    drug_name = rep("DrugA", 4),
    gene = c("IL6", "TNF", "TP53", "BAX"),
    score = c(-2.1, -1.4, 1.7, 1.0)
  )
  p_bc <- ts_plot_drug_reversal_barcode(sig_df, lib_df, "DrugA")
  expect_s3_class(p_bc, "ggplot")

  tf_act <- data.frame(source = c("NFKB1", "STAT3", "TP53"), score = c(2.4, 1.1, -1.9))
  tf_tg <- data.frame(target = c("IL6", "TNF", "CXCL8"), predicted_delta = c(-1.5, -1.2, -0.8))
  p_tf <- ts_plot_tf_lollipop(tf_act, tf_tg, selected_tf = "NFKB1")
  expect_true(inherits(p_tf, "ggplot") || inherits(p_tf, "patchwork"))
})

test_that("LIT-20 renders GSEA ridge/distribution and leading-edge Jaccard clusters", {
  pw_df <- data.frame(
    ID = c("PW1", "PW2", "PW3"),
    Description = c("Pathway Alpha", "Pathway Beta", "Pathway Gamma"),
    NES = c(2.1, -1.8, 1.4),
    p.adjust = c(0.001, 0.01, 0.03),
    core_enrichment = c("G1/G2/G3/G4", "G3/G4/G5/G6", "G5/G6/G7/G8"),
    stringsAsFactors = FALSE
  )
  p_g <- ts_plot_gsea_ridge_tree(pw_df, gsea_obj = NULL, top_n = 3L)
  expect_true(inherits(p_g, "ggplot") || inherits(p_g, "patchwork"))
})
