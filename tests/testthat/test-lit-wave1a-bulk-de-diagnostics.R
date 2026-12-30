test_that("LIT-01 ts_plot_rle_qc flags shifted outlier and handles edge cases", {
  source(testthat::test_path("..", "..", "tools", "pkg_skeleton", "R", "bulk_de_diagnostics.R"),
         local = TRUE)

  # Edge case: NULL input
  res_null <- ts_plot_rle_qc(NULL)
  expect_s3_class(res_null$plot, "ggplot")
  expect_length(res_null$outliers, 0L)

  # Synthetic log2 expression matrix with 1 shifted sample
  set.seed(42)
  mat <- matrix(rnorm(120 * 6, mean = 8, sd = 0.4), nrow = 120, ncol = 6)
  colnames(mat) <- paste0("S", 1:6)
  rownames(mat) <- paste0("G", 1:120)
  mat[, 6] <- mat[, 6] + 1.5  # strong shift -> outlier

  meta <- data.frame(condition = c("A", "A", "A", "B", "B", "B"),
                     row.names = colnames(mat))
  res <- ts_plot_rle_qc(mat, meta = meta, group_col = "condition")
  expect_s3_class(res$plot, "ggplot")
  expect_equal(nrow(res$stats), 6L)
  expect_true("S6" %in% res$outliers)
})

test_that("LIT-02 ts_plot_de_pvalue_calibration computes pi0, lambda_GC and shape", {
  source(testthat::test_path("..", "..", "tools", "pkg_skeleton", "R", "bulk_de_diagnostics.R"),
         local = TRUE)

  set.seed(123)
  n <- 500L
  z <- c(rnorm(400, 0, 1), rnorm(100, 3.5, 1))
  de_df <- data.frame(
    gene = paste0("G", seq_len(n)),
    log2FoldChange = z * 0.5,
    pvalue = 2 * stats::pnorm(-abs(z)),
    stat = z
  )
  res <- ts_plot_de_pvalue_calibration(de_df)
  expect_s3_class(res$hist_plot, "ggplot")
  expect_s3_class(res$qq_plot, "ggplot")
  expect_s3_class(res$z_plot, "ggplot")
  expect_true(is.finite(res$pi0) && res$pi0 >= 0 && res$pi0 <= 1)
  expect_true(is.finite(res$lambda_gc) && res$lambda_gc > 0.5)
  expect_match(res$shape, "enriched|uniform|conservative|anti-conservative")
})

test_that("LIT-03 ts_plot_de_dispersion_comet supports lfcSE fallback and raw comet arrows", {
  source(testthat::test_path("..", "..", "tools", "pkg_skeleton", "R", "bulk_de_diagnostics.R"),
         local = TRUE)

  set.seed(7)
  de_df <- data.frame(
    baseMean = 10^runif(100, 0.5, 4),
    log2FoldChange = rnorm(100, 0, 1),
    log2FoldChange_raw = rnorm(100, 0, 1.8),
    lfcSE = runif(100, 0.1, 0.8)
  )
  res <- ts_plot_de_dispersion_comet(de_df)
  expect_s3_class(res$disp_plot, "ggplot")
  expect_s3_class(res$comet_plot, "ggplot")
  expect_match(res$summary, "raw vs shrunk")
})

test_that("LIT-04 ts_plot_sample_leverage computes Mahalanobis ellipse, leverage, and VIF", {
  source(testthat::test_path("..", "..", "tools", "pkg_skeleton", "R", "bulk_de_diagnostics.R"),
         local = TRUE)

  set.seed(99)
  mat <- matrix(rnorm(80 * 12, mean = 7, sd = 0.5), nrow = 80, ncol = 12)
  colnames(mat) <- paste0("S", 1:12)
  mat[, 12] <- mat[, 12] + rnorm(80, 0, 3.0)  # outlier sample

  meta <- data.frame(
    condition = rep(c("Ctrl", "Treat"), each = 6),
    batch = rep(c("B1", "B2"), times = 6),
    rin = runif(12, 7.0, 9.5),
    row.names = colnames(mat)
  )
  res <- ts_plot_sample_leverage(mat, meta = meta, group_col = "condition",
                                 covariates = c("condition", "batch", "rin"))
  expect_s3_class(res$mahalanobis_plot, "ggplot")
  expect_s3_class(res$cooks_plot, "ggplot")
  expect_s3_class(res$collinearity_plot, "ggplot")
  expect_true(length(res$vif) == 3L)
  expect_true(all(is.finite(res$vif) & res$vif >= 1))
})
