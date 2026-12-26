# =============================================================================
# test-proteomics-qc-stats.R — Wave 1 Proteomics QC & Stats (AM-PM-01..05, 08)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "theme.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "proteomics_qc_stats.R"), local = FALSE)
})

test_that("AM-PM-01 ts_proteo_sample_size computes monotonic sample sizes and power curve", {
  set.seed(1)
  mat <- matrix(rnorm(40 * 8, mean = 20, sd = 0.5), nrow = 40, ncol = 8)
  grp <- rep(c("Ctrl", "Treat"), each = 4)
  res <- ts_proteo_sample_size(expr_mat = mat, groups = grp, desired_fc = c(1.5, 2.0, 3.0))
  expect_true(is.list(res))
  expect_true(is.data.frame(res$sample_size))
  expect_equal(nrow(res$sample_size), 3L)
  # Larger FC needs fewer or equal samples per group
  expect_gte(res$sample_size$n_per_group[1L], res$sample_size$n_per_group[3L])
  p <- ts_plot_proteo_sample_size(res)
  expect_s3_class(p, "ggplot")
})

test_that("AM-PM-02 ts_plot_proteo_comparison_ci works with SE and explicit CIs", {
  df_se <- data.frame(
    contrast = c("A_vs_B", "A_vs_C", "B_vs_C"),
    log2FC = c(1.8, -0.4, 2.2),
    se = c(0.25, 0.3, 0.4),
    padj = c(0.001, 0.45, 0.002),
    stringsAsFactors = FALSE
  )
  expect_s3_class(ts_plot_proteo_comparison_ci(df_se), "ggplot")

  df_ci <- data.frame(
    label = c("P1", "P2"),
    log2FoldChange = c(1.2, -1.5),
    ci_low = c(0.7, -2.1),
    ci_high = c(1.7, -0.9),
    padj = c(0.01, 0.03),
    stringsAsFactors = FALSE
  )
  expect_s3_class(ts_plot_proteo_comparison_ci(df_ci), "ggplot")
})

test_that("AM-PM-03 ts_plot_proteo_residuals_qq returns both diagnostic plots", {
  set.seed(2)
  mat <- matrix(rnorm(30 * 6, mean = 18, sd = 0.6), nrow = 30, ncol = 6)
  grp <- rep(c("A", "B"), each = 3)
  res <- ts_plot_proteo_residuals_qq(expr_mat = mat, groups = grp)
  expect_s3_class(res$residuals_vs_fitted, "ggplot")
  expect_s3_class(res$qq_plot, "ggplot")
  expect_equal(res$summary$n_total, 180L)
})

test_that("AM-PM-04 ts_plot_proteo_detect detects left-shifted MNAR missingness", {
  set.seed(3)
  complete_rows <- matrix(rnorm(20 * 6, mean = 22, sd = 0.5), nrow = 20, ncol = 6)
  missing_rows <- matrix(rnorm(20 * 6, mean = 17, sd = 0.5), nrow = 20, ncol = 6)
  missing_rows[sample.int(length(missing_rows), 30)] <- NA_real_
  mat <- rbind(complete_rows, missing_rows)
  res <- ts_plot_proteo_detect(mat)
  expect_s3_class(res$density_plot, "ggplot")
  expect_s3_class(res$ecdf_plot, "ggplot")
  expect_gt(res$summary$intensity_shift, 2.0)
})

test_that("AM-PM-05 ts_plot_proteo_sig_overlap summarizes contrast frequencies", {
  sig_mat <- matrix(c(
    TRUE, TRUE, FALSE,
    TRUE, FALSE, FALSE,
    FALSE, FALSE, FALSE,
    TRUE, TRUE, TRUE
  ), nrow = 4, ncol = 3, byrow = TRUE)
  res <- ts_plot_proteo_sig_overlap(sig_mat)
  expect_s3_class(res$plot, "ggplot")
  expect_equal(sum(res$counts$n_features), 3L)
})

test_that("AM-PM-08 ts_proteo_median_cv separates clean samples from noisy blanks", {
  set.seed(4)
  s_clean <- matrix(rnorm(30 * 4, mean = 20, sd = 0.1), nrow = 30, ncol = 4)
  s_blank <- matrix(rnorm(30 * 2, mean = 15, sd = 1.2), nrow = 30, ncol = 2)
  mat <- cbind(s_clean, s_blank)
  colnames(mat) <- c("S1", "S2", "S3", "S4", "Blank1", "Blank2")
  fg <- rep(paste0("Prot", seq_len(10)), each = 3)
  cv_df <- ts_proteo_median_cv(mat, sample_type = c(rep("Sample", 4), rep("Blank", 2)),
                               is_log = TRUE, feature_groups = fg, cv_threshold = 0.30)
  expect_equal(nrow(cv_df), 6L)
  expect_true(all(cv_df$pass_qc[1:4]))
  expect_false(any(cv_df$pass_qc[5:6]))
  expect_s3_class(ts_plot_proteo_median_cv(cv_df), "ggplot")
})
