# =============================================================================
# tests/testthat/test-perseus-gnps-views.R
# Surgical unit tests for Wave 1 PM-02, PM-03, PM-04, PM-14
# =============================================================================

local_source <- function() {
  if (!exists("ts_perseus_volcano_curve", mode = "function")) {
    candidates <- c(
      file.path("tools", "pkg_skeleton", "R", "perseus_gnps_views.R"),
      file.path("..", "..", "tools", "pkg_skeleton", "R", "perseus_gnps_views.R")
    )
    hit <- candidates[file.exists(candidates)][1L]
    source(hit)
  }
}

test_that("PM-02: ts_perseus_volcano_curve classifies Up/Down/NS and collapses cleanly when s0=0", {
  local_source()
  df <- data.frame(
    gene = paste0("G", 1:6),
    log2FoldChange = c(3.0, -2.5, 0.05, 1.2, -0.2, 0.0),
    pvalue = c(1e-6, 1e-5, 0.01, 0.001, 0.5, 0.8),
    stringsAsFactors = FALSE
  )
  res <- ts_perseus_volcano_curve(df, label_col = "gene", fdr = 0.05, s0 = 0.2)
  expect_true(is.list(res))
  expect_equal(nrow(res$data), 6L)
  expect_true(res$n_up >= 1L)
  expect_true(res$n_down >= 1L)
  expect_true(res$n_ns >= 2L)
  expect_true(all(res$curve_pos$x > 0.2))
  expect_true(all(res$curve_neg$x < -0.2))

  res0 <- ts_perseus_volcano_curve(df, fdr = 0.05, s0 = 0)
  expect_equal(unique(round(res0$curve_pos$y, 6)), round(-log10(0.05), 6))

  p <- ts_plot_perseus_volcano(df, label_col = "gene", fdr = 0.05, s0 = 0.2, label_top = 4L)
  expect_s3_class(p, "ggplot")
})

test_that("PM-02: input validation rejects bad fdr/s0/empty data", {
  local_source()
  df <- data.frame(log2FoldChange = c(1, -1), pvalue = c(0.01, 0.02))
  expect_error(ts_perseus_volcano_curve(data.frame()))
  expect_error(ts_perseus_volcano_curve(df, fdr = 0))
  expect_error(ts_perseus_volcano_curve(df, s0 = -0.1))
})

test_that("PM-03: ts_perseus_impute_downshift fills NAs in the low-abundance tail", {
  local_source()
  set.seed(123)
  mat <- matrix(rnorm(400, mean = 20, sd = 2), nrow = 100, ncol = 4)
  colnames(mat) <- paste0("S", 1:4)
  mat[1:15, 1] <- NA
  mat[10:20, 3] <- NA

  res <- ts_perseus_impute_downshift(mat, width = 0.3, downshift = 1.8, seed = 42L)
  expect_false(anyNA(res$imputed_mat))
  expect_equal(sum(res$was_na), 26L)
  expect_true(mean(res$imputed_mat[res$was_na]) < mean(mat, na.rm = TRUE) - 1.5)

  p <- ts_plot_perseus_impute_overlay(mat, imputed_res = res)
  expect_s3_class(p, "ggplot")
  p_s1 <- ts_plot_perseus_impute_overlay(mat, imputed_res = res, sample_col = "S1")
  expect_s3_class(p_s1, "ggplot")
})

test_that("PM-04: ts_gnps_mirror_cosine aligns numeric m/z and character feature IDs", {
  local_source()
  q_df <- data.frame(mz = c(100.0, 150.0, 200.0, 250.0), intensity = c(80, 100, 40, 20))
  r_df <- data.frame(mz = c(100.01, 150.0, 200.01, 300.0), intensity = c(75, 100, 35, 50))
  m_num <- ts_gnps_mirror_cosine(q_df, r_df, key_col = "mz", int_col = "intensity", tol = 0.02)
  expect_equal(m_num$n_matched, 3L)
  expect_true(m_num$cosine > 0.8 && m_num$cosine <= 1.0)
  expect_s3_class(ts_plot_gnps_mirror(m_num), "ggplot")

  q_id <- data.frame(feature = c("A", "B", "C"), value = c(1.5, -0.8, 2.0))
  r_id <- data.frame(feature = c("A", "B", "D"), value = c(1.5, -0.8, 0.5))
  m_id <- ts_gnps_mirror_cosine(q_id, r_id, key_col = "feature", int_col = "value")
  expect_equal(m_id$n_matched, 2L)
  expect_s3_class(ts_plot_gnps_mirror(m_id, query_label = "Sig A", ref_label = "Sig B"), "ggplot")
})

test_that("PM-14: ts_perseus_multiscatter_stats flags outlier sample and renders heatmap", {
  local_source()
  set.seed(7)
  base <- rnorm(80, mean = 10, sd = 2)
  mat <- cbind(
    S1 = base + rnorm(80, 0, 0.2),
    S2 = base + rnorm(80, 0, 0.2),
    S3 = base + rnorm(80, 0, 0.2),
    S4 = base + rnorm(80, 0, 0.2),
    S5 = rnorm(80, mean = 10, sd = 2) # outlier
  )
  st <- ts_perseus_multiscatter_stats(mat, method = "pearson", z_outlier = 1.5)
  expect_equal(dim(st$cor_mat), c(5L, 5L))
  expect_true("S5" %in% st$summary$sample[st$summary$is_outlier])
  expect_s3_class(ts_plot_perseus_multiscatter(mat, method = "pearson", z_outlier = 1.5), "ggplot")
})
