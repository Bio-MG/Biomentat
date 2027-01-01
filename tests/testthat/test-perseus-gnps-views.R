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

test_that("A-PM-14: ts_pattern_hunter_templates exposes all 6 preset templates", {
  local_source()
  tmpls <- ts_pattern_hunter_templates()
  expect_type(tmpls, "list")
  expect_setequal(
    names(tmpls),
    c("linear_up", "linear_down", "peak_mid", "valley_mid", "late_surge", "early_drop")
  )
  for (nm in names(tmpls)) {
    expect_true(is.numeric(tmpls[[nm]]$weights))
    expect_true(length(tmpls[[nm]]$weights) >= 3L)
    expect_true(stats::sd(tmpls[[nm]]$weights) > 0)
  }
})

test_that("A-PM-14: ts_pattern_hunter_correlate works in template mode with presets, groups, and custom pattern_vec", {
  local_source()
  groups <- factor(c("T0", "T0", "T1", "T1", "T2", "T2", "T3", "T3"),
                   levels = c("T0", "T1", "T2", "T3"))
  mat <- rbind(
    Metab_Up     = c(1.0, 1.2, 2.1, 2.3, 3.0, 3.2, 4.1, 4.3),
    Metab_Down   = c(4.3, 4.1, 3.2, 3.0, 2.3, 2.1, 1.2, 1.0),
    Metab_Peak   = c(1.0, 1.0, 4.0, 4.0, 4.0, 4.0, 1.0, 1.0),
    Metab_Valley = c(4.0, 4.2, 1.3, 0.9, 1.2, 1.1, 3.9, 4.1),
    Metab_Noise  = c(2.0, 2.5, 2.1, 2.4, 2.0, 2.5, 2.1, 2.4)
  )
  colnames(mat) <- paste0("S", seq_len(ncol(mat)))

  res_up <- ts_pattern_hunter_correlate(mat, groups = groups, mode = "template",
                                        preset = "linear_up", method = "pearson", top_n = 3L)
  expect_equal(res_up$mode, "template")
  expect_equal(res_up$method, "pearson")
  expect_equal(nrow(res_up$table), 5L)
  expect_equal(nrow(res_up$top_table), 3L)
  expect_true(all(c("feature", "cor", "abs_cor", "p_val", "fdr", "n_pairs", "direction") %in%
                    colnames(res_up$table)))
  # Top hits should be Metab_Up (+) and Metab_Down (-)
  expect_true(all(res_up$table$feature[1:2] %in% c("Metab_Up", "Metab_Down")))
  up_row <- res_up$table[res_up$table$feature == "Metab_Up", ]
  dn_row <- res_up$table[res_up$table$feature == "Metab_Down", ]
  expect_gt(up_row$cor, 0.95)
  expect_equal(up_row$direction, "Positive")
  expect_lt(dn_row$cor, -0.95)
  expect_equal(dn_row$direction, "Negative")
  # Sorted descending by |r|
  expect_equal(res_up$table$abs_cor, sort(res_up$table$abs_cor, decreasing = TRUE))
  expect_true(up_row$fdr < 0.01)

  # Peak & valley presets
  res_pk <- ts_pattern_hunter_correlate(mat, groups = groups, mode = "template", preset = "peak_mid")
  expect_equal(res_pk$table$feature[1L], "Metab_Peak")
  expect_gt(res_pk$table$cor[1L], 0.90)

  res_vl <- ts_pattern_hunter_correlate(mat, groups = groups, mode = "template", preset = "valley_mid")
  expect_true(all(res_vl$table$feature[1:2] %in% c("Metab_Valley", "Metab_Peak")))
  expect_gt(res_vl$table$cor[res_vl$table$feature == "Metab_Valley"], 0.90)

  # Remaining presets + groups = NULL
  for (pr in c("linear_down", "late_surge", "early_drop")) {
    r_null <- ts_pattern_hunter_correlate(mat, groups = NULL, mode = "template", preset = pr)
    expect_equal(nrow(r_null$table), 5L)
    expect_equal(length(r_null$pattern_used), ncol(mat))
  }

  # Custom numeric pattern_vec (per-group and per-sample) + string "1-4-4-1"
  r_cust_grp <- ts_pattern_hunter_correlate(mat, groups = groups, mode = "template",
                                            pattern_vec = c(1, 4, 4, 1))
  expect_equal(r_cust_grp$table$feature[1L], "Metab_Peak")
  expect_null(r_cust_grp$preset)

  r_cust_str <- ts_pattern_hunter_correlate(mat, groups = groups, mode = "template",
                                            pattern_vec = "1-4-4-1")
  expect_equal(r_cust_str$table$cor, r_cust_grp$table$cor)

  r_cust_smp <- ts_pattern_hunter_correlate(mat, groups = NULL, mode = "template",
                                            pattern_vec = seq_len(ncol(mat)))
  expect_true(all(r_cust_smp$table$feature[1:2] %in% c("Metab_Up", "Metab_Down")))
})

test_that("A-PM-14: ts_pattern_hunter_correlate works in feature mode and across Pearson/Spearman/Kendall", {
  local_source()
  mat <- rbind(
    Target = c(1, 2, 3, 4, 5, 6),
    Pos1   = c(2, 4, 6, 8, 10, 12),
    Neg1   = c(12, 10, 8, 6, 4, 2),
    Quad   = c(1, 4, 9, 9, 4, 1)
  )
  colnames(mat) <- paste0("S", 1:6)

  for (m in c("pearson", "spearman", "kendall")) {
    res <- ts_pattern_hunter_correlate(mat, mode = "feature", target_feature = "Target",
                                       method = m, top_n = 2L)
    expect_equal(res$mode, "feature")
    expect_equal(res$method, m)
    expect_equal(res$target_feature, "Target")
    expect_false("Target" %in% res$table$feature)
    expect_equal(nrow(res$table), 3L)
    expect_equal(nrow(res$top_table), 2L)
    expect_equal(res$table$cor[res$table$feature == "Pos1"], 1.0, tolerance = 1e-8)
    expect_equal(res$table$cor[res$table$feature == "Neg1"], -1.0, tolerance = 1e-8)
  }
})

test_that("A-PM-14: handles zero-variance rows, < 3 finite pairs, and ggplot rendering", {
  local_source()
  mat <- rbind(
    StrongPos = c(1, 2, 3, 4, 5, 6),
    StrongNeg = c(6, 5, 4, 3, 2, 1),
    ZeroVar   = c(5, 5, 5, 5, 5, 5),
    TooFew    = c(1, 2, NA, Inf, NA, NA),
    ZeroFin   = c(3, 3, 3, NA, NA, 3)
  )
  colnames(mat) <- paste0("S", 1:6)

  res <- expect_no_warning(
    ts_pattern_hunter_correlate(mat, mode = "template", preset = "linear_up", method = "pearson")
  )
  expect_equal(res$n_features_tested, 5L)
  expect_equal(res$n_valid, 2L)
  expect_true(is.na(res$table$cor[res$table$feature == "ZeroVar"]))
  expect_true(is.na(res$table$cor[res$table$feature == "TooFew"]))
  expect_true(is.na(res$table$cor[res$table$feature == "ZeroFin"]))
  expect_equal(res$table$n_pairs[res$table$feature == "TooFew"], 2L)
  expect_true(all(is.finite(res$table$fdr[1:2])))
  # Valid rows sort before NA rows
  expect_true(all(res$table$feature[1:2] %in% c("StrongPos", "StrongNeg")))

  p <- ts_plot_pattern_hunter(res, top_n = 10L, title = "Custom PH Title")
  expect_s3_class(p, "ggplot")
  gb <- ggplot2::ggplot_build(p)
  expect_true(length(gb$data) >= 3L)
  # Check Positive (#E11D48) and Negative (#2563EB) bar fill colors
  bar_fills <- unique(gb$data[[1L]]$fill)
  expect_true(all(c("#E11D48", "#2563EB") %in% bar_fills))

  # Empty valid correlations renders graceful empty-state ggplot
  mat_bad <- rbind(Z1 = c(1, 1, 1, 1), Z2 = c(NA, 2, NA, 3))
  res_bad <- ts_pattern_hunter_correlate(mat_bad, preset = "linear_up")
  expect_equal(res_bad$n_valid, 0L)
  p_empty <- ts_plot_pattern_hunter(res_bad)
  expect_s3_class(p_empty, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_empty))
})

test_that("A-PM-14: invalid inputs throw pattern_hunter_error", {
  local_source()
  mat <- rbind(A = c(1, 2, 3, 4), B = c(4, 3, 2, 1), Z = c(2, 2, 2, 2))
  colnames(mat) <- paste0("S", 1:4)

  expect_error(ts_pattern_hunter_correlate(NULL), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(matrix(numeric(0), 0, 0)), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(matrix(1:4, nrow = 1, ncol = 4)), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(matrix(1:4, nrow = 2, ncol = 2)), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(matrix(letters[1:8], 2, 4)), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, mode = "bad_mode"), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, method = "bad_method"), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, preset = "unknown_preset"), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, top_n = 0L), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, mode = "feature", target_feature = "NO_SUCH"),
               class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, mode = "feature", target_feature = "Z"),
               class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, groups = c("A", "B")), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, groups = c("A", "A", "A", "A")),
               class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, pattern_vec = c(1, 2)), class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, pattern_vec = c(2, 2, 2, 2)),
               class = "pattern_hunter_error")
  expect_error(ts_pattern_hunter_correlate(mat, pattern_vec = "invalid_text"),
               class = "pattern_hunter_error")
  expect_error(ts_plot_pattern_hunter(list()), class = "pattern_hunter_error")
  res <- ts_pattern_hunter_correlate(mat)
  expect_error(ts_plot_pattern_hunter(res, top_n = -1L), class = "pattern_hunter_error")
})
