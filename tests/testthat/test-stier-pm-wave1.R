# =============================================================================
# tests/testthat/test-stier-pm-wave1.R
# Surgical unit tests for Wave 1 S-Tier PM-01, PM-05, PM-06, PM-07
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "perseus_gnps_views.R"), local = FALSE)
})

# ── PM-01: Matrix-Processing Workflow DAG ────────────────────────────────────
test_that("PM-01: ts_matrix_dag supports branching, lineage, tables, and plotting", {
  dag <- ts_matrix_dag_new(name = "DIA_LFQ_run", data_summary = "4200 x 12")
  expect_s3_class(dag, "ts_matrix_dag")
  expect_equal(nrow(ts_matrix_dag_nodes(dag)), 1L)
  expect_equal(nrow(ts_matrix_dag_edges(dag)), 0L)

  # Root-only plot builds cleanly
  p0 <- ts_plot_matrix_dag(dag)
  expect_s3_class(p0, "ggplot")
  expect_silent(ggplot2::ggplot_build(p0))

  dag1 <- ts_matrix_dag_add_step(dag, "root", "log2", "log2_transform", list(base = 2), "log2 values")
  # Immutability check: original dag unchanged
  expect_equal(nrow(ts_matrix_dag_nodes(dag)), 1L)
  expect_equal(nrow(ts_matrix_dag_nodes(dag1)), 2L)

  # Fork two distinct branches from log2
  dag2 <- ts_matrix_dag_add_step(dag1, "log2", "norm_med", "median_center", list(), "centered")
  dag2 <- ts_matrix_dag_add_step(dag2, "log2", "norm_qtl", "quantile_norm", list(), "quantile")
  dag2 <- ts_matrix_dag_add_step(dag2, "norm_med", "imp_mnar", "left_shift_impute",
                                 list(width = 0.3, downshift = 1.8), "complete")
  dag2 <- ts_matrix_dag_add_step(dag2, "norm_qtl", "imp_knn", "knn_impute",
                                 list(k = 5L), "complete")

  expect_equal(ts_matrix_dag_lineage(dag2, "root"), "root")
  expect_equal(ts_matrix_dag_lineage(dag2, "imp_mnar"), c("root", "log2", "norm_med", "imp_mnar"))
  expect_equal(ts_matrix_dag_lineage(dag2, "imp_knn"), c("root", "log2", "norm_qtl", "imp_knn"))

  nodes_df <- ts_matrix_dag_nodes(dag2)
  edges_df <- ts_matrix_dag_edges(dag2)
  expect_equal(nrow(nodes_df), 6L)
  expect_equal(nrow(edges_df), 5L)
  expect_equal(nodes_df$n_children[nodes_df$step_id == "log2"], 2L)
  expect_true(nodes_df$branch_id[nodes_df$step_id == "norm_med"] !=
                nodes_df$branch_id[nodes_df$step_id == "norm_qtl"])
  expect_equal(nodes_df$branch_id[nodes_df$step_id == "imp_mnar"],
               nodes_df$branch_id[nodes_df$step_id == "norm_med"])

  p <- ts_plot_matrix_dag(dag2, highlight_id = "imp_mnar")
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("PM-01: DAG rejects duplicate step_id, missing parent_id, and bad inputs", {
  dag <- ts_matrix_dag_new("validation_dag")
  dag <- ts_matrix_dag_add_step(dag, "root", "s1", "log2")
  expect_error(ts_matrix_dag_add_step(dag, "root", "s1", "filter"), class = "matrix_dag_error")
  expect_error(ts_matrix_dag_add_step(dag, "nonexistent", "s2", "filter"), class = "matrix_dag_error")
  expect_error(ts_matrix_dag_lineage(dag, "missing"), class = "matrix_dag_error")
  expect_error(ts_plot_matrix_dag(dag, highlight_id = "missing"), class = "matrix_dag_error")
  expect_error(ts_matrix_dag_new(""), class = "matrix_dag_error")
  expect_error(ts_matrix_dag_add_step(list(), "root", "s2", "op"), class = "matrix_dag_error")
})

# ── PM-05: Guided Processing Wizard ──────────────────────────────────────────
test_that("PM-05: ts_processing_wizard_params returns deterministic tailored recommendations", {
  r_prot <- ts_processing_wizard_params("proteomics", n_samples = 12L, missing_pct = 22,
                                        has_qc_pool = FALSE, design = "two_group")
  expect_equal(r_prot$modality, "proteomics")
  expect_equal(r_prot$log_transform$method, "log2")
  expect_equal(r_prot$imputation$method, "left_shifted_normal")
  expect_equal(r_prot$stat_test$method, "moderated_ttest")
  expect_equal(nrow(r_prot$steps_summary), 5L)
  expect_true(all(nzchar(r_prot$steps_summary$rationale)))

  # Determinism check
  r_prot2 <- ts_processing_wizard_params("DIA", n_samples = 12L, missing_pct = 22,
                                         has_qc_pool = FALSE, design = "two_group")
  expect_identical(r_prot$steps_summary, r_prot2$steps_summary)

  # Metabolomics with QC pool enables QC-LOWESS drift correction
  r_metab <- ts_processing_wizard_params("metabolomics", n_samples = 30L, missing_pct = 18,
                                         has_qc_pool = TRUE, design = "multi_group")
  expect_equal(r_metab$normalization$method, "pqn_plus_qc_lowess")
  expect_true(r_metab$normalization$qc_drift_correction)
  expect_equal(r_metab$imputation$method, "lod_half_min")
  expect_equal(r_metab$stat_test$method, "limma_anova")

  # Warnings for small n, high missingness, and missing QC pool on large LC-MS
  r_warn <- ts_processing_wizard_params("lipidomics", n_samples = 24L, missing_pct = 55,
                                        has_qc_pool = FALSE, design = "time_series")
  expect_equal(r_warn$imputation$method, "none_or_presence_absence")
  expect_true(length(r_warn$warnings) >= 2L)

  r_small <- ts_processing_wizard_params("proteomics", n_samples = 4L, missing_pct = 0,
                                         design = "paired")
  expect_equal(r_small$imputation$method, "none")
  expect_true(any(grepl("Small cohort", r_small$warnings)))
})

test_that("PM-05: wizard rejects invalid arguments", {
  expect_error(ts_processing_wizard_params("unknown_omics", 10, 10), class = "processing_wizard_error")
  expect_error(ts_processing_wizard_params("proteomics", 1, 10), class = "processing_wizard_error")
  expect_error(ts_processing_wizard_params("proteomics", 10, 120), class = "processing_wizard_error")
  expect_error(ts_processing_wizard_params("proteomics", 10, -5), class = "processing_wizard_error")
  expect_error(ts_processing_wizard_params("proteomics", 10, 10, design = "bad"), class = "processing_wizard_error")
})

# ── PM-06: Single-Sample Acquisition QC Strip ────────────────────────────────
test_that("PM-06: ts_acquisition_qc_summary flags low injection and drift runs robustly", {
  qc_df <- data.frame(
    sample = paste0("Run_", sprintf("%02d", 1:10)),
    Total.Quantity = c(100, 102, 98, 101, 20, 99, 103, 97, 100, 101),
    FWHM = c(0.15, 0.16, 0.15, 0.14, 0.15, 0.16, 0.15, 0.48, 0.15, 0.16),
    Precursors.Identified = c(5000, 5050, 4980, 5020, 1200, 4990, 5010, 4970, 5030, 5005),
    stringsAsFactors = FALSE
  )
  res <- ts_acquisition_qc_summary(qc_df, sample_col = "sample", z_thresh = 3)
  expect_true("Run_05" %in% res$flagged_samples)
  expect_true("Run_08" %in% res$flagged_samples)
  expect_false("Run_01" %in% res$flagged_samples)

  r5_q <- res$long_df[res$long_df$sample == "Run_05" & res$long_df$metric == "Total.Quantity", ]
  expect_equal(r5_q$flag_label, "low_injection")
  r8_f <- res$long_df[res$long_df$sample == "Run_08" & res$long_df$metric == "FWHM", ]
  expect_equal(r8_f$flag_label, "drift")

  p <- ts_plot_acquisition_qc_strip(qc_df, sample_col = "sample", z_thresh = 3)
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))

  # Accepts precomputed summary object as well
  p2 <- ts_plot_acquisition_qc_strip(res)
  expect_s3_class(p2, "ggplot")
})

test_that("PM-06: acquisition QC handles constant metrics and validates inputs", {
  const_df <- data.frame(sample = paste0("R", 1:5), M1 = rep(10, 5), stringsAsFactors = FALSE)
  res <- ts_acquisition_qc_summary(const_df, sample_col = "sample", metric_cols = "M1")
  expect_equal(length(res$flagged_samples), 0L)
  expect_true(all(res$long_df$robust_z == 0))

  expect_error(ts_acquisition_qc_summary(data.frame()), class = "acquisition_qc_error")
  expect_error(ts_acquisition_qc_summary(const_df, sample_col = "missing"), class = "acquisition_qc_error")
  expect_error(ts_acquisition_qc_summary(const_df, metric_cols = "no_col"), class = "acquisition_qc_error")
  expect_error(ts_acquisition_qc_summary(const_df, z_thresh = 0), class = "acquisition_qc_error")
})

# ── PM-07: QC-LOWESS Signal Drift Correction ─────────────────────────────────
test_that("PM-07: ts_qc_lowess_correct reduces QC CV on drifted positive intensities", {
  set.seed(101)
  n_s <- 18L
  run_order <- seq_len(n_s)
  is_qc <- run_order %in% c(2L, 5L, 8L, 11L, 14L, 17L)

  # Strong multiplicative drift across run order (1.0 -> 2.2)
  drift1 <- 1 + 1.2 * ((run_order - 1) / (n_s - 1))
  drift2 <- 1 + 0.5 * sin(run_order / 3)
  mat <- rbind(
    M1 = 1000 * drift1 * (1 + rnorm(n_s, 0, 0.02)),
    M2 = 500 * drift2 * (1 + rnorm(n_s, 0, 0.02)),
    M3 = 200 * rep(1, n_s) * (1 + rnorm(n_s, 0, 0.03))
  )
  colnames(mat) <- paste0("Inj_", run_order)

  res <- ts_qc_lowess_correct(mat, run_order = run_order, is_qc = is_qc, span = 0.75)
  expect_equal(res$mode, "multiplicative")
  expect_equal(dim(res$corrected_mat), dim(mat))
  expect_false(any(!is.finite(res$corrected_mat)))
  expect_true(res$corrected_qc_cv[["M1"]] < res$raw_qc_cv[["M1"]])
  expect_true(res$cv_reduction[["M1"]] > 0.1)
  expect_equal(nrow(res$feature_diagnostics), 3L)

  p <- ts_plot_qc_lowess_diagnostic(res)
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))

  p_m2 <- ts_plot_qc_lowess_diagnostic(res, feature = "M2")
  expect_s3_class(p_m2, "ggplot")
  expect_silent(ggplot2::ggplot_build(p_m2))
})

test_that("PM-07: additive mode for negative values, skipped low-QC row, and validation", {
  run_order <- 1:10
  is_qc <- c(FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)
  mat <- rbind(
    F_neg = seq(-1.0, 8.0, length.out = 10),
    F_zero = seq(-2.0, 2.5, length.out = 10),
    F_na = c(1, NA, 2, NA, 3, 4, 5, NA, 6, 7)
  )
  rownames(mat) <- c("F_neg", "F_zero", "F_na")

  res <- ts_qc_lowess_correct(mat, run_order, is_qc, span = 0.8)
  expect_equal(res$mode, "additive")
  expect_equal(res$feature_diagnostics$status[3L], "skipped_insufficient_qc")
  expect_true(res$corrected_qc_cv[["F_neg"]] < res$raw_qc_cv[["F_neg"]])
  expect_true(is.na(res$raw_qc_cv[["F_zero"]]))

  expect_error(ts_qc_lowess_correct(mat, run_order, rep(FALSE, 10)), class = "qc_lowess_error")
  expect_error(ts_qc_lowess_correct(mat, run_order, is_qc, span = 1.5), class = "qc_lowess_error")
  expect_error(ts_qc_lowess_correct(mat, rep(1, 10), is_qc), class = "qc_lowess_error")
  expect_error(ts_plot_qc_lowess_diagnostic(res, feature = "NOPE"), class = "qc_lowess_error")
})
