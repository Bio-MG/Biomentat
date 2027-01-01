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

test_that("A-PM-09 ts_proteo_cv_distribution computes exact linear %CV and handles n < 2 honestly", {
  set.seed(11)
  n_feat <- 25L
  g_clean <- matrix(rnorm(n_feat * 4L, mean = 20, sd = 0.06), nrow = n_feat, ncol = 4L)
  g_noisy <- matrix(rnorm(n_feat * 4L, mean = 20, sd = 0.80), nrow = n_feat, ncol = 4L)
  g_single <- matrix(rnorm(n_feat, mean = 20, sd = 0.2), nrow = n_feat, ncol = 1L)
  mat <- cbind(g_clean, g_noisy, g_single)
  rownames(mat) <- paste0("Prot", seq_len(n_feat))
  colnames(mat) <- c(paste0("C", 1:4), paste0("N", 1:4), "Solo1")
  grps <- c(rep("Clean", 4L), rep("Noisy", 4L), "Solo")

  res <- ts_proteo_cv_distribution(mat, groups = grps, is_log = TRUE, cv_cutoff = 0.20)
  expect_true(is.list(res))
  expect_equal(nrow(res$group_summary), 3L)

  clean_row <- res$group_summary[res$group_summary$group == "Clean", , drop = FALSE]
  noisy_row <- res$group_summary[res$group_summary$group == "Noisy", , drop = FALSE]
  solo_row  <- res$group_summary[res$group_summary$group == "Solo", , drop = FALSE]

  expect_identical(clean_row$status, "ok")
  expect_identical(noisy_row$status, "ok")
  expect_identical(solo_row$status, "insufficient_replicates")
  expect_equal(solo_row$n_features_tested, 0L)
  expect_true(is.na(solo_row$median_cv))
  expect_lt(clean_row$median_cv, noisy_row$median_cv)
  expect_gt(clean_row$pct_below_cutoff, noisy_row$pct_below_cutoff)

  # Exact numerical parity check on feature 1 of Clean group
  v1 <- 2^g_clean[1L, ]
  expected_cv1 <- stats::sd(v1) / mean(v1)
  got_cv1 <- res$cv_long$cv[res$cv_long$feature == "Prot1" & res$cv_long$group == "Clean"]
  expect_equal(got_cv1, expected_cv1, tolerance = 1e-12)

  p_dens <- ts_plot_proteo_cv_distribution(res, show_histogram = FALSE)
  expect_s3_class(p_dens, "ggplot")
  expect_match(p_dens$labels$subtitle, "Clean:")
  expect_match(p_dens$labels$subtitle, "Solo: skipped")

  p_hist <- ts_plot_proteo_cv_distribution(res, max_cv_pct = 30, show_histogram = TRUE)
  expect_s3_class(p_hist, "ggplot")

  # Honest errors
  expect_error(
    ts_proteo_cv_distribution(mat, groups = c("A", "B")),
    class = "proteomics_qc_stats_error"
  )
  expect_error(
    ts_proteo_cv_distribution(mat[, 1:2], groups = c("SoloA", "SoloB")),
    class = "proteomics_qc_stats_error"
  )
})

test_that("A-PM-11 ts_proteo_split_imputation_export separates unimputed/imputed with SHA-256 and path confinement", {
  set.seed(21)
  raw_mat <- matrix(rnorm(12L * 4L, mean = 20, sd = 0.5), nrow = 12L, ncol = 4L,
                    dimnames = list(paste0("P", seq_len(12L)), paste0("S", seq_len(4L))))
  raw_mat[c(1L, 4L, 9L), 1L] <- NA_real_
  raw_mat[c(2L, 12L), 3L] <- NA_real_

  # In-memory determinism + RNG non-leak
  set.seed(999L)
  seed_before <- get(".Random.seed", envir = globalenv())
  r1 <- ts_proteo_split_imputation_export(raw_mat, seed = 42L)
  seed_after <- get(".Random.seed", envir = globalenv())
  expect_identical(seed_after, seed_before)

  r2 <- ts_proteo_split_imputation_export(raw_mat, seed = 42L)
  expect_identical(r1$imputed, r2$imputed)
  expect_equal(r1$manifest$n_features, 12L)
  expect_equal(r1$manifest$n_samples, 4L)
  expect_equal(r1$manifest$n_imputed, 5L)
  expect_equal(sum(is.na(r1$unimputed[, -1L])), 5L)
  expect_equal(sum(is.na(r1$imputed[, -1L])), 0L)
  expect_equal(sum(as.matrix(r1$mask[, -1L])), 5L)

  # Observed entries preserved bit-for-bit
  obs_idx <- !is.na(raw_mat)
  expect_equal(as.matrix(r1$imputed[, -1L])[obs_idx], raw_mat[obs_idx], tolerance = 0)

  # Alternative methods
  r_min <- ts_proteo_split_imputation_export(raw_mat, method = "min_half")
  r_med <- ts_proteo_split_imputation_export(raw_mat, method = "median")
  expect_equal(sum(is.na(r_min$imputed[, -1L])), 0L)
  expect_equal(sum(is.na(r_med$imputed[, -1L])), 0L)

  # Disk write (CSV + TSV) with SHA-256 verification and confinement
  root_dir <- tempfile("proteo_root_")
  out_csv <- file.path(root_dir, "export_csv")
  out_tsv <- file.path(root_dir, "export_tsv")
  on.exit(unlink(root_dir, recursive = TRUE, force = TRUE), add = TRUE)
  dir.create(root_dir, recursive = TRUE)

  d_csv <- ts_proteo_split_imputation_export(raw_mat, out_dir = out_csv, format = "csv",
                                             allowed_roots = root_dir)
  expect_true(all(file.exists(unlist(d_csv$files))))
  if (requireNamespace("digest", quietly = TRUE)) {
    expect_identical(
      d_csv$manifest$files$unimputed$sha256,
      unname(digest::digest(file = d_csv$files$unimputed, algo = "sha256", serialize = FALSE))
    )
    expect_identical(
      d_csv$manifest$files$imputed$sha256,
      unname(digest::digest(file = d_csv$files$imputed, algo = "sha256", serialize = FALSE))
    )
  }
  back_unimp <- utils::read.csv(d_csv$files$unimputed, check.names = FALSE)
  back_imp <- utils::read.csv(d_csv$files$imputed, check.names = FALSE)
  expect_equal(sum(is.na(back_unimp[, -1L])), 5L)
  expect_equal(sum(is.na(back_imp[, -1L])), 0L)

  d_tsv <- ts_proteo_split_imputation_export(raw_mat, out_dir = out_tsv, format = "tsv",
                                             allowed_roots = root_dir)
  expect_true(file.exists(d_tsv$files$unimputed))

  # Validation & path-traversal refusal
  bad_imp <- raw_mat
  bad_imp[is.na(bad_imp)] <- 15
  rownames(bad_imp)[1L] <- "WRONG_ID"
  expect_error(
    ts_proteo_split_imputation_export(raw_mat, imputed_mat = bad_imp),
    class = "proteomics_qc_stats_error"
  )
  expect_error(
    ts_proteo_split_imputation_export(raw_mat, imputed_mat = raw_mat),
    class = "proteomics_qc_stats_error"
  )
  expect_error(
    ts_proteo_split_imputation_export(raw_mat, out_dir = file.path(root_dir, "..", "escape"),
                                      allowed_roots = root_dir),
    class = "proteomics_qc_stats_error"
  )
  expect_error(
    ts_proteo_split_imputation_export(raw_mat, out_dir = paste0(root_dir, "_evil"),
                                      allowed_roots = root_dir),
    class = "proteomics_qc_stats_error"
  )
})

test_that("A-PM-09 and A-PM-11 UI wiring is present in mod_bulk_de_viz.R", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  vz_txt <- paste(readLines(file.path(root, "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE),
                  collapse = "\n")
  expect_match(vz_txt, "proteo_cv_dist_plot")
  expect_match(vz_txt, "dl_proteo_cv_dist_png")
  expect_match(vz_txt, "dl_proteo_cv_dist_csv")
  expect_match(vz_txt, "dl_proteo_split_export")
  expect_match(vz_txt, "ts_proteo_cv_distribution")
  expect_match(vz_txt, "ts_proteo_split_imputation_export")
})

test_that("A-PM-02 ts_proteo_rank_data & ts_plot_proteo_rank rank abundances, parse search groups, and guard edge cases", {
  set.seed(31)
  mat <- matrix(c(
    1000, 1100, 1050, 980,
    500,  520,  NA,   490,
    120,  115,  130,  125,
    40,   42,   38,   41,
    NA,   NA,   NA,   NA
  ), nrow = 5L, ncol = 4L, byrow = TRUE,
  dimnames = list(c("ALB", "MAPK1", "AKT1", "TP53", "ALL_NA"), paste0("S", 1:4)))

  rk <- ts_proteo_rank_data(
    mat, stat = "median",
    search_groups = "Kinases: mapk1, AKT1; TumorSup: TP53",
    log_transform = TRUE
  )
  expect_equal(rk$n_features, 4L)
  expect_equal(rk$n_all_na_dropped, 1L)
  expect_equal(rk$n_highlighted, 3L)
  expect_identical(rk$table$feature, c("ALB", "MAPK1", "AKT1", "TP53"))
  expect_identical(rk$table$rank, 1:4)
  expect_identical(rk$table$search_group, c("Background", "Kinases", "Kinases", "TumorSup"))
  expect_equal(rk$table$value[1L], log10(stats::median(c(1000, 1100, 1050, 980))), tolerance = 1e-12)
  expect_equal(nrow(rk$group_summary), 2L)

  # Named list search groups + sample subset
  rk_sub <- ts_proteo_rank_data(mat, samples = c("S1", "S2"),
                                search_groups = list(Top = "ALB"))
  expect_equal(rk_sub$n_highlighted, 1L)
  expect_s3_class(ts_plot_proteo_rank(rk), "ggplot")
  expect_s3_class(ts_plot_proteo_rank(ts_proteo_rank_data(mat)), "ggplot")

  # Honest errors
  expect_error(ts_proteo_rank_data(matrix(NA_real_, 3, 2)), class = "proteomics_qc_stats_error")
  expect_error(ts_proteo_rank_data(matrix(-5, 3, 2), log_transform = TRUE), class = "proteomics_qc_stats_error")
  expect_error(ts_proteo_rank_data(mat, samples = "NO_SUCH_SAMPLE"), class = "proteomics_qc_stats_error")
})

test_that("A-PM-03 ts_proteo_sample_profile_data & ts_plot_proteo_sample_profile handle groups, NAs, z-score, and single-sample", {
  set.seed(32)
  mat <- matrix(c(
    20.1, 20.4, 22.0, 22.5, 19.8, 20.0,
    18.0, NA,   16.2, 16.0, 18.1, 18.3,
    15.0, 15.0, 15.0, 15.0, 15.0, 15.0
  ), nrow = 3L, ncol = 6L, byrow = TRUE,
  dimnames = list(c("P1", "P2", "CONST"), c("Ctrl_1", "Ctrl_2", "Treat_1", "Treat_2", "Ctrl_3", "Ctrl_4")))
  grps <- c("Ctrl", "Ctrl", "Treat", "Treat", "Ctrl", "Ctrl")

  pr <- ts_proteo_sample_profile_data(mat, features = "P1, p2, CONST, MISSING_X",
                                      groups = grps, z_score = TRUE)
  expect_identical(pr$features_used, c("P1", "P2", "CONST"))
  expect_identical(pr$missing_features, "MISSING_X")
  expect_identical(pr$zero_var_features, "CONST")
  # Samples re-ordered by group: all 4 Ctrl before 2 Treat
  expect_identical(pr$sample_order, c("Ctrl_1", "Ctrl_2", "Ctrl_3", "Ctrl_4", "Treat_1", "Treat_2"))
  expect_equal(sum(pr$long_df$is_missing), 1L)
  expect_true(all(pr$long_df$value[pr$long_df$feature == "CONST"] == 0))
  expect_s3_class(ts_plot_proteo_sample_profile(pr), "ggplot")

  # Auto-select default features + single-sample graceful handling
  pr_auto <- ts_proteo_sample_profile_data(mat[, 1L, drop = FALSE], z_score = TRUE)
  expect_equal(length(pr_auto$sample_order), 1L)
  expect_s3_class(ts_plot_proteo_sample_profile(pr_auto), "ggplot")

  # Honest errors
  expect_error(ts_proteo_sample_profile_data(mat, features = "NO_MATCH"), class = "proteomics_qc_stats_error")
  expect_error(ts_proteo_sample_profile_data(mat, groups = c("A", "B")), class = "proteomics_qc_stats_error")
})

test_that("A-PM-10 ts_proteo_feature_coverage & ts_proteo_plex_pca compute coverage bars and TMT plex PCA", {
  set.seed(33)
  mat <- matrix(rnorm(30L * 8L, mean = 20, sd = 0.6), nrow = 30L, ncol = 8L,
                dimnames = list(paste0("Prot", seq_len(30L)), paste0("TMT_", seq_len(8L))))
  # Add plex shift, missing values, a zero-variance row, and an all-NA row
  mat[, 5:8] <- mat[, 5:8] + 2.0
  mat[1:6, 2L] <- NA_real_
  mat[29L, ] <- 15.0         # zero-variance row -> dropped cleanly
  mat[30L, ] <- NA_real_     # all-NA row -> dropped cleanly

  meta <- data.frame(
    sample = colnames(mat),
    tmt_plex = rep(c("Plex1", "Plex2"), each = 4L),
    condition = rep(c("Ctrl", "Treat"), times = 4L),
    stringsAsFactors = FALSE
  )

  cov_res <- ts_proteo_feature_coverage(mat, groups = meta$tmt_plex)
  expect_equal(nrow(cov_res$per_sample), 8L)
  expect_equal(cov_res$per_sample$n_quantified[2L], 23L)  # 30 - 6 - 1 all-NA
  expect_equal(cov_res$per_sample$n_quantified[1L], 29L)
  expect_equal(cov_res$summary$n_complete_features, 23L)
  expect_s3_class(ts_plot_proteo_feature_coverage(cov_res), "ggplot")
  expect_s3_class(ts_plot_proteo_feature_coverage(cov_res, show_missing_stack = TRUE), "ggplot")

  pca_res <- ts_proteo_plex_pca(mat, sample_meta = meta)
  expect_identical(pca_res$plex_col, "tmt_plex")
  expect_identical(pca_res$condition_col, "condition")
  expect_equal(pca_res$n_zero_var_dropped, 1L)
  expect_equal(pca_res$n_features_used, 28L)
  expect_equal(pca_res$n_imputed, 6L)
  expect_equal(nrow(pca_res$scores), 8L)
  expect_true(all(c("PC1", "PC2") %in% colnames(pca_res$scores)))
  expect_s3_class(ts_plot_proteo_plex_pca(pca_res), "ggplot")

  # complete_only mode drops rows with NA
  pca_comp <- ts_proteo_plex_pca(mat, sample_meta = meta, impute = "complete_only")
  expect_equal(pca_comp$n_imputed, 0L)
  expect_equal(pca_comp$n_features_used, 22L)  # 23 complete - 1 zero-var

  # Honest errors: < 3 samples, all-constant matrix
  expect_error(ts_proteo_plex_pca(mat[, 1:2]), class = "proteomics_qc_stats_error")
  expect_error(ts_proteo_plex_pca(matrix(5, nrow = 10L, ncol = 4L)), class = "proteomics_qc_stats_error")
})

test_that("A-PM-02, A-PM-03, and A-PM-10 UI & server wiring are present in mod_bulk_de_viz.R", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  vz_txt <- paste(readLines(file.path(root, "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE),
                  collapse = "\n")
  for (sym in c(
    "proteo_rank_plot", "dl_proteo_rank_png", "dl_proteo_rank_csv", "ts_proteo_rank_data",
    "proteo_profile_plot", "dl_proteo_profile_png", "dl_proteo_profile_csv", "ts_proteo_sample_profile_data",
    "proteo_coverage_plot", "proteo_plex_pca_plot", "dl_proteo_cov_png", "dl_proteo_pca_png",
    "dl_proteo_cov_csv", "ts_proteo_feature_coverage", "ts_proteo_plex_pca"
  )) {
    expect_match(vz_txt, sym, fixed = TRUE)
  }
})

test_that("A-PM-06 ts_volcano_named_themes & ts_volcano_theme_get expose 5 valid themes with safe fallback", {
  themes <- ts_volcano_named_themes()
  expected_ids <- c("curtain_default", "nature_clean", "dark_slate", "high_contrast_cb", "pastel_minimal")
  expect_identical(names(themes), expected_ids)

  req_fields <- c("up_col", "down_col", "ns_col", "highlight_col", "bg_col",
                  "plot_theme", "base_size", "point_size", "alpha")
  for (tid in expected_ids) {
    th <- ts_volcano_theme_get(tid)
    expect_true(all(req_fields %in% names(th)))
    expect_identical(th$id, tid)
    for (ck in c("up_col", "down_col", "ns_col", "highlight_col", "bg_col")) {
      expect_match(th[[ck]], "^#[0-9A-Fa-f]{6}$")
    }
    expect_true(th$plot_theme %in% c("minimal", "classic", "bw", "light", "void"))
    expect_gt(th$base_size, 0)
    expect_gt(th$point_size, 0)
    expect_gt(th$alpha, 0)
    expect_lte(th$alpha, 1)
  }

  # Case-insensitive lookup + graceful fallback on invalid/NULL/NA + custom list override
  expect_identical(ts_volcano_theme_get("  DARK_SLATE  ")$id, "dark_slate")
  expect_identical(ts_volcano_theme_get(NULL)$id, "curtain_default")
  expect_identical(ts_volcano_theme_get(NA_character_)$id, "curtain_default")
  expect_identical(ts_volcano_theme_get("unknown_theme_xyz")$id, "curtain_default")
  th_custom <- ts_volcano_theme_get(list(id = "nature_clean", up_col = "#1234ab", base_size = 99, alpha = 0.01))
  expect_identical(th_custom$id, "nature_clean")
  expect_identical(th_custom$up_col, "#1234AB")
  expect_equal(th_custom$base_size, 30)
  expect_equal(th_custom$alpha, 0.05)
})

test_that("A-PM-06 ts_volcano_session_serialize, save_json & load_json roundtrip cleanly with security & clamping", {
  de_df <- data.frame(
    gene = c("TP53", "EGFR", "MAPK1", "AKT1", "GAPDH"),
    log2FoldChange = c(2.4, -1.9, 1.3, 0.2, -0.1),
    padj = c(1e-6, 0.002, 0.01, 0.4, 0.9),
    stringsAsFactors = FALSE
  )

  sess <- ts_volcano_session_serialize(
    contrast_name   = "Treat_vs_Ctrl",
    lfc_thresh      = 1.25,
    padj_thresh     = 0.01,
    theme_id        = "high_contrast_cb",
    highlight_genes = c("TP53", "EGFR", "TP53"),
    search_groups   = list(Kinases = c("MAPK1", "AKT1"), Singleton = "TP53"),
    selected_gene   = "TP53",
    plot_title      = "Curtain Proteomics Volcano",
    interactive     = TRUE,
    de_df           = de_df
  )
  expect_identical(sess$schema, "biomentat-curtain-volcano/v1")
  expect_identical(sess$contrast_name, "Treat_vs_Ctrl")
  expect_equal(sess$thresholds$lfc, 1.25)
  expect_equal(sess$thresholds$padj, 0.01)
  expect_identical(sess$theme$id, "high_contrast_cb")
  expect_identical(sess$highlights$genes, c("TP53", "EGFR"))
  expect_identical(sess$highlights$search_groups$Kinases, c("MAPK1", "AKT1"))
  expect_identical(sess$highlights$search_groups$Singleton, "TP53")
  expect_identical(sess$highlights$selected_gene, "TP53")
  expect_identical(sess$plot_title, "Curtain Proteomics Volcano")
  expect_true(sess$interactive)
  expect_equal(sess$summary_counts$n_total, 5L)
  expect_equal(sess$summary_counts$n_up, 2L)
  expect_equal(sess$summary_counts$n_down, 1L)
  expect_equal(sess$summary_counts$n_ns, 2L)
  expect_equal(sess$summary_counts$n_highlighted, 2L)

  # Clamping on serialize + null de_df honest zeros
  sess_clamped <- ts_volcano_session_serialize(
    contrast_name = "C1", lfc_thresh = 999, padj_thresh = 0, de_df = NULL
  )
  expect_equal(sess_clamped$thresholds$lfc, 20)
  expect_equal(sess_clamped$thresholds$padj, 1e-12)
  expect_equal(sess_clamped$summary_counts$n_total, 0L)

  root_dir <- tempfile("volcano_sess_root_")
  on.exit(unlink(root_dir, recursive = TRUE, force = TRUE), add = TRUE)
  dir.create(root_dir, recursive = TRUE)
  json_path <- file.path(root_dir, "nested", "volcano_session.json")

  saved <- ts_volcano_session_save_json(sess, json_path, allowed_roots = root_dir)
  expect_true(file.exists(saved$path))
  expect_gt(saved$bytes, 0L)
  if (requireNamespace("digest", quietly = TRUE)) {
    expect_identical(
      saved$sha256,
      unname(digest::digest(file = saved$path, algo = "sha256", serialize = FALSE))
    )
  }

  loaded <- ts_volcano_session_load_json(saved$path, allowed_roots = root_dir)
  expect_identical(loaded$schema, "biomentat-curtain-volcano/v1")
  expect_identical(loaded$contrast_name, "Treat_vs_Ctrl")
  expect_equal(loaded$thresholds$lfc, 1.25)
  expect_equal(loaded$thresholds$padj, 0.01)
  expect_identical(loaded$theme$id, "high_contrast_cb")
  expect_identical(loaded$highlights$genes, c("TP53", "EGFR"))
  expect_identical(loaded$highlights$search_groups$Kinases, c("MAPK1", "AKT1"))
  expect_identical(loaded$highlights$search_groups$Singleton, "TP53")
  expect_identical(loaded$highlights$selected_gene, "TP53")
  expect_true(loaded$interactive)

  # Single-gene highlight & empty highlights roundtrip
  sess_1g <- ts_volcano_session_serialize("C1", highlight_genes = "TP53")
  p_1g <- file.path(root_dir, "one_gene.json")
  ts_volcano_session_save_json(sess_1g, p_1g, allowed_roots = root_dir)
  loaded_1g <- ts_volcano_session_load_json(p_1g, allowed_roots = root_dir)
  expect_identical(loaded_1g$highlights$genes, "TP53")

  # Security: path traversal '..' and allowed_roots confinement (save & load & helper)
  expect_error(.volcano_confine_file("", allowed_roots = root_dir), class = "volcano_session_error")
  expect_error(.volcano_confine_file(file.path(root_dir, "..", "x.json"), allowed_roots = root_dir), class = "volcano_session_error")
  expect_error(
    ts_volcano_session_save_json(sess, file.path(root_dir, "..", "escape.json"), allowed_roots = root_dir),
    class = "volcano_session_error"
  )
  expect_error(
    ts_volcano_session_save_json(sess, paste0(root_dir, "_evil.json"), allowed_roots = root_dir),
    class = "volcano_session_error"
  )
  expect_error(
    ts_volcano_session_load_json(file.path(root_dir, "..", "escape.json"), allowed_roots = root_dir),
    class = "volcano_session_error"
  )
  expect_error(
    ts_volcano_session_load_json(paste0(root_dir, "_evil.json"), allowed_roots = root_dir),
    class = "volcano_session_error"
  )

  # Oversize rejection
  expect_error(
    ts_volcano_session_load_json(saved$path, max_bytes = 20L, allowed_roots = root_dir),
    class = "volcano_session_error"
  )

  # Bad schema rejection
  bad_schema_path <- file.path(root_dir, "bad_schema.json")
  writeLines('{"schema":"wrong-schema/v9","thresholds":{"lfc":1,"padj":0.05}}', bad_schema_path)
  expect_error(
    ts_volcano_session_load_json(bad_schema_path, allowed_roots = root_dir),
    class = "volcano_session_error"
  )

  # Missing file & malformed JSON rejection
  expect_error(
    ts_volcano_session_load_json(file.path(root_dir, "missing.json"), allowed_roots = root_dir),
    class = "volcano_session_error"
  )
  bad_json_path <- file.path(root_dir, "corrupt.json")
  writeLines("{not valid json", bad_json_path)
  expect_error(
    ts_volcano_session_load_json(bad_json_path, allowed_roots = root_dir),
    class = "volcano_session_error"
  )

  # Threshold clamping & color validation on load from out-of-range JSON
  oob_path <- file.path(root_dir, "oob.json")
  writeLines(
    '{"schema":"biomentat-curtain-volcano/v1","thresholds":{"lfc":-4,"padj":3.5},"theme":{"id":"dark_slate","up_col":"not_hex"}}',
    oob_path
  )
  loaded_oob <- ts_volcano_session_load_json(oob_path, allowed_roots = root_dir)
  expect_equal(loaded_oob$thresholds$lfc, 0)
  expect_equal(loaded_oob$thresholds$padj, 1.0)
  expect_identical(loaded_oob$theme$id, "dark_slate")
  expect_identical(loaded_oob$theme$up_col, ts_volcano_theme_get("dark_slate")$up_col)

  oob_hi_path <- file.path(root_dir, "oob_hi.json")
  writeLines(
    '{"schema":"biomentat-curtain-volcano/v1","thresholds":{"lfc":99,"padj":1e-30}}',
    oob_hi_path
  )
  loaded_hi <- ts_volcano_session_load_json(oob_hi_path, allowed_roots = root_dir)
  expect_equal(loaded_hi$thresholds$lfc, 20)
  expect_equal(loaded_hi$thresholds$padj, 1e-12)
})

test_that("A-PM-06 ts_volcano_session_apply produces honest apply/skip plans for full, partial, and empty matches", {
  sess <- ts_volcano_session_serialize(
    contrast_name   = "Treat_vs_Ctrl",
    lfc_thresh      = 1.5,
    padj_thresh     = 0.01,
    theme_id        = "nature_clean",
    highlight_genes = c("TP53", "EGFR", "MISSING_1"),
    search_groups   = list(G1 = c("TP53", "MISSING_2"), G2 = c("MISSING_3")),
    selected_gene   = "EGFR",
    plot_title      = "Nature Volcano",
    interactive     = FALSE
  )

  # Partial gene match + contrast present
  plan_partial <- ts_volcano_session_apply(
    sess,
    available_genes     = c("TP53", "EGFR", "GAPDH"),
    available_contrasts = c("Treat_vs_Ctrl", "Alt_vs_Ctrl")
  )
  expect_true(all(c("lfc_thresh", "padj_thresh", "theme_id", "theme",
                    "contrast_name", "highlight_genes", "selected_gene",
                    "search_groups", "plot_title") %in% plan_partial$applied))
  expect_identical(plan_partial$highlight_genes_matched, c("TP53", "EGFR"))
  expect_identical(plan_partial$highlight_genes_missing, "MISSING_1")
  expect_identical(plan_partial$values$highlight_genes, c("TP53", "EGFR"))
  expect_identical(plan_partial$values$contrast_name, "Treat_vs_Ctrl")
  expect_identical(plan_partial$values$selected_gene, "EGFR")
  expect_identical(plan_partial$values$theme_id, "nature_clean")
  expect_identical(plan_partial$values$search_groups$G1, "TP53")
  expect_false("G2" %in% names(plan_partial$values$search_groups))
  expect_gt(length(plan_partial$skipped), 0L)

  # Full match (no missing genes/contrasts)
  sess_full <- ts_volcano_session_serialize(
    contrast_name   = "Treat_vs_Ctrl",
    lfc_thresh      = 1.0,
    padj_thresh     = 0.05,
    theme_id        = "pastel_minimal",
    highlight_genes = c("TP53", "EGFR"),
    selected_gene   = "TP53"
  )
  plan_full <- ts_volcano_session_apply(
    sess_full,
    available_genes     = c("TP53", "EGFR", "GAPDH"),
    available_contrasts = c("Treat_vs_Ctrl")
  )
  expect_equal(length(plan_full$skipped), 0L)
  expect_identical(plan_full$highlight_genes_matched, c("TP53", "EGFR"))
  expect_equal(length(plan_full$highlight_genes_missing), 0L)

  # Disjoint genes & contrast absent
  plan_none <- ts_volcano_session_apply(
    sess,
    available_genes     = c("ACTB"),
    available_contrasts = c("Other_Contrast")
  )
  expect_equal(length(plan_none$highlight_genes_matched), 0L)
  expect_identical(plan_none$highlight_genes_missing, c("TP53", "EGFR", "MISSING_1"))
  expect_false("contrast_name" %in% plan_none$applied)
  expect_false("selected_gene" %in% plan_none$applied)
  expect_false("highlight_genes" %in% plan_none$applied)
  expect_true(any(grepl("contrast_name", plan_none$skipped, fixed = TRUE)))
  expect_true(any(grepl("highlight_genes", plan_none$skipped, fixed = TRUE)))
  expect_true(any(grepl("selected_gene", plan_none$skipped, fixed = TRUE)))

  # Invalid session object throws volcano_session_error
  expect_error(
    ts_volcano_session_apply(list(schema = "bad/v0")),
    class = "volcano_session_error"
  )
})
