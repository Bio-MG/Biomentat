# =============================================================================
# test-generic-omics-t9.R — Tests for T9 / F-16 Generic Omics UPSTREAM Pipeline
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/error_state.R")
source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/bulk_import_engine.R")
source_project_file("tools/pkg_skeleton/R/bulk_mnar_de.R")
source_project_file("tools/pkg_skeleton/R/session_checkpoint.R")
source_project_file("tools/pkg_skeleton/R/biomentat_handoff.R")
source_project_file("tools/pkg_skeleton/R/dataset_directory.R")
source_project_file("tools/pkg_skeleton/R/generic_omics_t9.R")

.make_generic_bundle <- function(root_dir, modality = "proteomics",
                                 profile = "biomentat-proteomics-v1",
                                 log_scale = TRUE, value_scale = NULL,
                                 with_ptm = FALSE, with_na = TRUE) {
  bdir <- file.path(root_dir, paste0("bundle_", modality))
  sub_name <- if (identical(modality, "generic")) "generic_omics" else modality
  sdir <- file.path(bdir, sub_name)
  dir.create(sdir, recursive = TRUE, showWarnings = FALSE)

  man <- list(
    dataset_id = paste0("demo_", modality),
    artifact_profile = profile,
    log_scale = log_scale,
    biomentat_exchange = list(
      schema_version = "biomentat-exchange/v1",
      data_type = "generic_omics",
      modality = modality,
      na_preserved = TRUE
    )
  )
  if (!is.null(value_scale)) man$value_scale <- value_scale
  jsonlite::write_json(man, file.path(bdir, "manifest.json"), auto_unbox = TRUE)

  if (identical(modality, "lipidomics")) {
    fids <- c("PC(34:1)", "PC(36:2)", "PE(38:4)", "TG(52:3)", "SM(d18:1/16:0)")
  } else if (identical(modality, "metabolomics")) {
    fids <- c("MET_001", "MET_002", "MET_003", "MET_004", "MET_005")
  } else {
    fids <- c("P04637", "P38398", "P00533", "P42224", "Q9Y6K9")
  }

  m <- matrix(
    c(
      20.1, 20.4, 20.2, 22.5, 22.8, 22.6,
      18.0, 18.2, 18.1, 16.0, 16.2, 16.1,
      15.5, 15.4, 15.6, 15.5, 15.6, 15.4,
      19.2, 19.0, 19.1, 21.0, 21.2, 21.1,
      17.4, 17.5, 17.3, 17.2, 17.1, 17.4
    ),
    nrow = 5L, ncol = 6L, byrow = TRUE
  )
  if (with_na) {
    m[1L, 1L] <- NA_real_
    m[2L, 1:3] <- NA_real_
  }
  if (!log_scale && identical(value_scale, "beta_value")) {
    m <- (m - 14) / 10
  }
  int_df <- cbind(data.frame(feature_id = fids, stringsAsFactors = FALSE), as.data.frame(m))
  colnames(int_df) <- c("feature_id", "C1", "C2", "C3", "T1", "T2", "T3")
  utils::write.table(int_df, file.path(sdir, "intensities.tsv"),
                     sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

  feat_df <- data.frame(
    feature_id = fids,
    gene_symbol = if (modality %in% c("proteomics", "generic")) c("TP53", "BRCA1", "EGFR", "STAT1", "IKBKG") else rep("", 5L),
    uniprot_id = if (identical(modality, "proteomics")) fids else rep("", 5L),
    stringsAsFactors = FALSE
  )
  utils::write.table(feat_df, file.path(sdir, "features.tsv"),
                     sep = "\t", row.names = FALSE, quote = FALSE)

  samp_df <- data.frame(
    sample_id = c("C1", "C2", "C3", "T1", "T2", "T3"),
    condition = c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"),
    stringsAsFactors = FALSE
  )
  utils::write.table(samp_df, file.path(sdir, "samples.tsv"),
                     sep = "\t", row.names = FALSE, quote = FALSE)

  if (with_ptm) {
    ptm_df <- data.frame(
      site_id = c("P04637_S15", "P38398_S1423"),
      uniprot_id = c("P04637", "P38398"),
      gene_symbol = c("TP53", "BRCA1"),
      C1 = c(19.0, 17.5), C2 = c(19.2, 17.7), C3 = c(19.1, 17.6),
      T1 = c(23.0, 15.0), T2 = c(23.1, 15.1), T3 = c(22.9, 15.2),
      stringsAsFactors = FALSE
    )
    utils::write.table(ptm_df, file.path(sdir, "ptm_sites.tsv"),
                       sep = "\t", row.names = FALSE, quote = FALSE)
    denom_df <- int_df[1:2, , drop = FALSE]
    utils::write.table(denom_df, file.path(sdir, "protein_denominator.tsv"),
                       sep = "\t", row.names = FALSE, quote = FALSE)
  }
  bdir
}

test_that("All 4 UPSTREAM generic_omics profiles pass validation, scan, and bundle read", {
  tmp <- tempfile("genomics_t9_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  b_prot <- .make_generic_bundle(tmp, "proteomics", "biomentat-proteomics-v1", with_ptm = TRUE, with_na = TRUE)
  b_lip  <- .make_generic_bundle(tmp, "lipidomics", "biomentat-lipidomics-v1", with_na = FALSE)
  b_met  <- .make_generic_bundle(tmp, "metabolomics", "biomentat-metabolomics-v1", with_na = TRUE)
  b_gen  <- .make_generic_bundle(tmp, "generic", "biomentat-generic-omics-v1", log_scale = FALSE, value_scale = "beta_value", with_na = FALSE)

  for (b in c(b_prot, b_lip, b_met, b_gen)) {
    expect_true(ts_is_generic_omics_drop(b))
    val <- ts_validate_generic_omics_drop(b)
    expect_true(val$valid, info = paste("Validation failed for", b))
    obj <- ts_read_generic_omics_bundle(b)
    expect_identical(obj$data_type, "generic_omics")
    expect_false(obj$is_count_matrix)
    expect_true(is.matrix(obj$counts))
    expect_true(is.data.frame(obj$feature_meta))
    expect_identical(rownames(obj$metadata), colnames(obj$counts))
  }

  prot_obj <- ts_read_generic_omics_bundle(b_prot)
  expect_true(anyNA(prot_obj$counts))
  expect_false(is.null(prot_obj$ptm_data))
  expect_equal(nrow(prot_obj$ptm_data$sites), 2L)

  scan <- ts_dataset_dir_scan(datasets_dir = tmp, validate = TRUE)
  expect_equal(length(scan), 4L)
  expect_true(all(vapply(scan, function(x) identical(x$status, "valid"), logical(1L))))
})

test_that("ts_prepare_generic_viz_matrix preserves NAs in filtered and makes vst_mat finite", {
  mat <- matrix(c(
    20.1, NA, 20.3, 22.0, 22.1, 22.2,
    NA, NA, NA, 18.0, 18.2, 18.1,
    10.0, NA, NA, NA, NA, NA
  ), nrow = 3L, ncol = 6L, byrow = TRUE)
  rownames(mat) <- c("F1", "F2", "F3")
  colnames(mat) <- paste0("S", 1:6)

  prep <- ts_prepare_generic_viz_matrix(mat, min_present_frac = 0.5)
  expect_equal(nrow(prep$filtered), 2L)
  expect_true(anyNA(prep$filtered))
  expect_false(anyNA(prep$vst_mat))
  expect_true(all(is.finite(prep$vst_mat)))
  expect_identical(dim(prep$filtered), dim(prep$vst_mat))
})

test_that("F-16 lipid parser & chain-length x double-bond heatmap work", {
  ids <- c("PC(34:1)", "PC(36:2)", "TG 52:3", "PE O-36:4", "PI(18:0_20:4)")
  parsed <- ts_parse_lipid_species(ids)
  expect_equal(parsed$lipid_class, c("PC", "PC", "TG", "PE", "PI"))
  expect_equal(parsed$total_carbons, c(34L, 36L, 52L, 36L, 38L))
  expect_equal(parsed$total_double_bonds, c(1L, 2L, 3L, 4L, 4L))

  de_df <- data.frame(
    gene = ids,
    log2FoldChange = c(1.5, -1.2, 2.1, 0.8, -0.9),
    padj = c(0.001, 0.02, 0.005, 0.2, 0.04),
    stringsAsFactors = FALSE
  )
  p <- ts_plot_lipid_chain_heatmap(de_df)
  expect_s3_class(p, "ggplot")
})

test_that("PTM-to-protein normalization and MNAR missingness plot work", {
  ptm_mat <- matrix(c(20, 21, 22, 23, 18, 19, 20, 21), nrow = 2L, ncol = 4L, byrow = TRUE,
                    dimnames = list(c("P1_S1", "P2_S2"), c("S1", "S2", "S3", "S4")))
  prot_mat <- matrix(c(18, 18.5, 19, 19.5), nrow = 1L, ncol = 4L,
                     dimnames = list("P04637", c("S1", "S2", "S3", "S4")))
  ptm_meta <- data.frame(uniprot_id = c("P04637", "MISSING_ID"), gene_symbol = c("TP53", "NONE"),
                         stringsAsFactors = FALSE)
  res <- ts_ptm_normalize_to_protein(ptm_mat, prot_mat, ptm_meta, log_scale = TRUE)
  expect_equal(res$n_sites_matched, 1L)
  expect_equal(res$n_sites_unmatched, 1L)
  expect_equal(as.numeric(res$matrix[1L, ]), c(2, 2.5, 3, 3.5))

  mat <- matrix(c(
    20, 21, 20.5, NA, NA, NA,
    18, NA, 18.2, 19, NA, 19.1,
    15, 15.1, 15.2, 15.3, 15.4, 15.5
  ), nrow = 3L, ncol = 6L, byrow = TRUE,
  dimnames = list(c("F1", "F2", "F3"), c("C1", "C2", "C3", "T1", "T2", "T3")))
  p <- ts_plot_mnar_missingness(mat, c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"))
  expect_s3_class(p, "ggplot")

  de_mnar <- run_bulk_mnar_de(mat, c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"))
  expect_true(is.list(de_mnar))
  expect_true(is.data.frame(de_mnar$table))
  expect_equal(nrow(de_mnar$table), 3L)
})

test_that("default DE engine selects generic_omics for lipidomics/metabolomics even with sparse NAs", {
  eng_path <- testthat::test_path("..", "..", "modules", "bulk_de", "mod_bulk_de_engine.R")
  lines <- readLines(eng_path, warn = FALSE, encoding = "UTF-8")
  start_idx <- grep("\\.default_de_engine <- function", lines)[1L]
  expect_false(is.na(start_idx))
  end_idx <- start_idx + which(grepl("^  \\}", lines[start_idx:length(lines)]))[1L] - 1L
  env <- new.env(parent = baseenv())
  env$`%||%` <- function(x, y) if (is.null(x)) y else x
  eval(parse(text = lines[start_idx:end_idx]), envir = env)

  eng <- c("deseq2", "edger", "limma", "dream", "mnar", "generic_omics")
  mat_na <- matrix(c(10, NA, 12, 13), nrow = 2L)

  expect_equal(
    env$.default_de_engine(eng, list(data_type = "generic_omics", omics_modality = "lipidomics", counts = mat_na)),
    "generic_omics"
  )
  expect_equal(
    env$.default_de_engine(eng, list(data_type = "generic_omics", omics_modality = "metabolomics", counts = mat_na)),
    "generic_omics"
  )
  expect_equal(
    env$.default_de_engine(eng, list(data_type = "generic_omics", omics_modality = "proteomics", counts = mat_na)),
    "mnar"
  )
  expect_equal(
    env$.default_de_engine(eng, list(data_type = "rnaseq", counts = matrix(1:4, nrow = 2L))),
    "deseq2"
  )
})

# =============================================================================
# M2 (F-19) — Proteomics QC: Missingness Heatmap + Imputation Diagnostic
# =============================================================================

test_that("F-19 ts_plot_missingness_heatmap handles 2-level groups, NULL groups, !=2 levels, zero-NA, and zero-variance slices", {
  skip_if_not_installed("ComplexHeatmap")

  mat <- matrix(c(
    20, 21, 20.5, NA, NA, NA,
    18, NA, 18.2, 19, NA, 19.1,
    15, 15.1, 15.2, 15.3, 15.4, 15.5,
    16, 16.1, 16.2, 16.3, 16.4, 16.5,
    17, NA, 17.2, 17.3, NA, 17.5
  ), nrow = 5L, ncol = 6L, byrow = TRUE,
  dimnames = list(paste0("P", 1:5), c("C1", "C2", "C3", "T1", "T2", "T3")))

  grps2 <- c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat")
  ht <- ts_plot_missingness_heatmap(mat, groups = grps2, draw = FALSE)
  expect_true(inherits(ht, "Heatmap") || inherits(ht, "HeatmapList"))

  # draw = TRUE on off-screen device (including 1-row / zero-variance slice safety)
  pdf_tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf_tmp)
  on.exit({
    try(grDevices::dev.off(), silent = TRUE)
    unlink(pdf_tmp)
  }, add = TRUE)
  expect_no_error(ts_plot_missingness_heatmap(mat, groups = grps2, draw = TRUE))

  # groups = NULL renders cleanly
  expect_no_error(ts_plot_missingness_heatmap(mat, groups = NULL, draw = FALSE))
  expect_no_error(ts_plot_missingness_heatmap(mat, groups = NULL, draw = TRUE))

  # != 2 levels skips regime classification gracefully
  expect_no_error(ts_plot_missingness_heatmap(mat, groups = rep("only_one", 6L), draw = FALSE))
  expect_no_error(ts_plot_missingness_heatmap(mat, groups = c("A", "A", "B", "B", "C", "C"), draw = FALSE))

  # Zero-NA matrix (zero variance across obs_mat) renders without clustering error
  mat_full <- matrix(seq_len(18L), nrow = 3L, ncol = 6L,
                     dimnames = list(paste0("G", 1:3), paste0("S", 1:6)))
  expect_no_error(ts_plot_missingness_heatmap(mat_full, groups = grps2, draw = TRUE))

  # Numeric data.frame coercion & NULL dimnames fallback + max_features cap
  df_no_names <- as.data.frame(mat)
  rownames(df_no_names) <- NULL
  colnames(df_no_names) <- NULL
  expect_no_error(ts_plot_missingness_heatmap(df_no_names, groups = NULL, max_features = 3L, draw = FALSE))

  # Validation errors (< 2 rows, < 2 cols, mismatched groups length)
  expect_error(
    ts_plot_missingness_heatmap(mat[1L, , drop = FALSE]),
    class = "generic_omics_error"
  )
  expect_error(
    ts_plot_missingness_heatmap(mat[, 1L, drop = FALSE]),
    class = "generic_omics_error"
  )
  expect_error(
    ts_plot_missingness_heatmap(mat, groups = c("ctrl", "treat")),
    class = "generic_omics_error"
  )
})

test_that("F-19 ts_plot_imputation_diagnostic handles methods, scale alignment, RNG preservation, and edge cases", {
  mat_raw <- matrix(c(
    20.1, 20.4, 20.2, NA, NA, NA,
    18.0, NA, 18.1, 16.0, 16.2, 16.1,
    15.5, 15.4, 15.6, 15.5, 15.6, 15.4,
    19.2, 19.0, 19.1, 21.0, NA, 21.1
  ), nrow = 4L, ncol = 6L, byrow = TRUE,
  dimnames = list(paste0("P", 1:4), c("C1", "C2", "C3", "T1", "T2", "T3")))
  grps2 <- c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat")

  # Seed preservation when mat_imputed = NULL
  set.seed(12345L)
  seed_before <- .Random.seed
  for (mth in c("auto", "perseus_mnar", "min_half", "median")) {
    p <- ts_plot_imputation_diagnostic(mat_raw, groups = grps2, method = mth)
    expect_s3_class(p, "ggplot")
    st <- attr(p, "imputation_stats")
    expect_true(is.list(st))
    expect_identical(as.integer(st$n_missing), 5L)
    expect_identical(as.integer(st$n_total), 24L)
    expect_true(is.finite(st$obs_mean) && is.finite(st$imp_mean))
    expect_false(isTRUE(st$scale_aligned))
    expect_match(p$labels$subtitle, "Missing:", fixed = TRUE)
  }
  expect_identical(.Random.seed, seed_before)

  # Scale alignment: linear filtered_counts (max > 100) vs log2(x + 1) vst_mat (max <= 50)
  mat_lin <- 2^mat_raw - 1
  prep <- ts_prepare_generic_viz_matrix(mat_lin, min_present_frac = 0.0)
  p_align <- ts_plot_imputation_diagnostic(prep$filtered, mat_imputed = prep$vst_mat, log_align = TRUE)
  expect_s3_class(p_align, "ggplot")
  expect_true(isTRUE(attr(p_align, "imputation_stats")$scale_aligned))

  p_noalign <- ts_plot_imputation_diagnostic(prep$filtered, mat_imputed = prep$vst_mat, log_align = FALSE)
  expect_false(isTRUE(attr(p_noalign, "imputation_stats")$scale_aligned))

  # Zero-NA edge case
  mat_full <- prep$vst_mat
  p_zero <- ts_plot_imputation_diagnostic(mat_full)
  expect_s3_class(p_zero, "ggplot")
  expect_identical(as.integer(attr(p_zero, "imputation_stats")$n_missing), 0L)

  # Validation errors (bad dims, < 2 finite values, mismatched mat_imputed, non-finite mat_imputed)
  expect_error(
    ts_plot_imputation_diagnostic(mat_raw[, 1L, drop = FALSE]),
    class = "generic_omics_error"
  )
  expect_error(
    ts_plot_imputation_diagnostic(matrix(c(1, NA, NA, NA), nrow = 2L)),
    class = "generic_omics_error"
  )
  expect_error(
    ts_plot_imputation_diagnostic(mat_raw, mat_imputed = matrix(1, nrow = 2L, ncol = 2L)),
    class = "generic_omics_error"
  )
  bad_imp <- prep$vst_mat
  bad_imp[1L, 1L] <- NA_real_
  expect_error(
    ts_plot_imputation_diagnostic(prep$filtered, mat_imputed = bad_imp),
    class = "generic_omics_error"
  )
})

test_that("F-19 mod_bulk_de_viz renders proteomics QC cards BEFORE DE results exist", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("ComplexHeatmap")

  viz_env <- new.env(parent = globalenv())
  viz_env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  sys.source(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_viz.R"), envir = viz_env)

  mat_raw <- matrix(c(
    20.1, 20.4, 20.2, NA, NA, NA,
    18.0, NA, 18.1, 16.0, 16.2, 16.1,
    15.5, 15.4, 15.6, 15.5, 15.6, 15.4,
    19.2, 19.0, 19.1, 21.0, NA, 21.1
  ), nrow = 4L, ncol = 6L, byrow = TRUE,
  dimnames = list(paste0("P", 1:4), c("C1", "C2", "C3", "T1", "T2", "T3")))
  prep <- ts_prepare_generic_viz_matrix(mat_raw, min_present_frac = 0.0)

  meta <- data.frame(
    sample_id = colnames(mat_raw),
    condition = c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"),
    row.names = colnames(mat_raw),
    stringsAsFactors = FALSE
  )

  gd <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(
      data_type = "generic_omics",
      modality = "proteomics",
      counts = mat_raw,
      metadata = meta
    )
  )
  srv <- shiny::reactiveValues(
    filtered_counts = prep$filtered,
    vst_mat = prep$vst_mat,
    contrasts = list(),
    active_contrast = NULL,
    active_condition_col = "condition"
  )

  wrapper <- function(id, global_data, shared_rv) {
    shiny::moduleServer(id, function(input, output, session) {
      viz_env$.de_viz_server(input, output, session, session$ns, global_data, shared_rv)
    })
  }

  shiny::testServer(wrapper, args = list(global_data = gd, shared_rv = srv), {
    ui_out <- output$generic_omics_viz_ui
    ui_txt <- as.character(ui_out$html)
    expect_match(ui_txt, "proteo_missingness_heatmap", fixed = TRUE)
    expect_match(ui_txt, "proteo_imputation_diag", fixed = TRUE)
    expect_match(ui_txt, "mnar_missingness_plot", fixed = TRUE)
    # lipid_chain_heatmap reste gate sur DE
    expect_false(grepl("lipid_chain_heatmap", ui_txt, fixed = TRUE))
  })

  # Avec metadata mono-niveau (< 2 niveaux) : proteo_missingness_heatmap et
  # proteo_imputation_diag restent rendus sans crash (grp_opt = NULL)
  gd_mono <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(
      data_type = "generic_omics",
      modality = "proteomics",
      counts = mat_raw,
      metadata = data.frame(
        sample_id = colnames(mat_raw),
        condition = rep("only_ctrl", ncol(mat_raw)),
        row.names = colnames(mat_raw),
        stringsAsFactors = FALSE
      )
    )
  )
  shiny::testServer(wrapper, args = list(global_data = gd_mono, shared_rv = srv), {
    ui_mono <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_mono, "proteo_missingness_heatmap", fixed = TRUE)
    expect_match(ui_mono, "proteo_imputation_diag", fixed = TRUE)
  })
})
