# =============================================================================
# test-sc-trajectory-glmm-h21.R — H-21 multi-subject GLMM-spline trajectory DE
# =============================================================================

source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/error_log.R")
source_project_file("tools/pkg_skeleton/R/state.R")
source_project_file("tools/pkg_skeleton/R/palettes.R")
source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/export.R")
source_project_file("tools/pkg_skeleton/R/drive_allowlist.R")
source_project_file("tools/pkg_skeleton/R/drive_watcher.R")
source_project_file("tools/pkg_skeleton/R/sc_trajectory.R")
source_project_file("modules/sc/mod_sc_trajectory.R")

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(Seurat)
  library(ggplot2)
})

.make_h21_seurat <- function() {
  set.seed(42L)
  n_subj <- 3L
  n_per <- 40L
  n_cells <- n_subj * n_per
  donors <- rep(paste0("D", seq_len(n_subj)), each = n_per)
  pt <- rep(seq(0, 1, length.out = n_per), times = n_subj)
  donor_eff <- c(D1 = -0.8, D2 = 0.0, D3 = 0.8)[donors]

  genes <- c(
    "G-UP1", "G-UP2",
    "G-DN1", "G-DN2",
    "G-TR1", "G-TR2",
    "G-SUBJ1", "G-SUBJ2",
    paste0("G-NS", 1:4)
  )
  mat <- matrix(0, nrow = length(genes), ncol = n_cells,
                dimnames = list(genes, paste0("C", seq_len(n_cells))))

  # Strong Up genes
  mat["G-UP1", ] <- pmax(0, 0.5 + 3.0 * pt + donor_eff * 0.4 + rnorm(n_cells, 0, 0.2))
  mat["G-UP2", ] <- pmax(0, 0.4 + 2.5 * pt + donor_eff * 0.3 + rnorm(n_cells, 0, 0.25))
  # Strong Down genes
  mat["G-DN1", ] <- pmax(0, 3.5 - 3.0 * pt + donor_eff * 0.4 + rnorm(n_cells, 0, 0.2))
  mat["G-DN2", ] <- pmax(0, 3.0 - 2.4 * pt + donor_eff * 0.3 + rnorm(n_cells, 0, 0.25))
  # Strong Transient (hump-shaped peak at 0.5)
  mat["G-TR1", ] <- pmax(0, 0.5 + 3.2 * exp(-((pt - 0.5)^2) / 0.04) + donor_eff * 0.3 + rnorm(n_cells, 0, 0.2))
  mat["G-TR2", ] <- pmax(0, 0.6 + 2.8 * sin(pi * pt) + donor_eff * 0.25 + rnorm(n_cells, 0, 0.25))
  # Pure subject shift (no pseudotime effect)
  mat["G-SUBJ1", ] <- pmax(0, 2.0 + donor_eff * 1.2 + rnorm(n_cells, 0, 0.2))
  mat["G-SUBJ2", ] <- pmax(0, 2.2 - donor_eff * 1.0 + rnorm(n_cells, 0, 0.2))
  # Noise genes
  for (g in paste0("G-NS", 1:4)) {
    mat[g, ] <- pmax(0, 1.5 + rnorm(n_cells, 0, 0.3))
  }

  counts <- round(expm1(mat) * 5)
  meta <- data.frame(
    pseudotime = pt,
    donor = donors,
    row.names = colnames(counts),
    stringsAsFactors = FALSE
  )
  obj <- Seurat::CreateSeuratObject(counts = counts, meta.data = meta)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  SeuratObject::LayerData(obj, layer = "data") <- mat
  obj
}

test_that("H-21: sc_run_traj_glmm_test detects Up/Down/Transient and ignores subject shift", {
  obj <- .make_h21_seurat()
  res <- sc_run_traj_glmm_test(
    obj,
    traj_var = "pseudotime",
    subject_var = NULL, # auto-detect donor
    max_genes = 50L,
    n_knots = 3L,
    min_pct = 0.1,
    fdr_thresh = 0.05,
    use_sclane = FALSE
  )

  expect_type(res, "list")
  expect_identical(res$subject_var, "donor")
  expect_identical(res$n_subjects, 3L)
  expect_identical(res$n_cells, 120L)
  expect_true(nrow(res$table) == 12L)
  expect_true(nrow(res$curves) > 0L)
  expect_match(res$engine, "GLMM-Spline|Spline-LM")

  cls <- stats::setNames(res$table$dynamic_class, res$table$gene_ID)
  expect_identical(unname(cls["G-UP1"]), "Up")
  expect_identical(unname(cls["G-UP2"]), "Up")
  expect_identical(unname(cls["G-DN1"]), "Down")
  expect_identical(unname(cls["G-DN2"]), "Down")
  expect_identical(unname(cls["G-TR1"]), "Transient")
  expect_identical(unname(cls["G-TR2"]), "Transient")
  expect_identical(unname(cls["G-SUBJ1"]), "NS")
  expect_identical(unname(cls["G-SUBJ2"]), "NS")
})

test_that("H-21: sc_run_traj_glmm_test validates inputs and raises sc_trajectory_error", {
  obj <- .make_h21_seurat()
  expect_error(
    sc_run_traj_glmm_test(obj, traj_var = "nonexistent"),
    class = "sc_trajectory_error"
  )
  obj$single_donor <- "only_one"
  expect_error(
    sc_run_traj_glmm_test(obj, traj_var = "pseudotime", subject_var = "single_donor"),
    class = "sc_trajectory_error"
  )
  expect_error(
    sc_run_traj_glmm_test(NULL),
    class = "sc_trajectory_error"
  )
})

test_that("H-21: plotting helpers return ggplot objects for data and empty states", {
  obj <- .make_h21_seurat()
  res <- sc_run_traj_glmm_test(obj, traj_var = "pseudotime", subject_var = "donor", use_sclane = FALSE)

  p_sum <- sc_plot_traj_glmm_summary(res)
  p_dyn <- sc_plot_traj_glmm_dynamics(res, top_n = 4L)
  expect_s3_class(p_sum, "ggplot")
  expect_s3_class(p_dyn, "ggplot")

  expect_s3_class(sc_plot_traj_glmm_summary(NULL), "ggplot")
  expect_s3_class(sc_plot_traj_glmm_dynamics(NULL), "ggplot")
})

test_that("H-21: mod_sc_trajectory UI and server expose GLMM tab and populate shared_rv", {
  local_i18n <- list(t = function(x) x)
  old_i18n <- get0("i18n", envir = globalenv())
  assign("i18n", local_i18n, envir = globalenv())
  on.exit({
    if (is.null(old_i18n)) rm(list = "i18n", envir = globalenv())
    else assign("i18n", old_i18n, envir = globalenv())
  }, add = TRUE)

  ui_html <- paste(as.character(mod_sc_trajectory_output_ui("trajectory")), collapse = " ")
  for (id in c("trajectory-traj_glmm_var_ui", "trajectory-traj_glmm_subject_ui",
               "trajectory-run_traj_glmm", "trajectory-traj_glmm_summary_plot",
               "trajectory-traj_glmm_dynamics_plot", "trajectory-traj_glmm_table",
               "trajectory-dl_traj_glmm_csv")) {
    expect_match(ui_html, id, fixed = TRUE)
  }

  obj <- .make_h21_seurat()
  gd <- shiny::reactiveValues(sc_obj = obj, i18n = NULL, language = "fr")
  sr <- shiny::reactiveValues(
    traj_reduction = "pca",
    traj_method = NULL,
    traj_genes = character(0),
    active_tab = NULL
  )

  testServer(mod_sc_trajectory_server,
             args = list(id = "trajectory", global_data = gd, shared_rv = sr), {
    session$setInputs(
      traj_glmm_var = "pseudotime",
      traj_glmm_subject = "donor",
      traj_glmm_max_genes = 50L,
      traj_glmm_knots = 3L,
      run_traj_glmm = 1L
    )
    session$flushReact()
    res <- sr$traj_glmm_result
    expect_type(res, "list")
    expect_identical(res$subject_var, "donor")
    expect_true(res$n_sig >= 6L)
  })
})
