# =============================================================================
# test-sc-qc-report.R — Tests for sc_qc_report.R (BK-82 + A-SC-16 Trailmaker)
# =============================================================================
# Covers ALL existing functions (`sc_qc_compute_sample_metrics`,
# `sc_qc_filter_by_donor`, `sc_qc_build_html_report`) and all new A-SC-16
# Trailmaker wizard functions (`ts_sc_qc_wizard_preview`,
# `ts_sc_qc_wizard_apply`, `ts_plot_sc_qc_wizard_funnel`,
# `ts_plot_sc_qc_pre_post`) plus `mod_sc_qc_server` reactive integration.
# =============================================================================

skip_if_not_installed("SeuratObject")
skip_if_not_installed("Seurat")
skip_if_not_installed("ggplot2")

source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/state.R")
source_project_file("tools/pkg_skeleton/R/datatable.R")
source_project_file("tools/pkg_skeleton/R/sc_qc_report.R")
source_project_file("modules/sc/mod_sc_qc.R")

suppressPackageStartupMessages({
  library(shiny)
  library(Matrix)
})

.make_qc_test_seurat <- function(n_cells = 40L, seed = 123L) {
  set.seed(seed)
  genes <- c("MT-CO1", "MT-ND1", "RPL10", "RPS3", paste0("G", seq_len(36L)))
  n_genes <- length(genes)
  mat <- matrix(0, nrow = n_genes, ncol = n_cells,
                dimnames = list(genes, paste0("C", seq_len(n_cells))))

  for (j in seq_len(n_cells)) {
    # Cells 1..5: very few genes (dropped at Step 1 min_features)
    if (j <= 5L) {
      mat[5:6, j] <- c(2, 3)
    } else if (j <= 10L) {
      # Cells 6..10: high mito % (dropped at Step 2 max_mito)
      mat[1:2, j] <- c(45, 35)
      mat[5:16, j] <- 2
    } else if (j <= 14L) {
      # Cells 11..14: good genes/mito, flagged as doublets or high ambient (dropped at Step 3)
      mat[1, j] <- 1
      mat[3, j] <- 3
      mat[5:22, j] <- 4
    } else {
      # Cells 15..40: clean passing cells
      mat[1, j] <- 1
      mat[3:4, j] <- 2
      mat[5:25, j] <- sample(2:8, 21L, replace = TRUE)
    }
  }

  sp <- methods::as(mat, "CsparseMatrix")
  obj <- SeuratObject::CreateSeuratObject(counts = sp)
  obj$orig.ident <- rep(c("DonorA", "DonorB"), length.out = n_cells)
  obj$is_doublet <- seq_len(n_cells) %in% c(11L, 12L)
  obj$ambient_frac <- ifelse(seq_len(n_cells) %in% c(13L, 14L), 0.45, 0.05)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj
}

# ── 1. Existing BK-82 functions in sc_qc_report.R ────────────────────────────

test_that("sc_qc_compute_sample_metrics summarizes per-sample and global QC metrics", {
  obj <- .make_qc_test_seurat()
  qc <- sc_qc_compute_sample_metrics(
    obj,
    sample_col = "orig.ident",
    doublets_col = "is_doublet",
    ambient_col = "ambient_frac",
    min_features = 5L,
    max_features = 100L,
    max_mito = 20
  )

  expect_identical(nrow(qc$per_sample), 2L)
  expect_identical(qc$global$n_cells, 40L)
  expect_equal(qc$global$doublet_rate_pct, 5)
  expect_true(is.finite(qc$global$ambient_median))
  expect_identical(length(qc$cell_pass), 40L)
  # Cells 1..5 fail min_features, 6..10 fail max_mito, 11..12 are doublets -> 28 pass
  expect_identical(qc$global$pass_qc_n, 28L)

  # Fallback when sample_col is missing
  qc_fb <- sc_qc_compute_sample_metrics(obj, sample_col = "missing_col", min_features = 5L, max_mito = 20)
  expect_identical(qc_fb$per_sample$sample, "sample_1")

  expect_error(sc_qc_compute_sample_metrics(list()), class = "sc_qc_error")
})

test_that("sc_qc_filter_by_donor filters cells and refuses empty output", {
  obj <- .make_qc_test_seurat()
  res <- sc_qc_filter_by_donor(
    obj,
    sample_col = "orig.ident",
    min_features = 5L,
    max_mito = 20,
    drop_doublets = TRUE,
    doublets_col = "is_doublet"
  )
  expect_identical(res$before_n, 40L)
  expect_identical(res$after_n, 28L)
  expect_identical(res$dropped_n, 12L)
  expect_identical(as.integer(ncol(res$object)), 28L)

  expect_error(
    sc_qc_filter_by_donor(obj, min_features = 99999L),
    class = "sc_qc_error"
  )
})

test_that("sc_qc_build_html_report renders complete offline HTML and rejects invalid input", {
  obj <- .make_qc_test_seurat()
  qc <- sc_qc_compute_sample_metrics(obj, min_features = 5L, max_mito = 20)
  html <- sc_qc_build_html_report(qc, title = "Custom QC Title")

  expect_true(grepl("Custom QC Title", html, fixed = TRUE))
  expect_true(grepl("ALL_SAMPLES", html, fixed = TRUE))
  expect_true(grepl("DonorA", html, fixed = TRUE))
  expect_true(grepl("DonorB", html, fixed = TRUE))

  expect_error(sc_qc_build_html_report(NULL), class = "sc_qc_error")
  expect_error(sc_qc_build_html_report(list()), class = "sc_qc_error")
})

# ── 2. New A-SC-16 Trailmaker QC Wizard pure-R engine ────────────────────────

test_that("ts_sc_qc_wizard_preview computes sequential 4-step funnel and pre/post stats", {
  obj <- .make_qc_test_seurat()
  wiz <- ts_sc_qc_wizard_preview(
    obj,
    sample_col = "orig.ident",
    min_features = 5L,
    max_features = 100L,
    min_counts = 10L,
    max_counts = Inf,
    max_mito = 20,
    max_ribo = 100,
    drop_doublets = TRUE,
    doublets_col = "is_doublet",
    max_ambient = 0.20,
    ambient_col = "ambient_frac"
  )

  expect_identical(wiz$before_n, 40L)
  expect_identical(wiz$after_n, 26L)
  expect_identical(wiz$dropped_n, 14L)

  # Funnel monotonicity and step drops: 40 -> 35 (-5) -> 30 (-5) -> 26 (-4) -> 26 (0)
  expect_identical(wiz$funnel$step_id,
                   c("raw", "step1_genes_umi", "step2_mito_ribo", "step3_doublets_ambient", "final_pass"))
  expect_identical(wiz$funnel$n_cells_remaining, c(40L, 35L, 30L, 26L, 26L))
  expect_identical(wiz$funnel$n_cells_dropped_step, c(0L, 5L, 5L, 4L, 0L))
  expect_equal(sum(wiz$funnel$n_cells_dropped_step), 14L)

  # Pre vs Post comparison table
  expect_identical(wiz$pre_post$metric,
                   c("Cells", "Median Genes", "Median UMIs", "Median % Mito", "Median % Ribo", "Samples"))
  expect_equal(wiz$pre_post$pre[1L], 40)
  expect_equal(wiz$pre_post$post[1L], 26)
  expect_equal(wiz$pre_post$delta[1L], -14)
  expect_equal(wiz$pre_post$pct_change[1L], -35)

  # Per-sample breakdown
  expect_identical(nrow(wiz$per_sample), 2L)
  expect_identical(sum(wiz$per_sample$pre_cells), 40L)
  expect_identical(sum(wiz$per_sample$post_cells), 26L)
})

test_that("ts_sc_qc_wizard_preview handles 0 passing cells and validates bounds cleanly", {
  obj <- .make_qc_test_seurat()

  wiz0 <- ts_sc_qc_wizard_preview(obj, min_features = 5000L, max_features = 8000L)
  expect_identical(wiz0$after_n, 0L)
  expect_identical(wiz0$dropped_n, 40L)
  expect_equal(wiz0$pre_post$post[1L], 0)
  expect_true(is.na(wiz0$pre_post$post[2L]))
  expect_equal(wiz0$pre_post$post[6L], 0)

  expect_error(ts_sc_qc_wizard_preview(NULL), class = "sc_qc_wizard_error")
  expect_error(ts_sc_qc_wizard_preview(obj, min_features = 500L, max_features = 100L),
               class = "sc_qc_wizard_error")
  expect_error(ts_sc_qc_wizard_preview(obj, min_counts = 1000L, max_counts = 500L),
               class = "sc_qc_wizard_error")
  expect_error(ts_sc_qc_wizard_preview(obj, max_mito = 120),
               class = "sc_qc_wizard_error")
  expect_error(ts_sc_qc_wizard_preview(obj, max_ribo = -5),
               class = "sc_qc_wizard_error")
  expect_error(ts_sc_qc_wizard_preview(obj, max_ambient = 1.5),
               class = "sc_qc_wizard_error")
  expect_error(ts_sc_qc_wizard_preview(obj, min_features = NA_real_),
               class = "sc_qc_wizard_error")
})

test_that("ts_sc_qc_wizard_apply subsets Seurat object and refuses empty selection", {
  obj <- .make_qc_test_seurat()
  wiz <- ts_sc_qc_wizard_preview(
    obj,
    min_features = 5L, max_features = 100L,
    max_mito = 20, drop_doublets = TRUE, doublets_col = "is_doublet",
    max_ambient = 0.20, ambient_col = "ambient_frac"
  )
  applied <- ts_sc_qc_wizard_apply(obj, wiz)
  expect_s4_class(applied$object, "Seurat")
  expect_identical(applied$before_n, 40L)
  expect_identical(applied$after_n, 26L)
  expect_identical(applied$dropped_n, 14L)
  expect_identical(as.integer(ncol(applied$object)), 26L)

  wiz_empty <- ts_sc_qc_wizard_preview(obj, min_features = 5000L, max_features = 8000L)
  expect_error(ts_sc_qc_wizard_apply(obj, wiz_empty), class = "sc_qc_wizard_error")

  wiz_bad <- wiz
  wiz_bad$cell_pass <- wiz$cell_pass[1:5]
  expect_error(ts_sc_qc_wizard_apply(obj, wiz_bad), class = "sc_qc_wizard_error")
})

test_that("ts_plot_sc_qc_wizard_funnel and ts_plot_sc_qc_pre_post build clean ggplot objects", {
  obj <- .make_qc_test_seurat()
  wiz <- ts_sc_qc_wizard_preview(
    obj,
    min_features = 5L, max_features = 100L,
    max_mito = 20, drop_doublets = TRUE, doublets_col = "is_doublet",
    max_ambient = 0.20, ambient_col = "ambient_frac"
  )

  p_fun <- ts_plot_sc_qc_wizard_funnel(wiz)
  expect_s3_class(p_fun, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_fun))

  for (m in c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb")) {
    p_dist <- ts_plot_sc_qc_pre_post(wiz, metric = m)
    expect_s3_class(p_dist, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p_dist))
  }

  # Zero post-filter cells should still render cleanly without errors
  wiz0 <- ts_sc_qc_wizard_preview(obj, min_features = 5000L, max_features = 8000L)
  p0 <- ts_plot_sc_qc_pre_post(wiz0, metric = "nFeature_RNA")
  expect_s3_class(p0, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p0))

  expect_error(ts_plot_sc_qc_wizard_funnel(NULL), class = "sc_qc_wizard_error")
  expect_error(ts_plot_sc_qc_pre_post(NULL), class = "sc_qc_wizard_error")
})

# ── 3. Module UI & Reactive Server Integration (mod_sc_qc) ───────────────────

test_that("mod_sc_qc_ui includes Trailmaker wizard tab and controls without span leak in wiz_dist_metric", {
  old_tr_plain <- get0(".tr_plain", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (is.null(old_tr_plain)) {
      if (exists(".tr_plain", envir = globalenv(), inherits = FALSE)) {
        rm(".tr_plain", envir = globalenv())
      }
    } else {
      assign(".tr_plain", old_tr_plain, envir = globalenv())
    }
  }, add = TRUE)

  mock_i18n <- list(t = function(x) x)
  assign(".tr_plain", function(k) k, envir = globalenv())
  ui_html <- as.character(mod_sc_qc_ui("qc", mock_i18n))
  expect_true(grepl("qc_wizard", ui_html, fixed = TRUE))
  expect_true(grepl("wiz_apply_filter", ui_html, fixed = TRUE))
  expect_true(grepl("dl_wiz_prepost_csv", ui_html, fixed = TRUE))
  expect_true(grepl("wiz_funnel_plot", ui_html, fixed = TRUE))
  expect_true(grepl("wiz_prepost_plot", ui_html, fixed = TRUE))

  # Regression test: span-wrapping i18n$t() must NOT leak <span class="i18n"> into <option> labels
  span_i18n <- list(t = function(x) sprintf('<span class="i18n">%s</span>', x))
  assign(".tr_plain", function(k) gsub("<[^>]+>", "", span_i18n$t(k)), envir = globalenv())
  span_ui <- as.character(mod_sc_qc_ui("qc", span_i18n))
  sel_match <- regmatches(
    span_ui,
    regexpr('<select[^>]*id="qc-wiz_dist_metric"[\\s\\S]*?</select>', span_ui, perl = TRUE)
  )
  expect_length(sel_match, 1L)
  expect_false(grepl("<span", sel_match, fixed = TRUE))
  expect_true(grepl("nFeature_RNA", sel_match, fixed = TRUE))
  expect_true(grepl("percent.mt", sel_match, fixed = TRUE))
})

test_that("mod_sc_qc_server wizard steps, live preview, apply, and CSV export work without epoch bump", {
  obj <- .make_qc_test_seurat()

  old_notif <- get0("showNotification", envir = globalenv())
  on.exit({
    if (!is.null(old_notif)) assign("showNotification", old_notif, envir = globalenv())
  }, add = TRUE)
  assign("showNotification", function(...) invisible(NULL), envir = globalenv())

  gd <- shiny::reactiveValues(
    sc_obj = obj,
    sc_obj_epoch = 0L,
    i18n = NULL,
    language = "fr"
  )

  testServer(mod_sc_qc_server, args = list(id = "qc", global_data = gd), {
    session$setInputs(
      sample_col = "orig.ident",
      doublets_col = "is_doublet",
      ambient_col = "ambient_frac",
      wiz_min_features = 5L,
      wiz_max_features = 100L,
      wiz_min_counts = 0L,
      wiz_max_counts = NA_real_,
      wiz_max_mito = 20,
      wiz_max_ribo = 100,
      wiz_drop_doublets = TRUE,
      wiz_max_ambient = 0.20,
      wiz_dist_metric = "nFeature_RNA"
    )
    session$flushReact()

    expect_identical(wizard_step(), 1L)
    session$setInputs(wiz_next = 1L)
    expect_identical(wizard_step(), 2L)
    session$setInputs(wiz_next = 2L)
    expect_identical(wizard_step(), 3L)
    session$setInputs(wiz_next = 3L)
    expect_identical(wizard_step(), 4L)
    session$setInputs(wiz_next = 4L)
    expect_identical(wizard_step(), 4L)
    session$setInputs(wiz_prev = 1L)
    expect_identical(wizard_step(), 3L)

    wiz <- wizard_preview()
    expect_identical(wiz$before_n, 40L)
    expect_identical(wiz$after_n, 26L)
    expect_identical(wiz$dropped_n, 14L)

    sum_html <- as.character(output$wiz_summary_ui$html)
    expect_true(grepl("40", sum_html, fixed = TRUE))
    expect_true(grepl("26", sum_html, fixed = TRUE))

    # CSV export
    csv_path <- output$dl_wiz_prepost_csv
    expect_true(file.exists(csv_path))
    csv_df <- utils::read.csv(csv_path, stringsAsFactors = FALSE)
    expect_identical(nrow(csv_df), 6L)
    expect_equal(csv_df$post[1L], 26)

    # Zero-cell guard refuses without overwriting sc_obj
    session$setInputs(wiz_min_features = 5000L, wiz_apply_filter = 1L)
    session$flushReact()
    expect_identical(as.integer(ncol(shiny::isolate(gd$sc_obj))), 40L)

    # Valid apply commits filtered Seurat object WITHOUT bumping sc_obj_epoch
    session$setInputs(wiz_min_features = 5L, wiz_apply_filter = 2L)
    session$flushReact()
    expect_identical(as.integer(ncol(shiny::isolate(gd$sc_obj))), 26L)
    expect_identical(shiny::isolate(gd$sc_obj_epoch), 0L)
  })
})
