# =============================================================================
# test-spatial-rankmap-h20.R — H-20 RankMap SC -> Spatial rank annotation
# =============================================================================

source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/spatial_phenotype_transfer.R")
source_project_file("modules/spatial/mod_spatial_transfer.R")

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
})

.make_h20_fixture <- function() {
  set.seed(123L)
  n_genes <- 40L
  genes <- paste0("Gene", seq_len(n_genes))
  types <- c("Tcell", "Bcell", "Macro")

  # Reference SC: 3 cell types x 15 cells
  n_ref_per <- 15L
  ref_labels <- rep(types, each = n_ref_per)
  ref_mat <- matrix(rgamma(n_genes * length(ref_labels), shape = 2, rate = 1),
                    nrow = n_genes, ncol = length(ref_labels),
                    dimnames = list(genes, paste0("SC_", seq_along(ref_labels))))
  # Strong type-specific marker blocks
  ref_mat[1:8, ref_labels == "Tcell"] <- ref_mat[1:8, ref_labels == "Tcell"] + 8
  ref_mat[9:16, ref_labels == "Bcell"] <- ref_mat[9:16, ref_labels == "Bcell"] + 8
  ref_mat[17:24, ref_labels == "Macro"] <- ref_mat[17:24, ref_labels == "Macro"] + 8

  # Spatial query: 3 regions x 15 spots, nonlinearly rescaled (expm1) to test rank invariance
  n_sp_per <- 15L
  true_sp <- rep(types, each = n_sp_per)
  sp_base <- matrix(rgamma(n_genes * length(true_sp), shape = 2, rate = 1),
                    nrow = n_genes, ncol = length(true_sp),
                    dimnames = list(genes, paste0("Spot_", seq_along(true_sp))))
  sp_base[1:8, true_sp == "Tcell"] <- sp_base[1:8, true_sp == "Tcell"] + 7
  sp_base[9:16, true_sp == "Bcell"] <- sp_base[9:16, true_sp == "Bcell"] + 7
  sp_base[17:24, true_sp == "Macro"] <- sp_base[17:24, true_sp == "Macro"] + 7
  # Non-linear monotonic shift simulates cross-platform dynamic range gap
  query_mat <- expm1(sp_base * 0.5)

  coords <- data.frame(
    id = colnames(query_mat),
    x = rep(1:9, each = 5),
    y = rep(1:5, times = 9),
    stringsAsFactors = FALSE
  )

  list(
    ref_mat = ref_mat,
    ref_labels = ref_labels,
    query_mat = query_mat,
    coords = coords,
    true_sp = true_sp
  )
}

test_that("H-20: spatial_rankmap_annotate recovers cross-platform cell types accurately", {
  fx <- .make_h20_fixture()
  res <- spatial_rankmap_annotate(
    ref_mat = fx$ref_mat,
    ref_labels = fx$ref_labels,
    query_mat = fx$query_mat,
    coords = fx$coords,
    max_features = 40L,
    min_overlap = 10L,
    min_margin = 0.03,
    min_score = 0.05,
    use_rankmap = FALSE
  )

  expect_type(res, "list")
  expect_true(all(c("spot_predictions", "score_matrix", "type_summary", "meta") %in% names(res)))
  expect_identical(nrow(res$spot_predictions), ncol(fx$query_mat))
  expect_identical(nrow(res$type_summary), 3L)
  expect_true(all(nzchar(res$type_summary$top_markers)))
  expect_match(res$meta$engine, "RankMap")

  acc <- mean(res$spot_predictions$predicted_type == fx$true_sp)
  expect_gte(acc, 0.90)
  expect_true(all(res$spot_predictions$confidence >= 0 & res$spot_predictions$confidence <= 1))
  expect_true(all(is.finite(res$spot_predictions$margin)))
})

test_that("H-20: case-insensitive matching fallback and ambiguity threshold work", {
  fx <- .make_h20_fixture()
  q_upper <- fx$query_mat
  rownames(q_upper) <- toupper(rownames(q_upper))

  res <- spatial_rankmap_annotate(
    ref_mat = fx$ref_mat,
    ref_labels = fx$ref_labels,
    query_mat = q_upper,
    coords = fx$coords,
    min_margin = 0.99, # force ambiguous
    use_rankmap = FALSE
  )

  expect_true(isTRUE(res$meta$case_matched))
  expect_identical(res$meta$pct_ambiguous, 100)
  expect_true(all(res$spot_predictions$assigned_label == "Ambiguous"))
})

test_that("H-20: spatial_rankmap_annotate validates inputs with spatial_transfer_error", {
  fx <- .make_h20_fixture()
  expect_error(
    spatial_rankmap_annotate(fx$ref_mat, rep("OnlyOne", ncol(fx$ref_mat)), fx$query_mat, fx$coords),
    class = "spatial_transfer_error"
  )
  q_bad <- fx$query_mat
  rownames(q_bad) <- paste0("Other", seq_len(nrow(q_bad)))
  expect_error(
    spatial_rankmap_annotate(fx$ref_mat, fx$ref_labels, q_bad, fx$coords, min_overlap = 10L),
    class = "spatial_transfer_error"
  )
  expect_error(
    spatial_rankmap_annotate(fx$ref_mat, fx$ref_labels, fx$query_mat, data.frame()),
    class = "spatial_transfer_error"
  )
})

test_that("H-20: RankMap plots return ggplot objects for data and empty states", {
  fx <- .make_h20_fixture()
  res <- spatial_rankmap_annotate(fx$ref_mat, fx$ref_labels, fx$query_mat, fx$coords, use_rankmap = FALSE)

  expect_s3_class(plot_spatial_rankmap_map(res$spot_predictions, color_by = "assigned_label"), "ggplot")
  expect_s3_class(plot_spatial_rankmap_map(res$spot_predictions, color_by = "confidence"), "ggplot")
  expect_s3_class(plot_spatial_rankmap_map(res$spot_predictions, color_by = "margin"), "ggplot")
  expect_s3_class(plot_spatial_rankmap_map(NULL), "ggplot")

  expect_s3_class(plot_spatial_rankmap_confidence(res$type_summary), "ggplot")
  expect_s3_class(plot_spatial_rankmap_confidence(NULL), "ggplot")
})

test_that("H-20: mod_spatial_transfer UI exposes RankMap controls and output tab", {
  local_i18n <- list(t = function(x) x)
  old_i18n <- get0("i18n", envir = globalenv())
  assign("i18n", local_i18n, envir = globalenv())
  on.exit({
    if (is.null(old_i18n)) rm(list = "i18n", envir = globalenv())
    else assign("i18n", old_i18n, envir = globalenv())
  }, add = TRUE)

  ctrl_html <- paste(as.character(mod_spatial_transfer_controls_ui("tr")), collapse = " ")
  out_html  <- paste(as.character(mod_spatial_transfer_ui("tr")), collapse = " ")

  for (id in c("tr-rankmap_label_col_ui", "tr-rankmap_max_features",
               "tr-rankmap_min_margin", "tr-btn_run_rankmap")) {
    expect_match(ctrl_html, id, fixed = TRUE)
  }
  for (id in c("tr-rankmap_summary_badges", "tr-rankmap_color_by",
               "tr-plot_rankmap_map", "tr-plot_rankmap_conf",
               "tr-btn_pin_rankmap_genes", "tr-dl_rankmap_csv",
               "tr-tbl_rankmap_summary")) {
    expect_match(out_html, id, fixed = TRUE)
  }
})
