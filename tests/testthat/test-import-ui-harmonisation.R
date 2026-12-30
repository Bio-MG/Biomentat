# =============================================================================
# test-import-ui-harmonisation.R — Regression guards for harmonised Import UI
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(bsicons)
  library(DT)
  library(shinyFiles)
})

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/rdata_io.R")
source_project_file("modules/import/mod_rdata_picker.R")
source_project_file("modules/import/mod_dataset_dirs_options.R")
source_project_file("modules/import/mod_import_sc.R")
source_project_file("modules/import/mod_import_bulk.R")
source_project_file("modules/import/mod_import_spatial.R")
source_project_file("modules/import/mod_geo.R")

.iuh_stub_ui <- function() {
  saved <- list(
    i18n = get0("i18n", envir = globalenv(), inherits = FALSE),
    .tr_plain = get0(".tr_plain", envir = globalenv(), inherits = FALSE),
    i18n_plain = get0("i18n_plain", envir = globalenv(), inherits = FALSE)
  )
  assign("i18n", list(t = function(x) x), envir = globalenv())
  assign(".tr_plain", function(x) x, envir = globalenv())
  assign("i18n_plain", function(x) x, envir = globalenv())
  saved
}

.iuh_restore_ui <- function(saved) {
  for (nm in names(saved)) {
    if (is.null(saved[[nm]])) {
      rm(list = intersect(nm, ls(globalenv())), envir = globalenv())
    } else {
      assign(nm, saved[[nm]], envir = globalenv())
    }
  }
}

test_that("app.R keeps BULK-9 fillable and uses .ts-ds-table instead of .ds-chip-grid", {
  app_src <- paste(readLines(file.path(ts_project_root(), "app.R"),
                             warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  css_src <- paste(readLines(file.path(ts_project_root(), "www", "css", "biomentat_app.css"),
                             warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(app_src, 'fillable\\s*=\\s*c\\(\\s*"tab_spatial"\\s*,\\s*"tab_sc"\\s*\\)')
  expect_match(app_src, "css/biomentat_app.css", fixed = TRUE)
  expect_match(css_src, ".ts-ds-table { table-layout: fixed;", fixed = TRUE)
  expect_false(grepl("ds-chip-grid", app_src, fixed = TRUE))
  expect_false(grepl("ds-chip-grid", css_src, fixed = TRUE))
})

test_that("SC and Bulk dataset discovery builders return structured <tr> rows with visible Charger labels", {
  sc_scan <- list(
    demo_sc = list(status = "valid", format = "10x_v3", n_samples = 2L, raison = NULL),
    bad_sc  = list(status = "invalid", format = "10x_v3", n_samples = 0L, raison = "missing_barcodes")
  )
  sc_rows <- .sc_datasets_table_rows(sc_scan, ns = function(x) x, tr = function(k) k)
  expect_false(is.null(sc_rows$demo_sc$row))
  expect_identical(sc_rows$demo_sc$row$name, "tr")
  sc_html <- paste(capture.output(print(sc_rows$bad_sc$row)), collapse = "\n")
  expect_match(sc_html, "Charger", fixed = TRUE)
  expect_match(sc_html, "missing_barcodes", fixed = TRUE)
  expect_false(grepl("\u23F5", sc_html, fixed = TRUE))

  bulk_scan <- list(
    demo_bulk = list(
      status = "valid",
      raison = NULL,
      manifest = list(species = "human", matrix_type = "raw_counts"),
      checks = list(experimental_design = list(n_samples = 6L))
    ),
    bad_bulk = list(
      status = "invalid",
      raison = "pseudoreplication_detected",
      manifest = list(species = "human", matrix_type = "raw_counts"),
      checks = list(experimental_design = list(n_samples = 3L))
    )
  )
  bulk_rows <- .bulk_datasets_table_rows(bulk_scan, ns = function(x) x, tr = function(k) k)
  expect_false(is.null(bulk_rows$demo_bulk$row))
  expect_identical(bulk_rows$demo_bulk$row$name, "tr")
  bulk_html <- paste(capture.output(print(bulk_rows$bad_bulk$row)), collapse = "\n")
  expect_match(bulk_html, "Charger", fixed = TRUE)
  expect_match(bulk_html, "pseudoreplication_detected", fixed = TRUE)
  expect_false(grepl("\u23F5", bulk_html, fixed = TRUE))
})

test_that("All 4 import UIs render layout_sidebar without collapsed KPI summaries", {
  saved <- .iuh_stub_ui()
  on.exit(.iuh_restore_ui(saved), add = TRUE)

  for (fn in list(mod_import_sc_ui, mod_import_bulk_ui, mod_import_spatial_ui, mod_geo_ui)) {
    html <- paste(as.character(fn("test_id")), collapse = "\n")
    expect_match(html, "bslib-sidebar-layout", fixed = TRUE)
    expect_false(grepl("ds-collapse", html, fixed = TRUE))
    expect_false(grepl("ds-chip-grid", html, fixed = TRUE))
  }

  for (fn in list(mod_import_sc_ui, mod_import_bulk_ui, mod_import_spatial_ui)) {
    html <- paste(as.character(fn("test_id")), collapse = "\n")
    expect_match(html, 'id="test_id-ds_filter_query"', fixed = TRUE)
    expect_match(html, 'id="test_id-ds_filter_valid_only"', fixed = TRUE)
  }

  sp_html <- paste(as.character(mod_import_spatial_ui("test_id")), collapse = "\n")
  expect_match(sp_html, 'id="test_id-btn_scan_shared_ref_ds"', fixed = TRUE)
  expect_match(sp_html, 'id="test_id-btn_use_active_sc_ref"', fixed = TRUE)

  geo_html <- paste(as.character(mod_geo_ui("test_id")), collapse = "\n")
  expect_match(geo_html, 'id="test_id-geo_kpi_source"', fixed = TRUE)
  expect_match(geo_html, 'id="test_id-console_log"', fixed = TRUE)

  sc_html <- paste(as.character(mod_import_sc_ui("test_id")), collapse = "\n")
  expect_match(sc_html, 'shinyjs-hide[^>]*id="test_id-btn_cancel_import_a"|id="test_id-btn_cancel_import_a"[^>]*shinyjs-hide', perl = TRUE)
  expect_match(sc_html, 'shinyjs-hide[^>]*id="test_id-btn_cancel_import_b"|id="test_id-btn_cancel_import_b"[^>]*shinyjs-hide', perl = TRUE)
})
