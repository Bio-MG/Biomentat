# ==============================================================================
# tests/testthat/test-mod-cross-omics-hub.R
# Guard for Track 2b Slice 1: modules/session/mod_cross_omics_hub.R extraction
# ==============================================================================

load_project_pkg()

test_that("mod_cross_omics_hub.R parses cleanly and is wired into app.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_cross_omics_hub.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(mod_path, encoding = "UTF-8"))

  env <- new.env(parent = globalenv())
  expect_no_error(sys.source(mod_path, envir = env))
  expect_true(exists("register_cross_omics_hub_server", envir = env, mode = "function"))

  app_txt <- paste(readLines(app_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(app_txt, 'source\\("modules/session/mod_cross_omics_hub\\.R"\\)')
  expect_match(app_txt, "register_cross_omics_hub_server\\(")

  app_n <- length(readLines(app_path, warn = FALSE, encoding = "UTF-8"))
  expect_lt(app_n, 4050L)
})

test_that("A-SC-09 KANA Snapshot Comparison Gallery UI & server wiring exist in mod_cross_omics_hub.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_cross_omics_hub.R")
  src <- paste(readLines(mod_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")

  for (sym in c(
    "cross_hub_snap_capture", "cross_hub_snap_gallery_ui",
    "cross_hub_snap_cmp_a", "cross_hub_snap_cmp_b",
    "cross_hub_snap_cmp_cards_ui", "cross_hub_snap_cmp_metrics_ui",
    "cross_hub_snap_cmp_params_txt", "cross_hub_gallery_json_dl",
    "ts_snapshot_gallery_add", "ts_snapshot_gallery_compare",
    "ts_snapshot_gallery_save_json", "ts_snapshot_capture_session_state"
  )) {
    expect_match(src, sym, fixed = TRUE)
  }
})

test_that("A-AI-08 Pluto Bio Storyboard Card 7 UI & server wiring work end-to-end", {
  skip_if_not_installed("shiny")
  suppressPackageStartupMessages(library(shiny))
  env <- new.env(parent = globalenv())
  env$`%||%` <- function(a, b) if (is.null(a)) b else a
  source(file.path(ts_project_root(), "modules/session/mod_cross_omics_hub.R"), local = env)

  mock_i18n <- list(t = function(x) x)
  ui <- env$mod_cross_omics_hub_ui(mock_i18n)
  html <- as.character(htmltools::renderTags(ui)$html)

  for (id in c(
    "cross_hub_sb_title", "cross_hub_sb_layout", "cross_hub_sb_preset",
    "cross_hub_sb_palette", "cross_hub_sb_panel_type",
    "cross_hub_sb_panel_title", "cross_hub_sb_panel_caption",
    "cross_hub_sb_add", "cross_hub_sb_panels_ui",
    "cross_hub_sb_preview_plot", "cross_hub_sb_png_dl",
    "cross_hub_sb_svg_dl", "cross_hub_sb_html_dl",
    "cross_hub_sb_json_dl", "cross_hub_sb_json_upload"
  )) {
    expect_match(html, id, fixed = TRUE)
  }

  global_data <- shiny::reactiveValues(
    sc_obj = NULL,
    bulk_obj = NULL,
    spatial_obj = NULL,
    bulk_datasets = list(),
    gene_scratchpad = list(genes = c("TP53", "IFNG")),
    spatial_reference = NULL,
    spatial_results_cache = list(),
    sc_shared = list(),
    global_palette = "default",
    language = "en",
    storyboard = NULL
  )

  de_demo <- data.frame(
    gene = c("TP53", "IFNG", "MYC", "STAT1"),
    log2FoldChange = c(2.4, 3.1, -1.8, 1.5),
    padj = c(1e-6, 1e-8, 2e-4, 0.01),
    baseMean = c(500, 920, 310, 440),
    stringsAsFactors = FALSE
  )

  srv <- function(input, output, session) {
    env$register_cross_omics_hub_server(
      input, output, session, global_data,
      .tr = identity,
      pip_manual_colors_rv = function() c("#0072B2", "#E69F00"),
      resolve_bulk_de_df = function() de_demo
    )
  }

  shiny::testServer(srv, {
    empty_html <- as.character(output$cross_hub_sb_panels_ui$html)
    expect_match(empty_html, "Storyboard", fixed = TRUE)

    session$setInputs(
      cross_hub_sb_title = "Pluto Canvas Demo",
      cross_hub_sb_layout = "1x2",
      cross_hub_sb_preset = "nature_double",
      cross_hub_sb_palette = "aaas"
    )
    expect_identical(global_data$storyboard$title, "Pluto Canvas Demo")
    expect_identical(global_data$storyboard$layout, "1x2")
    expect_identical(global_data$storyboard$palette, "aaas")

    session$setInputs(
      cross_hub_sb_panel_type = "volcano_de",
      cross_hub_sb_panel_title = "Volcano <script>alert(1)</script>",
      cross_hub_sb_panel_caption = "Caption & 'quotes'",
      cross_hub_sb_add = 1L
    )
    expect_length(global_data$storyboard$panels, 1L)

    session$setInputs(
      cross_hub_sb_panel_type = "narrative_note",
      cross_hub_sb_panel_title = "Note 2",
      cross_hub_sb_panel_caption = "Key pathway summary",
      cross_hub_sb_add = 2L
    )
    expect_length(global_data$storyboard$panels, 2L)

    panels_html <- as.character(output$cross_hub_sb_panels_ui$html)
    expect_false(grepl("<script>alert(1)</script>", panels_html, fixed = TRUE))
    expect_true(grepl("&lt;script&gt;alert(1)&lt;/script&gt;", panels_html, fixed = TRUE))
    expect_match(panels_html, "cross_hub_sb_panel_op", fixed = TRUE)

    # Reorder panel_002 up
    session$setInputs(cross_hub_sb_panel_op = list(id = "panel_002", op = "up", nonce = 1))
    expect_identical(names(global_data$storyboard$panels), c("panel_002", "panel_001"))

    # Render preview plot cleanly
    expect_no_error(output$cross_hub_sb_preview_plot)

    # Export JSON and HTML via downloadHandlers
    tmp_json <- tempfile(fileext = ".json")
    tmp_html <- tempfile(fileext = ".html")
    on.exit(unlink(c(tmp_json, tmp_html)), add = TRUE)

    res_j <- ts_storyboard_save_json(global_data$storyboard, tmp_json, allowed_roots = tempdir())
    expect_true(file.exists(res_j$path))
    res_h <- ts_storyboard_export_html(
      global_data$storyboard, tmp_html,
      data_bundle = list(bulk_de = de_demo),
      allowed_roots = tempdir()
    )
    expect_true(file.exists(res_h$path))

    # Remove panel_002
    session$setInputs(cross_hub_sb_panel_op = list(id = "panel_002", op = "remove", nonce = 2))
    expect_length(global_data$storyboard$panels, 1L)
    expect_identical(names(global_data$storyboard$panels), "panel_001")
  })
})
