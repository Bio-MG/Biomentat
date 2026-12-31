# ==============================================================================
# tests/testthat/test-mod-cross-omics-hub.R
# Guard for Track 2b Slice 1: modules/session/mod_cross_omics_hub.R extraction
# ==============================================================================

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
