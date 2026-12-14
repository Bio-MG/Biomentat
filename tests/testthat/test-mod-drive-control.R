# ==============================================================================
# tests/testthat/test-mod-drive-control.R
# Guard for Track 2b Slice 5 (Final): modules/session/mod_drive_control.R
# ==============================================================================

test_that("mod_drive_control.R parses cleanly, exports register_drive_control_server, and is wired in app.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_drive_control.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(file = mod_path, encoding = "UTF-8"))

  env <- new.env(parent = globalenv())
  expect_no_error(sys.source(mod_path, envir = env))
  expect_true(exists("register_drive_control_server", envir = env, mode = "function"))

  app_lines <- readLines(app_path, warn = FALSE, encoding = "UTF-8")
  app_src <- paste(app_lines, collapse = "\n")
  expect_match(app_src, 'source("modules/session/mod_drive_control.R")', fixed = TRUE)
  expect_match(app_src, "register_drive_control_server(", fixed = TRUE)
  expect_lt(length(app_lines), 1550L)
})
