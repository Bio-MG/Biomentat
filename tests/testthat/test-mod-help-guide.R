# ==============================================================================
# tests/testthat/test-mod-help-guide.R
# Guard for Track 2b Slice 3: modules/session/mod_help_guide.R extraction
# ==============================================================================

test_that("mod_help_guide.R parses cleanly, exports register_help_guide_server, and is wired in app.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_help_guide.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(file = mod_path, encoding = "UTF-8"))

  env <- new.env(parent = globalenv())
  expect_no_error(sys.source(mod_path, envir = env))
  expect_true(exists("register_help_guide_server", envir = env, mode = "function"))

  mod_src <- paste(readLines(mod_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(mod_src, "observeEvent(input$help_btn", fixed = TRUE)
  expect_match(mod_src, "Guide d'Utilisation - Biomentat v1.0", fixed = TRUE)

  app_src <- paste(readLines(app_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(app_src, 'source("modules/session/mod_help_guide.R")', fixed = TRUE)
  expect_match(app_src, "register_help_guide_server(input, output, session, global_data)", fixed = TRUE)
})
