# ==============================================================================
# tests/testthat/test-mod-session-io.R
# Guard for Track 2b Slice 5 (Final): modules/session/mod_session_io.R
# ==============================================================================

test_that("mod_session_io.R parses cleanly, exports register_session_io_server, and is wired in app.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_session_io.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(file = mod_path, encoding = "UTF-8"))

  env <- new.env(parent = globalenv())
  expect_no_error(sys.source(mod_path, envir = env))
  expect_true(exists("register_session_io_server", envir = env, mode = "function"))

  app_lines <- readLines(app_path, warn = FALSE, encoding = "UTF-8")
  app_src <- paste(app_lines, collapse = "\n")
  expect_match(app_src, 'source("modules/session/mod_session_io.R")', fixed = TRUE)
  expect_match(app_src, "register_session_io_server(", fixed = TRUE)
  expect_lt(length(app_lines), 1600L)
})

test_that("register_session_io_server computes save_session_weight for empty and populated sessions", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_session_io.R")
  env <- new.env(parent = globalenv())
  env$`%||%` <- function(a, b) if (is.null(a)) b else a
  sys.source(file.path(root, "tools", "pkg_skeleton", "R", "memory.R"), envir = env)
  sys.source(mod_path, envir = env)

  global_data <- shiny::reactiveValues(
    sc_obj = NULL,
    bulk_obj = NULL,
    spatial_obj = NULL,
    sc_shared = NULL,
    session_results_pending = NULL
  )
  .tr_id <- function(x) x

  shiny::testServer(
    function(input, output, session) {
      env$register_session_io_server(input, output, session, global_data, .tr = .tr_id)
    },
    {
      w_empty <- output$save_session_weight
      expect_match(w_empty, "Snapshot : vide", fixed = TRUE)

      global_data$sc_obj <- numeric(1024 * 1024)
      session$flushReact()
      w_pop <- output$save_session_weight
      expect_match(w_pop, "Snapshot estimé", fixed = TRUE)
    }
  )
})
