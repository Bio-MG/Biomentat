# ==============================================================================
# tests/testthat/test-mod-status-ram.R
# Guard for Track 2b Slice 4: modules/session/mod_status_ram.R extraction
# ==============================================================================

test_that("mod_status_ram.R parses cleanly, exports register_status_ram_server, and is wired in app.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_status_ram.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(file = mod_path, encoding = "UTF-8"))

  env <- new.env(parent = globalenv())
  expect_no_error(sys.source(mod_path, envir = env))
  expect_true(exists("register_status_ram_server", envir = env, mode = "function"))

  app_lines <- readLines(app_path, warn = FALSE, encoding = "UTF-8")
  app_src <- paste(app_lines, collapse = "\n")
  expect_match(app_src, 'source("modules/session/mod_status_ram.R")', fixed = TRUE)
  expect_match(app_src, "register_status_ram_server(", fixed = TRUE)
  expect_lt(length(app_lines), 2400L)
})

test_that("register_status_ram_server renders status panel, mem_usage, and updates RAM options", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_status_ram.R")
  env <- new.env(parent = globalenv())
  env$`%||%` <- function(a, b) if (is.null(a)) b else a
  env$.strip_i18n_html <- function(x) as.character(x)
  env$.t_fmt <- function(fmt, ...) {
    args <- list(...)
    out <- fmt
    for (nm in names(args)) {
      out <- gsub(paste0("{", nm, "}"), as.character(args[[nm]]), out, fixed = TRUE)
    }
    out
  }
  env$ts_process_rss_mb <- function() 256
  env$clean_mem <- function() invisible(NULL)
  sys.source(mod_path, envir = env)

  old_fg <- getOption("future.globals.maxSize")
  old_sr <- getOption("shiny.maxRequestSize")
  on.exit({
    options(future.globals.maxSize = old_fg, shiny.maxRequestSize = old_sr)
  }, add = TRUE)

  global_data <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    sc_obj = NULL,
    bulk_obj = NULL,
    spatial_obj = NULL,
    spatial_datasets = list(),
    spatial_reference = NULL
  )

  shiny::testServer(
    function(input, output, session) {
      env$register_status_ram_server(input, output, session, global_data)
    },
    {
      status_empty <- as.character(output$global_status_panel$html)
      expect_match(status_empty, "Aucune donnée", fixed = TRUE)
      expect_match(status_empty, "Single-Cell", fixed = TRUE)
      expect_match(status_empty, "Bulk RNA", fixed = TRUE)
      expect_match(status_empty, "Spatial", fixed = TRUE)

      global_data$bulk_obj <- list(counts = matrix(1, nrow = 2, ncol = 3))
      session$flushReact()
      status_bulk <- as.character(output$global_status_panel$html)
      expect_match(status_bulk, "3 échantillon(s) importé(s)", fixed = TRUE)

      mem_txt <- output$mem_usage
      expect_true(is.character(mem_txt))
      expect_match(mem_txt, "MB (session R", fixed = TRUE)

      session$setInputs(ram_future_gb = 6, ram_upload_gb = 3, apply_ram_settings = 1L)
      session$flushReact()
      expect_equal(getOption("future.globals.maxSize"), 6 * 1024^3)
      expect_equal(getOption("shiny.maxRequestSize"), 3 * 1024^3)
    }
  )
})
