# ==============================================================================
# tests/testthat/test-mod-palette-pip.R
# Guard for Track 2b Slice 3: modules/session/mod_palette_pip.R extraction
# ==============================================================================

test_that("mod_palette_pip.R parses cleanly, exports register_palette_pip_server, and is wired in app.R", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_palette_pip.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(file = mod_path, encoding = "UTF-8"))

  env <- new.env(parent = globalenv())
  expect_no_error(sys.source(mod_path, envir = env))
  expect_true(exists("register_palette_pip_server", envir = env, mode = "function"))

  app_lines <- readLines(app_path, warn = FALSE, encoding = "UTF-8")
  app_src <- paste(app_lines, collapse = "\n")
  expect_match(app_src, 'source("modules/session/mod_palette_pip.R")', fixed = TRUE)
  expect_match(app_src, "register_palette_pip_server(", fixed = TRUE)
  expect_match(app_src, "pip_manual_colors_rv = palette_pip$pip_manual_colors_rv", fixed = TRUE)
  expect_lt(length(app_lines), 3250L)
})

test_that("register_palette_pip_server initializes reactiveVals and syncs targets/plot_params", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_palette_pip.R")
  env <- new.env(parent = globalenv())
  for (dep in c("defaults.R", "state.R", "palettes.R", "packs.R")) {
    sys.source(file.path(root, "tools", "pkg_skeleton", "R", dep), envir = env)
  }
  sys.source(mod_path, envir = env)

  global_data <- shiny::reactiveValues(
    global_palette = "default",
    global_manual_colors = NULL,
    global_manual_gradient = NULL,
    packs = list(),
    sc_shared = shiny::reactiveValues(),
    bulk_shared_rv = shiny::reactiveValues(),
    spatial_shared_rv = shiny::reactiveValues(),
    plot_params = NULL
  )
  .tr_id <- function(x) x

  pip_res <- NULL
  shiny::testServer(
    function(input, output, session) {
      pip_res <<- env$register_palette_pip_server(
        input, output, session, global_data,
        .tr = .tr_id, .tr_plain = .tr_id
      )
    },
    {
      expect_true(is.list(pip_res))
      expect_equal(length(pip_res$pip_manual_colors_rv()), 6L)
      expect_identical(pip_res$pip_manual_grad_rv()$low, "#2166AC")
      expect_identical(unname(pip_res$pip_manual_roles_rv()[["up"]]), "#D73027")

      session$setInputs(global_palette_select = "viridis", apply_global_palette = 1L)
      session$flushReact()
      expect_identical(global_data$global_palette, "viridis")
      expect_identical(global_data$bulk_shared_rv$bulk_palette, "viridis")
      expect_identical(global_data$spatial_shared_rv$color_palette, "viridis")

      session$setInputs(
        global_plot_theme = "bw",
        global_plot_base_size = 14,
        global_plot_legend_pos = "bottom",
        apply_global_plot_params = 1L
      )
      session$flushReact()
      expect_true(isTRUE(global_data$plot_params$active))
      expect_identical(global_data$plot_params$theme, "bw")
      expect_identical(global_data$plot_params$base_size, 14)

      n_before <- length(pip_res$pip_manual_colors_rv())
      session$setInputs(pip_add_color = 1L)
      session$flushReact()
      expect_equal(length(pip_res$pip_manual_colors_rv()), n_before + 1L)
      session$setInputs(pip_rem_color = 1L)
      session$flushReact()
      expect_equal(length(pip_res$pip_manual_colors_rv()), n_before)
    }
  )
})

test_that("palette_pip_ui renders floating PiP card with expected IDs and JS hooks (Slice 4)", {
  root <- ts_project_root()
  env <- new.env(parent = globalenv())
  for (dep in c("defaults.R", "palettes.R", "packs.R")) {
    sys.source(file.path(root, "tools", "pkg_skeleton", "R", dep), envir = env)
  }
  sys.source(file.path(root, "modules", "session", "mod_palette_pip.R"), envir = env)
  expect_true(exists("palette_pip_ui", envir = env, mode = "function"))

  ui_tag <- env$palette_pip_ui(list(t = identity), identity)
  expect_s3_class(ui_tag, "shiny.tag")
  html <- as.character(ui_tag)
  expect_match(html, 'id="global_palette_pip"', fixed = TRUE)
  expect_match(html, 'id="global_palette_select"', fixed = TRUE)
  expect_match(html, 'id="pip_chroma_wheel"', fixed = TRUE)
  expect_match(html, "__tsPopoutPalette", fixed = TRUE)

  app_src <- paste(readLines(file.path(root, "app.R"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(app_src, "palette_pip_ui(i18n, .tr_plain)", fixed = TRUE)
})
