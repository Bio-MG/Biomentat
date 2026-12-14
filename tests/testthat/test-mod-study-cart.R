test_that("mod_study_cart.R parses cleanly, exports helpers, and is wired in app.R (Track 2b Slice 2)", {
  root <- ts_project_root()
  mod_path <- file.path(root, "modules", "session", "mod_study_cart.R")
  hub_path <- file.path(root, "modules", "session", "mod_cross_omics_hub.R")
  app_path <- file.path(root, "app.R")

  expect_true(file.exists(mod_path))
  expect_no_error(parse(file = mod_path))

  env <- new.env(parent = globalenv())
  sys.source(mod_path, envir = env)
  expect_true(exists("ts_resolve_bulk_de_df", envir = env, mode = "function"))
  expect_true(exists("register_study_cart_server", envir = env, mode = "function"))

  hub_src <- paste(readLines(hub_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(hub_src, "open_concordance_modal = .open_concordance_modal", fixed = TRUE)

  app_lines <- readLines(app_path, warn = FALSE, encoding = "UTF-8")
  app_src <- paste(app_lines, collapse = "\n")
  expect_match(app_src, 'source("modules/session/mod_study_cart.R")', fixed = TRUE)
  expect_match(app_src, "register_study_cart_server(", fixed = TRUE)
  expect_match(app_src, "open_concordance_modal = cross_omics_hub$open_concordance_modal", fixed = TRUE)
  expect_lt(length(app_lines), 3850L)
})

test_that("ts_resolve_bulk_de_df resolves direct or shared_rv contrasts", {
  root <- ts_project_root()
  env <- new.env(parent = globalenv())
  sys.source(file.path(root, "modules", "session", "mod_study_cart.R"), envir = env)

  expect_null(env$ts_resolve_bulk_de_df(list()))

  df1 <- data.frame(gene = "TP53", log2FoldChange = 1.5, stringsAsFactors = FALSE)
  expect_identical(env$ts_resolve_bulk_de_df(list(bulk_de_results = df1)), df1)

  df2 <- data.frame(gene = "MYC", log2FoldChange = -1.2, stringsAsFactors = FALSE)
  gd <- list(bulk_shared_rv = list(active_contrast = "C2", contrasts = list(C1 = df1, C2 = df2)))
  expect_identical(env$ts_resolve_bulk_de_df(gd), df2)
})

test_that("study_cart_pip_ui renders floating Study Cart card with expected IDs (Slice 4)", {
  root <- ts_project_root()
  env <- new.env(parent = globalenv())
  sys.source(file.path(root, "modules", "session", "mod_study_cart.R"), envir = env)
  expect_true(exists("study_cart_pip_ui", envir = env, mode = "function"))

  ui_tag <- env$study_cart_pip_ui(list(t = identity), identity)
  expect_s3_class(ui_tag, "shiny.tag")
  html <- as.character(ui_tag)
  expect_match(html, 'id="global_scratchpad_pip"', fixed = TRUE)
  expect_match(html, 'id="scratchpad_paste_input"', fixed = TRUE)
  expect_match(html, "ts_scratchpad_badge", fixed = TRUE)

  app_src <- paste(readLines(file.path(root, "app.R"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(app_src, "study_cart_pip_ui(i18n, .tr_plain)", fixed = TRUE)
})
