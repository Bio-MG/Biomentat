# ==============================================================================
# tests/testthat/test-ia-reform-w2.R
# Acceptance & regression tests for Option rapide + UX/UI & IA Reform v2 (Wave 2)
# Pure ASCII only (CONVENTIONS C7 safe).
# ==============================================================================

skip_if_not_installed("shiny")
skip_if_not_installed("bslib")
skip_if_not_installed("jsonlite")
suppressPackageStartupMessages(library(shiny))

.ia2_find_assign_rhs <- function(ast, var_name) {
  hit <- ts_ast_find(ast, function(node) {
    if (!ts_ast_is_call_to(node, "<-")) return(FALSE)
    l <- as.list(node)
    if (length(l) != 3L) return(FALSE)
    identical(tryCatch(as.character(l[[2L]]), error = function(e) ""), var_name)
  })
  if (is.null(hit)) return(NULL)
  as.list(hit)[[3L]]
}

.ia2_arg_str <- function(call_expr, arg_name) {
  if (!is.call(call_expr)) return(NULL)
  l <- as.list(call_expr)
  nm <- names(l)
  if (is.null(nm)) return(NULL)
  idx <- which(nm == arg_name)
  if (!length(idx)) return(NULL)
  v <- l[[idx[1L]]]
  if (is.character(v) && length(v) == 1L) v else NULL
}

.ia2_unnamed_args <- function(call_expr) {
  if (!is.call(call_expr)) return(list())
  l <- as.list(call_expr)[-1L]
  nm <- names(l)
  if (is.null(nm)) return(l)
  l[!nzchar(nm)]
}

test_that("app.R mounts tab_cross_omics first in nav_cross_omics and wires nav_shortcut_concordance", {
  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia2_find_assign_rhs(app_ast, "ui_static")
  srv_rhs <- .ia2_find_assign_rhs(app_ast, "server")

  cross_menu <- ts_ast_find(ui_rhs, function(x) {
    ts_ast_is_call_to(x, "nav_menu") && identical(.ia2_arg_str(x, "value"), "nav_cross_omics")
  })
  expect_false(is.null(cross_menu))

  unnamed <- .ia2_unnamed_args(cross_menu)
  expect_true(length(unnamed) >= 2L)
  expect_true(ts_ast_is_call_to(unnamed[[1L]], "nav_panel"))
  expect_identical(.ia2_arg_str(unnamed[[1L]], "value"), "tab_cross_omics")
  expect_match(ts_ast_deparse(unnamed[[1L]]), "mod_cross_omics_hub_ui", fixed = TRUE)

  cross_blob <- ts_ast_deparse(cross_menu)
  expect_match(cross_blob, "nav_shortcut_concordance", fixed = TRUE)
  expect_match(cross_blob, "tab_drug_repurposing", fixed = TRUE)
  expect_match(cross_blob, "tab_bio_ai", fixed = TRUE)

  srv_blob <- ts_ast_deparse(srv_rhs)
  expect_match(srv_blob, "input$nav_shortcut_concordance", fixed = TRUE)
  expect_match(srv_blob, "cross_omics_hub$open_concordance_modal()", fixed = TRUE)
})

test_that("Option rapide: generic_omics shortcut emits notification and mod_import_bulk_ui shows banner", {
  app_ast <- ts_ast_parse("app.R")
  srv_rhs <- .ia2_find_assign_rhs(app_ast, "server")
  gen_obs <- ts_ast_find(srv_rhs, function(x) {
    ts_ast_is_call_to(x, "observeEvent") &&
      grepl("nav_shortcut_generic_omics", ts_ast_deparse(x), fixed = TRUE)
  })
  expect_false(is.null(gen_obs))
  expect_match(ts_ast_deparse(gen_obs), "showNotification", fixed = TRUE)

  imp_src <- paste(readLines(file.path(ts_project_root(), "modules/import/mod_import_bulk.R"), warn = FALSE), collapse = "\n")
  expect_match(imp_src, "generic_omics_banner", fixed = TRUE)
  expect_match(imp_src, "bulk_data_type", fixed = TRUE)
})

test_that("mod_cross_omics_hub_ui renders 4 workspace cards, status bar, and action buttons", {
  source(file.path(ts_project_root(), "modules/session/mod_cross_omics_hub.R"), local = TRUE)
  mock_i18n <- list(t = function(x) x)
  ui <- mod_cross_omics_hub_ui(mock_i18n)
  html <- as.character(htmltools::renderTags(ui)$html)

  for (id in c(
    "cross_hub_status_bar",
    "cross_hub_concordance_summary",
    "cross_hub_cart_preview",
    "cross_hub_multi_summary",
    "cross_hub_open_concordance",
    "cross_hub_open_cart",
    "cross_hub_cart_to_drug",
    "cross_hub_goto_multiblock",
    "cross_hub_goto_meta",
    "cross_hub_goto_drug",
    "cross_hub_open_guided_tree"
  )) {
    expect_match(html, id, fixed = TRUE)
  }
})

test_that("register_cross_omics_hub_server renders hub outputs and exposes open_concordance_modal", {
  env <- new.env(parent = globalenv())
  env$`%||%` <- function(a, b) if (is.null(a)) b else a
  env$ts_cross_omics_gene_sets <- function(...) list(sets = list())
  env$ts_upset_compute_intersections <- function(...) list(intersections = list())
  source(file.path(ts_project_root(), "modules/session/mod_cross_omics_hub.R"), local = env)

  global_data <- shiny::reactiveValues(
    sc_obj = NULL,
    bulk_obj = NULL,
    spatial_obj = NULL,
    bulk_datasets = list(d1 = list(), d2 = list()),
    gene_scratchpad = list(genes = c("TP53", "BRCA1", "MYC")),
    spatial_reference = NULL,
    spatial_results_cache = list(),
    sc_shared = list(),
    global_palette = "default"
  )

  srv <- function(input, output, session) {
    res <- env$register_cross_omics_hub_server(
      input, output, session, global_data,
      .tr = identity,
      pip_manual_colors_rv = function() c("#0072B2", "#E69F00"),
      resolve_bulk_de_df = function() NULL
    )
    expect_true(is.list(res))
    expect_true(is.function(res$open_concordance_modal))
  }

  shiny::testServer(srv, {
    sb <- as.character(output$cross_hub_status_bar$html)
    expect_match(sb, "Single-Cell", fixed = TRUE)
    expect_match(sb, "Bulk RNA", fixed = TRUE)
    expect_match(sb, "(2)", fixed = TRUE)
    expect_match(sb, "Study Cart: 3", fixed = TRUE)

    cp <- as.character(output$cross_hub_cart_preview$html)
    expect_match(cp, "TP53", fixed = TRUE)
    expect_match(cp, "BRCA1", fixed = TRUE)
    expect_match(cp, "MYC", fixed = TRUE)

    ms <- as.character(output$cross_hub_multi_summary$html)
    expect_match(ms, "2", fixed = TRUE)

    cs <- as.character(output$cross_hub_concordance_summary$html)
    expect_match(cs, "0/3", fixed = TRUE)
  })
})

test_that("Wave 2 preserves 236L source() calls, BULK-9, and new FR/EN keys in translation.json", {
  app_lines <- readLines(file.path(ts_project_root(), "app.R"), warn = FALSE)
  n_sources <- sum(grepl('^source\\("[^"]+"\\)', app_lines))
  expect_identical(n_sources, 236L)

  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia2_find_assign_rhs(app_ast, "ui_static")
  bulk_panel <- ts_ast_find(ui_rhs, function(x) {
    ts_ast_is_call_to(x, "nav_panel") && identical(.ia2_arg_str(x, "value"), "tab_bulk")
  })
  expect_false(is.null(bulk_panel))
  bulk_unnamed <- .ia2_unnamed_args(bulk_panel)
  expect_length(bulk_unnamed, 2L)
  expect_true(ts_ast_is_call_to(bulk_unnamed[[2L]], "mod_bulk_ui"))

  tr <- jsonlite::fromJSON(file.path(ts_project_root(), "i18n/translation.json"), simplifyVector = TRUE)
  fr_keys <- tr$translation$fr
  for (k in c(
    "Hub Cross-Omics",
    "Concordance Cross-Omics",
    "Mode Omics g\u00e9n\u00e9rique actif",
    "Ouvrir la vue Concordance & Bundle",
    "Ouvrir le Panier d'\u00e9tude",
    "Ouvrir Multi-Block",
    "Ouvrir M\u00e9ta-Analyse",
    "Ouvrir Drug & Perturb",
    "Guide d'analyse & Arbre",
    "Tester dans Drug & Perturb"
  )) {
    expect_true(k %in% fr_keys, info = paste("Missing FR key:", k))
  }
})
