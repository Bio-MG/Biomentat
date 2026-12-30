# ==============================================================================
# tests/testthat/test-ia-reform-w1.R
# Acceptance & regression tests for Biomentat UX/UI & IA Reform v2 (Wave 1)
# Pure ASCII only (CONVENTIONS C7 safe).
# ==============================================================================

skip_if_not_installed("shiny")
skip_if_not_installed("bslib")
skip_if_not_installed("DT")
skip_if_not_installed("jsonlite")
suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(DT))

# --- Helpers (AST & source inspection) ----------------------------------------

.ia_find_assign_rhs <- function(ast, var_name) {
  hit <- ts_ast_find(ast, function(node) {
    if (!ts_ast_is_call_to(node, "<-")) return(FALSE)
    l <- as.list(node)
    if (length(l) != 3L) return(FALSE)
    identical(tryCatch(as.character(l[[2L]]), error = function(e) ""), var_name)
  })
  if (is.null(hit)) return(NULL)
  as.list(hit)[[3L]]
}

.ia_named_arg <- function(call_expr, arg_name) {
  if (!is.call(call_expr)) return(NULL)
  l <- as.list(call_expr)
  nm <- names(l)
  if (is.null(nm)) return(NULL)
  idx <- which(nm == arg_name)
  if (!length(idx)) return(NULL)
  l[[idx[1L]]]
}

.ia_unnamed_args <- function(call_expr) {
  if (!is.call(call_expr)) return(list())
  l <- as.list(call_expr)[-1L]
  nm <- names(l)
  if (is.null(nm)) return(l)
  l[!nzchar(nm)]
}

.ia_arg_str <- function(call_expr, arg_name) {
  v <- .ia_named_arg(call_expr, arg_name)
  if (is.character(v) && length(v) == 1L) v else NULL
}

.ia_has_ancestor_if <- function(root_expr, target_pred) {
  found_inside_if <- NA
  .ia_descend <- function(node, in_if) {
    if (!is.na(found_inside_if)) return(invisible(NULL))
    if (!is.call(node)) return(invisible(NULL))
    if (isTRUE(target_pred(node))) {
      found_inside_if <<- in_if
      return(invisible(NULL))
    }
    now_if <- in_if || ts_ast_is_call_to(node, "if")
    l <- as.list(node)
    for (i in seq_along(l)) {
      ok <- tryCatch(is.call(l[[i]]), error = function(e) FALSE)
      if (isTRUE(ok)) .ia_descend(l[[i]], now_if)
    }
    invisible(NULL)
  }
  .ia_descend(root_expr, FALSE)
  found_inside_if
}

# --- 1. Top Navbar & Menu Composition -----------------------------------------

test_that("app.R page_navbar has 5 top-level entries, palette button, and study cart dock pill", {
  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia_find_assign_rhs(app_ast, "ui_static")
  expect_false(is.null(ui_rhs))
  expect_true(ts_ast_is_call_to(ui_rhs, "page_navbar"))

  expect_identical(.ia_arg_str(ui_rhs, "id"), "main_nav")
  expect_identical(.ia_arg_str(ui_rhs, "selected"), "tab_import_sc")
  fillable_val <- eval(.ia_named_arg(ui_rhs, "fillable"), envir = baseenv())
  expect_identical(fillable_val, c("tab_spatial", "tab_sc"))

  pos_args <- .ia_unnamed_args(ui_rhs)
  nav_entries <- Filter(function(x) {
    ts_ast_is_call_to(x, "nav_menu") || ts_ast_is_call_to(x, "nav_panel")
  }, pos_args)
  expect_length(nav_entries, 5L)

  expect_true(ts_ast_is_call_to(nav_entries[[1L]], "nav_menu"))
  expect_identical(.ia_arg_str(nav_entries[[1L]], "value"), "nav_plan_import")
  expect_match(ts_ast_deparse(nav_entries[[1L]][[2L]]), "Plan & Import", fixed = TRUE)

  expect_true(ts_ast_is_call_to(nav_entries[[2L]], "nav_panel"))
  expect_identical(.ia_arg_str(nav_entries[[2L]], "value"), "tab_sc")

  expect_true(ts_ast_is_call_to(nav_entries[[3L]], "nav_panel"))
  expect_identical(.ia_arg_str(nav_entries[[3L]], "value"), "tab_bulk")

  expect_true(ts_ast_is_call_to(nav_entries[[4L]], "nav_panel"))
  expect_identical(.ia_arg_str(nav_entries[[4L]], "value"), "tab_spatial")

  expect_true(ts_ast_is_call_to(nav_entries[[5L]], "nav_menu"))
  expect_identical(.ia_arg_str(nav_entries[[5L]], "value"), "nav_cross_omics")
  expect_match(ts_ast_deparse(.ia_named_arg(nav_entries[[5L]], "title")),
               "Cross-Omics & Tools", fixed = TRUE)

  nav_items <- Filter(function(x) ts_ast_is_call_to(x, "nav_item"), pos_args)
  palette_hits <- Filter(function(x) {
    grepl("open_global_palette_modal", ts_ast_deparse(x), fixed = TRUE)
  }, nav_items)
  expect_length(palette_hits, 1L)

  footer_expr <- .ia_named_arg(ui_rhs, "footer")
  expect_false(is.null(footer_expr))
  expect_match(ts_ast_deparse(footer_expr), "ts_dock_pill_scratchpad", fixed = TRUE)
})

test_that("Plan & Import menu places tab_preseq first, divider, imports, and tab_import_geo strictly last", {
  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia_find_assign_rhs(app_ast, "ui_static")
  plan_menu <- ts_ast_find(ui_rhs, function(x) {
    ts_ast_is_call_to(x, "nav_menu") && identical(.ia_arg_str(x, "value"), "nav_plan_import")
  })
  expect_false(is.null(plan_menu))

  children <- .ia_unnamed_args(plan_menu)
  # First unnamed argument is title i18n$t("Plan & Import"); menu entries follow.
  menu_items <- Filter(function(x) {
    ts_ast_is_call_to(x, "nav_panel") || ts_ast_is_call_to(x, "nav_item")
  }, children)
  expect_gte(length(menu_items), 7L)

  first_item <- menu_items[[1L]]
  expect_true(ts_ast_is_call_to(first_item, "nav_panel"))
  expect_identical(.ia_arg_str(first_item, "value"), "tab_preseq")

  second_item <- menu_items[[2L]]
  expect_true(ts_ast_is_call_to(second_item, "nav_item"))
  expect_match(ts_ast_deparse(second_item), "dropdown-divider", fixed = TRUE)

  last_item <- menu_items[[length(menu_items)]]
  expect_true(ts_ast_is_call_to(last_item, "nav_panel"))
  expect_identical(.ia_arg_str(last_item, "value"), "tab_import_geo")

  menu_blob <- ts_ast_deparse(plan_menu)
  for (req_id in c("tab_import_sc", "tab_import_bulk", "tab_import_spatial",
                   "nav_shortcut_generic_omics", "tab_import_geo")) {
    expect_match(menu_blob, req_id, fixed = TRUE)
  }
})

test_that("Cross-Omics & Tools menu holds expected items and statically mounts tab_bio_ai", {
  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia_find_assign_rhs(app_ast, "ui_static")
  cross_menu <- ts_ast_find(ui_rhs, function(x) {
    ts_ast_is_call_to(x, "nav_menu") && identical(.ia_arg_str(x, "value"), "nav_cross_omics")
  })
  expect_false(is.null(cross_menu))

  cross_blob <- ts_ast_deparse(cross_menu)
  for (req_id in c("tab_drug_repurposing", "nav_shortcut_multiblock",
                   "nav_shortcut_meta_analysis", "nav_shortcut_study_cart",
                   "tab_bio_ai")) {
    expect_match(cross_blob, req_id, fixed = TRUE)
  }

  bio_ai_in_if <- .ia_has_ancestor_if(ui_rhs, function(node) {
    ts_ast_is_call_to(node, "nav_panel") && identical(.ia_arg_str(node, "value"), "tab_bio_ai")
  })
  expect_identical(bio_ai_in_if, FALSE)
})

test_that("Preserved Wave 1 invariants: 10 value= IDs, BULK-9 single direct child, and 236L source() calls", {
  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia_find_assign_rhs(app_ast, "ui_static")

  panel_nodes <- ts_ast_find_all(ui_rhs, function(x) ts_ast_is_call_to(x, "nav_panel"))
  panel_vals <- unlist(lapply(panel_nodes, .ia_arg_str, arg_name = "value"), use.names = FALSE)
  expected_ids <- c(
    "tab_preseq", "tab_import_sc", "tab_import_bulk", "tab_import_spatial",
    "tab_import_geo", "tab_sc", "tab_bulk", "tab_spatial",
    "tab_drug_repurposing", "tab_bio_ai"
  )
  expect_true(all(expected_ids %in% panel_vals))

  # BULK-9: tab_bulk nav_panel has a single direct UI child mod_bulk_ui("bulk")
  bulk_panel <- Filter(function(x) identical(.ia_arg_str(x, "value"), "tab_bulk"), panel_nodes)
  expect_length(bulk_panel, 1L)
  bulk_unnamed <- .ia_unnamed_args(bulk_panel[[1L]])
  # First unnamed arg is title i18n$t("Analyse Bulk RNA"); second must be mod_bulk_ui("bulk")
  expect_length(bulk_unnamed, 2L)
  expect_true(ts_ast_is_call_to(bulk_unnamed[[2L]], "mod_bulk_ui"))

  # Sourcing pin: 252L explicit source() calls in app.R (re-pinned from 236L, v1.8.0 manifest sync)
  app_src <- paste(readLines(file.path(ts_project_root(), "app.R"), warn = FALSE, encoding = "UTF-8"),
                   collapse = "\n")
  src_hits <- regmatches(app_src, gregexpr('source\\("([^"]+)"\\)', app_src))[[1L]]
  expect_identical(length(src_hits), 252L)
})

# --- 2. Dynamic Bio-AI Toggle, Smart Shortcuts & .ui_html_cache Safety --------

test_that("params_workflow holds bio_ai and adaptive_nav switches, and server wires nav_show/nav_hide + shortcuts", {
  app_ast <- ts_ast_parse("app.R")
  ui_rhs <- .ia_find_assign_rhs(app_ast, "ui_static")
  params_panel <- ts_ast_find(ui_rhs, function(x) {
    ts_ast_is_call_to(x, "accordion_panel") && identical(.ia_arg_str(x, "value"), "params_workflow")
  })
  expect_false(is.null(params_panel))
  params_blob <- ts_ast_deparse(params_panel)
  expect_match(params_blob, "enable_bio_ai_toggle", fixed = TRUE)
  expect_match(params_blob, "persona_adaptive_nav_toggle", fixed = TRUE)

  srv_rhs <- .ia_find_assign_rhs(app_ast, "server")
  expect_false(is.null(srv_rhs))
  srv_blob <- ts_ast_deparse(srv_rhs)

  expect_match(srv_blob, 'freezeReactiveValue(input, "enable_bio_ai_toggle")', fixed = TRUE)
  expect_match(srv_blob, 'nav_show("main_nav", "tab_bio_ai"', fixed = TRUE)
  expect_match(srv_blob, 'nav_hide("main_nav", "tab_bio_ai"', fixed = TRUE)

  bio_srv_in_if <- .ia_has_ancestor_if(srv_rhs, function(node) {
    ts_ast_is_call_to(node, "mod_bio_ai_server")
  })
  expect_identical(bio_srv_in_if, FALSE)

  # Smart shortcut observers in server()
  obs_multiblock <- ts_ast_observe_block("app.R", "nav_shortcut_multiblock")
  mb_blob <- ts_ast_deparse(obs_multiblock)
  expect_match(mb_blob, "tab_bulk", fixed = TRUE)
  expect_match(mb_blob, "tab_bulk_multi", fixed = TRUE)
  expect_match(mb_blob, "panel_multi_compare", fixed = TRUE)
  expect_match(mb_blob, "bulk-multi-multi_tabs", fixed = TRUE)
  expect_match(mb_blob, "tab_multiblock", fixed = TRUE)

  obs_meta <- ts_ast_observe_block("app.R", "nav_shortcut_meta_analysis")
  meta_blob <- ts_ast_deparse(obs_meta)
  expect_match(meta_blob, "tab_bulk", fixed = TRUE)
  expect_match(meta_blob, "tab_bulk_multi", fixed = TRUE)
  expect_match(meta_blob, "panel_multi_compare", fixed = TRUE)
  expect_match(meta_blob, "bulk-multi-multi_tabs", fixed = TRUE)
  expect_match(meta_blob, "tab_meta", fixed = TRUE)

  obs_cart <- ts_ast_observe_block("app.R", "nav_shortcut_study_cart")
  expect_match(ts_ast_deparse(obs_cart), "ts_open_study_cart", fixed = TRUE)
})

# --- 3. 3-Persona Adaptive Navbar & Reviewer Read-Only Locks ------------------

test_that("ts_persona_css defines adaptive navbar selectors while keeping stepper/banner unconditional", {
  source_project_file("tools/pkg_skeleton/R/persona_shell.R")
  css <- ts_persona_css()

  expect_match(css, 'data-persona="guided"][data-persona-adaptive-nav="true"]', fixed = TRUE)
  expect_match(css, '#main_nav a.dropdown-toggle[data-value="nav_plan_import"]', fixed = TRUE)
  expect_match(css, '#main_nav a[data-value="tab_sc"]', fixed = TRUE)
  expect_match(css, '#main_nav a[data-value="tab_bulk"]', fixed = TRUE)
  expect_match(css, '#main_nav a[data-value="tab_spatial"]', fixed = TRUE)
  expect_match(css, '#main_nav a.dropdown-toggle[data-value="nav_cross_omics"]', fixed = TRUE)
  expect_false(grepl('#main_nav a.nav-link[data-value="tab_', css, fixed = TRUE))
  expect_match(css, ".ts-guided-cross-badge", fixed = TRUE)

  # Reviewer CSS muting across Cross-Omics & Tools, Bulk Multi, and Pre-Seq
  for (sel in c(
    "#drug_repurposing-btn_import_cart",
    "#drug_repurposing-btn_run_conn",
    "#scratchpad_add_btn",
    "#bio_ai-ask",
    "#bio_ai-mcp_propose_run",
    "#preseq_clinic-btn_demo_confounded",
    "#conc_upset_pin_btn",
    "#conc_me_pin_top",
    "#bulk-multi-run",
    "#bulk-multi-run_multiblock",
    "#bulk-multi-run_subcell"
  )) {
    expect_match(css, sel, fixed = TRUE)
  }

  # Existing stepper and reviewer banner rules remain unconditional on data-persona-adaptive-nav
  expect_match(css, 'body[data-persona="guided"] #ts-guided-stepper {', fixed = TRUE)
  expect_match(css, 'body[data-persona="reviewer"] #ts-reviewer-banner {', fixed = TRUE)
})

test_that("ts_persona_css navbar selectors match rendered bslib::page_navbar DOM anchors", {
  skip_if_not_installed("xml2")
  skip_if_not_installed("htmltools")
  source_project_file("tools/pkg_skeleton/R/persona_shell.R")

  ui <- bslib::page_navbar(
    id = "main_nav",
    selected = "tab_import_sc",
    bslib::nav_menu(
      "Plan & Import",
      value = "nav_plan_import",
      bslib::nav_panel("Pre-Seq", value = "tab_preseq", "p"),
      bslib::nav_panel("SC Import", value = "tab_import_sc", "isc")
    ),
    bslib::nav_panel("Analyse Single-Cell", value = "tab_sc", "sc"),
    bslib::nav_panel("Analyse Bulk RNA", value = "tab_bulk", "bk"),
    bslib::nav_panel("Analyse Spatiale", value = "tab_spatial", "sp"),
    bslib::nav_menu(
      "Cross-Omics & Tools",
      value = "nav_cross_omics",
      bslib::nav_panel("Drug", value = "tab_drug_repurposing", "dr")
    )
  )
  rendered <- htmltools::renderTags(ui)
  html <- paste(as.character(rendered$html), collapse = "\n")
  doc <- xml2::read_html(html)

  for (core_id in c("tab_sc", "tab_bulk", "tab_spatial")) {
    xp <- sprintf('//*[@id="main_nav"]//a[@data-value="%s"]', core_id)
    hits <- xml2::xml_find_all(doc, xp)
    expect_length(hits, 1L)
    cls <- xml2::xml_attr(hits[[1L]], "class")
    tokens <- if (is.na(cls) || !nzchar(cls)) character(0) else strsplit(trimws(cls), "\\s+")[[1L]]
    expect_false("nav-link" %in% tokens,
                 info = paste("Core tab anchor unexpectedly has .nav-link:", core_id))
  }

  for (menu_id in c("nav_plan_import", "nav_cross_omics")) {
    xp <- sprintf('//*[@id="main_nav"]//a[@data-value="%s"]', menu_id)
    hits <- xml2::xml_find_all(doc, xp)
    expect_length(hits, 1L)
    cls <- xml2::xml_attr(hits[[1L]], "class")
    tokens <- if (is.na(cls) || !nzchar(cls)) character(0) else strsplit(trimws(cls), "\\s+")[[1L]]
    expect_true("dropdown-toggle" %in% tokens,
                info = paste("Menu toggle anchor missing .dropdown-toggle:", menu_id))
  }

  css <- ts_persona_css()
  expect_match(css, '#main_nav a[data-value="tab_sc"]', fixed = TRUE)
  expect_match(css, '#main_nav a[data-value="tab_bulk"]', fixed = TRUE)
  expect_match(css, '#main_nav a[data-value="tab_spatial"]', fixed = TRUE)
  expect_false(grepl('#main_nav a.nav-link[data-value="tab_sc"]', css, fixed = TRUE))
  expect_false(grepl('#main_nav a.nav-link[data-value="tab_bulk"]', css, fixed = TRUE))
  expect_false(grepl('#main_nav a.nav-link[data-value="tab_spatial"]', css, fixed = TRUE))
})

test_that("register_persona_shell_server propagates persona_adaptive_nav_toggle and persona_mode", {
  source_project_file("tools/pkg_skeleton/R/persona_shell.R")
  source_project_file("modules/session/mod_persona_shell.R")

  gd <- shiny::reactiveValues(
    persona = "expert",
    persona_adaptive_nav = TRUE,
    language = "fr",
    bulk_obj = NULL,
    sc_obj = NULL,
    spatial_obj = NULL
  )
  srv <- function(input, output, session) {
    register_persona_shell_server(input, output, session, gd, .tr = identity)
  }
  shiny::testServer(srv, {
    # Observers use ignoreInit = TRUE, so prime initial values first
    session$setInputs(
      persona_adaptive_nav_toggle = TRUE,
      persona_mode = "expert",
      persona_exit_reviewer = 0L
    )
    session$setInputs(persona_adaptive_nav_toggle = FALSE)
    expect_false(gd$persona_adaptive_nav)
    session$setInputs(persona_adaptive_nav_toggle = TRUE)
    expect_true(gd$persona_adaptive_nav)
    session$setInputs(persona_mode = "guided")
    expect_identical(gd$persona, "guided")
    session$setInputs(persona_mode = "reviewer")
    expect_identical(gd$persona, "reviewer")
    session$setInputs(persona_exit_reviewer = 1L)
    expect_identical(gd$persona, "expert")
  })
})

test_that("Reviewer read-only lock blocks mutating actions in Cross-Omics & Tools, Bulk Multi, and Pre-Seq", {
  source_project_file("tools/pkg_skeleton/R/persona_shell.R")
  source_project_file("modules/session/mod_persona_shell.R")
  source_project_file("tools/pkg_skeleton/R/drug_repurposing.R")
  source_project_file("modules/session/mod_drug_repurposing.R")
  source_project_file("tools/pkg_skeleton/R/bio_ai_assistant.R")
  source_project_file("modules/session/mod_bio_ai.R")
  source_project_file("tools/pkg_skeleton/R/gene_scratchpad.R")
  source_project_file("modules/session/mod_study_cart.R")
  source_project_file("tools/pkg_skeleton/R/multiomics_enrichment.R")
  source_project_file("modules/session/mod_cross_omics_hub.R")
  source_project_file("tools/pkg_skeleton/R/preseq_clinic.R")
  source_project_file("modules/session/mod_preseq_clinic.R")
  source_project_file("tools/pkg_skeleton/R/bulk_multi_compare.R")
  source_project_file("tools/pkg_skeleton/R/bulk_multiblock.R")
  source_project_file("modules/bulk/mod_bulk_multi.R")

  # 1. mod_drug_repurposing_server
  gd_drug <- shiny::reactiveValues(
    i18n = NULL,
    language = "fr",
    persona = "reviewer",
    gene_scratchpad = list(genes = c("IL6", "TNF", "CXCL8", "STAT3", "NFKB1"))
  )
  shiny::testServer(mod_drug_repurposing_server, args = list(global_data = gd_drug), {
    init_sig <- sig_rv()
    init_tf <- tf_rv()
    session$setInputs(
      sig_up = "MYC",
      sig_down = "TP53",
      tf_select = "MYC",
      tf_delta = 2.0,
      btn_import_cart = 1L,
      btn_load_demo = 1L,
      btn_run_conn = 1L,
      btn_run_tf = 1L
    )
    expect_identical(sig_rv(), init_sig)
    expect_identical(tf_rv()$selected_tf, init_tf$selected_tf)
  })

  # 2. mod_bio_ai_server (no globalenv()$.tr stub needed)
  gd_ai <- shiny::reactiveValues(lang = "fr", persona = "reviewer", i18n = NULL)
  shiny::testServer(mod_bio_ai_server, args = list(global_data = gd_ai), {
    session$setInputs(
      enabled = TRUE,
      provider = "ollama",
      prompt = "Summarize top genes",
      ask = 1L,
      probe_local = 1L,
      mcp_propose_run = 1L,
      clear = 1L,
      undo_turn = 1L
    )
    expect_identical(rv$reply, "")
    expect_identical(rv$mode, "idle")
    expect_length(rv$history$turns, 0L)
    expect_null(rv$pending_action)
    expect_null(rv$probe_msg)
  })

  # 3. register_study_cart_server
  init_pad <- ts_scratchpad_add(ts_scratchpad_new(), c("TP53", "MYC"), source = "manual")
  gd_cart <- shiny::reactiveValues(
    persona = "reviewer",
    language = "fr",
    gene_scratchpad = init_pad,
    sc_obj = NULL,
    spatial_obj = NULL,
    bulk_obj = list(counts = matrix(1, 2, 2))
  )
  cart_srv <- function(input, output, session) {
    register_study_cart_server(input, output, session, gd_cart, .tr = identity)
  }
  shiny::testServer(cart_srv, {
    session$setInputs(
      scratchpad_paste_input = "BRCA1, EGFR",
      scratchpad_add_btn = 1L,
      scratchpad_remove_gene = "TP53",
      scratchpad_clear_btn = 1L,
      cart_pin_bulk_sig = 1L
    )
    expect_identical(gd_cart$gene_scratchpad$genes, c("TP53", "MYC"))
    expect_length(gd_cart$gene_scratchpad$signatures, 0L)
  })

  # 4. mod_bulk_multi_server
  samples <- paste0("S", seq_len(6))
  m1 <- matrix(seq_len(24), nrow = 4, ncol = 6, dimnames = list(paste0("G", 1:4), samples))
  meta <- data.frame(condition = rep(c("ctrl", "case"), each = 3), row.names = samples, stringsAsFactors = FALSE)
  de_df <- data.frame(log2FoldChange = c(2, -2), pvalue = c(1e-4, 2e-4), padj = c(1e-3, 2e-3),
                      row.names = c("G1", "G2"), stringsAsFactors = FALSE)
  ds_list <- list(
    D1 = list(obj = list(counts = m1, metadata = meta),
              pipeline = list(vst_mat = m1, active_condition_col = "condition", contrasts = list(c1 = de_df))),
    D2 = list(obj = list(counts = m1, metadata = meta),
              pipeline = list(vst_mat = m1, active_condition_col = "condition", contrasts = list(c1 = de_df)))
  )
  gd_bm <- shiny::reactiveValues(
    language = "fr",
    i18n = NULL,
    persona = "reviewer",
    bulk_datasets = ds_list,
    bulk_multi_comparison = NULL,
    bulk_obj = list(counts = m1)
  )
  shiny::testServer(mod_bulk_multi_server, args = list(global_data = gd_bm), {
    session$setInputs(
      datasets = c("D1", "D2"),
      contrast = "c1",
      lfc_thresh = 1,
      padj_thresh = 0.05,
      multiblock_mode = "nemo",
      run = 1L,
      run_multiblock = 1L,
      run_subcell = 1L
    )
    expect_null(gd_bm$bulk_multi_comparison)
    expect_null(last_result())
    expect_null(multiblock_result())
    expect_null(subcell_result())
  })

  # 5. mod_preseq_clinic_server
  gd_pre <- shiny::reactiveValues(i18n = NULL, language = "fr", persona = "reviewer")
  shiny::testServer(mod_preseq_clinic_server, args = list(global_data = gd_pre), {
    session$setInputs(btn_demo_confounded = 1L, btn_demo_balanced = 1L)
    expect_null(design_df_rv())
  })

  # 6. mod_cross_omics_hub_server (register_cross_omics_hub_server)
  hub_pad <- ts_scratchpad_add(ts_scratchpad_new(), c("IL6", "TNF"), source = "manual")
  gd_hub <- shiny::reactiveValues(
    persona = "reviewer",
    language = "fr",
    i18n = NULL,
    gene_scratchpad = hub_pad,
    sc_obj = NULL,
    sc_shared = NULL,
    sc_results = NULL,
    spatial_obj = NULL,
    spatial_results_cache = NULL,
    bulk_obj = NULL
  )
  hub_de <- data.frame(
    gene = c("IL6", "TNF", "TP53", "MYC"),
    log2FoldChange = c(2.5, 1.8, -1.5, 1.2),
    padj = c(0.001, 0.002, 0.003, 0.01),
    stringsAsFactors = FALSE
  )
  hub_srv <- function(input, output, session) {
    register_cross_omics_hub_server(
      input, output, session, gd_hub,
      .tr = identity,
      pip_manual_colors_rv = shiny::reactiveVal(c("#000000")),
      resolve_bulk_de_df = function() hub_de
    )
  }
  shiny::testServer(hub_srv, {
    session$setInputs(conc_upset_pin_btn = 0L, conc_me_pin_top = 0L)
    session$setInputs(conc_upset_pin_btn = 1L, conc_me_pin_top = 1L)
    expect_identical(gd_hub$gene_scratchpad$genes, c("IL6", "TNF"))
  })
})

# --- 4. i18n Translations -----------------------------------------------------

test_that("i18n/translation.json includes all 17 Wave 1 FR/EN keys and preserves Import Donnees", {
  tr_path <- file.path(ts_project_root(), "i18n", "translation.json")
  expect_true(file.exists(tr_path))
  tr_data <- jsonlite::fromJSON(tr_path, simplifyDataFrame = TRUE)
  tbl <- tr_data$translation
  expect_true(is.data.frame(tbl))
  expect_true(all(c("fr", "en") %in% colnames(tbl)))

  expected_pairs <- list(
    c("Plan & Import", "Plan & Import"),
    c("Import de donn\u00e9es", "Data Import"),
    c("Pre-Seq (Pre-Sequencing Clinic)", "Pre-Seq (Pre-Sequencing Clinic)"),
    c("Cross-Omics & Tools", "Cross-Omics & Tools"),
    c("Outils", "Tools"),
    c("Multi-Block (DIABLO / NEMO)", "Multi-Block (DIABLO / NEMO)"),
    c("M\u00e9ta-Analyse Horizontale", "Horizontal Meta-Analysis"),
    c("Panier d'\u00e9tude (Study Cart)", "Study Cart"),
    c("Assistant Bio IA (Local)", "Bio AI Assistant (Local)"),
    c("Activer Assistant Bio IA (Local)", "Enable Bio AI Assistant (Local)"),
    c("Activez ou masquez l'onglet Assistant Bio IA dans Cross-Omics & Tools sans red\u00e9marrage.",
      "Show or hide the Bio AI Assistant tab in Cross-Omics & Tools without restarting."),
    c("Adapter la navbar au persona", "Adapt navbar to persona"),
    c("Adapte la mise en valeur de la barre de navigation selon le profil (Guided / Expert / Reviewer).",
      "Adapts navbar emphasis to the active profile (Guided / Expert / Reviewer)."),
    c("Assistant Bio IA activ\u00e9 dans Cross-Omics & Tools",
      "Bio AI Assistant enabled in Cross-Omics & Tools"),
    c("Assistant Bio IA masqu\u00e9", "Bio AI Assistant hidden"),
    c("S\u00e9lectionnez >= 2 datasets et ex\u00e9cutez la comparaison dans Bulk > Multi-jeux pour activer l'int\u00e9gration multi-blocs.",
      "Select >= 2 datasets and run the comparison in Bulk > Multi-dataset to enable multi-block integration."),
    c("S\u00e9lectionnez >= 2 datasets et ex\u00e9cutez la comparaison dans Bulk > Multi-jeux pour activer la m\u00e9ta-analyse.",
      "Select >= 2 datasets and run the comparison in Bulk > Multi-dataset to enable meta-analysis.")
  )

  for (p in expected_pairs) {
    idx <- which(tbl$fr == p[1L])
    expect_true(length(idx) >= 1L, info = paste("Missing FR key:", p[1L]))
    if (length(idx) >= 1L) {
      expect_identical(tbl$en[idx[1L]], p[2L], info = paste("EN mismatch for FR key:", p[1L]))
    }
  }

  # Legacy key preserved for existing Bulk / Help Guide references
  expect_true("Import Donn\u00e9es" %in% tbl$fr)
})
