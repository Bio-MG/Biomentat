# ==============================================================================
# tools/pkg_skeleton/R/persona_shell.R
# P1.1 (Pilier #5) — Shell adaptatif 3-Personas (Option X, pure R logic)
#
# Zero Shiny calls (C2 compliant). Controls persona normalization, server-side
# reviewer read-only predicate, 5-step Guided stepper metadata & status, and
# declarative CSS for <body data-persona="guided|expert|reviewer">.
# ==============================================================================

TS_PERSONAS <- c("guided", "expert", "reviewer")
TS_DEFAULT_PERSONA <- "expert"

TS_APP_MODE_THEMES <- c(
  "clean_light",
  "publication_crisp",
  "bio_slate",
  "high_contrast",
  "warm_paper"
)
TS_DEFAULT_APP_MODE_THEME <- "clean_light"

#' Normalize a persona identifier to one of TS_PERSONAS
#' @param x Character scalar (or NULL).
#' @return One of "guided", "expert", "reviewer".
ts_normalize_persona <- function(x) {
  if (is.null(x) || length(x) == 0L || !is.character(x)) {
    return(TS_DEFAULT_PERSONA)
  }
  val <- tolower(trimws(x[[1L]]))
  if (is.na(val) || !(val %in% TS_PERSONAS)) {
    return(TS_DEFAULT_PERSONA)
  }
  val
}

#' Check whether the current session is locked in Reviewer Read-Only mode
#' @param global_data reactiveValues or list holding $persona.
#' @return Logical scalar (TRUE only when persona == "reviewer").
is_reviewer_readonly <- function(global_data) {
  if (is.null(global_data)) return(FALSE)
  p <- tryCatch(state_get(global_data, "persona"), error = function(e) NULL)
  identical(ts_normalize_persona(p), "reviewer")
}

#' Canonical 5-step linear workflow metadata for the Guided persona
#' @return data.frame with step, id, label_fr, label_en, desc_fr, desc_en, nav_target.
ts_guided_steps <- function() {
  data.frame(
    step = 1L:5L,
    id = c("import", "qc", "compare", "interpret", "export"),
    label_fr = c(
      "1. Importer",
      "2. QC & Filtrage",
      "3. Comparer (DE)",
      "4. Interpr\u00e9ter",
      "5. Exporter"
    ),
    label_en = c(
      "1. Import",
      "2. QC & Filtering",
      "3. Compare (DE)",
      "4. Interpret",
      "5. Export"
    ),
    desc_fr = c(
      "Charger un jeu Bulk, Single-Cell ou Spatial",
      "Contr\u00f4le qualit\u00e9, filtrage et normalisation",
      "Analyse diff\u00e9rentielle ou marqueurs de clusters",
      "Voies m\u00e9taboliques, enrichissement et figures",
      "Rapport reproductible et export des r\u00e9sultats"
    ),
    desc_en = c(
      "Load a Bulk, Single-Cell, or Spatial dataset",
      "Quality control, filtering, and normalization",
      "Differential expression or cluster markers",
      "Pathway enrichment and publication figures",
      "Reproducible report and result exports"
    ),
    nav_target = c(
      "tab_import_bulk",
      "tab_bulk",
      "tab_bulk",
      "tab_bulk",
      "tab_bulk"
    ),
    stringsAsFactors = FALSE
  )
}

#' Compute step completion status for the Guided 5-step stepper
#' @param global_data reactiveValues or list (NULL-safe).
#' @return Character vector of length 5 with values "done", "active", "pending".
ts_guided_step_status <- function(global_data) {
  out <- rep("pending", 5L)
  if (is.null(global_data)) {
    out[1L] <- "active"
    return(out)
  }
  safe_get <- function(env, key) {
    if (is.null(env)) return(NULL)
    tryCatch(env[[key]], error = function(e) NULL)
  }
  has_bulk <- !is.null(safe_get(global_data, "bulk_obj"))
  has_sc   <- !is.null(safe_get(global_data, "sc_obj"))
  has_sp   <- !is.null(safe_get(global_data, "spatial_obj"))
  has_data <- has_bulk || has_sc || has_sp

  bulk_rv <- safe_get(global_data, "bulk_shared_rv")
  sc_rv   <- safe_get(global_data, "sc_shared")

  has_qc <- !is.null(safe_get(bulk_rv, "vst_mat")) ||
    !is.null(safe_get(sc_rv, "qc_snapshot")) ||
    has_sp

  contrasts_val <- safe_get(bulk_rv, "contrasts")
  has_de <- (is.list(contrasts_val) && length(contrasts_val) > 0L) ||
    !is.null(safe_get(sc_rv, "markers_data"))

  has_interp <- !is.null(safe_get(bulk_rv, "pathway_results")) ||
    !is.null(safe_get(sc_rv, "pathway_results"))

  has_export <- !is.null(safe_get(bulk_rv, "last_export")) ||
    has_interp

  done_flags <- c(has_data, has_qc, has_de, has_interp, has_export)
  out[done_flags] <- "done"
  first_pending <- which(!done_flags)[1L]
  if (!is.na(first_pending)) {
    out[first_pending] <- "active"
  }
  out
}

#' Declarative CSS driving <body data-persona="guided|expert|reviewer">
#' @return Character scalar CSS block.
ts_persona_css <- function() {
  paste(
    "#ts-guided-stepper, #ts-reviewer-banner { display: none; }",
    "body[data-persona=\"expert\"] #ts-guided-stepper,",
    "body[data-persona=\"expert\"] #ts-reviewer-banner { display: none !important; }",
    "body[data-persona=\"guided\"] #ts-guided-stepper {",
    "  display: flex !important; align-items: center; justify-content: center;",
    "  gap: 0.45rem; flex-wrap: wrap; padding: 0.35rem 0.75rem;",
    "  background: var(--bs-body-bg); border-bottom: 1px solid var(--bs-border-color);",
    "  font-size: 0.82rem;",
    "}",
    "body[data-persona=\"guided\"] .ts-expert-only { display: none !important; }",
    ".ts-step-pill {",
    "  display: inline-flex; align-items: center; gap: 0.35rem;",
    "  padding: 0.22rem 0.65rem; border-radius: 999px;",
    "  text-decoration: none !important; border: 1px solid var(--bs-border-color);",
    "  color: var(--bs-body-color); background: var(--bs-tertiary-bg);",
    "}",
    ".ts-step-pill.ts-step-done {",
    "  border-color: var(--bs-success); color: var(--bs-success-text-emphasis, #0f5132);",
    "  background: var(--bs-success-bg-subtle, #d1e7dd);",
    "}",
    ".ts-step-pill.ts-step-active {",
    "  border-color: var(--bs-primary); color: var(--bs-primary-text-emphasis, #084298);",
    "  background: var(--bs-primary-bg-subtle, #cfe2ff); font-weight: 600;",
    "}",
    ".ts-step-sep { color: var(--bs-secondary-color); font-size: 0.75rem; }",
    "body[data-persona=\"reviewer\"] #ts-reviewer-banner {",
    "  display: flex !important; align-items: center; gap: 0.6rem;",
    "  padding: 0.35rem 0.9rem; background: #fff3cd; color: #664d03;",
    "  border-bottom: 1px solid #ffecb5; font-size: 0.84rem; font-weight: 500;",
    "}",
    "body[data-persona=\"reviewer\"] #purge_data_btn,",
    "body[data-persona=\"reviewer\"] #reset_app,",
    "body[data-persona=\"reviewer\"] #apply_ram_settings,",
    "body[data-persona=\"reviewer\"] #drug_repurposing-btn_import_cart,",
    "body[data-persona=\"reviewer\"] #drug_repurposing-btn_load_demo,",
    "body[data-persona=\"reviewer\"] #drug_repurposing-byo_library_file,",
    "body[data-persona=\"reviewer\"] .btn-file:has(#drug_repurposing-byo_library_file),",
    "body[data-persona=\"reviewer\"] #drug_repurposing-btn_run_conn,",
    "body[data-persona=\"reviewer\"] #drug_repurposing-btn_run_tf,",
    "body[data-persona=\"reviewer\"] #scratchpad_add_btn,",
    "body[data-persona=\"reviewer\"] #scratchpad_clear_btn,",
    "body[data-persona=\"reviewer\"] #cart_pin_sc_cluster,",
    "body[data-persona=\"reviewer\"] #cart_pin_spatial_roi,",
    "body[data-persona=\"reviewer\"] #cart_pin_bulk_sig,",
    "body[data-persona=\"reviewer\"] #bio_ai-probe_local,",
    "body[data-persona=\"reviewer\"] #bio_ai-mcp_propose_run,",
    "body[data-persona=\"reviewer\"] #bio_ai-approve_action,",
    "body[data-persona=\"reviewer\"] #bio_ai-reject_action,",
    "body[data-persona=\"reviewer\"] #bio_ai-ask,",
    "body[data-persona=\"reviewer\"] #bio_ai-clear,",
    "body[data-persona=\"reviewer\"] #bio_ai-undo_turn,",
    "body[data-persona=\"reviewer\"] #preseq_clinic-btn_demo_confounded,",
    "body[data-persona=\"reviewer\"] #preseq_clinic-btn_demo_balanced,",
    "body[data-persona=\"reviewer\"] #preseq_clinic-design_csv,",
    "body[data-persona=\"reviewer\"] .btn-file:has(#preseq_clinic-design_csv),",
    "body[data-persona=\"reviewer\"] #conc_upset_pin_btn,",
    "body[data-persona=\"reviewer\"] #conc_me_pin_top,",
    "body[data-persona=\"reviewer\"] #bulk-multi-run,",
    "body[data-persona=\"reviewer\"] #bulk-multi-run_multiblock,",
    "body[data-persona=\"reviewer\"] #bulk-multi-run_subcell,",
    "body[data-persona=\"reviewer\"] .ts-mutating-action {",
    "  opacity: 0.45 !important; pointer-events: none !important;",
    "}",
    ".ts-guided-cross-badge { display: none; }",
    "body[data-persona=\"guided\"][data-persona-adaptive-nav=\"true\"] .ts-guided-cross-badge {",
    "  display: inline-block; font-size: 0.65rem; vertical-align: middle;",
    "}",
    "body[data-persona=\"guided\"][data-persona-adaptive-nav=\"true\"] #main_nav a.dropdown-toggle[data-value=\"nav_plan_import\"],",
    "body[data-persona=\"guided\"][data-persona-adaptive-nav=\"true\"] #main_nav a[data-value=\"tab_sc\"],",
    "body[data-persona=\"guided\"][data-persona-adaptive-nav=\"true\"] #main_nav a[data-value=\"tab_bulk\"],",
    "body[data-persona=\"guided\"][data-persona-adaptive-nav=\"true\"] #main_nav a[data-value=\"tab_spatial\"] {",
    "  font-weight: 600; border-bottom: 2px solid var(--bs-primary);",
    "}",
    "body[data-persona=\"guided\"][data-persona-adaptive-nav=\"true\"] #main_nav a.dropdown-toggle[data-value=\"nav_cross_omics\"] {",
    "  opacity: 0.85;",
    "}",
    sep = "\n"
  )
}

#' Theme presets metadata for LatchBio-style code-hidden App Mode (A-AI-09)
#' @return data.frame with id, label_fr, label_en, bg, card_bg, text_color, accent, border, font_stack.
ts_app_mode_themes <- function() {
  data.frame(
    id = TS_APP_MODE_THEMES,
    label_fr = c(
      "Clair \u00e9pur\u00e9",
      "Publication nette",
      "Ardoise Bio",
      "Contraste \u00e9lev\u00e9",
      "Papier chaud"
    ),
    label_en = c(
      "Clean Light",
      "Publication Crisp",
      "Bio Slate",
      "High Contrast",
      "Warm Paper"
    ),
    bg = c(
      "#F8FAFC",
      "#FFFFFF",
      "#0F172A",
      "#FFFFFF",
      "#FAF7F2"
    ),
    card_bg = c(
      "#FFFFFF",
      "#FFFFFF",
      "#1E293B",
      "#FFFFFF",
      "#FFFDF9"
    ),
    text_color = c(
      "#0F172A",
      "#111827",
      "#F1F5F9",
      "#000000",
      "#1C1917"
    ),
    accent = c(
      "#2563EB",
      "#0F766E",
      "#38BDF8",
      "#0000CC",
      "#B45309"
    ),
    border = c(
      "#E2E8F0",
      "#D1D5DB",
      "#334155",
      "#000000",
      "#E7E0D6"
    ),
    font_stack = c(
      "'Inter', 'Segoe UI', system-ui, -apple-system, sans-serif",
      "'Helvetica Neue', Arial, 'Liberation Sans', sans-serif",
      "'Inter', 'Segoe UI', system-ui, sans-serif",
      "'Segoe UI', Arial, sans-serif",
      "'Georgia', 'Source Serif 4', 'Times New Roman', serif"
    ),
    stringsAsFactors = FALSE
  )
}

#' Normalize an App Mode theme preset ID to one of TS_APP_MODE_THEMES
#' @param theme_id Character scalar (or NULL).
#' @return One of TS_APP_MODE_THEMES (defaults to "clean_light").
ts_app_mode_normalize <- function(theme_id) {
  if (is.null(theme_id) || length(theme_id) == 0L || !is.character(theme_id)) {
    return(TS_DEFAULT_APP_MODE_THEME)
  }
  val <- tolower(trimws(theme_id[[1L]]))
  if (is.na(val) || !(val %in% TS_APP_MODE_THEMES)) {
    return(TS_DEFAULT_APP_MODE_THEME)
  }
  val
}

#' Declarative CSS driving <body data-app-mode="on|off" data-app-theme="<id>">
#' @return Character scalar CSS block.
ts_app_mode_css <- function() {
  themes <- ts_app_mode_themes()
  theme_blocks <- vapply(seq_len(nrow(themes)), function(i) {
    sprintf(
      paste(
        "body[data-app-mode=\"on\"][data-app-theme=\"%s\"] {",
        "  --ts-app-bg: %s;",
        "  --ts-app-card-bg: %s;",
        "  --ts-app-text: %s;",
        "  --ts-app-accent: %s;",
        "  --ts-app-border: %s;",
        "  --ts-app-font: %s;",
        "  --bs-body-bg: %s;",
        "  --bs-body-color: %s;",
        "  --bs-card-bg: %s;",
        "  --bs-border-color: %s;",
        "  --bs-primary: %s;",
        "}",
        sep = "\n"
      ),
      themes$id[i],
      themes$bg[i],
      themes$card_bg[i],
      themes$text_color[i],
      themes$accent[i],
      themes$border[i],
      themes$font_stack[i],
      themes$bg[i],
      themes$text_color[i],
      themes$card_bg[i],
      themes$border[i],
      themes$accent[i]
    )
  }, character(1L))

  paste(
    "#ts-app-mode-exit-pill { display: none !important; }",
    "body[data-app-mode=\"off\"] #ts-app-mode-exit-pill { display: none !important; }",
    "body[data-app-mode=\"on\"] #drive_badge,",
    "body[data-app-mode=\"on\"] #drive_not_selected_note,",
    "body[data-app-mode=\"on\"] #ts-utility-dock,",
    "body[data-app-mode=\"on\"] .ts-dev-chrome,",
    "body[data-app-mode=\"on\"] #conc_repro_code_pre,",
    "body[data-app-mode=\"on\"] #conc_r_history_pre,",
    "body[data-app-mode=\"on\"] .ts-dev-only {",
    "  display: none !important;",
    "}",
    "body[data-app-mode=\"on\"] #app_mode_enabled {",
    "  display: inline-block !important;",
    "  visibility: visible !important;",
    "  pointer-events: auto !important;",
    "}",
    "body[data-app-mode=\"on\"] #ts-app-mode-exit-pill {",
    "  display: inline-flex !important;",
    "  align-items: center;",
    "  gap: 0.45rem;",
    "  position: fixed;",
    "  bottom: 14px;",
    "  right: 18px;",
    "  z-index: 1055;",
    "  padding: 0.3rem 0.7rem;",
    "  border-radius: 999px;",
    "  background: var(--ts-app-card-bg, #ffffff);",
    "  color: var(--ts-app-text, #0f172a);",
    "  border: 1px solid var(--ts-app-accent, #2563eb);",
    "  box-shadow: 0 4px 14px rgba(15, 23, 42, 0.16);",
    "  font-size: 0.82rem;",
    "  font-family: var(--ts-app-font, inherit);",
    "}",
    "body[data-app-mode=\"on\"] {",
    "  background-color: var(--ts-app-bg, #F8FAFC) !important;",
    "  color: var(--ts-app-text, #0F172A) !important;",
    "  font-family: var(--ts-app-font, inherit);",
    "}",
    "body[data-app-mode=\"on\"] .bslib-page-main,",
    "body[data-app-mode=\"on\"] .tab-pane > .bslib-sidebar-layout > .main {",
    "  background-color: var(--ts-app-bg, #F8FAFC);",
    "}",
    "body[data-app-mode=\"on\"] .card,",
    "body[data-app-mode=\"on\"] .bslib-card {",
    "  background-color: var(--ts-app-card-bg, #FFFFFF);",
    "  color: var(--ts-app-text, #0F172A);",
    "  border-color: var(--ts-app-border, #E2E8F0);",
    "  box-shadow: 0 1px 4px rgba(15, 23, 42, 0.06);",
    "}",
    "body[data-app-mode=\"on\"] .card > .card-header {",
    "  border-bottom-color: var(--ts-app-border, #E2E8F0);",
    "}",
    "body[data-app-mode=\"on\"] .shiny-plot-output,",
    "body[data-app-mode=\"on\"] .plotly.html-widget {",
    "  border-radius: 6px;",
    "}",
    "body[data-app-mode=\"on\"][data-app-theme=\"bio_slate\"] .navbar,",
    "body[data-app-mode=\"on\"][data-app-theme=\"bio_slate\"] .bslib-sidebar-layout > .sidebar {",
    "  background-color: #1E293B !important;",
    "  color: #F1F5F9 !important;",
    "  border-color: #334155 !important;",
    "}",
    "body[data-app-mode=\"on\"][data-app-theme=\"bio_slate\"] .form-control,",
    "body[data-app-mode=\"on\"][data-app-theme=\"bio_slate\"] .form-select,",
    "body[data-app-mode=\"on\"][data-app-theme=\"bio_slate\"] .selectize-input {",
    "  background-color: #0F172A;",
    "  color: #F1F5F9;",
    "  border-color: #475569;",
    "}",
    "body[data-app-mode=\"on\"][data-app-theme=\"high_contrast\"] .card,",
    "body[data-app-mode=\"on\"][data-app-theme=\"high_contrast\"] .bslib-card {",
    "  border-width: 2px;",
    "  box-shadow: none;",
    "}",
    paste(theme_blocks, collapse = "\n"),
    sep = "\n"
  )
}
