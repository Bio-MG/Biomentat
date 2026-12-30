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
