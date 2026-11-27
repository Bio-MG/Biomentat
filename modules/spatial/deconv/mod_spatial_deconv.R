# =============================================================================
# modules/spatial/deconv/mod_spatial_deconv.R — ORCHESTRATOR
# =============================================================================
# Phase 2 refactor: the former ~1008-line monolithic file is now split into:
#   mod_spatial_deconv_ui.R        — all UI builders
#   mod_spatial_deconv_reference.R — .deconv_reference_server()
#   mod_spatial_deconv_refviz.R    — .deconv_refviz_server()
#   mod_spatial_deconv_outputs.R   — .deconv_outputs_server()
#   This file                      — orchestrator (wires sub-servers, owns
#                                    the deconv task dispatch + result handling)
#
# The mirai deconv task body lives in R/utils_spatial_deconv_tasks.R
# (run_spatial_deconv_body), preloaded into every daemon.
#
# State contract (shared_rv):
#   WRITE : shared_rv$deconv_props, shared_rv$deconv_params
# =============================================================================

RCTD_CELL_MIN_INSTANCE <- if (exists("TS_RCTD_MIN_CELLS_PER_TYPE")) TS_RCTD_MIN_CELLS_PER_TYPE else 25L
LABEL_TRANSFER_MIN_SHARED_GENES <- 50L

mod_spatial_deconv_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Session-scoped scalar translation (plain strings, never HTML spans).
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── i18n: push translated labels/choices for build-time-frozen inputs on
    # every language change (values NEVER change; selection is preserved).
    # The bslib task buttons cannot be relabelled server-side
    # (update_task_button() has no label argument) — they keep their
    # client-side JS-shim translation from i18n$t() at build time.
    observeEvent(global_data$language, {
      updateRadioButtons(session, "mode",
        label = .tr("Méthode"),
        choices = stats::setNames(
          c("rctd", "labeltransfer", "stdeconvolve"),
          c(.tr("Avec référence scRNA-seq (RCTD)"),
            .tr("Transfert d'ancres (Label Transfer, Seurat)"),
            .tr("Sans référence (LDA, type STdeconvolve)"))))
      updateNumericInput(session, "rctd_n_hvg",
                         label = .tr("Max gènes (HVG) avant RCTD (RAM/vitesse)"))
      updateRadioButtons(session, "lt_norm_method",
        label = .tr("Normalisation"),
        choices = stats::setNames(
          c("lognorm", "sct"),
          c(.tr("LogNormalize (rapide, recommande CPU)"),
            .tr("SCTransform (vignette Seurat, plus lent)"))))
      updateNumericInput(session, "lt_ncells",
                         label = .tr("Cellules pour l'apprentissage SCTransform (ncells)"))
      updateNumericInput(session, "lt_npcs",
                         label = .tr("Composantes PCA (requete spatiale)"))
      updateNumericInput(session, "n_topics",
                         label = .tr("Nombre de types cellulaires (K)"))
      updateNumericInput(session, "n_top_od",
                         label = .tr("Gènes surdisperses maximum (vitesse)"))
      updateSelectInput(session, "ref_viz_reduction", label = .tr("Reduction"))
      updateCheckboxInput(session, "ref_viz_interactive",
                          label = .tr("Vue interactive (Plotly)"))
    }, ignoreInit = TRUE)

    log_file <- spatial_log_path(session, "deconv")
    tracker  <- create_reactive_tracker(session, log_file)
    last_deconv_mode <- reactiveVal(NULL)

    # ── Sub-server 1: Reference state & preparation ───────────────────────
    ref <- .deconv_reference_server(input, output, session, ns, global_data, shared_rv)

    # ── Sub-server 2: Reference UMAP/PCA preview ──────────────────────────
    .deconv_refviz_server(
      input, output, session, ns, global_data, shared_rv,
      ref_state = ref$ref_state,
      input_ref_celltype_col = reactive(input$ref_celltype_col)
    )

    # ── Sub-server 3: Result outputs (bar plot, DT, colocalisation) ───────
    .deconv_outputs_server(input, output, session, ns, global_data, shared_rv)

    observe({
      mode_val <- input$mode %||% "rctd"
      needs_ref <- mode_val %in% c("rctd", "labeltransfer")
      has_spatial <- !is.null(global_data$spatial_obj$bpcells_dir) &&
        !is.null(global_data$spatial_obj$coords)
      ref_ready <- isTRUE(ref$reference_is_ready())
      has_local_viz_ref <- !is.null(ref$ref_state$obj) &&
        !is.null(input$ref_celltype_col) && nzchar(input$ref_celltype_col)
      can_ref_viz <- needs_ref && (isTRUE(ref$using_shared_ref()) || has_local_viz_ref)

      shinyjs::toggleState("ref_file", condition = needs_ref)
      shinyjs::toggleState("btn_ref_viz", condition = can_ref_viz)
      shinyjs::toggleState("btn_deconv", condition = has_spatial && (!needs_ref || ref_ready))
    })

    # ── Main deconvolution task (calls shared body) ───────────────────────
    deconv_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    deconv_task <- ExtendedTask$new(function(bpcells_dir, pass_idx, coords, mode,
                                              ref_path, n_topics, n_top_od,
                                              lt_npcs, lt_norm_method, lt_ncells,
                                              min_shared_genes, rctd_n_hvg, log_file) {
      m <- mirai::mirai(
        {
          run_spatial_deconv_body(
            bpcells_dir = bpcells_dir, pass_idx = pass_idx, coords = coords,
            mode = mode, ref_path = ref_path, n_topics = n_topics,
            n_top_od = n_top_od, lt_npcs = lt_npcs, lt_norm_method = lt_norm_method,
            lt_ncells = lt_ncells, min_shared_genes = min_shared_genes,
            rctd_n_hvg = rctd_n_hvg, log_file = log_file
          )
        },
        bpcells_dir = bpcells_dir, pass_idx = pass_idx, coords = coords, mode = mode,
        ref_path = ref_path, n_topics = n_topics, n_top_od = n_top_od,
        lt_npcs = lt_npcs, lt_norm_method = lt_norm_method, lt_ncells = lt_ncells,
        min_shared_genes = min_shared_genes, rctd_n_hvg = rctd_n_hvg, log_file = log_file,
        .timeout = switch(mode,
                          "labeltransfer" = LABEL_TRANSFER_TIMEOUT_MS,
                          "rctd"          = RCTD_TIMEOUT_MS,
                          MIRAI_TASK_TIMEOUT_MS)
      )
      if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(deconv_handle, m) else m
    })
    bslib::bind_task_button(deconv_task, "btn_deconv")
    observe({
      shinyjs::toggle("btn_cancel_deconv", condition = identical(deconv_task$status(), "running"))
    })
    observeEvent(input$btn_cancel_deconv, {
      if (exists("ts_async_handle_cancel", mode = "function")) ts_async_handle_cancel(deconv_handle)
      write_mirai_log(log_file, "ANNULE par l'utilisateur.")
      showNotification(.tr("\u26d4 D\u00e9convolution annul\u00e9e."), type = "warning", duration = 6)
    })

    # ── Dispatch button ───────────────────────────────────────────────────
    observeEvent(input$btn_deconv, {
      req(global_data$spatial_obj$bpcells_dir, global_data$spatial_obj$coords)

      if (input$mode %in% c("rctd", "labeltransfer")) {
        if (!ref$reference_is_ready()) {
          reason <- if (ref$using_shared_ref()) {
            .tr("référence partagée introuvable ou invalide -- réimportez-la depuis l'onglet Import > Spatial")
          } else {
            switch(ref$ref_state$status,
              "empty"   = .tr("Aucune référence chargée (section 'Référence scRNA-seq')"),
              "loading" = .tr("chargement de la référence encore en cours -- patientez puis reessayez"),
              "error"   = sprintf(.tr("la référence a echoue au chargement (%s)"),
                                  ref$ref_state$message %||% .tr("cause inconnue")),
              "loaded"  = if (is.null(input$ref_celltype_col) || !nzchar(input$ref_celltype_col)) {
                .tr("aucune colonne 'type cellulaire' sélectionnée")
              } else {
                .tr("reference pas encore preparee -- cliquez '1) Preparer la reference (disque)' puis reessayez")
              },
              .tr("cause inconnue")
            )
          }
          showNotification(paste(.tr("Chargez d'abord une référence scRNA-seq complete :"), reason),
                            type = "warning", duration = 14)
          return()
        }
      }

      if (identical(input$mode, "rctd")) {
        ref_check <- tryCatch(readRDS(ref$effective_ref_path()), error = function(e) NULL)
        if (is.null(ref_check)) {
          showNotification(.tr("Référence introuvable ou illisible — réimportez le fichier de référence."),
                            type = "error", duration = 8)
          return()
        }
        tab <- table(as.character(ref_check$cell_types))
        too_small <- names(tab)[tab < RCTD_CELL_MIN_INSTANCE]
        if (length(too_small) > 0) {
          showNotification(.t_fmt(
            .tr("RCTD nécessite au moins {min_cells} cellules par type dans la référence. Type(s) insuffisant(s) : {bad_types}. "),
            min_cells = RCTD_CELL_MIN_INSTANCE,
            bad_types = paste(sprintf("%s (%d)", too_small, as.integer(tab[too_small])), collapse = ", ")
          ), type = "error", duration = 14)
          showNotification(
            if (ref$using_shared_ref()) {
              .tr(paste0(
               "Repréparez la référence partagée depuis l'onglet Import > Spatial (case 'Fusionner/exclure les ",
               "types rares') avant de relancer."))
            } else {
              .tr(paste0(
               "Cochez 'Fusionner/exclure les types rares' (sidebar) puis cliquez à nouveau '1) Préparer la ",
               "référence' avant de relancer."))
            },
            type = "warning", duration = 14)
          return()
        }
      }

      # Garde pool (diagnostic live 2026-11-12 : 4 journaux deconv à 0 octet) :
      # armer + vérifier avant dispatch ; sans pool, notification honnête et pas de reset_log.
      if (!ts_mirai_pool_available(ensure_fn = ensure_app_daemons)) {
        showNotification(.tr("Pool mirai indisponible — relancez l'application."),
                         type = "error", duration = 10)
        return()
      }

      last_deconv_mode(input$mode)
      reset_log(log_file)
      shared_rv$deconv_params <- list(
        mode = input$mode,
        ref_path = if (input$mode %in% c("rctd", "labeltransfer")) ref$effective_ref_path() else NULL,
        ref_source_label = if (input$mode %in% c("rctd", "labeltransfer")) {
          if (ref$using_shared_ref()) "reference partagee (Import > Spatial)" else "upload local (session)"
        } else NULL,
        n_topics = input$n_topics, n_top_od = input$n_top_od,
        lt_npcs = input$lt_npcs, lt_norm_method = input$lt_norm_method, lt_ncells = input$lt_ncells,
        rctd_n_hvg = input$rctd_n_hvg %||% DECONV_DEFAULT_N_HVG
      )
      deconv_task$invoke(
        bpcells_dir      = global_data$spatial_obj$bpcells_dir,
        pass_idx         = shared_rv$qc_pass_idx,
        coords           = global_data$spatial_obj$coords,
        mode             = input$mode,
        ref_path         = ref$effective_ref_path(),
        n_topics         = input$n_topics,
        n_top_od         = input$n_top_od %||% 1000,
        lt_npcs          = input$lt_npcs %||% 30,
        lt_norm_method   = input$lt_norm_method %||% "lognorm",
        lt_ncells        = input$lt_ncells %||% 3000,
        min_shared_genes = LABEL_TRANSFER_MIN_SHARED_GENES,
        rctd_n_hvg       = input$rctd_n_hvg %||% DECONV_DEFAULT_N_HVG,
        log_file         = log_file
      )
    })

    # ── Task status handling ──────────────────────────────────────────────
    observeEvent(deconv_task$status(), {
      if (deconv_task$status() == "success") {
        h <- get0("deconv_handle", inherits = TRUE)
        if (!is.null(h) && exists("ts_async_handle_clear", mode = "function")) ts_async_handle_clear(h)
        shared_rv$deconv_props <- deconv_task$result()
        if (is.function(global_data$session_checkpoint_publish)) global_data$session_checkpoint_publish("deconv_complete", layer2_extras = list(deconv_props = shared_rv$deconv_props))  # ASR-WIRING : point de pose (contrat SESSION_CHECKPOINT_RESTORE_CONTRACT.md §3.1)
        showNotification(.tr("Deconvolution terminée."), type = "message", duration = 5)
      } else if (deconv_task$status() == "error") {
        h <- get0("deconv_handle", inherits = TRUE)
        if (!is.null(h) && exists("ts_async_handle_is_cancelled", mode = "function") &&
            ts_async_handle_is_cancelled(h)) {
          return()
        }
        # Journal honnête (cf. mod_spatial_deconv_refviz.R — diagnostic
        # 2026-11-12 : « voir le log » pointait sur un fichier vide) : un
        # daemon mort n'a rien écrit — c'est le côté app qui journalise
        # l'erreur RÉELLE de la tâche, horodatée, pour le tracker.
        err_txt <- tryCatch(conditionMessage(deconv_task$result()),
                            error = function(e) conditionMessage(e))
        write_mirai_log(log_file, paste0("ECHEC : ", err_txt))
        ceiling_txt <- switch(last_deconv_mode() %||% "?",
                              "labeltransfer" = "45 min",
                              "rctd"          = "40 min",
                              "20 min")
        showNotification(.t_fmt(
          .tr("Erreur (ou depassement du délai de {ceiling}) pendant la deconvolution — voir le log. Essayez 'Reinitialiser les daemons' dans l'entete Spatial puis relancez."),
          ceiling = ceiling_txt
        ), type = "error", duration = 12)
      }
    })

    output$deconv_progress_text <- renderText({
      global_data$language  # i18n: re-render on language switch
      lines <- tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })
  })
}