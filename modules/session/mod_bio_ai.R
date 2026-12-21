# ==============================================================================
# modules/session/mod_bio_ai.R — W8.2b: Opt-in Bio AI Assistant
# ==============================================================================
# - Strictly opt-in (`enabled = FALSE` by default): zero network calls and zero
#   external payload when off.
# - Privacy-first: attaches only aggregated summary metadata (`bio_ai_redact_summary_context`),
#   never raw count matrices or sample-level PII.
# - Testable via `testServer()` with optional `ask_fn` seam.
# ==============================================================================

mod_bio_ai_ui <- function(id) {
  ns <- NS(id)
  bslib::layout_sidebar(
    fillable = TRUE,
    sidebar = bslib::sidebar(
      width = 340,
      title = .tr("Configuration Bio IA"),
      bslib::input_switch(
        ns("enabled"),
        .tr("Activer l'assistant Bio IA (opt-in)"),
        value = FALSE
      ),
      tags$small(
        class = "text-muted d-block mb-2",
        .tr("Désactivé par défaut. Aucune donnée n'est envoyée sans activation explicite.")
      ),
      hr(class = "my-2"),
      selectInput(
        ns("provider"),
        .tr("Fournisseur IA"),
        choices = c(
          "Local / Hors-ligne (résumé)" = "local_offline",
          "Google Gemini (aisdk)" = "gemini",
          "OpenAI (aisdk)" = "openai",
          "Anthropic Claude (aisdk)" = "anthropic"
        ),
        selected = "local_offline"
      ),
      textInput(
        ns("model"),
        .tr("Modèle"),
        value = "deterministic-summary"
      ),
      passwordInput(
        ns("api_key"),
        .tr("Clé API (session uniquement)"),
        placeholder = "ENV: GEMINI_API_KEY / OPENAI_API_KEY / ANTHROPIC_API_KEY"
      ),
      checkboxGroupInput(
        ns("context_scopes"),
        .tr("Contexte agrégé à joindre"),
        choices = c(
          "Bulk DE" = "bulk",
          "Single-Cell" = "sc",
          "Spatial" = "spatial",
          "Biostat" = "biostat"
        ),
        selected = c("bulk", "sc", "spatial", "biostat")
      )
    ),
    bslib::card(
      fill = TRUE,
      bslib::card_header(
        class = "d-flex justify-content-between align-items-center",
        span(icon("robot"), " ", .tr("Assistant scientifique multi-omiques (W8.2b)")),
        uiOutput(ns("status_badge"))
      ),
      bslib::card_body(
        uiOutput(ns("main_ui"))
      )
    )
  )
}

.bio_ai_collect_global_context <- function(global_data, scopes = c("bulk", "sc", "spatial", "biostat")) {
  scopes <- as.character(scopes %||% character(0))
  bulk_sum <- NULL
  sc_sum <- NULL
  sp_sum <- NULL
  biostat_dec <- NULL

  if ("bulk" %in% scopes && !is.null(global_data$bulk_shared)) {
    bs <- tryCatch(global_data$bulk_shared, error = function(e) NULL)
    if (!is.null(bs)) {
      de_tbl <- tryCatch(bs$de_results, error = function(e) NULL)
      contrast_nm <- tryCatch(bs$active_contrast %||% "N/A", error = function(e) "N/A")
      if (is.data.frame(de_tbl) && nrow(de_tbl) > 0L) {
        lfc_col <- intersect(c("logFC", "log2FoldChange"), colnames(de_tbl))[1L]
        padj_col <- intersect(c("adj.P.Val", "padj"), colnames(de_tbl))[1L]
        sig <- if (!is.na(padj_col)) de_tbl[!is.na(de_tbl[[padj_col]]) & de_tbl[[padj_col]] < 0.05, , drop = FALSE] else de_tbl
        n_up <- if (!is.na(lfc_col)) sum(sig[[lfc_col]] > 0, na.rm = TRUE) else 0L
        n_down <- if (!is.na(lfc_col)) sum(sig[[lfc_col]] < 0, na.rm = TRUE) else 0L
        bulk_sum <- list(contrast = contrast_nm, n_up = n_up, n_down = n_down, top_genes = sig)
      }
    }
  }

  if ("sc" %in% scopes && !is.null(global_data$sc_obj)) {
    sc <- tryCatch(global_data$sc_obj, error = function(e) NULL)
    if (!is.null(sc)) {
      n_cells <- tryCatch(ncol(sc), error = function(e) 0L)
      n_genes <- tryCatch(nrow(sc), error = function(e) 0L)
      cl <- tryCatch({
        md <- sc[[]]
        if ("seurat_clusters" %in% colnames(md)) as.list(table(as.character(md$seurat_clusters))) else NULL
      }, error = function(e) NULL)
      sc_sum <- list(n_cells = n_cells, n_genes = n_genes, clusters = cl, top_markers = NULL)
    }
  }

  if ("spatial" %in% scopes && !is.null(global_data$spatial_obj)) {
    sp <- tryCatch(global_data$spatial_obj, error = function(e) NULL)
    if (!is.null(sp)) {
      sp_sum <- list(
        platform = tryCatch(as.character(attr(sp, "platform") %||% "spatial"), error = function(e) "spatial"),
        n_spots = tryCatch(ncol(sp), error = function(e) 0L),
        n_genes = tryCatch(nrow(sp), error = function(e) 0L),
        domains = NULL
      )
    }
  }

  if ("biostat" %in% scopes && !is.null(global_data$biostat_decision)) {
    biostat_dec <- tryCatch(global_data$biostat_decision, error = function(e) NULL)
  }

  bio_ai_redact_summary_context(
    bulk_summary = bulk_sum,
    sc_summary = sc_sum,
    spatial_summary = sp_sum,
    biostat_decision = biostat_dec
  )
}

mod_bio_ai_server <- function(id, global_data = list(), ask_fn = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    rv <- reactiveValues(
      reply = "",
      mode = "idle",
      provider = "local_offline",
      model = "deterministic-summary",
      error = NULL,
      history = bio_ai_history_new(),
      turn_seq = 0L,
      methods_md = "",
      taint_flags = character(0)
    )

    observeEvent(input$provider, {
      tbl <- bio_ai_providers()
      idx <- match(input$provider, tbl$id)
      if (!is.na(idx)) {
        updateTextInput(session, "model", value = tbl$default_model[idx])
      }
    }, ignoreInit = TRUE)

    current_context <- reactive({
      .bio_ai_collect_global_context(global_data, scopes = input$context_scopes)
    })

    output$status_badge <- renderUI({
      if (!isTRUE(input$enabled)) {
        return(span(class = "badge bg-secondary", .tr("Désactivé (opt-in)")))
      }
      if (identical(rv$mode, "llm")) {
        span(class = "badge bg-success", paste0(rv$provider, " · ", rv$model))
      } else if (identical(rv$mode, "error")) {
        span(class = "badge bg-danger", .tr("Erreur"))
      } else {
        span(class = "badge bg-info text-dark", .tr("Local / Prêt"))
      }
    })

    output$main_ui <- renderUI({
      if (!isTRUE(input$enabled)) {
        return(div(
          class = "p-4 text-center border rounded bg-light",
          icon("shield-halved", class = "fa-2x text-primary mb-2"),
          h5(.tr("Assistant Bio IA (mode opt-in)")),
          p(
            class = "text-muted mx-auto",
            style = "max-width: 620px;",
            .tr("Activez l'interrupteur dans le panneau de gauche pour interroger l'assistant. Seuls des résumés agrégés (gènes de tête, effectifs de clusters) sont utilisés — jamais les matrices brutes.")
          )
        ))
      }

      tagList(
        div(
          class = "d-flex flex-wrap gap-2 mb-3",
          actionButton(ns("quick_bulk"), .tr("Interpréter top gènes Bulk DE"), class = "btn-outline-primary btn-sm"),
          actionButton(ns("quick_sc"), .tr("Résumer clusters Single-Cell"), class = "btn-outline-primary btn-sm"),
          actionButton(ns("quick_spatial"), .tr("Synthèse Spatiale"), class = "btn-outline-primary btn-sm")
        ),
        textAreaInput(
          ns("prompt"),
          .tr("Question scientifique"),
          rows = 3,
          width = "100%",
          placeholder = .tr("Ex. : Quelles voies biologiques expliquent les gènes de tête du contraste actif ?")
        ),
        div(
          class = "d-flex flex-wrap gap-2 mb-3",
          actionButton(ns("ask"), .tr("Analyser avec l'assistant"), icon = icon("paper-plane"), class = "btn-primary"),
          if (length(rv$history$turns) > 0L) {
            actionButton(ns("undo_turn"), .tr("Annuler dernier tour"), icon = icon("rotate-left"), class = "btn-outline-warning")
          },
          actionButton(ns("clear"), .tr("Effacer"), icon = icon("eraser"), class = "btn-outline-secondary")
        ),
        if (length(rv$taint_flags) > 0L) {
          div(
            class = "alert alert-warning py-2 small",
            icon("shield-halved"), " ",
            .tr("Garde de données activée : motifs sensibles neutralisés avant envoi."),
            " (", paste(rv$taint_flags, collapse = ", "), ")"
          )
        },
        if (!is.null(rv$error) && nzchar(rv$error)) {
          div(class = "alert alert-danger", rv$error)
        },
        if (nzchar(rv$reply)) {
          div(
            class = "p-3 border rounded bg-white mb-3",
            shiny::markdown(rv$reply)
          )
        },
        bslib::accordion(
          open = FALSE,
          bslib::accordion_panel(
            .tr("Journal d'analyse & Methods (auto)"),
            div(
              class = "d-flex flex-wrap gap-2 mb-2",
              tags$button(
                type = "button",
                class = "btn btn-outline-primary btn-sm",
                onclick = sprintf(
                  "var el = document.getElementById('%s'); if (el && navigator.clipboard) { navigator.clipboard.writeText(el.innerText || el.textContent || ''); }",
                  ns("methods_preview")
                ),
                icon("copy"), " ", .tr("Copier Methods")
              ),
              downloadButton(ns("dl_methods_md"), .tr("Exporter Methods (.md)"), class = "btn-outline-secondary btn-sm")
            ),
            verbatimTextOutput(ns("methods_preview"))
          ),
          bslib::accordion_panel(
            .tr("Aperçu du contexte JSON agrégé (lecture seule)"),
            verbatimTextOutput(ns("context_preview"))
          )
        )
      )
    })

    output$context_preview <- renderText({
      ctx <- current_context()
      if (!length(ctx)) return("{}")
      jsonlite::toJSON(ctx, auto_unbox = TRUE, pretty = TRUE, null = "null")
    })

    output$methods_preview <- renderText({
      if (!nzchar(rv$methods_md %||% "")) {
        return(.tr("Aucun tour enregistré pour le moment."))
      }
      rv$methods_md
    })

    output$dl_methods_md <- downloadHandler(
      filename = function() {
        paste0("biomentat_ai_methods_", format(Sys.Date(), "%Y%m%d"), ".md")
      },
      content = function(file) {
        txt <- if (nzchar(rv$methods_md %||% "")) {
          rv$methods_md
        } else {
          bio_ai_history_export_methods(rv$history, lang = tryCatch(global_data$lang %||% "fr", error = function(e) "fr"))
        }
        writeLines(enc2utf8(txt), file, useBytes = TRUE)
      }
    )

    observeEvent(input$quick_bulk, {
      updateTextAreaInput(session, "prompt", value = .tr("Interprète les gènes différentiellement exprimés de tête du contraste Bulk actif et propose des vérifications."))
    })
    observeEvent(input$quick_sc, {
      updateTextAreaInput(session, "prompt", value = .tr("Résume la distribution des clusters Single-Cell et suggère les prochaines étapes d'annotation."))
    })
    observeEvent(input$quick_spatial, {
      updateTextAreaInput(session, "prompt", value = .tr("Synthétise les métriques du jeu Spatial actif et les domaines détectés."))
    })

    observeEvent(input$undo_turn, {
      res_undo <- bio_ai_history_undo_turn(rv$history)
      rv$history <- res_undo$history
      lang_now <- tryCatch(global_data$lang %||% "fr", error = function(e) "fr")
      n_left <- length(rv$history$turns)
      if (n_left > 0L) {
        rv$reply <- rv$history$turns[[n_left]]$reply %||% ""
      } else {
        rv$reply <- ""
        rv$mode <- "idle"
      }
      rv$methods_md <- bio_ai_history_export_methods(rv$history, lang = lang_now)
    })

    observeEvent(input$clear, {
      rv$reply <- ""
      rv$error <- NULL
      rv$mode <- "idle"
      rv$history <- bio_ai_history_new()
      rv$methods_md <- ""
      rv$taint_flags <- character(0)
      updateTextAreaInput(session, "prompt", value = "")
    })

    observeEvent(input$ask, {
      req(isTRUE(input$enabled))
      q <- trimws(as.character(input$prompt %||% "")[1L])
      if (!nzchar(q)) {
        rv$error <- .tr("Veuillez saisir une question avant d'envoyer.")
        return()
      }
      rv$error <- NULL
      ctx <- isolate(current_context())
      if (exists("bio_ai_taint_check", mode = "function")) {
        tc <- bio_ai_taint_check(ctx)
        rv$taint_flags <- tc$flags %||% character(0)
        ctx <- tc$sanitized_context
      } else {
        rv$taint_flags <- character(0)
      }
      lang_now <- tryCatch(global_data$lang %||% "fr", error = function(e) "fr")
      runner <- if (is.function(ask_fn)) ask_fn else bio_ai_ask
      res <- runner(
        user_prompt = q,
        provider = input$provider %||% "local_offline",
        model = input$model,
        api_key = input$api_key,
        context_summary = ctx,
        lang = lang_now
      )
      rv$mode <- res$mode %||% "local_offline"
      rv$provider <- res$provider %||% "local_offline"
      rv$model <- res$model %||% "deterministic-summary"
      if (isTRUE(res$ok)) {
        rv$reply <- res$text %||% ""
        rv$error <- NULL
        rv$turn_seq <- as.integer(rv$turn_seq) + 1L
        rv$history <- bio_ai_history_push(
          rv$history,
          turn_id = paste0("t", rv$turn_seq),
          user_prompt = q,
          reply = rv$reply,
          action_meta = list(provider = rv$provider, model = rv$model)
        )
        rv$methods_md <- bio_ai_history_export_methods(rv$history, lang = lang_now)
      } else {
        rv$reply <- ""
        rv$error <- res$error %||% .tr("Erreur inconnue de l'assistant.")
      }
    })

    invisible(rv)
  })
}
