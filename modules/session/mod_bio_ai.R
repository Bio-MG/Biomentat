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
  .tr_str <- function(k) {
    if (exists(".tr_plain", mode = "function")) return(.tr_plain(k))
    as.character(k)[1L]
  }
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
        choices = stats::setNames(
          c("local_offline", "ollama", "lm_studio", "gemini", "openai", "anthropic"),
          c(
            .tr_str("Local / Hors-ligne (résumé)"),
            "Ollama (100% local)",
            "LM Studio (100% local)",
            "Google Gemini (aisdk)",
            "OpenAI (aisdk)",
            "Anthropic Claude (aisdk)"
          )
        ),
        selected = "local_offline"
      ),
      selectizeInput(
        ns("model"),
        .tr("Modèle"),
        choices = c("deterministic-summary"),
        selected = "deterministic-summary",
        options = list(create = TRUE, placeholder = .tr("Sélectionner ou saisir un modèle"))
      ),
      textInput(
        ns("local_endpoint"),
        .tr("Endpoint local (loopback uniquement)"),
        value = "http://127.0.0.1:11434"
      ),
      actionButton(
        ns("probe_local"),
        .tr("Tester serveur local"),
        icon = icon("plug"),
        class = "btn-outline-info btn-sm w-100 mb-2"
      ),
      uiOutput(ns("probe_status")),
      checkboxInput(
        ns("allow_external"),
        .tr("Autoriser API externe (opt-in)"),
        value = FALSE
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
      ),
      hr(class = "my-2"),
      radioButtons(
        ns("ai_mode"),
        .tr("Mode assistant"),
        choices = stats::setNames(
          c("ask", "plan", "agent", "report"),
          c(.tr_str("Ask (lecture seule)"),
            .tr_str("Plan (liste d'étapes)"),
            .tr_str("Agent (outils MCP)"),
            .tr_str("Rapport (synthèse)"))
        ),
        selected = "ask"
      ),
      tags$details(
        class = "mt-2 border rounded p-2",
        tags$summary(
          class = "small fw-semibold text-muted",
          style = "cursor:pointer;",
          icon("ban"), " ", .tr("Exclusions (analyses déjà testées)")
        ),
        div(
          class = "mt-2",
          textInput(
            ns("exc_label"),
            label = NULL,
            placeholder = .tr_str("Ex. : Voie p53 déjà testée")
          ),
          div(
            class = "d-flex gap-1 mb-2",
            actionButton(ns("exc_add"), .tr("Ajouter exclusion"), class = "btn-outline-secondary btn-sm flex-fill"),
            actionButton(ns("exc_clear"), .tr("Vider exclusions"), class = "btn-outline-danger btn-sm")
          ),
          uiOutput(ns("exc_list_ui"))
        )
      )
    ),
    bslib::card(
      fill = TRUE,
      bslib::card_header(
        class = "d-flex justify-content-between align-items-center",
        span(icon("robot"), " ", .tr("Assistant scientifique multi-omiques")),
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
      sc_shared <- tryCatch(global_data$sc_shared, error = function(e) NULL)
      top_mk <- tryCatch({
        mk <- if (!is.null(sc_shared)) sc_shared$markers_data else NULL
        if (is.data.frame(mk) && nrow(mk) > 0L) mk else NULL
      }, error = function(e) NULL)
      comm_sum <- tryCatch({
        cr <- if (!is.null(sc_shared)) sc_shared$communication_result else NULL
        tbl <- if (is.list(cr) && is.data.frame(cr$table)) cr$table else if (is.data.frame(cr)) cr else NULL
        if (is.data.frame(tbl) && nrow(tbl) > 0L) {
          pw_col <- intersect(c("pathway_name", "pathway", "pathway_id"), colnames(tbl))[1L]
          top_pw <- if (!is.na(pw_col)) {
            pw_tab <- sort(table(as.character(tbl[[pw_col]])), decreasing = TRUE)
            pw_tab <- pw_tab[nzchar(names(pw_tab))]
            as.list(utils::head(pw_tab, 20L))
          } else NULL
          list(
            source = as.character(if (is.list(cr)) cr$source %||% "imported" else "imported")[1L],
            n_interactions = nrow(tbl),
            n_pathways = if (!is.na(pw_col)) length(unique(stats::na.omit(as.character(tbl[[pw_col]])))) else 0L,
            top_pathways = top_pw
          )
        } else NULL
      }, error = function(e) NULL)
      sc_sum <- list(n_cells = n_cells, n_genes = n_genes, clusters = cl, top_markers = top_mk, communication = comm_sum)
    }
  }

  if ("spatial" %in% scopes && !is.null(global_data$spatial_obj)) {
    sp <- tryCatch(global_data$spatial_obj, error = function(e) NULL)
    if (!is.null(sp)) {
      sk <- if (is.list(sp) && !is.null(sp$sketch)) sp$sketch else sp
      doms <- tryCatch({
        md <- sk[[]]
        dom_col <- intersect(c("niche", "spatial_niche", "banksy_cluster", "domain", "seurat_clusters", "cluster"), colnames(md))[1L]
        if (!is.na(dom_col)) {
          stats_list <- list()
          stats_list[[dom_col]] <- as.list(utils::head(sort(table(as.character(md[[dom_col]])), decreasing = TRUE), 30L))
          stats_list
        } else NULL
      }, error = function(e) NULL)
      sp_sum <- list(
        platform = tryCatch(as.character(attr(sp, "platform") %||% (if (is.list(sp)) sp$platform else NULL) %||% "spatial"), error = function(e) "spatial"),
        n_spots = tryCatch(ncol(sk), error = function(e) 0L),
        n_genes = tryCatch(nrow(sk), error = function(e) 0L),
        domains = doms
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
    .tr <- function(key) {
      tr <- tryCatch(global_data$i18n, error = function(e) NULL)
      if (!is.null(tr) && is.function(tr$t)) {
        return(tryCatch(tr$t(key), error = function(e) as.character(key)))
      }
      g_i18n <- get0("i18n", envir = globalenv(), inherits = FALSE)
      if (!is.null(g_i18n) && is.function(g_i18n$t)) {
        return(tryCatch(g_i18n$t(key), error = function(e) as.character(key)))
      }
      as.character(key)
    }
    rv <- reactiveValues(
      reply = "",
      mode = "idle",
      provider = "local_offline",
      model = "deterministic-summary",
      error = NULL,
      history = bio_ai_history_new(),
      turn_seq = 0L,
      methods_md = "",
      taint_flags = character(0),
      probe_msg = NULL,
      probe_ok = NA,
      mcp_ro_result = NULL,
      pending_action = NULL,
      last_action_outcome = NULL,
      rag_chunks = list(),
      rag_match_mode = "idle",
      audit_path = tempfile("biomentat_agent_audit_", fileext = ".jsonl"),
      audit_rev = 0L,
      exclusions = if (exists("bio_ai_exclusion_new", mode = "function")) bio_ai_exclusion_new() else list(items = list()),
      meeting = NULL,
      plan_checklist = NULL
    )

    observeEvent(input$provider, {
      tbl <- bio_ai_providers()
      idx <- match(input$provider, tbl$id)
      if (!is.na(idx)) {
        ep <- if ("default_endpoint" %in% colnames(tbl) && nzchar(tbl$default_endpoint[idx])) {
          tbl$default_endpoint[idx]
        } else {
          input$local_endpoint
        }
        if ("default_endpoint" %in% colnames(tbl) && nzchar(tbl$default_endpoint[idx])) {
          updateTextInput(session, "local_endpoint", value = tbl$default_endpoint[idx])
        }
        def_m <- tbl$default_model[idx]
        if (input$provider %in% c("ollama", "lm_studio")) {
          pr <- tryCatch(
            bio_ai_probe_local_server(provider = input$provider, endpoint = ep, timeout_sec = 2),
            error = function(e) list(ok = FALSE, models = character(0))
          )
          if (isTRUE(pr$ok) && length(pr$models) > 0L) {
            updateSelectizeInput(session, "model", choices = pr$models, selected = pr$models[1L], server = FALSE)
          } else {
            updateSelectizeInput(session, "model", choices = c(def_m), selected = def_m, server = FALSE)
          }
        } else {
          updateSelectizeInput(session, "model", choices = c(def_m), selected = def_m, server = FALSE)
        }
      }
    }, ignoreInit = TRUE)

    observeEvent(input$probe_local, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI Probe"))) return()
      prov <- input$provider %||% "ollama"
      if (!prov %in% c("ollama", "lm_studio")) {
        rv$probe_ok <- FALSE
        rv$probe_msg <- .tr("Sélectionnez Ollama ou LM Studio pour tester un serveur local.")
        return()
      }
      pr <- tryCatch(
        bio_ai_probe_local_server(provider = prov, endpoint = input$local_endpoint),
        error = function(e) list(ok = FALSE, models = character(0), error = conditionMessage(e))
      )
      rv$probe_ok <- isTRUE(pr$ok)
      if (isTRUE(pr$ok)) {
        n_m <- length(pr$models)
        if (n_m > 0L) {
          updateSelectizeInput(session, "model", choices = pr$models, selected = pr$models[1L], server = FALSE)
        }
        rv$probe_msg <- if (n_m > 0L) {
          paste0(.tr("Serveur local prêt"), " (", n_m, " ", .tr("modèle(s)"), "): ", paste(utils::head(pr$models, 4L), collapse = ", "))
        } else {
          .tr("Serveur local joint, aucun modèle détecté.")
        }
      } else {
        rv$probe_msg <- paste0(.tr("Serveur local indisponible : "), pr$error %||% "")
      }
    })

    output$probe_status <- renderUI({
      if (is.null(rv$probe_msg) || !nzchar(rv$probe_msg)) return(NULL)
      cls <- if (isTRUE(rv$probe_ok)) "small text-success mb-2" else "small text-warning mb-2"
      tags$div(class = cls, rv$probe_msg)
    })

    current_context <- reactive({
      .bio_ai_collect_global_context(global_data, scopes = input$context_scopes)
    })

    output$exc_list_ui <- renderUI({
      items <- if (is.list(rv$exclusions)) rv$exclusions$items %||% list() else list()
      if (!length(items)) {
        return(tags$div(class = "small text-muted", .tr("Aucune exclusion définie.")))
      }
      tags$div(
        class = "d-flex flex-wrap gap-1",
        lapply(items, function(it) {
          tags$span(
            class = "badge bg-light text-dark border",
            as.character(it$label %||% "")
          )
        })
      )
    })

    output$status_badge <- renderUI({
      if (!isTRUE(input$enabled)) {
        return(span(class = "badge bg-secondary", .tr("Désactivé (opt-in)")))
      }
      mode_id <- tolower(as.character(input$ai_mode %||% "ask")[1L])
      mode_pill <- span(class = "badge bg-light text-dark border me-1 text-uppercase", mode_id)
      state_pill <- if (identical(rv$mode, "llm")) {
        span(class = "badge bg-success", paste0(rv$provider, " · ", rv$model))
      } else if (identical(rv$mode, "error")) {
        span(class = "badge bg-danger", .tr("Erreur"))
      } else {
        span(class = "badge bg-info text-dark", .tr("Local / Prêt"))
      }
      tagList(mode_pill, state_pill)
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
          actionButton(ns("quick_spatial"), .tr("Synthèse Spatiale"), class = "btn-outline-primary btn-sm"),
          actionButton(ns("mcp_ro_inspect"), .tr("MCP RO : Inspecter session"), icon = icon("magnifying-glass"), class = "btn-outline-secondary btn-sm"),
          actionButton(ns("mcp_propose_run"), .tr("MCP Dry-Run : Simuler action"), icon = icon("shield"), class = "btn-outline-warning btn-sm"),
          actionButton(ns("btn_team_meeting"), .tr("Réunion d'équipe (IA)"), icon = icon("users"), class = "btn-outline-info btn-sm")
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
        if (!is.null(rv$pending_action)) {
          lang_card <- tryCatch(global_data$lang %||% "fr", error = function(e) "fr")
          card_meta <- if (exists("bio_ai_format_approval_card", mode = "function")) {
            tryCatch(
              bio_ai_format_approval_card(
                tool_name = as.character(rv$pending_action$tool %||% "unknown"),
                args = rv$pending_action$args %||% list(),
                reason = as.character(rv$pending_action$reason %||% ""),
                action_id = as.character(rv$pending_action$action_id %||% ""),
                lang = lang_card
              ),
              error = function(e) NULL
            )
          } else NULL
          badge_cls <- if (!is.null(card_meta)) {
            switch(card_meta$risk_level, low = "bg-success", high = "bg-warning text-dark", "bg-danger")
          } else "bg-warning text-dark"
          div(
            class = "card border-warning mb-3 biomentat-approval-card",
            div(
              class = "card-header d-flex justify-content-between align-items-center py-2 bg-warning-subtle",
              span(class = "fw-semibold", icon("triangle-exclamation"), " ", .tr("Action MCP en attente d'approbation humaine (dry-run)")),
              if (!is.null(card_meta)) span(class = paste("badge", badge_cls), card_meta$risk_badge)
            ),
            div(
              class = "card-body py-2",
              if (!is.null(card_meta) && nzchar(card_meta$reason %||% "")) {
                tags$p(class = "small text-muted mb-2", card_meta$reason)
              },
              tags$pre(
                class = "small bg-light border rounded p-2 mb-2",
                if (!is.null(card_meta)) {
                  paste0(card_meta$tool, "\n", card_meta$args_preview)
                } else {
                  jsonlite::toJSON(rv$pending_action, auto_unbox = TRUE, pretty = TRUE, null = "null")
                }
              ),
              div(
                class = "d-flex gap-2",
                actionButton(ns("approve_action"), .tr("Approuver et exécuter"), icon = icon("check"), class = "btn-success btn-sm"),
                actionButton(ns("reject_action"), .tr("Rejeter"), icon = icon("xmark"), class = "btn-outline-danger btn-sm")
              )
            )
          )
        },
        if (!is.null(rv$meeting)) {
          div(
            class = "card border-info mb-3",
            div(
              class = "card-header d-flex flex-wrap justify-content-between align-items-center gap-2 py-2 bg-info-subtle",
              span(class = "fw-semibold", icon("users"), " ", .tr("Réunion d'équipe (IA)"), " — ", as.character(rv$meeting$topic %||% "")),
              downloadButton(ns("dl_meeting_md"), .tr("Exporter réunion (.md)"), class = "btn-outline-primary btn-sm")
            ),
            div(
              class = "card-body py-2 small",
              lapply(rv$meeting$turns %||% list(), function(mt) {
                div(
                  class = "border-start border-2 border-info ps-2 mb-2",
                  tags$strong(paste0("[", as.character(mt$role_label %||% mt$role), "] ")),
                  span(as.character(mt$message %||% ""))
                )
              }),
              tags$div(class = "fw-semibold text-success mt-2", as.character(rv$meeting$consensus_summary %||% ""))
            )
          )
        },
        if (!is.null(rv$plan_checklist) && exists("bio_ai_render_plan_checklist_html", mode = "function")) {
          lang_chk <- tryCatch(global_data$lang %||% "fr", error = function(e) "fr")
          div(
            class = "mb-3",
            shiny::HTML(bio_ai_render_plan_checklist_html(rv$plan_checklist, checklist_id = ns("plan_chk"), lang = lang_chk))
          )
        },
        if (!is.null(rv$mcp_ro_result)) {
          div(
            class = "alert alert-info py-2 small mb-3",
            tags$strong(.tr("Résultat MCP RO : ")),
            as.character(rv$mcp_ro_result$tool %||% ""),
            " — ",
            if (isTRUE(rv$mcp_ro_result$ok)) .tr("OK (lecture seule)") else .tr("Bloqué")
          )
        },
        if (nzchar(rv$reply)) {
          div(
            class = "p-3 border rounded bg-white mb-3",
            shiny::markdown(bio_ai_escape_reply_html(rv$reply))
          )
        },
        if (nzchar(rv$reply) || length(rv$rag_chunks) > 0L) {
          div(
            class = "p-3 border rounded bg-light mb-3",
            div(
              class = "d-flex flex-wrap justify-content-between align-items-center gap-2 mb-2",
              div(
                class = "fw-semibold",
                icon("book-open"), " ",
                paste0(.tr("Sources & Contexte RAG récupérés"), " (", length(rv$rag_chunks), " chunks)"),
                if (length(rv$rag_chunks) > 0L && nzchar(rv$rag_match_mode %||% "") && !identical(rv$rag_match_mode, "idle")) {
                  span(class = "badge bg-outline-secondary border text-dark ms-2 small", as.character(rv$rag_match_mode))
                }
              ),
              downloadButton(ns("dl_rag_json"), .tr("Exporter sources RAG (.json)"), class = "btn-outline-secondary btn-sm")
            ),
            if (length(rv$rag_chunks) == 0L) {
              tags$p(class = "text-muted small mb-0", .tr("Aucune source de contexte agrégé disponible pour cette réponse."))
            } else {
              tagList(lapply(seq_along(rv$rag_chunks), function(i) {
                ch <- rv$rag_chunks[[i]]
                c_idx <- as.integer(ch$citation_idx %||% i)[1L]
                m_terms <- as.character(ch$matched_terms %||% character(0))
                snip <- as.character(bio_ai_sanitize_data_field(as.character(ch$snippet %||% "")[1L]))[1L]
                div(
                  class = "border rounded bg-white p-2 mb-2",
                  div(
                    class = "d-flex flex-wrap align-items-center gap-1 mb-1",
                    span(class = "badge bg-primary", paste0("[", c_idx, "]")),
                    span(class = "badge bg-secondary text-uppercase", as.character(ch$domain %||% "context")),
                    if (nzchar(as.character(ch$source_table %||% ""))) {
                      span(class = "badge bg-light text-dark border", as.character(ch$source_table))
                    },
                    span(
                      class = "badge bg-info text-dark",
                      sprintf("%s: %.2f", .tr("Score"), as.numeric(ch$score %||% 0))
                    ),
                    tags$strong(class = "small ms-1", as.character(ch$title %||% ""))
                  ),
                  if (length(m_terms) > 0L) {
                    tags$div(
                      class = "small text-muted mb-1",
                      tags$span(class = "fw-semibold", .tr("Termes correspondants"), ": "),
                      paste(m_terms, collapse = ", ")
                    )
                  },
                  tags$div(class = "small font-monospace text-break", snip)
                )
              }))
            }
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
          ),
          bslib::accordion_panel(
            .tr("Journal d'audit agent (agent_audit.jsonl)"),
            verbatimTextOutput(ns("audit_preview"))
          ),
          bslib::accordion_panel(
            .tr("Catalogue d'outils MCP (capacités)"),
            div(
              class = "d-flex flex-wrap align-items-center gap-2 mb-2",
              textInput(ns("mcp_cat_query"), label = NULL, placeholder = .tr("Filtrer les outils MCP..."), width = "260px"),
              checkboxInput(ns("mcp_cat_ro"), .tr("Lecture seule uniquement"), value = FALSE)
            ),
            uiOutput(ns("mcp_catalog_ui"))
          )
        )
      )
    })

    output$context_preview <- renderText({
      ctx <- current_context()
      if (!length(ctx)) return("{}")
      jsonlite::toJSON(ctx, auto_unbox = TRUE, pretty = TRUE, null = "null")
    })

    output$audit_preview <- renderText({
      rv$audit_rev
      entries <- bio_ai_audit_log_read(audit_path = rv$audit_path, max_entries = 25L)
      if (!length(entries)) {
        return(.tr("Aucun événement d'audit enregistré."))
      }
      jsonlite::toJSON(entries, auto_unbox = TRUE, pretty = TRUE, null = "null")
    })

    output$mcp_catalog_ui <- renderUI({
      if (!exists("ts_mcp_tool_catalog", mode = "function")) {
        return(tags$p(class = "small text-muted mb-0", .tr("Aucun outil MCP correspondant.")))
      }
      q <- trimws(as.character(input$mcp_cat_query %||% "")[1L])
      ro <- if (isTRUE(input$mcp_cat_ro)) TRUE else NULL
      tbl <- tryCatch(
        ts_mcp_tool_catalog(query = if (nzchar(q)) q else NULL, read_only = ro),
        error = function(e) data.frame()
      )
      if (!is.data.frame(tbl) || nrow(tbl) == 0L) {
        return(tags$p(class = "small text-muted mb-0", .tr("Aucun outil MCP correspondant.")))
      }
      div(
        class = "table-responsive",
        style = "max-height:280px;overflow-y:auto;",
        tags$table(
          class = "table table-sm table-striped small mb-0",
          tags$thead(tags$tr(
            tags$th("Tool"), tags$th("Category"), tags$th("Risk"), tags$th("RO"), tags$th("Description")
          )),
          tags$tbody(lapply(seq_len(nrow(tbl)), function(i) {
            rk <- as.character(tbl$risk[i] %||% "")
            rk_cls <- switch(rk, low = "bg-success", medium = "bg-warning text-dark", "bg-danger")
            tags$tr(
              tags$td(tags$code(as.character(tbl$name[i] %||% ""))),
              tags$td(as.character(tbl$category[i] %||% "")),
              tags$td(tags$span(class = paste("badge", rk_cls), rk)),
              tags$td(if (isTRUE(tbl$read_only[i])) tags$span(class = "badge bg-info text-dark", "RO") else tags$span(class = "badge bg-secondary", "W")),
              tags$td(as.character(tbl$description[i] %||% ""))
            )
          }))
        )
      )
    })

    output$dl_meeting_md <- downloadHandler(
      filename = function() paste0("biomentat_team_meeting_", format(Sys.Date(), "%Y%m%d"), ".md"),
      content = function(file) {
        req(!is.null(rv$meeting), exists("bio_ai_export_meeting_transcript", mode = "function"))
        md <- bio_ai_export_meeting_transcript(rv$meeting, format = "markdown")
        writeLines(enc2utf8(md), file, useBytes = TRUE)
      }
    )

    observeEvent(input$exc_add, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI Exclusion"))) return()
      lbl <- trimws(as.character(input$exc_label %||% "")[1L])
      if (!nzchar(lbl)) return()
      if (exists("bio_ai_exclusion_add", mode = "function")) {
        rv$exclusions <- bio_ai_exclusion_add(rv$exclusions, label = lbl)
      }
      updateTextInput(session, "exc_label", value = "")
    })

    observeEvent(input$exc_clear, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI Exclusion Clear"))) return()
      rv$exclusions <- if (exists("bio_ai_exclusion_new", mode = "function")) bio_ai_exclusion_new() else list(items = list())
    })

    observeEvent(input$btn_team_meeting, {
      req(isTRUE(input$enabled))
      if (!exists("bio_ai_team_meeting", mode = "function")) return()
      q <- trimws(as.character(input$prompt %||% "")[1L])
      topic <- if (nzchar(q)) q else .tr("Nouvelle analyse d'équipe")
      ctx <- isolate(current_context())
      lang_now <- tryCatch(global_data$lang %||% global_data$language %||% "fr", error = function(e) "fr")
      rv$meeting <- bio_ai_team_meeting(
        topic = topic,
        context_summary = ctx,
        exclusions = rv$exclusions,
        lang = lang_now,
        rounds = 1L
      )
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

    output$dl_rag_json <- downloadHandler(
      filename = function() {
        paste0("biomentat_rag_sources_", format(Sys.Date(), "%Y%m%d"), ".json")
      },
      content = function(file) {
        payload <- list(
          schema = "biomentat-rag-sources/v1",
          generated_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
          match_mode = rv$rag_match_mode %||% "idle",
          n_chunks = length(rv$rag_chunks),
          chunks = lapply(rv$rag_chunks, function(ch) {
            list(
              citation_idx = as.integer(ch$citation_idx %||% 0L),
              chunk_id = as.character(ch$chunk_id %||% ""),
              domain = as.character(ch$domain %||% ""),
              source_table = as.character(ch$source_table %||% ""),
              title = as.character(bio_ai_sanitize_data_field(as.character(ch$title %||% ""))),
              score = as.numeric(ch$score %||% 0),
              matched_terms = as.character(ch$matched_terms %||% character(0)),
              snippet = as.character(bio_ai_sanitize_data_field(as.character(ch$snippet %||% "")))
            )
          })
        )
        json_txt <- jsonlite::toJSON(payload, auto_unbox = TRUE, pretty = TRUE, null = "null")
        writeLines(enc2utf8(as.character(json_txt)), file, useBytes = TRUE)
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
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI Undo"))) return()
      res_undo <- bio_ai_history_undo_turn(rv$history)
      rv$history <- res_undo$history
      lang_now <- tryCatch(global_data$lang %||% "fr", error = function(e) "fr")
      n_left <- length(rv$history$turns)
      if (n_left > 0L) {
        rv$reply <- rv$history$turns[[n_left]]$reply %||% ""
        prev_prompt <- rv$history$turns[[n_left]]$user_prompt %||% ""
        ctx_now <- isolate(current_context())
        rag_prev <- tryCatch(
          bio_ai_retrieve_rag_chunks(prev_prompt, context_summary = ctx_now, top_k = 5L),
          error = function(e) list(chunks = list(), match_mode = "idle")
        )
        rv$rag_chunks <- rag_prev$chunks %||% list()
        rv$rag_match_mode <- rag_prev$match_mode %||% "idle"
      } else {
        rv$reply <- ""
        rv$mode <- "idle"
        rv$rag_chunks <- list()
        rv$rag_match_mode <- "idle"
      }
      rv$methods_md <- bio_ai_history_export_methods(rv$history, lang = lang_now)
    })

    observeEvent(input$mcp_ro_inspect, {
      req(isTRUE(input$enabled))
      ctx <- isolate(current_context())
      rv$mcp_ro_result <- bio_ai_mcp_execute_ro(
        "bio_ai_read_summary",
        context_summary = ctx,
        audit_path = rv$audit_path
      )
      rv$audit_rev <- as.integer(rv$audit_rev) + 1L
    })

    observeEvent(input$mcp_propose_run, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI MCP Propose"))) return()
      req(isTRUE(input$enabled))
      rv$pending_action <- bio_ai_mcp_propose_action(
        "transcripto_drive_run",
        args = list(module = "bulk_de"),
        reason = .tr("Simulation dry-run demandée par l'utilisateur avant exécution."),
        audit_path = rv$audit_path
      )
      rv$audit_rev <- as.integer(rv$audit_rev) + 1L
    })

    observeEvent(input$approve_action, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI MCP Approve"))) return()
      req(!is.null(rv$pending_action))
      rv$last_action_outcome <- bio_ai_mcp_commit_action(
        rv$pending_action,
        approved = TRUE,
        audit_path = rv$audit_path
      )
      rv$pending_action <- NULL
      rv$audit_rev <- as.integer(rv$audit_rev) + 1L
    })

    observeEvent(input$reject_action, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI MCP Reject"))) return()
      req(!is.null(rv$pending_action))
      rv$last_action_outcome <- bio_ai_mcp_commit_action(
        rv$pending_action,
        approved = FALSE,
        audit_path = rv$audit_path
      )
      rv$pending_action <- NULL
      rv$audit_rev <- as.integer(rv$audit_rev) + 1L
    })

    observeEvent(input$clear, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI Clear"))) return()
      rv$reply <- ""
      rv$error <- NULL
      rv$mode <- "idle"
      rv$history <- bio_ai_history_new()
      rv$methods_md <- ""
      rv$taint_flags <- character(0)
      rv$mcp_ro_result <- NULL
      rv$pending_action <- NULL
      rv$last_action_outcome <- NULL
      rv$meeting <- NULL
      rv$plan_checklist <- NULL
      rv$rag_chunks <- list()
      rv$rag_match_mode <- "idle"
      updateTextAreaInput(session, "prompt", value = "")
    })

    observeEvent(input$ask, {
      if (exists("ts_guard_reviewer_readonly", mode = "function") && isTRUE(ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Bio AI Ask"))) return()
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
      lang_now <- tryCatch(global_data$lang %||% global_data$language %||% "fr", error = function(e) "fr")
      mode_now <- tryCatch(
        if (exists("bio_ai_validate_mode", mode = "function")) bio_ai_validate_mode(input$ai_mode %||% "ask") else "ask",
        error = function(e) "ask"
      )
      q_dispatch <- q
      if (!identical(mode_now, "ask") && exists("bio_ai_mode_prompt_prefix", mode = "function")) {
        q_dispatch <- paste0(bio_ai_mode_prompt_prefix(mode = mode_now, lang = lang_now), "\n\n", q_dispatch)
      }
      if (is.list(rv$exclusions) && length(rv$exclusions$items %||% list()) > 0L && exists("bio_ai_format_exclusion_block", mode = "function")) {
        exc_blk <- bio_ai_format_exclusion_block(rv$exclusions, lang = lang_now)
        if (nzchar(exc_blk)) q_dispatch <- paste0(q_dispatch, "\n\n", exc_blk)
      }
      res <- if (is.function(ask_fn)) {
        out_fn <- ask_fn(
          user_prompt = q_dispatch,
          provider = input$provider %||% "local_offline",
          model = input$model,
          api_key = input$api_key,
          context_summary = ctx,
          lang = lang_now
        )
        if (is.list(out_fn) && is.null(out_fn$rag_chunks)) {
          rag_res <- tryCatch(
            bio_ai_retrieve_rag_chunks(q, context_summary = ctx, top_k = 5L),
            error = function(e) list(chunks = list(), match_mode = "idle")
          )
          out_fn$rag_chunks <- rag_res$chunks %||% list()
          out_fn$rag_match_mode <- rag_res$match_mode %||% "idle"
        }
        out_fn
      } else {
        bio_ai_ask_with_rag(
          user_prompt = q_dispatch,
          provider = input$provider %||% "local_offline",
          model = input$model,
          api_key = input$api_key,
          context_summary = ctx,
          lang = lang_now,
          endpoint = input$local_endpoint,
          allow_external = isTRUE(input$allow_external),
          audit_path = rv$audit_path,
          top_k = 5L
        )
      }
      rv$audit_rev <- as.integer(rv$audit_rev) + 1L
      rv$mode <- res$mode %||% "local_offline"
      rv$provider <- res$provider %||% "local_offline"
      rv$model <- res$model %||% "deterministic-summary"
      if (isTRUE(res$ok)) {
        rv$reply <- res$text %||% ""
        rv$rag_chunks <- res$rag_chunks %||% list()
        rv$rag_match_mode <- res$rag_match_mode %||% "idle"
        if (identical(mode_now, "plan") && exists("bio_ai_plan_checklist_new", mode = "function")) {
          r_lines <- strsplit(as.character(rv$reply %||% ""), "\r?\n")[[1L]]
          num_steps <- trimws(sub("^\\s*\\d+[.)]\\s+", "", grep("^\\s*\\d+[.)]\\s+", r_lines, value = TRUE)))
          num_steps <- num_steps[nzchar(num_steps)]
          if (!length(num_steps)) {
            num_steps <- c(
              .tr("Vérifier les métriques QC et effets batch"),
              .tr("Examiner les gènes/marqueurs différentiels clés"),
              .tr("Valider l'enrichissement fonctionnel et les voies"),
              .tr("Consigner les étapes approuvées dans la provenance")
            )
          }
          rv$plan_checklist <- bio_ai_plan_checklist_new(
            title = .tr("Plan d'analyse généré"),
            steps = utils::head(num_steps, 8L)
          )
        } else {
          rv$plan_checklist <- NULL
        }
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
        rv$rag_chunks <- list()
        rv$rag_match_mode <- "idle"
        rv$error <- res$error %||% .tr("Erreur inconnue de l'assistant.")
      }
    })

    invisible(rv)
  })
}
