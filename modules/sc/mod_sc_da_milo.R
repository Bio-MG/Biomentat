# =============================================================================
# mod_sc_da_milo.R — Abondance differentielle 4E-1 : Milo (Stage 14)
# =============================================================================
# Le module ORCHESTRE uniquement : la porte de design (assert_da_design_result
# dans run_milo_da), le calcul (run_milo_da), le resultat canonique, les vues
# pures (sc_abundance_milo_views.R), la provenance et les exports residuent
# dans R/sc/. Le design Stage 13 (panel 8c) est consomme via
# shared_rv$da_design_result — Milo est IMPOSSIBLE sans design valide.
# Affichage : le signal est NIVEAU VOISINAGE, jamais un DA par type cellulaire.
# =============================================================================

mod_sc_da_milo_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class = "alert alert-light",
        style = "font-size:0.9em;border-left:3px solid #C0392B;",
        i18n$t("Milo teste l'abondance différentielle PAR VOISINAGE (régions d'un graphe kNN) — ce n'est PAS un test par type cellulaire. "),
        i18n$t("Le design du panel 8c est OBLIGATOIRE : un design bloqué ou périmé est refusé.")),

    selectInput(ns("milo_reduction"), i18n$t("Réduction de l'espace latent (graphe)"),
                choices = character(0), width = "100%"),
    fluidRow(
      column(6, selectInput(ns("milo_target"), i18n$t("Condition cible (logFC > 0)"),
                            choices = character(0), width = "100%")),
      column(6, selectInput(ns("milo_reference"), i18n$t("Condition référence"),
                            choices = character(0), width = "100%"))
    ),
    selectInput(ns("milo_identity"), i18n$t("Annotation d'identité des voisinages (descriptive)"),
                choices = c("(définie par le design)" = "", "(aucune)" = "__none__"),
                selected = "", width = "100%"),
    checkboxInput(ns("milo_use_batch"), i18n$t("Inclure le terme batch (design) dans le modèle"), value = TRUE),
    fluidRow(
      column(3, numericInput(ns("milo_k"), "k", value = TS_DA_MILO_K, min = 3, step = 1)),
      column(3, numericInput(ns("milo_prop"), "prop", value = TS_DA_MILO_PROP, min = 0.01, max = 1, step = 0.05)),
      column(3, numericInput(ns("milo_d"), "d", value = TS_DA_MILO_D, min = 2, step = 1)),
      column(3, numericInput(ns("milo_seed"), i18n$t("Graine"), value = TS_DA_MILO_SEED, step = 1))
    ),
    actionButton(ns("milo_run"), i18n$t("Lancer Milo"),
                 class = "btn-primary w-100", icon = icon("project-diagram")),
    div(class = "small text-muted mt-1", textOutput(ns("milo_status"))),
    hr(),
    downloadButton(ns("dl_milo_summary"), i18n$t("Exporter résumé Milo (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_milo_da_table"), i18n$t("Exporter table DA par voisinage (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_milo_assignment"), i18n$t("Exporter mappage cellules → voisinages (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_milo_composition"), i18n$t("Exporter contexte échantillons (CSV)"), class = "btn-sm btn-info w-100 mt-1"),
    downloadButton(ns("dl_milo_rds"), i18n$t("Exporter résultat (RDS)"), class = "btn-sm btn-info w-100 mt-1")
  )
}

mod_sc_da_milo_output_ui <- function(id) {
  ns <- NS(id)
  # CCC_NAV_DRAWER vague A jalon 1 (2026-11-11) : généralisation du pattern
  # tiroir optimisé du CCC (5f0a906 + bc9c09a) au panneau Milo (8d) —
  # candidat C2 du packet gate 2. JUMELLE : la carte .milo_drawer_groups est
  # redéclarée EN LOCAL dans mod_sc_da_milo_server (gel
  # test-milo-contract-freeze.R:111 — aucune constante top-level) ; égalité
  # verrouillée par test-mod-sc-da-milo-ui.R. Les `value` ASCII ci-dessous
  # sont les cibles des sauts (indépendantes de la traduction).
  .milo_drawer_groups <- list(
    "Vues & table DA" = list(
      list(value = "milo_tab_embed", label = "Signal sur embedding"),
      list(value = "milo_tab_logfc", label = "Distribution logFC"),
      list(value = "milo_tab_compo", label = "Composition échantillons"),
      list(value = "milo_tab_table", label = "Table DA (voisinages)")),
    "Limites" = list(
      list(value = "milo_tab_limites", label = "Limites")))
  card(
    full_screen = TRUE,
    # Pastille ouvrant le tiroir (motif 2L CCC : dans l'en-tête de carte,
    # aucune rangée verticale ajoutée) :
    card_header(
      div(class = "d-flex justify-content-between align-items-center gap-2",
          tags$span(i18n$t("Abondance différentielle — Milo (voisinages)")),
          tags$button(type = "button",
                      class = "btn btn-sm btn-outline-secondary flex-shrink-0",
                      `data-bs-toggle` = "offcanvas",
                      `data-bs-target` = paste0("#", ns("milo_drawer")),
                      `aria-controls` = ns("milo_drawer"),
                      icon("list-ul"), " ", i18n$t("Navigation & filtres")))
    ),
    navset_tab(
      id = ns("milo_out_tabs"),
      nav_panel(i18n$t("Signal sur embedding"), value = "milo_tab_embed",
                plotOutput(ns("milo_embed"), height = "520px"),
                div(class = "m-1",
                    downloadButton(ns("dl_milo_embed_png"), "PNG", class = "btn-sm btn-outline-secondary"),
                    downloadButton(ns("dl_milo_embed_pdf"), "PDF", class = "btn-sm btn-outline-secondary"))),
      nav_panel(i18n$t("Distribution logFC"), value = "milo_tab_logfc",
                plotOutput(ns("milo_dist"), height = "520px"),
                div(class = "m-1",
                    downloadButton(ns("dl_milo_dist_png"), "PNG", class = "btn-sm btn-outline-secondary"),
                    downloadButton(ns("dl_milo_dist_pdf"), "PDF", class = "btn-sm btn-outline-secondary"))),
      nav_panel(i18n$t("Composition échantillons"), value = "milo_tab_compo",
                plotOutput(ns("milo_compo"), height = "520px"),
                div(class = "m-1",
                    downloadButton(ns("dl_milo_compo_png"), "PNG", class = "btn-sm btn-outline-secondary"),
                    downloadButton(ns("dl_milo_compo_pdf"), "PDF", class = "btn-sm btn-outline-secondary"))),
      nav_panel(i18n$t("Beeswarm (types cellulaires)"), value = "milo_tab_beeswarm",
                plotOutput(ns("milo_beeswarm"), height = "520px"),
                div(class = "m-1",
                    downloadButton(ns("dl_milo_beeswarm_png"), "PNG", class = "btn-sm btn-outline-secondary"))),
      nav_panel(i18n$t("Table DA (voisinages)"), value = "milo_tab_table",
                DT::dataTableOutput(ns("milo_table"), height = "auto", fill = FALSE)),
      nav_panel(i18n$t("Limites"), value = "milo_tab_limites",
                div(class = "alert alert-danger m-3", style = "font-size:0.9em;",
                    i18n$t("Le signal Milo est NIVEAU VOISINAGE (région du graphe) : l'identité d'un voisinage (fraction ≥ 0.7) est descriptive et ne constitue PAS un DA par type cellulaire.")),
                div(class = "alert alert-warning m-3", style = "font-size:0.9em;",
                    i18n$t("Les cellules ne sont pas des réplicats biologiques : le contexte de composition reste au niveau échantillon.")),
                div(class = "alert alert-light m-3", style = "font-size:0.9em;",
                    uiOutput(ns("milo_contrast_note"))),
                div(class = "alert alert-light m-3", style = "font-size:0.9em;",
                    i18n$t("Milo n'interprète PAS la composition d'un type cellulaire — pour la DA compositionnelle par échantillon, voir l'onglet 2d. scCODA.")))
    ),
    # Tiroir offcanvas (DEUXIÈME enfant de la carte — motif comm_drawer ;
    # résumé d'état aria-live + sauts directs SANS replier la sidebar ni
    # dérouler les onglets) :
    tags$div(
    id = ns("milo_drawer"), class = "offcanvas offcanvas-end", tabindex = "-1",
    `aria-labelledby` = ns("milo_drawer_title"),
    tags$div(class = "offcanvas-header",
             h5(id = ns("milo_drawer_title"), class = "offcanvas-title",
                icon("list-ul"), " ", i18n$t("Navigation Milo")),
             # .tr_plain (strip span) — JAMAIS de $t() brut en contexte
             # attribut (BUG A11Y « Fermer », motif bc9c09a) :
             tags$button(type = "button", class = "btn-close",
                         `data-bs-dismiss` = "offcanvas",
                         `aria-label` = .tr_plain("Fermer"))),
    tags$div(class = "offcanvas-body",
      h6(i18n$t("État du résultat")),
      # aria-live : les SR annoncent les changements d'état résumés ici
      # (motif P4 CCC) ; le résumé est rendu serveur (renderUI) :
      div(class = "small text-muted", `aria-live` = "polite",
          uiOutput(ns("milo_drawer_summary"))),
      hr(),
      # Marqueur « où suis-je ? » + compteurs par groupe (motif P1+P2 CCC) :
      uiOutput(ns("milo_drawer_nav"))
    )
  )
  )
}

mod_sc_da_milo_server <- function(id, global_data, shared_rv = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    .status_label <- function(st) {
      lab <- milo_status_labels()
      if (is.character(st) && length(st) == 1L && st %in% names(lab)) lab[[st]] else st
    }

    milo_state <- reactiveValues(result = NULL, object_fingerprint = NULL)
    if (!is.null(shared_rv)) {
      observeEvent(state_get(shared_rv, "da_milo_result"), {
        r <- state_get(shared_rv, "da_milo_result")
        if (!is.null(r) && is.null(milo_state$result)) {
          milo_state$result <- r
          obj <- shiny::isolate(global_data$sc_obj)
          if (!is.null(obj)) milo_state$object_fingerprint <- velocity_object_fingerprint(obj)
          milo_status_rv(.status_label(r$status %||% "valid"))
        }
      }, ignoreInit = TRUE)
    }
    milo_status_rv <- reactiveVal(.tr("En attente : validez d'abord le design (panel 8c), puis lancez Milo."))

    output$milo_status <- renderText({ milo_status_rv() })

    # ── CCC_NAV_DRAWER vague A jalon 1 (2026-11-11) : tiroir « Navigation » ──
    # Pattern optimisé 5f0a906 + bc9c09a (marqueur ▸ bold du panneau courant,
    # compteurs par groupe, aria-live, .tr_plain) généralisé au panel Milo.
    # JUMELLE de la déclaration output_ui (égalité verrouillée
    # test-mod-sc-da-milo-ui.R) — aucune constante top-level (gel
    # test-milo-contract-freeze.R:111).
    .milo_drawer_groups <- list(
      "Vues & table DA" = list(
        list(value = "milo_tab_embed", label = "Signal sur embedding"),
        list(value = "milo_tab_logfc", label = "Distribution logFC"),
        list(value = "milo_tab_compo", label = "Composition échantillons"),
        list(value = "milo_tab_table", label = "Table DA (voisinages)")),
      "Limites" = list(
        list(value = "milo_tab_limites", label = "Limites")))

    # Résumé d'état du tiroir : 4 métriques DU CONTRAT (assert_milo_result) —
    # statut, contraste testé, n voisinages, couverture cellules. JAMAIS de
    # métrique inventée (aucun seuil de significativité fabriqué ici).
    output$milo_drawer_summary <- renderUI({
      global_data$language  # re-rendu au changement de langue (motif du module)
      r <- milo_state$result
      li <- function(n, lab) tags$li(tags$strong(n), " ", lab)
      if (is.null(r)) {
        return(tags$ul(class = "list-unstyled mb-0",
                       tags$li(milo_status_rv())))
      }
      nh <- r$neighbourhood_summary %||% NULL
      tc <- r$tested_contrast %||% list()
      nh_n <- if (!is.null(nh)) nh$n_neighbourhoods else NA_integer_
      nh_frac <- if (!is.null(nh)) nh$fraction_cells_in_nhoods else NA_real_
      tags$ul(class = "list-unstyled mb-0",
              style = "column-count:2;column-gap:1.5rem;",
              li(.status_label(r$status %||% ""), .tr("Statut")),
              li(paste0(tc$target %||% "\u2014", " / ", tc$reference %||% "\u2014"),
                 .tr("Contraste")),
              li(nh_n, .tr("Voisinages")),
              li(paste0(round(100 * as.numeric(nh_frac), 1), " %"),
                 .tr("Cellules couvertes")))
    })

    # Navigation du tiroir rendue DYNAMIQUEMENT (motif P1+P2 comm_drawer) :
    # input$milo_out_tabs (value ASCII) pilote le marqueur ▸ + fw-bold du
    # panneau courant ; le tiroir reste ouvert après le saut.
    output$milo_drawer_nav <- renderUI({
      global_data$language  # re-rendu au changement de langue (motif du module)
      sel <- input$milo_out_tabs %||% ""
      lapply(names(.milo_drawer_groups), function(grp) {
        items <- .milo_drawer_groups[[grp]]
        tags$div(class = "mb-3",
          h6(.tr(grp),
             tags$span(class = "badge text-bg-secondary ms-1", length(items))),
          lapply(items, function(pn) {
            active <- identical(sel, pn$value)
            actionButton(ns(paste0("milo_jump_", pn$value)),
                         label = if (active)
                           tagList(tags$span(class = "text-primary", "\u25B8 "),
                                   .tr(pn$label))
                         else .tr(pn$label),
                         class = paste("btn btn-link btn-sm text-start p-0 d-block",
                                       if (active) "fw-bold"))
          }))
      })
    })

    # Sauts directs : un observateur par panneau, ciblant les `value` posés
    # par l'output_ui (motif 2L CCC verbatim).
    lapply(.milo_drawer_groups, function(grp) {
      lapply(grp, function(pn) {
        observeEvent(input[[paste0("milo_jump_", pn$value)]], {
          nav_select("milo_out_tabs", selected = pn$value)
        })
      })
    })

    .check_fingerprint <- function() {
      req(global_data$sc_obj)
      req(milo_state$object_fingerprint)
      current_fp <- velocity_object_fingerprint(global_data$sc_obj)
      if (!identical(milo_state$object_fingerprint, current_fp)) {
        stale_msg <- .status_label("stale_against_current_seurat_object")
        showNotification(stale_msg, type = "error", duration = 8)
        shiny::validate(shiny::need(FALSE, stale_msg))
      }
      invisible(TRUE)
    }

    # Design Stage 13 : consomme le resultat canonique expose par le panel 8c
    # (shared_rv$da_design_result) — aucune revalidation locale, aucun calcul
    # de design duplique.
    .design_result <- reactive({
      if (is.null(shared_rv)) return(NULL)
      shared_rv$da_design_result
    })

    # UN SEUL observateur par declencheur (garde anti-duplication) : reset +
    # synchronisation des choix (reduction depuis l'objet ; conditions depuis
    # le design valide).
    observeEvent(c(global_data$sc_obj, .design_result()), {
      restored_milo <- if (!is.null(shared_rv)) state_get(shared_rv, "da_milo_result") else NULL
      if (is.null(restored_milo)) {
        milo_state$result <- NULL
        milo_state$object_fingerprint <- NULL
      } else {
        milo_state$result <- restored_milo
        if (!is.null(global_data$sc_obj)) milo_state$object_fingerprint <- velocity_object_fingerprint(global_data$sc_obj)
      }
      obj <- global_data$sc_obj
      des <- .design_result()
      if (is.null(obj)) {
        updateSelectInput(session, "milo_reduction", choices = character(0), selected = character(0))
      } else {
        reds <- names(obj@reductions)
        updateSelectInput(session, "milo_reduction", choices = reds,
                          selected = if ("pca" %in% reds) "pca" else reds[1])
      }
      if (is.null(des) || is.null(des$condition_summary) ||
          nrow(des$condition_summary) == 0L) {
        updateSelectInput(session, "milo_target", choices = character(0), selected = character(0))
        updateSelectInput(session, "milo_reference", choices = character(0), selected = character(0))
        milo_status_rv(.tr("En attente : validez d'abord le design (panel 8c), puis lancez Milo."))
        return()
      }
      conds <- as.character(des$condition_summary$condition)
      updateSelectInput(session, "milo_target", choices = conds,
                        selected = conds[length(conds)])
      updateSelectInput(session, "milo_reference", choices = conds,
                        selected = conds[1])
      meta_cols <- if (!is.null(obj)) colnames(obj@meta.data) else character(0)
      id_choice <- des$config$identity %||% NA_character_
      id_choices <- setNames(c("", "__none__", meta_cols),
                             c(.tr("(définie par le design)"), .tr("(aucune)"), meta_cols))
      updateSelectInput(session, "milo_identity", choices = id_choices,
                        selected = if (!is.na(id_choice) && nzchar(id_choice) &&
                                       id_choice %in% meta_cols) id_choice else "")
      milo_status_rv(.tr("Design valide disponible : choisissez le contraste puis lancez Milo."))
    }, ignoreInit = FALSE)

    # ── Lancement Milo (orchestration uniquement) ──────────────────────────
    observeEvent(input$milo_run, {
      req(global_data$sc_obj)
      des <- .design_result()
      if (is.null(des)) {
        showNotification(.tr("Aucun design validé : passez d'abord par le panel 8c (validation du plan expérimental)."),
                         type = "error", duration = 10)
        return()
      }
      tryCatch({
        obj <- assert_seurat(global_data$sc_obj, context = "Milo")
        if (is.null(input$milo_reduction) || !nzchar(input$milo_reduction)) {
          stop("Choisissez d'abord une réduction de l'espace latent.", call. = FALSE)
        }
        if (is.null(input$milo_target) || is.null(input$milo_reference) ||
            !nzchar(input$milo_target) || !nzchar(input$milo_reference) ||
            identical(input$milo_target, input$milo_reference)) {
          stop("Choisissez deux conditions DISTINCTES (cible ≠ référence).", call. = FALSE)
        }
        ident_choice <- input$milo_identity
        ident_col <- if (is.null(ident_choice) || ident_choice == "") NULL
                     else if (ident_choice == "__none__") "" else ident_choice

        # ── 4E-4 : le calcul part dans le POOL APPLICATIF partage ──────────
        # run_job() est le wrapper async UNIQUE du depot (regle 8 : aucun
        # second mecanisme de workers ; jamais MulticoreParam, jamais
        # enableWGCNAThreads). Le pool est celui de spatial_async.R, rendu
        # applicatif (APP_DAEMON_SOURCE_FILES) : il preloade la fermeture Milo,
        # sans quoi le daemon ne resout pas run_milo_da() (mesure : « could not
        # find function »).
        # Le repli synchrone de run_job() est DECLARE ici (statut + notification)
        # et non seulement journalise : l'utilisateur doit savoir que l'interface
        # va rester bloquee. scCODA reste hors du perimetre async (reticulate /
        # TensorFlow = un interpreteur Python par daemon).
        pool_ok <- isTRUE(ensure_app_daemons()) &&
                   requireNamespace("mirai", quietly = TRUE) &&
                   isTRUE(mirai::daemons_set())
        if (!pool_ok) {
          showNotification(
            .tr("Pool de calcul indisponible : l'analyse Milo tourne en synchrone — l'interface restera bloquée pendant le calcul."),
            type = "warning", duration = 10
          )
        }
        milo_status_rv(.tr("Calcul Milo en cours..."))
        nid <- showNotification(.tr("\u23f3 Calcul Milo DA en cours \u2014 cela peut prendre quelques dizaines de secondes\u2026"),
                                type = "message", duration = NULL, closeButton = FALSE)
        on.exit(try(removeNotification(nid), silent = TRUE), add = TRUE)

        res <- run_job(
          run_milo_da,
          seurat_obj          = obj,
          da_design_result    = des,
          reduction           = input$milo_reduction,
          target_condition    = input$milo_target,
          reference_condition = input$milo_reference,
          use_batch           = isTRUE(input$milo_use_batch),
          identity_col        = ident_col,
          k    = max(3L, as.integer(input$milo_k %||% TS_DA_MILO_K)),
          prop = min(max(as.numeric(input$milo_prop %||% TS_DA_MILO_PROP), 0.01), 1),
          d    = max(2L, as.integer(input$milo_d %||% TS_DA_MILO_D)),
          seed = as.integer(input$milo_seed %||% TS_DA_MILO_SEED),
          async      = TRUE,
          timeout_ms = TS_DA_MILO_TIMEOUT_MS
        )
        # Le resultat canonique est deja valide par construction ; la garde
        # explicite documente la consommation (contrat Stage 14).
        res <- assert_milo_result(res, seurat_obj = obj, context = "Milo")
        milo_state$result <- res
        milo_state$object_fingerprint <- velocity_object_fingerprint(obj)
        if (!is.null(shared_rv)) shared_rv$da_milo_result <- res

        provenance_append(shared_rv, res$provenance)

        verdict <- if (identical(res$status, "valid")) "✅" else "⚠️"
        msg <- sprintf(
          "%s %s — %d voisinage(s), contraste %s (cible '%s' vs référence '%s').",
          verdict, .status_label(res$status),
          nrow(res$DA_table %||% data.frame()),
          res$tested_contrast$contrast,
          res$tested_contrast$target, res$tested_contrast$reference
        )
        milo_status_rv(msg)
        showNotification(.tr("Analyse Milo terminée."), type = "message", duration = 4)

      }, error = function(e) {
        milo_state$result <- NULL
        milo_state$object_fingerprint <- NULL
        milo_status_rv(paste(.tr("Erreur Milo :"), conditionMessage(e)))
        showNotification(
          paste(.tr("Erreur Milo :"), conditionMessage(e)),
          type = "error", duration = 12
        )
      })
    })

    # ── Vues (consommatrices pures du resultat canonique) ──────────────────
    # L'embedding affiche la reduction ENREGISTREE au moment du calcul
    # (parameters$reduction) — changer le select apres coup ne reinterprete
    # pas le resultat.
    .embed_plot <- function() {
      plot_milo_da_embedding(
        milo_state$result, global_data$sc_obj,
        milo_state$result$parameters$reduction %||% input$milo_reduction
      )
    }
    .dist_plot <- function() plot_milo_da_distribution(milo_state$result)
    .compo_plot <- function() plot_milo_sample_composition(milo_state$result)
    .beeswarm_plot <- function() {
      req(exists("ts_plot_sc_milo_beeswarm", mode = "function"))
      da_df <- milo_state$result$DA_table
      req(is.data.frame(da_df), nrow(da_df) > 0L)
      grp_col <- if ("cell_type" %in% colnames(da_df)) {
        "cell_type"
      } else if ("identity" %in% colnames(da_df)) {
        "identity"
      } else {
        colnames(da_df)[1L]
      }
      ts_plot_sc_milo_beeswarm(da_df, group_col = grp_col,
                               alpha = milo_state$result$parameters$fdr_alpha %||% 0.1)
    }

    output$milo_embed <- renderPlot({
      if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
      .embed_plot()
    })
    output$milo_dist <- renderPlot({
      if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
      .dist_plot()
    })
    output$milo_compo <- renderPlot({
      if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
      .compo_plot()
    })
    output$milo_beeswarm <- renderPlot({
      if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
      .beeswarm_plot()
    })
    output$dl_milo_beeswarm_png <- downloadHandler(
      filename = function() paste0("milo_beeswarm_", Sys.Date(), ".png"),
      content = function(file) .export_figure(.beeswarm_plot, file)
    )

    output$milo_table <- DT::renderDataTable({
      req(milo_state$result)
      .check_fingerprint()
      ts_datatable(milo_state$result$DA_table, page_length = 15L,
                   filename_base = "milo_da_table", filter = "none") |>
        DT::formatSignif(columns = c("logFC", "logCPM", "F", "PValue", "FDR",
                                     "SpatialFDR", "identity_fraction"),
                         digits = 4)
    })

    output$milo_contrast_note <- renderUI({
      req(milo_state$result)
      tc <- milo_state$result$tested_contrast %||% list()
      tags$span(sprintf(
        "%s — formule : %s ; correction SpatialFDR (%s) ; graine : %s.",
        tc$interpretation %||% "",
        tc$formula %||% NA_character_,
        milo_state$result$parameters$fdr_weighting %||% "k-distance",
        milo_state$result$parameters$seed %||% NA_integer_
      ))
    })

    # ── Exports (traces par analysis_id ; figures = vues pures) ────────────
    .export_figure <- function(plot_fn, file) {
      .check_fingerprint()
      ts_export_plot(file, plot_fn(), width = 8, height = 6.5, dpi = 300)
    }

    output$dl_milo_embed_png <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_embedding", "png"),
      content = function(file) { if (!.export_guard(milo_state$result)) return(); .export_figure(.embed_plot, file) }
    )
    output$dl_milo_embed_pdf <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_embedding", "pdf"),
      content = function(file) { if (!.export_guard(milo_state$result)) return(); .export_figure(.embed_plot, file) }
    )
    output$dl_milo_dist_png <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_logfc_distribution", "png"),
      content = function(file) { if (!.export_guard(milo_state$result)) return(); .export_figure(.dist_plot, file) }
    )
    output$dl_milo_dist_pdf <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_logfc_distribution", "pdf"),
      content = function(file) { if (!.export_guard(milo_state$result)) return(); .export_figure(.dist_plot, file) }
    )
    output$dl_milo_compo_png <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_sample_composition", "png"),
      content = function(file) { if (!.export_guard(milo_state$result)) return(); .export_figure(.compo_plot, file) }
    )
    output$dl_milo_compo_pdf <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_sample_composition", "pdf"),
      content = function(file) { if (!.export_guard(milo_state$result)) return(); .export_figure(.compo_plot, file) }
    )

    # P0-3 (fix 2026-11-08, règle chantier 5) : refus NOMMÉ au lieu du req()
    # muet, erreur du builder notifiée (avant : handlers muets, zéro fichier —
    # REPORT_BULK P0-3). Même discipline que mod_sc_da_sccoda.R.
    .export_guard <- function(res) {
      if (is.null(res)) {
        showNotification(.tr("❌ Export impossible : aucun résultat Milo — lancez d'abord l'analyse (bouton « Lancer Milo »)."),
                         type = "error", duration = 10)
        return(FALSE)
      }
      TRUE
    }
    .csv_guarded <- function(writer) {
      tryCatch({ writer(); TRUE },
               error = function(e) {
                 showNotification(paste0("❌ Export CSV impossible : ", conditionMessage(e)),
                                  type = "error", duration = 12)
                 FALSE
               })
    }

    output$dl_milo_summary <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_summary", "csv"),
      content = function(file) {
        if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
        .csv_guarded(function() utils::write.csv(build_milo_summary(milo_state$result), file, row.names = FALSE))
      }
    )
    output$dl_milo_da_table <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_da_table", "csv"),
      content = function(file) {
        if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
        .csv_guarded(function() utils::write.csv(build_milo_da_table_export(milo_state$result), file, row.names = FALSE))
      }
    )
    output$dl_milo_assignment <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_cell_assignment", "csv"),
      content = function(file) {
        if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
        .csv_guarded(function() utils::write.csv(build_milo_nhood_assignment_export(milo_state$result), file, row.names = FALSE))
      }
    )
    output$dl_milo_composition <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_sample_composition", "csv"),
      content = function(file) {
        if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
        .csv_guarded(function() utils::write.csv(build_milo_sample_composition_export(milo_state$result), file, row.names = FALSE))
      }
    )
    output$dl_milo_rds <- downloadHandler(
      filename = function() milo_export_filename(milo_state$result, "milo_result", "rds"),
      content = function(file) {
        if (!.export_guard(milo_state$result)) return()
        .check_fingerprint()
        .csv_guarded(function() saveRDS(milo_state$result, file))
      }
    )

    return(milo_state)
  })
}
