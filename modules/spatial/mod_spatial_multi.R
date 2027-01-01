# =============================================================================
# modules/spatial/mod_spatial_multi.R — Phase 4: Multi-échantillons
# ("Working with multiple slices in Seurat", vignette parity)
# =============================================================================
# v3 (vague 5 — Phase 6 stats, B3) : nouvel onglet "Composition différentielle"
#    -- test du Chi2 d'independance (dataset x cluster) sur l'integration
#    conjointe (ci-dessus), via
#    R/utils_spatial_stats.R::compute_composition_differential() (deja pure,
#    synchrone, meme convention que mod_spatial_deconv.R's "Colocalisation").
#    FIX layout (retour terrain -- "les graphiques Residus standardises et
#    Proportions par échantillon restent dans un petit cadre malgre le bouton
#    plein ecran") : les deux plots sont maintenant dans des card(height=)
#    EXPLICITES (520px) + card_body(class="p-0") + plotOutput(height="100%"),
#    copie a l'identique du pattern DEJA UTILISE (et DEJA CONFIRME correct
#    par l'utilisateur) par l'onglet "UMAP conjoint" un peu plus bas dans ce
#    meme fichier -- un plotOutput/plotlyOutput sans hauteur explicite a
#    l'interieur d'un card() sans hauteur explicite retombe sur la hauteur
#    par defaut du navigateur (souvent ~400px), ce que full_screen=TRUE
#    n'affecte QUE lorsqu'on clique effectivement sur l'icone d'agrandissement
#    -- d'ou "le bouton plein ecran marche mais la vue normale reste petite".
#
# v2 (feedback biologiste — support rapport multi-echantillons,
# mod_spatial_report.R) : integration_result() (heretofore un reactiveVal
# LOCAL a ce module, invisible en dehors) est maintenant AUSSI ecrit dans
# global_data$spatial_multi_integration (plain list, pas reactif) des qu'un
# calcul reussit -- purement additif, permet a mod_spatial_report.R (et a
# tout futur module) de lire le dernier resultat d'integration conjointe
# sans dependre de l'etat interne de ce module (meme pattern que
# global_data$spatial_results_cache pour le cache par-echantillon).
#
# v1.1 (audit step 3.9b — multi-sample bugfix): output$dataset_picker_ui's
# sprintf() call had its format string accidentally split into TWO separate
# character arguments (missing string concatenation) instead of one
# continuous "%d ...(onglet Import > Spatial)..." string. Fixed.
#
# Operates on global_data$spatial_datasets (NEW top-level container, see
# app.R / mod_import_spatial.R): a named list of the SAME spatial_obj-shaped
# list every other spatial module already reads ($sketch, $bpcells_dir,
# $coords, ...), one entry per imported dataset. global_data$spatial_obj
# keeps pointing at whichever ONE dataset is "active" (see
# mod_import_spatial.R) — so this module is purely ADDITIVE: QC/Clustering/
# Deconvolution/Visualisation (tabs 1-4) are completely unaware multi-sample
# support exists and needed ZERO changes.
#
# Sketch-only integration (see R/utils_spatial_multi.R header for the full
# RAM-safety rationale) — the heavy step (merge + normalize + PCA +
# Harmony + UMAP + clustering) runs in its own mirai daemon, reopening each
# dataset's sketch from a tempfile (same pattern as the existing
# single-dataset sketch UMAP task, mod_spatial_viz.R) rather than shipping
# live Shiny state into the daemon. The per-section spatial maps below the
# integration button are cheap (sketch + coords, already in RAM) and render
# synchronously, exactly like every other "instant preview" in this app.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

mod_spatial_multi_controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          bsicons::bs_icon("info-circle"),
          i18n$t(" Comparez et integrez conjointement plusieurs echantillons spatiaux deja importes (onglet Import > Spatial). L'integration s'execute sur les \"sketches\" en RAM (echantillon <= max_sketch cellules par jeu de donnees, jamais les matrices pleine resolution) pour rester leger sur une machine CPU/32 Go.")),

      uiOutput(ns("dataset_picker_ui")),

      numericInput(ns("npcs"), i18n$t("Composantes PCA"), 30, min = 5, max = 50, step = 5),
      numericInput(ns("resolution"), i18n$t("Resolution (Leiden)"), 0.8, min = 0.1, max = 3, step = 0.1),
      checkboxInput(ns("use_harmony"), i18n$t("Correction de batch (Harmony, groupe = échantillon)"), value = TRUE),
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          i18n$t("Recommande pour comparer des échantillons/conditions differents. Desactivez si vos coupes proviennent du même tissu/bloc (ex: 2 moities d'un même cerveau) — comportement de la vignette Seurat par défaut, sans correction.")),

      bslib::input_task_button(ns("btn_integrate"), i18n$t("Lancer l'intégration"),
                                icon = icon("layer-group")),
      verbatimTextOutput(ns("integrate_progress_text"), placeholder = TRUE),

      hr(),
      radioButtons(ns("section_color_by"), i18n$t("Colorer les cartes par section"),
                   choices = stats::setNames(c("ncount", "cluster"),
                                             c(.tr_plain("nCount (avant intégration)"),
                                               .tr_plain("Cluster integre (après intégration)"))),
                   selected = "ncount"),

      hr(),
      div(class = "alert alert-light", style = "font-size:0.8rem;",
          bsicons::bs_icon("bar-chart-steps"),
          i18n$t(" Le test de composition differentielle (onglet \"Composition differentielle\") se recalcule automatiquement des qu'une integration conjointe est disponible ci-dessus — aucun bouton separe."))
  )
}

mod_spatial_multi_ui <- function(id) {
  ns <- NS(id)
    navset_card_underline(
      id = ns("multi_tabs"),
      selected = "section_maps",
      nav_panel(
        i18n$t("Cartes par section"),
        value = "section_maps",
        div(class = "alert alert-light small mt-2 mb-2",
            i18n$t("Équivalent de SpatialDimPlot(brain.merge) : une carte par échantillon sélectionne, cote a cote, même metrique/coloration pour comparaison directe.")),
        uiOutput(ns("section_maps_ui"))
      ),
      nav_panel(
        i18n$t("UMAP conjoint"),
        value = "joint_umap",
        div(class = "alert alert-light small mt-2 mb-2",
            i18n$t("Equivalent de DimPlot(brain.merge, group.by=c(\"ident\",\"orig.ident\")) : le panneau de gauche verifie l'effet de lot (les echantillons doivent bien se melanger si Harmony est actif) ; celui de droite montre les clusters biologiques resultants.")),
        layout_columns(
          col_widths = c(6, 6),
          row_heights = "460px",
          card(full_screen = TRUE, height = "460px",
               card_header(i18n$t("Colore par échantillon (effet de lot)")),
               card_body(class = "p-0", plotly::plotlyOutput(ns("umap_by_dataset"), height = "100%"))),
          card(full_screen = TRUE, height = "460px",
               card_header(i18n$t("Colore par cluster integre")),
               card_body(class = "p-0", plotly::plotlyOutput(ns("umap_by_cluster"), height = "100%")))
        )
      ),
      nav_panel(
        i18n$t("Composition différentielle"),
        value = "diff_comp",
        card_body(
          fillable = FALSE,
          div(class = "alert alert-light small mt-2 mb-2",
              i18n$t("Test du Chi2 d'independance (table de contingence dataset x cluster) sur l'intégration conjointe -- repli automatique sur un p simule (2000 replicats) si des effectifs attendus sont trop faibles (< 5). Les residus standardises indiquent QUELS clusters/échantillons s'ecartent le plus de l'independance (|résidu| > ~2 = ecart notable).")),
          uiOutput(ns("diffcomp_summary_ui")),
          layout_columns(
            col_widths = c(6, 6),
            fill = FALSE,
            style = "min-height: min-content;",
            card(full_screen = TRUE, height = "480px",
                 card_header(i18n$t("Residus standardises (dataset x cluster)")),
                 card_body(class = "p-0", plotOutput(ns("diffcomp_resid_plot"), height = "100%"))),
            card(full_screen = TRUE, height = "480px",
                 card_header(i18n$t("Proportions par échantillon")),
                 card_body(class = "p-0", plotOutput(ns("diffcomp_prop_plot"), height = "100%")))
          ),
          div(class = "mt-3", DT::DTOutput(ns("diffcomp_contingency_table")))
        )
      ),
      nav_panel(
        i18n$t("Abondance différentielle (Milo spatial)"),
        value = "spatial_milo",
        div(class = "alert alert-light small mt-2 mb-2",
            i18n$t("Détection de voisinages spatiaux différentiellement abondants entre conditions répliquées (spatial_milo_da — requiert au moins 2 échantillons Référence et 2 échantillons Cible après intégration conjointe).")),
        fluidRow(
          column(4, selectizeInput(ns("milo_ref_datasets"),
                                   i18n$t("Échantillons Référence (>= 2)"),
                                   choices = NULL, multiple = TRUE)),
          column(4, selectizeInput(ns("milo_target_datasets"),
                                   i18n$t("Échantillons Cible (>= 2)"),
                                   choices = NULL, multiple = TRUE)),
          column(4, div(style = "margin-top:24px;",
                        actionButton(ns("btn_spatial_milo"),
                                     i18n$t("Lancer Milo spatial"),
                                     icon = icon("diagram-project"),
                                     class = "btn-primary w-100")))
        ),
        verbatimTextOutput(ns("spatial_milo_status"), placeholder = TRUE),
        DT::DTOutput(ns("spatial_milo_table"))
      ),
      nav_panel(
        i18n$t("Alignement (VoltRon)"),
        value = "voltron_align",
        div(class = "alert alert-light small mt-2 mb-2",
            i18n$t("Recalage spatial affine par points de repère (VoltRon) : alignez une coupe requête sur une coupe référence à partir d'au moins 2 paires de repères.")),
        fluidRow(
          column(4, selectInput(ns("voltron_ref_ds"), i18n$t("Coupe référence"), choices = NULL)),
          column(4, selectInput(ns("voltron_qry_ds"), i18n$t("Coupe requête"), choices = NULL)),
          column(4, div(style = "margin-top:24px; display:flex; gap:6px;",
                        actionButton(ns("btn_voltron_autolandmarks"),
                                     i18n$t("Auto-repères"),
                                     icon = icon("crosshairs"),
                                     class = "btn-outline-secondary btn-sm"),
                        actionButton(ns("btn_voltron_align"),
                                     i18n$t("Aligner (VoltRon)"),
                                     icon = icon("object-group"),
                                     class = "btn-primary btn-sm")))
        ),
        textAreaInput(ns("voltron_landmarks_csv"),
                      i18n$t("Paires de repères (src_x,src_y,dst_x,dst_y — une paire par ligne)"),
                      value = "0,0,0,0\n100,0,100,0\n0,100,0,100",
                      rows = 4, width = "100%"),
        verbatimTextOutput(ns("voltron_status"), placeholder = TRUE),
        card(full_screen = TRUE, height = "460px",
             card_header(div(class = "d-flex justify-content-between align-items-center",
                             span(i18n$t("Superposition post-alignement (VoltRon)")),
                             downloadButton(ns("dl_voltron_overlay_html"), "HTML", class = "btn-sm btn-outline-secondary"))),
             card_body(class = "p-0", plotly::plotlyOutput(ns("voltron_overlay_plot"), height = "100%")))
      ),
      nav_panel(
        i18n$t("Multi-couches (ProTIGY v2)"),
        value = "protigy_stack",
        div(class = "alert alert-light small mt-2 mb-2",
            i18n$t("Empilement multi-couches (ProTIGY v2) : inspectez les couches ARN, métadonnées/morphologie ou protéines alignées par spot et calculez les corrélations inter-couches.")),
        fluidRow(
          column(3, selectInput(ns("protigy_layer_a"), i18n$t("Couche A"), choices = NULL)),
          column(3, selectInput(ns("protigy_feat_a"), i18n$t("Variable A"), choices = NULL)),
          column(3, selectInput(ns("protigy_layer_b"), i18n$t("Couche B"), choices = NULL)),
          column(3, selectInput(ns("protigy_feat_b"), i18n$t("Variable B"), choices = NULL))
        ),
        fluidRow(
          column(4, selectInput(ns("protigy_corr_method"), i18n$t("Méthode"),
                                choices = c("pearson", "spearman"), selected = "pearson")),
          column(4, div(style = "margin-top:24px;",
                        actionButton(ns("btn_protigy_corr"),
                                     i18n$t("Corrélation inter-couches"),
                                     icon = icon("chart-line"),
                                     class = "btn-primary btn-sm")))
        ),
        div(class = "mb-2", style = "overflow-x:auto;",
            DT::DTOutput(ns("protigy_layers_table"), height = "auto")),
        div(class = "mt-2 mb-2",
            verbatimTextOutput(ns("protigy_corr_status"), placeholder = TRUE)),
        card(full_screen = TRUE, height = "400px",
             card_header(div(class = "d-flex justify-content-between align-items-center",
                             span(i18n$t("Nuage inter-couches (ProTIGY v2)")),
                             downloadButton(ns("dl_protigy_corr_html"), "HTML", class = "btn-sm btn-outline-secondary"))),
             card_body(class = "p-0", plotly::plotlyOutput(ns("protigy_corr_plot"), height = "100%")))
      ),
      nav_panel(
        i18n$t("Resume"),
        value = "summary",
        uiOutput(ns("summary_ui")),
        DT::DTOutput(ns("n_per_dataset_table")),
        card(
          class = "mt-3",
          card_header(i18n$t("Gestion Mémoire & Chargement Paresseux (TissUUmaps 4)")),
          card_body(
            uiOutput(ns("spatial_lazy_status_ui")),
            fluidRow(
              column(5, selectInput(ns("spatial_lazy_target"), i18n$t("Échantillon cible"), choices = NULL)),
              column(7, div(style = "margin-top:24px; display:flex; gap:8px; flex-wrap:wrap;",
                            actionButton(ns("btn_spatial_unload"),
                                         i18n$t("Décharger en disque"),
                                         icon = icon("box-archive"),
                                         class = "btn-outline-warning btn-sm"),
                            actionButton(ns("btn_spatial_reload"),
                                         i18n$t("Recharger en RAM"),
                                         icon = icon("rotate-right"),
                                         class = "btn-outline-primary btn-sm")))
            ),
            div(class = "mt-2", DT::DTOutput(ns("spatial_lazy_inventory_dt")))
          )
        )
      )
    )
}

mod_spatial_multi_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # Session-scoped scalar translation (plain strings, never HTML spans).
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # i18n: push translated labels/choices for build-time-frozen inputs on
    # every language change (values NEVER change; selection is preserved).
    observeEvent(global_data$language, {
      updateNumericInput(session, "npcs", label = .tr("Composantes PCA"))
      updateNumericInput(session, "resolution", label = .tr("Resolution (Leiden)"))
      updateCheckboxInput(session, "use_harmony",
        label = .tr("Correction de batch (Harmony, groupe = échantillon)"))
      updateRadioButtons(session, "section_color_by",
        label = .tr("Colorer les cartes par section"),
        choices = stats::setNames(c("ncount", "cluster"),
                                  c(.tr("nCount (avant intégration)"),
                                    .tr("Cluster integre (après intégration)"))))
      updateSelectizeInput(session, "milo_ref_datasets",
        label = .tr("Échantillons Référence (>= 2)"))
      updateSelectizeInput(session, "milo_target_datasets",
        label = .tr("Échantillons Cible (>= 2)"))
      updateActionButton(session, "btn_spatial_milo",
        label = .tr("Lancer Milo spatial"))
      updateSelectInput(session, "spatial_lazy_target",
        label = .tr("Échantillon cible"))
      updateActionButton(session, "btn_spatial_unload",
        label = .tr("Décharger en disque"))
      updateActionButton(session, "btn_spatial_reload",
        label = .tr("Recharger en RAM"))
    }, ignoreInit = TRUE)

    # ── Dataset picker (dynamic: reflects whatever has been imported) ────
    output$dataset_picker_ui <- renderUI({
      global_data$language  # re-render on language switch
      ds_names <- names(global_data$spatial_datasets)
      if (length(ds_names) < 2) {
        return(div(class = "alert alert-warning", style = "font-size:0.8rem;",
                    sprintf(.tr("%d échantillon(s) importé(s) — importez-en au moins 2 (onglet Import > Spatial) pour utiliser cette page."),
                            length(ds_names))))
      }
      labels <- vapply(ds_names, function(nm) {
        entry <- global_data$spatial_datasets[[nm]]
        if (is.null(entry) || isTRUE(entry$unloaded) || is.null(entry$sketch)) {
          paste0(nm, " [", .tr("déchargé sur disque"), "]")
        } else {
          nm
        }
      }, character(1))
      checkboxGroupInput(ns("selected_datasets"), .tr("Échantillons a comparer"),
                         choices = stats::setNames(ds_names, labels),
                         selected = ds_names)
    })

    selected_ds <- reactive({
      req(global_data$spatial_datasets)
      sel <- input$selected_datasets %||% names(global_data$spatial_datasets)
      intersect(sel, names(global_data$spatial_datasets))
    })

    # ── Async integration task (mirai) ───────────────────────────────────
    log_file <- spatial_log_path(session, "multi_integrate")
    tracker  <- create_reactive_tracker(session, log_file)

    integrate_task <- ExtendedTask$new(function(sketch_paths, npcs, resolution, use_harmony, log_file) {
      mirai::mirai(
        {
          integrate_spatial_sketches(
            sketch_paths = sketch_paths, npcs = npcs, resolution = resolution,
            use_harmony = use_harmony, log_file = log_file
          )
        },
        sketch_paths = sketch_paths, npcs = npcs, resolution = resolution,
        use_harmony = use_harmony, log_file = log_file,
        .timeout = MIRAI_TASK_TIMEOUT_MS
      )
    })
    bslib::bind_task_button(integrate_task, "btn_integrate")

    observeEvent(input$btn_integrate, {
      ds <- selected_ds()
      if (length(ds) < 2) {
        showNotification(.tr("Sélectionnez au moins 2 échantillons."), type = "warning", duration = 6)
        return()
      }
      ds_map <- global_data$spatial_datasets %||% list()
      for (nm in ds) {
        entry <- ds_map[[nm]]
        if (is.null(entry) || isTRUE(entry$unloaded) || is.null(entry$sketch)) {
          if (exists("ts_spatial_reload_dataset", mode = "function")) {
            reload_res <- tryCatch(
              ts_spatial_reload_dataset(ds_map, nm),
              error = function(e) e
            )
            if (inherits(reload_res, "error")) {
              showNotification(
                sprintf(.tr("Intégration impossible : '%s' est déchargé et le rechargement a échoué (%s)."),
                        nm, conditionMessage(reload_res)),
                type = "error", duration = 8
              )
              return()
            }
            ds_map <- reload_res$spatial_datasets
            global_data$spatial_datasets <- ds_map
            showNotification(
              sprintf(.tr("Échantillon '%s' rechargé depuis le disque pour l'intégration."), nm),
              type = "message", duration = 4
            )
          } else {
            showNotification(
              sprintf(.tr("Intégration impossible : '%s' est déchargé sur disque."), nm),
              type = "error", duration = 8
            )
            return()
          }
        }
      }
      reset_log(log_file)
      sketch_paths <- stats::setNames(
        lapply(ds, function(nm) {
          tmp <- tempfile(fileext = ".rds")
          saveRDS(global_data$spatial_datasets[[nm]]$sketch, tmp)
          tmp
        }),
        ds
      )
      integrate_task$invoke(
        sketch_paths = sketch_paths, npcs = input$npcs, resolution = input$resolution,
        use_harmony = isTRUE(input$use_harmony), log_file = log_file
      )
    })

    integration_result <- reactiveVal(NULL)
    observeEvent(global_data$spatial_multi_integration, {
      integration_result(global_data$spatial_multi_integration)
    }, ignoreNULL = FALSE)
    observeEvent(integrate_task$status(), {
      if (integrate_task$status() == "success") {
        res <- integrate_task$result()
        integration_result(res)
        global_data$spatial_multi_integration <- list(
          embeddings = res$embeddings, n_per_dataset = res$n_per_dataset,
          reduction_used = res$reduction_used, datasets = selected_ds(),
          computed_at = Sys.time()
        )
        updateRadioButtons(session, "section_color_by", selected = "cluster")
        if (isTRUE(input$use_harmony) && identical(res$reduction_used, "pca")) {
          showNotification(
            .tr("Integration terminée avec repli sur PCA (Harmony indisponible ou en échec — voir le log)."),
            type = "warning", duration = 8
          )
        } else {
          showNotification(.tr("Integration terminée."), type = "message", duration = 5)
        }
      } else if (integrate_task$status() == "error") {
        if (exists("ts_async_reset_on_timeout", mode = "function")) ts_async_reset_on_timeout(integrate_task)
        showNotification(
          .tr("Erreur (ou depassement du délai) pendant l'intégration multi-échantillons — voir le log. Essayez 'Reinitialiser les daemons' dans l'entete Spatial puis relancez."),
          type = "error", duration = 12)
      }
    })

    output$integrate_progress_text <- renderText({
      global_data$language  # re-render on language switch
      lines <- tracker()
      if (length(lines) == 0) return(.tr("En attente..."))
      paste(lines, collapse = "\n")
    })

    # ── Per-section spatial maps (cheap, synchronous — sketch + coords) ──
    # Palette partagee (R/palettes.R::spatial_discrete_colors) : suit le
    # selecteur global de l'onglet Visualisation ; repli Dark 3 inchange
    # pour la palette "Défaut".
    cluster_palette <- function(v, kind = "cluster") spatial_discrete_colors(v, shared_rv, kind = kind)

    section_df <- function(dataset_name) {
      obj <- global_data$spatial_datasets[[dataset_name]]
      req(obj, !isTRUE(obj$unloaded), obj$sketch, obj$coords)
      sk_ids <- colnames(obj$sketch)
      df <- obj$coords[match(sk_ids, obj$coords$id), c("id", "x", "y")]

      if (identical(input$section_color_by, "cluster") && !is.null(integration_result())) {
        emb <- integration_result()$embeddings
        emb_ds <- emb[emb$dataset == dataset_name, ]
        m <- match(df$id, emb_ds$original_id)
        df$value <- emb_ds$cluster[m]
      } else {
        n_count <- Matrix::colSums(SeuratObject::LayerData(obj$sketch, layer = "counts"))
        df$value <- as.numeric(n_count[df$id])
      }
      df[stats::complete.cases(df[, c("x", "y")]), ]
    }

    output$section_maps_ui <- renderUI({
      global_data$language
      ds <- selected_ds()
      req(length(ds) > 0)
      ds_map <- global_data$spatial_datasets %||% list()
      div(
        style = "display:grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 1rem;",
        lapply(ds, function(nm) {
          entry <- ds_map[[nm]]
          if (is.null(entry) || isTRUE(entry$unloaded) || is.null(entry$sketch)) {
            card(height = "380px",
                 card_header(nm),
                 card_body(
                   div(class = "alert alert-info m-3",
                       bsicons::bs_icon("hdd"), " ",
                       .tr("Échantillon déchargé sur disque (TissUUmaps 4) — rechargez-le depuis l'onglet Résumé ou activez-le pour afficher la carte."))
                 ))
          } else {
            card(height = "380px",
                 card_header(nm),
                 card_body(class = "p-0", plotly::plotlyOutput(ns(paste0("map_", nm)), height = "100%")))
          }
        })
      )
    })

    observe({
      ds <- selected_ds()
      req(length(ds) > 0)
      ds_map <- global_data$spatial_datasets %||% list()
      for (nm in ds) {
        entry <- ds_map[[nm]]
        if (is.null(entry) || isTRUE(entry$unloaded) || is.null(entry$sketch)) next
        local({
          dataset_name <- nm
          output_id <- paste0("map_", dataset_name)
          output[[output_id]] <- plotly::renderPlotly({
            df <- section_df(dataset_name)
            req(nrow(df) > 0)

            if (is.numeric(df$value)) {
              pal <- leaflet::colorNumeric(spatial_color_ramp_hex(shared_rv), domain = range(df$value, na.rm = TRUE), na.color = "#CCCCCC")
              cols <- pal(df$value)
            } else {
              pal <- cluster_palette(df$value)
              cols <- if (!is.null(pal)) pal[as.character(df$value)] else "#CCCCCC"
              cols[is.na(cols)] <- "#CCCCCC"
            }

            plotly::plot_ly(
              data = df, x = ~x, y = ~-y, type = "scattergl", mode = "markers",
              marker = list(color = cols, size = 5, opacity = 0.85),
              text = ~paste0("ID: ", id, "<br>Valeur: ", value), hoverinfo = "text"
            ) |>
              plotly::layout(
                margin = list(l = 5, r = 5, t = 5, b = 5),
                xaxis = list(title = "", zeroline = FALSE, showgrid = FALSE),
                yaxis = list(title = "", zeroline = FALSE, showgrid = FALSE, scaleanchor = "x", scaleratio = 1)
              )
          })
        })
      }
    })

    # ── Joint UMAP (post-integration) ────────────────────────────────────
    output$umap_by_dataset <- plotly::renderPlotly({
      req(integration_result())
      emb <- integration_result()$embeddings
      pal <- cluster_palette(emb$dataset, kind = "dataset")
      plotly::plot_ly(emb, x = ~dim1, y = ~dim2, color = ~dataset, colors = pal,
                      type = "scattergl", mode = "markers",
                      marker = list(size = 5, opacity = 0.7)) |>
        plotly::layout(margin = list(l = 20, r = 20, t = 20, b = 20))
    })

    output$umap_by_cluster <- plotly::renderPlotly({
      req(integration_result())
      emb <- integration_result()$embeddings
      pal <- cluster_palette(emb$cluster)
      plotly::plot_ly(emb, x = ~dim1, y = ~dim2, color = ~cluster, colors = pal,
                      type = "scattergl", mode = "markers",
                      marker = list(size = 5, opacity = 0.7)) |>
        plotly::layout(margin = list(l = 20, r = 20, t = 20, b = 20))
    })

    # =========================================================================
    # B3 (vague 5) — Composition différentielle inter-echantillons
    # compute_composition_differential(embeddings) -> list(contingency=table,
    # chisq=list(statistic,p_value,method), residuals=data.frame(dataset,
    # cluster,std_resid), proportions=data.frame(dataset,cluster,proportion,n))
    # Purely reactive off integration_result() -- no extra button, same
    # convention as mod_spatial_deconv.R's colocalisation heatmap (B2).
    # =========================================================================
    composition_diff_result <- reactive({
      req(integration_result())
      tryCatch(
        compute_composition_differential(integration_result()$embeddings),
        error = function(e) {
          showNotification(paste(.tr("Erreur test de composition différentielle :"), conditionMessage(e)),
                           type = "error", duration = 8)
          NULL
        }
      )
    })

    output$diffcomp_summary_ui <- renderUI({
      global_data$language  # re-render on language switch
      res <- composition_diff_result()
      if (is.null(res)) {
        return(div(class = "alert alert-light",
                    .tr("Calculez d'abord une integration conjointe (bouton \"Lancer l'integration\" dans le panneau lateral).")))
      }
      sig <- if (res$chisq$p_value < 0.05) .tr("SIGNIFICATIVE") else .tr("non significative")
      p_str <- if (is.na(res$chisq$p_value)) "= NA" else if (res$chisq$p_value < 2.2e-16) "< 2.2e-16" else sprintf("= %.4g", res$chisq$p_value)
      div(class = if (res$chisq$p_value < 0.05) "alert alert-success" else "alert alert-light",
          sprintf(.tr("Chi2 = %.1f, p %s (%s) — composition %s entre échantillons (seuil 0.05)."),
                  res$chisq$statistic, p_str, res$chisq$method, sig))
    })

    output$diffcomp_resid_plot <- renderPlot({
      global_data$language  # re-render on language switch
      res <- req(composition_diff_result())
      ggplot2::ggplot(res$residuals, ggplot2::aes(x = cluster, y = dataset, fill = std_resid)) +
        ggplot2::geom_tile() +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", std_resid)), size = 3.2) +
        spatial_diverging_scale(shared_rv, aesthetic = "fill") +
        ts_theme("minimal", 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(x = .tr("Cluster"), y = .tr("Échantillon"), fill = .tr("Résidu\nstandardisé"),
                      title = .tr("Ecarts a l'independance (dataset x cluster)"))
    })

    output$diffcomp_prop_plot <- renderPlot({
      global_data$language  # re-render on language switch
      res <- req(composition_diff_result())
      lv  <- sort(unique(as.character(res$proportions$cluster)))
      ggplot2::ggplot(res$proportions, ggplot2::aes(x = dataset, y = proportion, fill = cluster)) +
        ggplot2::geom_col() +
        ggplot2::scale_fill_manual(values = spatial_discrete_colors(lv, shared_rv, kind = "cluster")) +
        ts_theme("minimal", 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)) +
        ggplot2::labs(x = NULL, y = .tr("Proportion"), fill = .tr("Cluster"),
                      title = .tr("Composition en clusters par échantillon"))
    })

    output$diffcomp_contingency_table <- DT::renderDT({
      global_data$language  # re-render on language switch
      res <- req(composition_diff_result())
      tab <- as.data.frame.matrix(res$contingency)
      tab <- cbind(Échantillon = rownames(tab), tab)
      colnames(tab)[1] <- .tr("Échantillon")
      ts_datatable(tab, page_length = 15L, filename_base = "spatial_multi_contingency",
                   filter = "none")
    })

    # ── Summary ───────────────────────────────────────────────────────────
    output$summary_ui <- renderUI({
      global_data$language  # re-render on language switch
      res <- integration_result()
      if (is.null(res)) {
        return(div(class = "alert alert-light",
                    .tr("Aucune integration calculee pour le moment. Selectionnez des echantillons et cliquez \"Lancer l'integration\".")))
      }
      msg_box <- div(class = "alert alert-success",
          .t_fmt(.tr("Integration terminée — reduction utilisee : {red} ; {n} elements au total sur {ds} échantillon(s)."),
                 red = res$reduction_used, n = nrow(res$embeddings),
                 ds = length(unique(res$embeddings$dataset))))
      if (isTRUE(res$harmony_fallback) || (isTRUE(input$use_harmony) && identical(res$reduction_used, "pca"))) {
        tagList(
          msg_box,
          div(class = "alert alert-warning mt-2",
              .tr("Note : Harmony était activé mais le calcul a basculé sur PCA brute (package absent ou échec de convergence)."))
        )
      } else {
        msg_box
      }
    })

    output$n_per_dataset_table <- DT::renderDT({
      global_data$language  # re-render on language switch
      res <- integration_result()
      req(res)
      tab <- as.data.frame(res$n_per_dataset)
      colnames(tab) <- c(.tr("Échantillon"), .tr("Elements (sketch)"))
      ts_datatable(tab, page_length = 15L, filename_base = "spatial_multi_n_per_dataset",
                   filter = "none", scroll_x = FALSE)
    })

    # ── A-SP-09 (TissUUmaps 4) : Lazy Load / Manual Unload Spatial Objects ──
    observe({
      ds_map <- global_data$spatial_datasets %||% list()
      nms <- names(ds_map) %||% character(0)
      cur <- isolate(input$spatial_lazy_target)
      sel <- if (!is.null(cur) && cur %in% nms) {
        cur
      } else {
        inactive <- setdiff(nms, global_data$active_spatial_dataset %||% "")
        if (length(inactive) > 0L) inactive[1L] else if (length(nms) > 0L) nms[1L] else character(0)
      }
      updateSelectInput(session, "spatial_lazy_target", choices = nms, selected = sel)
    })

    output$spatial_lazy_status_ui <- renderUI({
      global_data$language
      ds_map <- global_data$spatial_datasets %||% list()
      if (length(ds_map) == 0L) {
        return(div(class = "alert alert-light small mb-2",
                   .tr("Aucun échantillon spatial importé.")))
      }
      if (!exists("ts_spatial_memory_summary", mode = "function")) {
        return(NULL)
      }
      ms <- ts_spatial_memory_summary(ds_map, active_name = global_data$active_spatial_dataset)
      div(
        class = "alert alert-light small mb-2",
        sprintf(.tr("Échantillons : %d total | %d en RAM | %d déchargé(s) sur disque | RAM sketches ~%.2f Mo (libérable inactif : ~%.2f Mo)"),
                ms$n_total_ds, ms$n_loaded, ms$n_unloaded, ms$total_ram_mb, ms$reclaimable_inactive_mb)
      )
    })

    output$spatial_lazy_inventory_dt <- DT::renderDT({
      global_data$language
      ds_map <- global_data$spatial_datasets %||% list()
      req(length(ds_map) > 0L, exists("ts_spatial_object_inventory", mode = "function"))
      inv <- ts_spatial_object_inventory(ds_map, active_name = global_data$active_spatial_dataset)
      if (exists("ts_datatable", mode = "function")) {
        ts_datatable(inv, page_length = 10L, filename_base = "spatial_lazy_inventory",
                     filter = "none", scroll_x = TRUE)
      } else {
        DT::datatable(inv, options = list(pageLength = 10L, scrollX = TRUE), rownames = FALSE)
      }
    })

    observeEvent(input$btn_spatial_unload, {
      global_data$language
      target <- input$spatial_lazy_target
      ds_map <- global_data$spatial_datasets %||% list()
      if (is.null(target) || !nzchar(target) || !(target %in% names(ds_map))) {
        showNotification(.tr("Sélectionnez un échantillon spatial valide."), type = "warning", duration = 5)
        return()
      }
      entry <- ds_map[[target]]
      has_bp_parent <- !is.null(entry$bpcells_dir) && is.character(entry$bpcells_dir) &&
        length(entry$bpcells_dir) == 1L && !is.na(entry$bpcells_dir) &&
        nzchar(entry$bpcells_dir) &&
        !grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", entry$bpcells_dir) &&
        dir.exists(dirname(entry$bpcells_dir))
      lazy_cache_dir <- if (!has_bp_parent) {
        d <- file.path(tempdir(), "biomentat_spatial_lazy")
        if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
        d
      } else {
        NULL
      }
      res <- tryCatch(
        ts_spatial_unload_dataset(
          ds_map,
          name = target,
          cache_dir = lazy_cache_dir,
          allow_active = FALSE,
          active_name = global_data$active_spatial_dataset
        ),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        showNotification(conditionMessage(res), type = "error", duration = 6)
        return()
      }
      global_data$spatial_datasets <- res$spatial_datasets
      gc(FALSE)
      showNotification(
        sprintf(.tr("Échantillon '%s' déchargé sur disque (~%.2f Mo libérés)."), target, res$freed_mb_est),
        type = "message", duration = 5
      )
    })

    observeEvent(input$btn_spatial_reload, {
      global_data$language
      target <- input$spatial_lazy_target
      ds_map <- global_data$spatial_datasets %||% list()
      if (is.null(target) || !nzchar(target) || !(target %in% names(ds_map))) {
        showNotification(.tr("Sélectionnez un échantillon spatial valide."), type = "warning", duration = 5)
        return()
      }
      res <- tryCatch(
        ts_spatial_reload_dataset(ds_map, name = target),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        showNotification(conditionMessage(res), type = "error", duration = 6)
        return()
      }
      global_data$spatial_datasets <- res$spatial_datasets
      if (identical(target, global_data$active_spatial_dataset)) {
        global_data$spatial_obj <- res$spatial_datasets[[target]]
      }
      showNotification(
        sprintf(.tr("Échantillon '%s' rechargé en RAM (%s)."), target, res$source),
        type = "message", duration = 5
      )
    })

    # ── P2.4 (iii): Abondance différentielle spatiale (Milo spatial) ────────
    milo_source <- reactive({
      integration_result() %||% global_data$spatial_multi_integration
    })

    observe({
      res <- milo_source()
      if (is.null(res) || is.null(res$embeddings) || !"dataset" %in% colnames(res$embeddings)) {
        return()
      }
      ds_choices <- sort(unique(as.character(res$embeddings$dataset)))
      prev_ref <- intersect(input$milo_ref_datasets %||% character(0), ds_choices)
      prev_tgt <- intersect(input$milo_target_datasets %||% character(0), ds_choices)
      updateSelectizeInput(session, "milo_ref_datasets", choices = ds_choices, selected = prev_ref)
      updateSelectizeInput(session, "milo_target_datasets", choices = ds_choices, selected = prev_tgt)
    })

    spatial_milo_res <- reactiveVal(NULL)

    observeEvent(input$btn_spatial_milo, {
      global_data$language
      res <- milo_source()
      if (is.null(res) || is.null(res$embeddings) || nrow(res$embeddings) < 10L) {
        showNotification(.tr("Lancez d'abord l'intégration multi-échantillons avant Milo spatial."),
                         type = "error", duration = 8)
        return()
      }
      ref_ds <- unique(as.character(input$milo_ref_datasets %||% character(0)))
      tgt_ds <- unique(as.character(input$milo_target_datasets %||% character(0)))
      if (length(ref_ds) < 2L || length(tgt_ds) < 2L || length(intersect(ref_ds, tgt_ds)) > 0L) {
        showNotification(.tr("Sélectionnez au moins 2 échantillons Référence et 2 échantillons Cible disjoints."),
                         type = "error", duration = 8)
        return()
      }

      emb_df <- res$embeddings
      emb_sub <- emb_df[as.character(emb_df$dataset) %in% c(ref_ds, tgt_ds), , drop = FALSE]
      coord_cols <- if (all(c("dim1", "dim2") %in% colnames(emb_sub))) {
        c("dim1", "dim2")
      } else {
        c("UMAP_1", "UMAP_2")
      }
      if (!all(coord_cols %in% colnames(emb_sub)) || nrow(emb_sub) < 10L) {
        showNotification(.tr("Coordonnées d'embedding ou effectif insuffisants pour Milo spatial."),
                         type = "error", duration = 8)
        return()
      }

      spot_ids <- if ("cell_id" %in% colnames(emb_sub)) {
        as.character(emb_sub$cell_id)
      } else if (!is.null(emb_sub$original_id)) {
        make.unique(paste0(as.character(emb_sub$dataset), "_", as.character(emb_sub$original_id)))
      } else {
        paste0("spot_", seq_len(nrow(emb_sub)))
      }

      emb_mat <- as.matrix(emb_sub[, coord_cols, drop = FALSE])
      storage.mode(emb_mat) <- "double"
      rownames(emb_mat) <- spot_ids

      meta_df <- data.frame(
        sample = as.character(emb_sub$dataset),
        condition = ifelse(as.character(emb_sub$dataset) %in% ref_ds, "ref", "target"),
        niche = if ("cluster" %in% colnames(emb_sub)) as.character(emb_sub$cluster) else "C0",
        row.names = spot_ids,
        stringsAsFactors = FALSE
      )

      milo_out <- tryCatch(
        spatial_milo_da(
          embedding = emb_mat,
          metadata = meta_df,
          sample_col = "sample",
          condition_col = "condition",
          ref_level = "ref",
          target_level = "target",
          niche_col = "niche"
        ),
        error = function(e) e
      )

      if (inherits(milo_out, "error")) {
        showNotification(sprintf(.tr("Milo spatial impossible : %s"), conditionMessage(milo_out)),
                         type = "error", duration = 10)
        return()
      }
      spatial_milo_res(milo_out)
      showNotification(.tr("\u2713 Milo spatial terminé."), type = "message", duration = 5)
    })

    output$spatial_milo_status <- renderText({
      global_data$language
      r <- spatial_milo_res()
      if (is.null(r)) {
        return(.tr("En attente \u2014 sélectionnez >= 2 échantillons Référence et >= 2 Cible puis lancez Milo spatial."))
      }
      n_sig <- sum(r$DA_table$FDR < 0.05, na.rm = TRUE)
      sprintf(.tr("Milo spatial : %d voisinages testés | %d significatifs (FDR < 0.05) | k=%d"),
              nrow(r$DA_table), n_sig, r$parameters$k)
    })

    output$spatial_milo_table <- DT::renderDT({
      global_data$language
      r <- req(spatial_milo_res())
      ts_datatable(r$DA_table, page_length = 15L, filename_base = "spatial_milo_da")
    })

    # =========================================================================
    # VoltRon — Recalage spatial affine par paires de repères
    # =========================================================================
    voltron_res <- reactiveVal(NULL)

    observe({
      ds_map <- global_data$spatial_datasets %||% list()
      nms <- names(ds_map)
      if (length(nms) > 0L) {
        updateSelectInput(session, "voltron_ref_ds", choices = nms, selected = nms[1L])
        updateSelectInput(session, "voltron_qry_ds", choices = nms,
                          selected = if (length(nms) >= 2L) nms[2L] else nms[1L])
      }
    })

    observeEvent(input$btn_voltron_autolandmarks, {
      ds_map <- global_data$spatial_datasets %||% list()
      ref_nm <- input$voltron_ref_ds
      qry_nm <- input$voltron_qry_ds
      req(nzchar(ref_nm), nzchar(qry_nm), !is.null(ds_map[[ref_nm]]), !is.null(ds_map[[qry_nm]]))
      rc <- ds_map[[ref_nm]]$coords
      qc <- ds_map[[qry_nm]]$coords
      if (is.null(rc) || is.null(qc) || nrow(rc) < 3L || nrow(qc) < 3L) return()
      rx <- range(rc$x, na.rm = TRUE); ry <- range(rc$y, na.rm = TRUE)
      qx <- range(qc$x, na.rm = TRUE); qy <- range(qc$y, na.rm = TRUE)
      txt <- paste(
        sprintf("%.2f,%.2f,%.2f,%.2f", qx[1], qy[1], rx[1], ry[1]),
        sprintf("%.2f,%.2f,%.2f,%.2f", qx[2], qy[1], rx[2], ry[1]),
        sprintf("%.2f,%.2f,%.2f,%.2f", mean(qx), qy[2], mean(rx), ry[2]),
        sep = "\n"
      )
      updateTextAreaInput(session, "voltron_landmarks_csv", value = txt)
    })

    observeEvent(input$btn_voltron_align, {
      ds_map <- global_data$spatial_datasets %||% list()
      ref_nm <- input$voltron_ref_ds
      qry_nm <- input$voltron_qry_ds
      req(nzchar(ref_nm), nzchar(qry_nm), !is.null(ds_map[[ref_nm]]), !is.null(ds_map[[qry_nm]]))
      rc <- ds_map[[ref_nm]]$coords
      qc <- ds_map[[qry_nm]]$coords
      req(!is.null(rc), !is.null(qc), nrow(rc) > 0L, nrow(qc) > 0L)

      lines <- trimws(unlist(strsplit(input$voltron_landmarks_csv %||% "", "\n")))
      lines <- lines[nzchar(lines)]
      parsed <- tryCatch({
        mat <- do.call(rbind, lapply(lines, function(ln) as.numeric(trimws(strsplit(ln, ",")[[1L]]))))
        if (is.null(mat) || ncol(mat) != 4L || any(!is.finite(mat))) stop("Format CSV invalide (4 colonnes requises).", call. = FALSE)
        mat
      }, error = function(e) e)

      if (inherits(parsed, "error")) {
        showNotification(conditionMessage(parsed), type = "error", duration = 6)
        return()
      }

      reg <- tryCatch(
        ts_spatial_register_slices(
          ref_coords = rc,
          query_coords = qc,
          src_landmarks = parsed[, 1:2, drop = FALSE],
          dst_landmarks = parsed[, 3:4, drop = FALSE]
        ),
        error = function(e) e
      )
      if (inherits(reg, "error")) {
        showNotification(conditionMessage(reg), type = "error", duration = 8)
        return()
      }
      voltron_res(reg)
      showNotification(sprintf(.tr("Alignement VoltRon terminé (RMSE = %.4f)."), reg$fit$rmse),
                       type = "message", duration = 5)
    })

    output$voltron_status <- renderText({
      global_data$language
      r <- voltron_res()
      if (is.null(r)) return(.tr("En attente — sélectionnez deux coupes et cliquez sur Aligner (VoltRon)."))
      sprintf(.tr("Méthode : %s | Repères : %d | RMSE : %.4f | Spots alignés : %d"),
              r$fit$method, r$fit$n_landmarks, r$fit$rmse, nrow(r$registered_query))
    })

    output$voltron_overlay_plot <- plotly::renderPlotly({
      r <- req(voltron_res())
      df <- r$overlay_df
      plotly::plot_ly(df, x = ~x, y = ~-y, color = ~slice,
                      colors = c(reference = "#1f77b4", registered_query = "#ff7f0e"),
                      type = "scattergl", mode = "markers",
                      marker = list(size = 5, opacity = 0.65)) |>
        plotly::layout(margin = list(l = 20, r = 20, t = 20, b = 20),
                       yaxis = list(scaleanchor = "x", scaleratio = 1))
    })

    # =========================================================================
    # ProTIGY v2 — Empilement multi-couches & corrélation inter-couches
    # =========================================================================
    protigy_stack_rv <- reactive({
      sobj <- global_data$spatial_obj
      req(!is.null(sobj), !is.null(sobj$sketch), !is.null(sobj$coords))
      sk <- sobj$sketch
      st <- ts_protigy_create_stack(sobj$coords)
      # Layer 1: normalized RNA (top 200 variable or first 200 features for responsiveness)
      rna_mat <- tryCatch(SeuratObject::LayerData(sk, layer = "data"), error = function(e) NULL)
      if (is.null(rna_mat) || nrow(rna_mat) == 0L) {
        rna_mat <- tryCatch(SeuratObject::LayerData(sk, layer = "counts"), error = function(e) NULL)
      }
      if (!is.null(rna_mat) && nrow(rna_mat) > 0L) {
        keep_g <- head(rownames(rna_mat), 200L)
        st <- ts_protigy_add_layer(st, "rna", rna_mat[keep_g, , drop = FALSE], modality = "rna")
      }
      # Layer 2: numeric metadata (QC / morphology / scores)
      md <- sk@meta.data
      num_cols <- vapply(md, is.numeric, logical(1))
      if (any(num_cols)) {
        st <- ts_protigy_add_layer(st, "metadata", md[, num_cols, drop = FALSE], modality = "metadata")
      }
      # Layer 3: extra assays (e.g. ADT / Protein) if present
      extra_assays <- setdiff(names(sk@assays), SeuratObject::DefaultAssay(sk))
      for (as_nm in extra_assays) {
        amat <- tryCatch(SeuratObject::LayerData(sk, assay = as_nm, layer = "data"),
                         error = function(e) tryCatch(SeuratObject::LayerData(sk, assay = as_nm, layer = "counts"), error = function(e2) NULL))
        if (!is.null(amat) && nrow(amat) > 0L) {
          st <- ts_protigy_add_layer(st, tolower(as_nm), amat, modality = tolower(as_nm))
        }
      }
      st
    })

    observe({
      st <- protigy_stack_rv()
      lnms <- names(st$layers)
      if (length(lnms) > 0L) {
        updateSelectInput(session, "protigy_layer_a", choices = lnms, selected = lnms[1L])
        updateSelectInput(session, "protigy_layer_b", choices = lnms,
                          selected = if (length(lnms) >= 2L) lnms[2L] else lnms[1L])
      }
    })

    observeEvent(input$protigy_layer_a, {
      st <- protigy_stack_rv()
      la <- input$protigy_layer_a
      req(nzchar(la), la %in% names(st$layers))
      feats <- rownames(st$layers[[la]])
      updateSelectInput(session, "protigy_feat_a", choices = head(feats, 200L), selected = feats[1L])
    })

    observeEvent(input$protigy_layer_b, {
      st <- protigy_stack_rv()
      lb <- input$protigy_layer_b
      req(nzchar(lb), lb %in% names(st$layers))
      feats <- rownames(st$layers[[lb]])
      updateSelectInput(session, "protigy_feat_b", choices = head(feats, 200L), selected = feats[1L])
    })

    output$protigy_layers_table <- DT::renderDT({
      st <- req(protigy_stack_rv())
      ts_datatable(ts_protigy_layer_summary(st), page_length = 8L, filename_base = "protigy_layers")
    })

    protigy_corr_res <- eventReactive(input$btn_protigy_corr, {
      st <- req(protigy_stack_rv())
      req(nzchar(input$protigy_layer_a), nzchar(input$protigy_feat_a),
          nzchar(input$protigy_layer_b), nzchar(input$protigy_feat_b))
      tryCatch(
        ts_protigy_cross_layer_corr(
          st,
          layer_a = input$protigy_layer_a, feature_a = input$protigy_feat_a,
          layer_b = input$protigy_layer_b, feature_b = input$protigy_feat_b,
          method = input$protigy_corr_method %||% "pearson"
        ),
        error = function(e) e
      )
    })

    output$protigy_corr_status <- renderText({
      global_data$language
      r <- protigy_corr_res()
      if (is.null(r)) return(.tr("Sélectionnez deux couches/variables et lancez la corrélation."))
      if (inherits(r, "error")) return(conditionMessage(r))
      sprintf(.tr("ProTIGY v2 (%s) : r = %.4f | p = %.3e | n = %d spots"),
              r$method, r$cor, r$p_value, r$n_shared)
    })

    output$protigy_corr_plot <- plotly::renderPlotly({
      r <- req(protigy_corr_res())
      req(!inherits(r, "error"))
      plotly::plot_ly(r$values_df, x = ~x, y = ~y, type = "scattergl", mode = "markers",
                      marker = list(size = 5, opacity = 0.65, color = "#2ca02c")) |>
        plotly::layout(
          xaxis = list(title = paste0(input$protigy_layer_a, ": ", input$protigy_feat_a)),
          yaxis = list(title = paste0(input$protigy_layer_b, ": ", input$protigy_feat_b)),
          margin = list(l = 45, r = 20, t = 20, b = 45)
        )
    })

    output$dl_voltron_overlay_html <- downloadHandler(
      filename = function() paste0("voltron_overlay_", Sys.Date(), ".html"),
      content  = function(file) {
        r <- tryCatch(voltron_res(), error = function(e) NULL)
        if (is.null(r) || inherits(r, "error") || !requireNamespace("htmlwidgets", quietly = TRUE)) {
          writeLines("<html><body><p>VoltRon alignment not yet computed.</p></body></html>", file)
          return()
        }
        p <- plotly::plot_ly() |>
          plotly::add_markers(x = r$src_aligned[, 1], y = r$src_aligned[, 2], name = "Source (aligned)") |>
          plotly::add_markers(x = r$dst_coords[, 1], y = r$dst_coords[, 2], name = "Target")
        htmlwidgets::saveWidget(p, file, selfcontained = TRUE)
      }
    )

    output$dl_protigy_corr_html <- downloadHandler(
      filename = function() paste0("protigy_corr_", Sys.Date(), ".html"),
      content  = function(file) {
        r <- tryCatch(protigy_corr_res(), error = function(e) NULL)
        if (is.null(r) || inherits(r, "error") || !requireNamespace("htmlwidgets", quietly = TRUE)) {
          writeLines("<html><body><p>ProTIGY correlation not yet computed.</p></body></html>", file)
          return()
        }
        p <- plotly::plot_ly(r$values_df, x = ~x, y = ~y, type = "scattergl", mode = "markers",
                             marker = list(size = 5, opacity = 0.65, color = "#2ca02c")) |>
          plotly::layout(
            xaxis = list(title = paste0(input$protigy_layer_a, ": ", input$protigy_feat_a)),
            yaxis = list(title = paste0(input$protigy_layer_b, ": ", input$protigy_feat_b))
          )
        htmlwidgets::saveWidget(p, file, selfcontained = TRUE)
      }
    )
  })
}
