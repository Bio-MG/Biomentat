# =============================================================================
# modules/sc/mod_sc_qc.R — BK-82: Standardized Multi-Sample Single-Cell QC Report
# =============================================================================

mod_sc_qc_ui <- function(id, i18n) {
  ns <- NS(id)
  tagList(
    h6(i18n$t("Rapport QC Multi-Échantillons"), style = "font-weight:bold;"),
    selectInput(ns("sample_col"), i18n$t("Colonne échantillon / donneur"), choices = c("orig.ident")),
    fluidRow(
      column(4, numericInput(ns("min_features"), i18n$t("Min gènes"), value = 200L, min = 0L, step = 50L)),
      column(4, numericInput(ns("max_features"), i18n$t("Max gènes"), value = 8000L, min = 100L, step = 500L)),
      column(4, numericInput(ns("max_mito"), i18n$t("Max % mito"), value = 20, min = 0, max = 100, step = 1))
    ),
    fluidRow(
      column(6, selectInput(ns("doublets_col"), i18n$t("Colonne doublets (opt.)"), choices = c("(aucune)" = ""))),
      column(6, selectInput(ns("ambient_col"), i18n$t("Colonne RNA ambiant (opt.)"), choices = c("(aucune)" = "")))
    ),
    div(class = "d-flex gap-2 mb-2",
        actionButton(ns("run_qc"), i18n$t("Calculer QC"), class = "btn-sm btn-primary"),
        actionButton(ns("apply_donor_filter"), i18n$t("Filtrer par donneur"), class = "btn-sm btn-warning"),
        downloadButton(ns("dl_qc_html"), i18n$t("Exporter HTML QC"), class = "btn-sm btn-outline-secondary")),
    uiOutput(ns("qc_status_ui")),
    DT::DTOutput(ns("qc_table")),
    tags$hr(class = "my-2"),
    h6(i18n$t("Diagnostics avancés (top gènes, HVG, PCA elbow)"), style = "font-weight:bold;"),
    bslib::navset_tab(
      id = ns("qc_stier_tabs"),
      bslib::nav_panel(i18n$t("Top gènes exprimés"), plotOutput(ns("qc_highest_expr_plot"), height = "340px")),
      bslib::nav_panel(i18n$t("HVG (moyenne–variance)"), plotOutput(ns("qc_hvg_plot"), height = "340px")),
      bslib::nav_panel(i18n$t("PCA Elbow"), plotOutput(ns("qc_elbow_plot"), height = "320px")),
      bslib::nav_panel(
        i18n$t("Ambiant & Doublets"),
        div(class = "small text-muted my-1",
            i18n$t("Fraction de RNA ambiant (rho), score de doublets et enrichissement kNN (UMAP).")),
        plotOutput(ns("qc_lw5_amb_dbl_plot"), height = "420px")
      ),
      bslib::nav_panel(
        i18n$t("Vues avancées"),
        div(
          class = "d-flex align-items-center justify-content-between my-2",
          checkboxInput(ns("sc_dark_theme"), i18n$t("Thème sombre"), value = FALSE)
        ),
        fluidRow(
          column(
            6,
            tags$strong(i18n$t("Tracks d'expression")),
            fluidRow(
              column(8, textInput(ns("tracks_genes"), i18n$t("Gènes (séparés par des virgules)"), value = "")),
              column(4, numericInput(ns("tracks_max_cells"), i18n$t("Max cellules"), value = 300L, min = 20L, max = 2000L, step = 50L))
            ),
            plotOutput(ns("qc_tracks_plot"), height = "340px")
          ),
          column(
            6,
            tags$strong(i18n$t("Heatmap PCA")),
            fluidRow(
              column(6, numericInput(ns("dim_heatmap_ndims"), i18n$t("Nombre de composantes"), value = 2L, min = 1L, max = 10L, step = 1L)),
              column(6, numericInput(ns("dim_heatmap_ngenes"), i18n$t("Top gènes par composante"), value = 10L, min = 2L, max = 30L, step = 1L))
            ),
            plotOutput(ns("qc_dim_heatmap_plot"), height = "340px")
          )
        ),
        tags$hr(class = "my-2"),
        fluidRow(
          column(
            6,
            tags$strong(i18n$t("Scatter cellules")),
            fluidRow(
              column(4, selectInput(ns("scatter_cell_a"), i18n$t("Cellule A"), choices = character(0))),
              column(4, selectInput(ns("scatter_cell_b"), i18n$t("Cellule B"), choices = character(0))),
              column(4, div(class = "pt-4", checkboxInput(ns("scatter_log"), i18n$t("Transformation log1p"), value = FALSE)))
            ),
            plotOutput(ns("qc_cell_scatter_plot"), height = "340px")
          ),
          column(
            6,
            tags$strong(i18n$t("Centroïdes de clusters")),
            plotOutput(ns("qc_centroids_plot"), height = "340px")
          )
        )
      ),
      bslib::nav_panel(
        i18n$t("Perturbation & Topologie"),
        fluidRow(
          column(
            6,
            tags$strong(i18n$t("Densité Mixscape")),
            fluidRow(
              column(7, selectInput(ns("w1b_mixscape_col"), i18n$t("Colonne perturbation"), choices = c("orig.ident"))),
              column(5, textInput(ns("w1b_mixscape_ctrl"), i18n$t("Label contrôle"), value = "NT"))
            ),
            plotOutput(ns("qc_w1b_mixscape_plot"), height = "340px")
          ),
          column(
            6,
            tags$strong(i18n$t("Distance d'énergie")),
            selectInput(ns("w1b_edist_col"), i18n$t("Colonne groupe (E-distance)"), choices = c("orig.ident")),
            plotOutput(ns("qc_w1b_edistance_plot"), height = "340px")
          )
        ),
        tags$hr(class = "my-2"),
        fluidRow(
          column(
            6,
            tags$strong(i18n$t("Graphe PAGA")),
            numericInput(ns("w1b_paga_k"), i18n$t("Voisins kNN (PAGA)"), value = 10L, min = 2L, max = 50L, step = 1L),
            plotOutput(ns("qc_w1b_paga_plot"), height = "340px")
          ),
          column(
            6,
            tags$strong(i18n$t("Comparaison adaptative métadonnées")),
            fluidRow(
              column(6, selectInput(ns("w1b_coldata_x"), i18n$t("Variable X"), choices = character(0))),
              column(6, selectInput(ns("w1b_coldata_y"), i18n$t("Variable Y"), choices = character(0)))
            ),
            plotOutput(ns("qc_w1b_coldata_plot"), height = "340px")
          )
        ),
        tags$hr(class = "my-2"),
        fluidRow(
          column(
            12,
            tags$strong(i18n$t("OncoPrint proxy expression")),
            textInput(ns("w1b_onco_genes"), i18n$t("Gènes OncoPrint (séparés par des virgules)"), value = ""),
            plotOutput(ns("qc_w1b_oncoprint_plot"), height = "360px")
          )
        )
      ),
      bslib::nav_panel(
        i18n$t("Assistant QC pas-à-pas (Trailmaker)"),
        value = "qc_wizard",
        div(
          class = "d-flex flex-wrap align-items-center justify-content-between gap-2 my-2",
          uiOutput(ns("wiz_step_header_ui")),
          div(
            class = "d-flex gap-2",
            actionButton(ns("wiz_prev"), i18n$t("Précédent"), class = "btn-sm btn-outline-secondary"),
            actionButton(ns("wiz_next"), i18n$t("Suivant"), class = "btn-sm btn-primary")
          )
        ),
        uiOutput(ns("wiz_summary_ui")),
        bslib::navset_hidden(
          id = ns("wiz_step_panels"),
          bslib::nav_panel_hidden(
            "step1",
            tags$strong(i18n$t("Étape 1 : Gènes & UMI par cellule")),
            fluidRow(
              class = "mt-2",
              column(3, numericInput(ns("wiz_min_features"), i18n$t("Min gènes"), value = 200L, min = 0L, step = 50L)),
              column(3, numericInput(ns("wiz_max_features"), i18n$t("Max gènes"), value = 8000L, min = 100L, step = 500L)),
              column(3, numericInput(ns("wiz_min_counts"), i18n$t("Min UMI"), value = 0L, min = 0L, step = 500L)),
              column(3, numericInput(ns("wiz_max_counts"), i18n$t("Max UMI (vide = ∞)"), value = NA, min = 0L, step = 5000L))
            )
          ),
          bslib::nav_panel_hidden(
            "step2",
            tags$strong(i18n$t("Étape 2 : Pourcentage Mitochondrial & Ribosomal")),
            fluidRow(
              class = "mt-2",
              column(6, sliderInput(ns("wiz_max_mito"), i18n$t("Max % Mitochondrial"), min = 0, max = 100, value = 20, step = 1)),
              column(6, sliderInput(ns("wiz_max_ribo"), i18n$t("Max % Ribosomal"), min = 0, max = 100, value = 100, step = 1))
            )
          ),
          bslib::nav_panel_hidden(
            "step3",
            tags$strong(i18n$t("Étape 3 : Doublets & RNA ambiant")),
            fluidRow(
              class = "mt-2",
              column(6, checkboxInput(ns("wiz_drop_doublets"), i18n$t("Exclure les doublets détectés"), value = FALSE)),
              column(6, sliderInput(ns("wiz_max_ambient"), i18n$t("Max fraction RNA ambiant"), min = 0, max = 1, value = 1, step = 0.05))
            )
          ),
          bslib::nav_panel_hidden(
            "step4",
            tags$strong(i18n$t("Étape 4 : Comparaison Pré vs Post & Appliquer")),
            div(
              class = "d-flex flex-wrap align-items-center gap-2 my-2",
              actionButton(ns("wiz_apply_filter"), i18n$t("Appliquer le filtre QC"), class = "btn-sm btn-warning"),
              downloadButton(ns("dl_wiz_prepost_csv"), i18n$t("Exporter Pré/Post CSV"), class = "btn-sm btn-outline-secondary")
            ),
            DT::DTOutput(ns("wiz_prepost_table")),
            tags$hr(class = "my-2"),
            fluidRow(
              column(6, plotOutput(ns("wiz_funnel_plot"), height = "340px")),
              column(
                6,
                selectInput(
                  ns("wiz_dist_metric"),
                  i18n$t("Métrique de distribution"),
                  choices = stats::setNames(
                    c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
                    c(
                      .tr_plain("Gènes détectés (nFeature_RNA)"),
                      .tr_plain("UMIs totaux (nCount_RNA)"),
                      .tr_plain("% Mitochondrial"),
                      .tr_plain("% Ribosomal")
                    )
                  )
                ),
                plotOutput(ns("wiz_prepost_plot"), height = "300px")
              )
            )
          )
        )
      )
    )
  )
}

mod_sc_qc_server <- function(id, global_data, shared_rv = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    last_qc <- reactiveVal(NULL)
    wizard_step <- reactiveVal(1L)

    .commit_qc_sc_obj <- function(new_obj) {
      global_data$sc_obj <- new_obj
    }

    observeEvent(global_data$sc_obj, {
      obj <- global_data$sc_obj
      req(obj)
      cols <- colnames(obj@meta.data)
      updateSelectInput(session, "sample_col", choices = cols,
                        selected = if ("orig.ident" %in% cols) "orig.ident" else cols[1L])
      opt_choices <- c("(aucune)" = "", stats::setNames(cols, cols))
      updateSelectInput(session, "doublets_col", choices = opt_choices, selected = "")
      updateSelectInput(session, "ambient_col", choices = opt_choices, selected = "")
      cells <- tryCatch(colnames(obj), error = function(e) character(0))
      cells_sub <- utils::head(cells, 200L)
      updateSelectInput(session, "scatter_cell_a", choices = cells_sub,
                        selected = if (length(cells_sub) >= 1L) cells_sub[1L] else character(0))
      updateSelectInput(session, "scatter_cell_b", choices = cells_sub,
                        selected = if (length(cells_sub) >= 2L) cells_sub[2L] else if (length(cells_sub) >= 1L) cells_sub[1L] else character(0))
      sel_def <- if ("orig.ident" %in% cols) "orig.ident" else cols[1L]
      updateSelectInput(session, "w1b_mixscape_col", choices = cols, selected = sel_def)
      updateSelectInput(session, "w1b_edist_col", choices = cols, selected = sel_def)
      updateSelectInput(session, "w1b_coldata_x", choices = cols, selected = cols[1L])
      updateSelectInput(session, "w1b_coldata_y", choices = cols,
                        selected = if (length(cols) >= 2L) cols[2L] else cols[1L])
    }, ignoreInit = FALSE)

    observeEvent(input$run_qc, {
      req(global_data$sc_obj)
      dcol <- if (nzchar(input$doublets_col %||% "")) input$doublets_col else NULL
      acol <- if (nzchar(input$ambient_col %||% "")) input$ambient_col else NULL
      qc <- tryCatch(
        sc_qc_compute_sample_metrics(
          global_data$sc_obj,
          sample_col   = input$sample_col %||% "orig.ident",
          doublets_col = dcol,
          ambient_col  = acol,
          min_features = input$min_features %||% 200L,
          max_features = input$max_features %||% Inf,
          max_mito     = input$max_mito %||% 20
        ),
        error = function(e) {
          showNotification(paste(.tr("Erreur QC:"), e$message), type = "error")
          NULL
        }
      )
      if (!is.null(qc)) last_qc(qc)
    })

    observeEvent(input$apply_donor_filter, {
      req(global_data$sc_obj)
      dcol <- if (nzchar(input$doublets_col %||% "")) input$doublets_col else NULL
      res <- tryCatch(
        sc_qc_filter_by_donor(
          global_data$sc_obj,
          sample_col    = input$sample_col %||% "orig.ident",
          min_features  = input$min_features %||% 200L,
          max_features  = input$max_features %||% Inf,
          max_mito      = input$max_mito %||% 20,
          drop_doublets = !is.null(dcol),
          doublets_col  = dcol
        ),
        error = function(e) {
          showNotification(paste(.tr("Erreur filtrage QC:"), e$message), type = "error")
          NULL
        }
      )
      if (!is.null(res)) {
        .commit_qc_sc_obj(res$object)
        last_qc(res$qc_summary)
        showNotification(
          sprintf("%s: %d -> %d (-%d)", .tr("Filtrage donneur appliqué"), res$before_n, res$after_n, res$dropped_n),
          type = "message"
        )
      }
    })

    # ── A-SC-16 (Trailmaker) : Assistant QC pas-à-pas ──────────────────────
    observeEvent(global_data$language, {
      updateSelectInput(
        session,
        "wiz_dist_metric",
        choices = stats::setNames(
          c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
          c(
            .tr("Gènes détectés (nFeature_RNA)"),
            .tr("UMIs totaux (nCount_RNA)"),
            .tr("% Mitochondrial"),
            .tr("% Ribosomal")
          )
        ),
        selected = isolate(input$wiz_dist_metric) %||% "nFeature_RNA"
      )
    }, ignoreInit = TRUE)

    observeEvent(input$wiz_prev, {
      s <- max(1L, wizard_step() - 1L)
      wizard_step(s)
      bslib::nav_select("wiz_step_panels", paste0("step", s), session = session)
    })

    observeEvent(input$wiz_next, {
      s <- min(4L, wizard_step() + 1L)
      wizard_step(s)
      bslib::nav_select("wiz_step_panels", paste0("step", s), session = session)
    })

    wizard_preview <- reactive({
      obj <- global_data$sc_obj
      req(obj)
      dcol <- if (nzchar(input$doublets_col %||% "")) input$doublets_col else NULL
      acol <- if (nzchar(input$ambient_col %||% "")) input$ambient_col else NULL
      min_f <- input$wiz_min_features
      if (is.null(min_f) || length(min_f) == 0L || is.na(min_f)) min_f <- 0L
      max_f <- input$wiz_max_features
      if (is.null(max_f) || length(max_f) == 0L || is.na(max_f)) max_f <- Inf
      min_c <- input$wiz_min_counts
      if (is.null(min_c) || length(min_c) == 0L || is.na(min_c)) min_c <- 0L
      max_c <- input$wiz_max_counts
      if (is.null(max_c) || length(max_c) == 0L || is.na(max_c)) max_c <- Inf

      tryCatch(
        ts_sc_qc_wizard_preview(
          obj,
          sample_col    = input$sample_col %||% "orig.ident",
          min_features  = min_f,
          max_features  = max_f,
          min_counts    = min_c,
          max_counts    = max_c,
          max_mito      = input$wiz_max_mito %||% 20,
          max_ribo      = input$wiz_max_ribo %||% 100,
          drop_doublets = isTRUE(input$wiz_drop_doublets),
          doublets_col  = dcol,
          max_ambient   = input$wiz_max_ambient %||% 1,
          ambient_col   = acol
        ),
        error = function(e) list(.error = conditionMessage(e))
      )
    })

    output$wiz_step_header_ui <- renderUI({
      s <- wizard_step()
      step_titles <- c(
        .tr("1. Gènes & UMI"),
        .tr("2. Mito & Ribo"),
        .tr("3. Doublets & Ambiant"),
        .tr("4. Pré vs Post & Appliquer")
      )
      badges <- lapply(seq_len(4L), function(k) {
        cls <- if (k == s) "badge text-bg-primary me-1" else if (k < s) "badge text-bg-success me-1" else "badge text-bg-secondary me-1"
        span(class = cls, step_titles[k])
      })
      div(class = "d-flex flex-wrap align-items-center gap-1", badges)
    })

    output$wiz_summary_ui <- renderUI({
      wiz <- wizard_preview()
      if (is.null(wiz)) return(NULL)
      if (!is.null(wiz$.error)) {
        return(div(class = "alert alert-danger py-1 px-2 small my-1", wiz$.error))
      }
      pct <- if (wiz$before_n > 0L) round(100 * wiz$after_n / wiz$before_n, 1) else 0
      cls <- if (wiz$after_n == 0L) "alert alert-warning py-1 px-2 small my-1" else "alert alert-info py-1 px-2 small my-1"
      div(
        class = cls,
        sprintf("%s : %d | %s : %d (%.1f%%) | %s : %d",
                .tr("Pré-filtre"), wiz$before_n,
                .tr("Post-filtre"), wiz$after_n, pct,
                .tr("Écartées"), wiz$dropped_n)
      )
    })

    output$wiz_prepost_table <- DT::renderDT({
      wiz <- wizard_preview()
      req(wiz, is.null(wiz$.error))
      ts_datatable(wiz$pre_post, page_length = 10L, filename_base = "sc_qc_wizard_pre_post")
    })

    output$wiz_funnel_plot <- renderPlot({
      wiz <- wizard_preview()
      req(wiz)
      validate(need(is.null(wiz$.error), wiz$.error))
      .apply_sc_theme(ts_plot_sc_qc_wizard_funnel(wiz))
    })

    output$wiz_prepost_plot <- renderPlot({
      wiz <- wizard_preview()
      req(wiz)
      validate(need(is.null(wiz$.error), wiz$.error))
      metric_use <- input$wiz_dist_metric %||% "nFeature_RNA"
      .apply_sc_theme(ts_plot_sc_qc_pre_post(wiz, metric = metric_use))
    })

    observeEvent(input$wiz_apply_filter, {
      req(global_data$sc_obj)
      wiz <- wizard_preview()
      if (!is.null(wiz$.error)) {
        showNotification(paste(.tr("Erreur assistant QC:"), wiz$.error), type = "error")
        return()
      }
      res <- tryCatch(
        ts_sc_qc_wizard_apply(global_data$sc_obj, wiz),
        error = function(e) {
          showNotification(paste(.tr("Erreur filtrage QC:"), e$message), type = "error")
          NULL
        }
      )
      if (!is.null(res)) {
        .commit_qc_sc_obj(res$object)
        dcol <- if (nzchar(input$doublets_col %||% "")) input$doublets_col else NULL
        acol <- if (nzchar(input$ambient_col %||% "")) input$ambient_col else NULL
        refreshed_qc <- tryCatch(
          sc_qc_compute_sample_metrics(
            res$object,
            sample_col   = input$sample_col %||% "orig.ident",
            doublets_col = dcol,
            ambient_col  = acol,
            min_features = wiz$thresholds$min_features,
            max_features = wiz$thresholds$max_features,
            max_mito     = wiz$thresholds$max_mito
          ),
          error = function(e) NULL
        )
        if (!is.null(refreshed_qc)) last_qc(refreshed_qc)
        showNotification(
          sprintf("%s: %d -> %d (-%d)", .tr("Filtre QC assistant appliqué"), res$before_n, res$after_n, res$dropped_n),
          type = "message"
        )
      }
    })

    output$dl_wiz_prepost_csv <- downloadHandler(
      filename = function() sprintf("biomentat_sc_qc_pre_post_%s.csv", format(Sys.Date(), "%Y%m%d")),
      content = function(file) {
        wiz <- wizard_preview()
        req(wiz, is.null(wiz$.error))
        utils::write.csv(wiz$pre_post, file = file, row.names = FALSE)
      }
    )

    output$qc_status_ui <- renderUI({
      qc <- last_qc()
      if (is.null(qc)) return(NULL)
      g <- qc$global
      div(class = "alert alert-info py-1 px-2 small",
          sprintf("Total: %d | Pass QC: %d (%.1f%%) | Median genes: %.0f | Median %%mito: %.2f%%",
                  g$n_cells, g$pass_qc_n, g$pass_qc_pct, g$median_genes, g$median_pct_mito))
    })

    output$qc_table <- DT::renderDT({
      qc <- last_qc()
      req(qc)
      ts_datatable(rbind(qc$global, qc$per_sample), page_length = 10L, filename_base = "sc_qc_summary")
    })

    output$dl_qc_html <- downloadHandler(
      filename = function() sprintf("biomentat_sc_qc_%s.html", format(Sys.Date(), "%Y%m%d")),
      content = function(file) {
        qc <- last_qc()
        req(qc)
        writeLines(sc_qc_build_html_report(qc), con = file, useBytes = TRUE)
      }
    )

    .get_sc_expr_mat <- function(obj, layer = "counts") {
      tryCatch(
        SeuratObject::GetAssayData(obj, layer = layer),
        error = function(e) tryCatch(
          SeuratObject::GetAssayData(obj, slot = layer),
          error = function(e2) NULL
        )
      )
    }

    output$qc_highest_expr_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_sc_highest_expr_genes", mode = "function"),
          exists("ts_plot_sc_highest_expr_genes", mode = "function"))
      mat <- .get_sc_expr_mat(obj, "counts")
      validate(need(!is.null(mat) && nrow(mat) > 0L, .tr("Matrice counts indisponible.")))
      he <- ts_sc_highest_expr_genes(as.matrix(mat), n_top = 20L)
      ts_plot_sc_highest_expr_genes(he)
    })

    output$qc_hvg_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_sc_variable_features", mode = "function"),
          exists("ts_plot_sc_variable_features", mode = "function"))
      mat <- .get_sc_expr_mat(obj, "data")
      if (is.null(mat) || nrow(mat) == 0L) mat <- .get_sc_expr_mat(obj, "counts")
      validate(need(!is.null(mat) && nrow(mat) >= 10L, .tr("Matrice d'expression insuffisante pour HVG.")))
      vf <- ts_sc_variable_features(as.matrix(mat), n_features = min(2000L, nrow(mat)))
      ts_plot_sc_variable_features(vf, label_top = 10L)
    })

    output$qc_elbow_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_plot_sc_elbow", mode = "function"))
      reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character(0))
      validate(need("pca" %in% reds, .tr("Exécutez une PCA pour afficher le graphique Elbow.")))
      sdev <- tryCatch(SeuratObject::Stdev(obj, reduction = "pca"), error = function(e) NULL)
      validate(need(!is.null(sdev) && length(sdev) >= 2L, .tr("Écarts-types PCA indisponibles.")))
      ts_plot_sc_elbow(sdev, ndims = min(30L, length(sdev)))
    })

    .apply_sc_theme <- function(p) {
      if (isTRUE(input$sc_dark_theme) && exists("ts_theme_dark", mode = "function")) {
        p <- p + ts_theme_dark()
      }
      p
    }

    .get_sc_clusters <- function(obj) {
      sc_col <- input$sample_col %||% "orig.ident"
      md <- tryCatch(obj@meta.data, error = function(e) NULL)
      if (!is.null(md) && sc_col %in% colnames(md)) {
        return(as.character(md[[sc_col]]))
      }
      id_vec <- tryCatch(as.character(SeuratObject::Idents(obj)), error = function(e) NULL)
      if (!is.null(id_vec) && length(id_vec) == ncol(obj)) return(id_vec)
      rep("all", ncol(obj))
    }

    output$qc_tracks_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_plot_sc_tracks", mode = "function"))
      mat <- .get_sc_expr_mat(obj, "data")
      if (is.null(mat) || nrow(mat) == 0L) mat <- .get_sc_expr_mat(obj, "counts")
      validate(need(!is.null(mat) && nrow(mat) > 0L && ncol(mat) > 0L, .tr("Matrice d'expression indisponible.")))
      raw_genes <- trimws(strsplit(input$tracks_genes %||% "", ",", fixed = TRUE)[[1L]])
      raw_genes <- raw_genes[nzchar(raw_genes)]
      genes_ok <- if (length(raw_genes) > 0L) {
        unique(raw_genes[raw_genes %in% rownames(mat)])
      } else {
        utils::head(rownames(mat), 5L)
      }
      validate(need(length(genes_ok) > 0L, .tr("Aucun gène valide trouvé dans la matrice.")))
      sub_mat <- as.matrix(mat[genes_ok, , drop = FALSE])
      p <- ts_plot_sc_tracks(
        sub_mat,
        genes = genes_ok,
        clusters = .get_sc_clusters(obj),
        max_cells = input$tracks_max_cells %||% 300L
      )
      .apply_sc_theme(p)
    })

    output$qc_dim_heatmap_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_plot_sc_dim_heatmap", mode = "function"))
      reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character(0))
      validate(need("pca" %in% reds, .tr("Exécutez une PCA pour afficher la heatmap des loadings.")))
      loadings_mat <- tryCatch(SeuratObject::Loadings(obj, reduction = "pca"), error = function(e) NULL)
      validate(need(!is.null(loadings_mat) && nrow(loadings_mat) > 0L && ncol(loadings_mat) > 0L,
                    .tr("Loadings PCA indisponibles.")))
      nd <- max(1L, min(as.integer(input$dim_heatmap_ndims %||% 2L), ncol(loadings_mat)))
      p <- ts_plot_sc_dim_heatmap(
        as.matrix(loadings_mat),
        dims = seq_len(nd),
        n_genes = max(1L, as.integer(input$dim_heatmap_ngenes %||% 10L))
      )
      .apply_sc_theme(p)
    })

    output$qc_cell_scatter_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_plot_sc_cell_scatter", mode = "function"))
      mat <- .get_sc_expr_mat(obj, "data")
      if (is.null(mat) || nrow(mat) == 0L) mat <- .get_sc_expr_mat(obj, "counts")
      validate(need(!is.null(mat) && nrow(mat) > 0L && ncol(mat) > 0L, .tr("Matrice d'expression indisponible.")))
      id_a <- input$scatter_cell_a %||% ""
      id_b <- input$scatter_cell_b %||% ""
      validate(need(nzchar(id_a) && nzchar(id_b) && id_a %in% colnames(mat) && id_b %in% colnames(mat),
                    .tr("Sélectionnez deux cellules valides.")))
      sub_cols <- unique(c(id_a, id_b))
      p <- ts_plot_sc_cell_scatter(
        as.matrix(mat[, sub_cols, drop = FALSE]),
        id_a = id_a,
        id_b = id_b,
        log_transform = isTRUE(input$scatter_log)
      )
      .apply_sc_theme(p)
    })

    output$qc_centroids_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_sc_label_centroids", mode = "function"))
      reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character(0))
      red_use <- intersect(c("umap", "tsne", "pca"), reds)
      validate(need(length(red_use) > 0L,
                    .tr("Aucune réduction 2D (UMAP/tSNE/PCA) disponible pour les centroïdes.")))
      red_name <- red_use[1L]
      emb <- tryCatch(SeuratObject::Embeddings(obj, reduction = red_name), error = function(e) NULL)
      validate(need(!is.null(emb) && nrow(emb) > 0L && ncol(emb) >= 2L,
                    .tr("Coordonnées d'embedding insuffisantes pour les centroïdes.")))
      coords <- data.frame(
        x = as.numeric(emb[, 1L]),
        y = as.numeric(emb[, 2L]),
        cluster = as.character(.get_sc_clusters(obj)),
        stringsAsFactors = FALSE
      )
      cent <- ts_sc_label_centroids(coords, group_col = "cluster", x_col = "x", y_col = "y")
      axis_names <- colnames(emb)[1:2]
      p <- ggplot2::ggplot(coords, ggplot2::aes(x = .data$x, y = .data$y, color = .data$cluster)) +
        ggplot2::geom_point(alpha = 0.65, size = 1.4) +
        ggplot2::geom_label(
          data = cent,
          ggplot2::aes(x = .data$x, y = .data$y, label = .data$cluster),
          color = if (isTRUE(input$sc_dark_theme)) "#F8FAFC" else "#0F172A",
          fill = if (isTRUE(input$sc_dark_theme)) "#1E293B" else "#FFFFFF",
          alpha = 0.85,
          size = 3.2,
          show.legend = FALSE,
          inherit.aes = FALSE
        ) +
        ggplot2::labs(
          title = sprintf("%s (%s)", toupper(red_name), .tr("Centroïdes de clusters (SC-15)")),
          x = axis_names[1L],
          y = axis_names[2L],
          color = "Cluster"
        ) +
        ggplot2::theme_minimal(base_size = 11)
      .apply_sc_theme(p)
    })

    # ── Wave 1B Single-Cell S-Tier Views (SC-09..11, SC-16, SC-17) ───────────
    output$qc_w1b_mixscape_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_sc_mixscape_scores", mode = "function"),
          exists("ts_plot_sc_mixscape_density", mode = "function"))
      md <- tryCatch(obj@meta.data, error = function(e) NULL)
      validate(need(is.data.frame(md) && nrow(md) >= 2L, .tr("Métadonnées cellulaires indisponibles.")))
      mcol <- input$w1b_mixscape_col %||% colnames(md)[1L]
      validate(need(mcol %in% colnames(md), .tr("Colonne perturbation introuvable.")))
      grp <- as.character(md[[mcol]])
      uniq_g <- unique(grp[!is.na(grp)])
      validate(need(length(uniq_g) >= 2L, .tr("Au moins 2 groupes sont requis pour Mixscape.")))
      ctrl <- trimws(as.character(input$w1b_mixscape_ctrl %||% "NT")[1L])
      if (!nzchar(ctrl) || !(ctrl %in% uniq_g)) ctrl <- uniq_g[1L]
      mat <- .get_sc_expr_mat(obj, "data")
      if (is.null(mat) || nrow(mat) == 0L) mat <- .get_sc_expr_mat(obj, "counts")
      validate(need(!is.null(mat) && nrow(mat) >= 1L && ncol(mat) >= 2L, .tr("Matrice d'expression indisponible.")))
      ok <- !is.na(grp)
      if (sum(ok) > 600L) {
        set.seed(42L)
        keep_idx <- sort(sample(which(ok), 600L))
      } else {
        keep_idx <- which(ok)
      }
      gene_idx <- seq_len(min(200L, nrow(mat)))
      sub_mat <- as.matrix(mat[gene_idx, keep_idx, drop = FALSE])
      sub_grp <- grp[keep_idx]
      validate(need(length(unique(sub_grp)) >= 2L && ctrl %in% sub_grp,
                    .tr("Sous-échantillon insuffisant pour Mixscape (contrôle + perturbé requis).")))
      res <- ts_sc_mixscape_scores(sub_mat, is_perturbed = sub_grp, control_label = ctrl)
      .apply_sc_theme(ts_plot_sc_mixscape_density(res))
    })

    output$qc_w1b_edistance_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_sc_edistance_matrix", mode = "function"),
          exists("ts_plot_sc_edistance", mode = "function"))
      md <- tryCatch(obj@meta.data, error = function(e) NULL)
      validate(need(is.data.frame(md) && nrow(md) >= 2L, .tr("Métadonnées cellulaires indisponibles.")))
      ecol <- input$w1b_edist_col %||% colnames(md)[1L]
      validate(need(ecol %in% colnames(md), .tr("Colonne groupe introuvable.")))
      reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character(0))
      red_use <- intersect(c("pca", "umap", "tsne"), reds)
      validate(need(length(red_use) > 0L, .tr("Aucune réduction (PCA/UMAP/tSNE) disponible pour E-distance.")))
      emb <- tryCatch(SeuratObject::Embeddings(obj, reduction = red_use[1L]), error = function(e) NULL)
      validate(need(!is.null(emb) && nrow(emb) >= 2L, .tr("Coordonnées d'embedding insuffisantes.")))
      grp <- as.character(md[[ecol]])
      n_dims <- min(10L, ncol(emb))
      if (nrow(emb) > 400L) {
        set.seed(42L)
        idx <- sort(sample.int(nrow(emb), 400L))
        emb <- emb[idx, seq_len(n_dims), drop = FALSE]
        grp <- grp[idx]
      } else {
        emb <- emb[, seq_len(n_dims), drop = FALSE]
      }
      validate(need(length(unique(grp[!is.na(grp)])) >= 2L, .tr("Au moins 2 groupes sont requis pour E-distance.")))
      dm <- ts_sc_edistance_matrix(as.matrix(emb), groups = grp)
      .apply_sc_theme(ts_plot_sc_edistance(dm))
    })

    output$qc_w1b_paga_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_sc_paga_graph", mode = "function"),
          exists("ts_plot_sc_paga", mode = "function"))
      reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character(0))
      red_use <- intersect(c("umap", "tsne", "pca"), reds)
      validate(need(length(red_use) > 0L, .tr("Aucune réduction 2D disponible pour PAGA.")))
      emb <- tryCatch(SeuratObject::Embeddings(obj, reduction = red_use[1L]), error = function(e) NULL)
      validate(need(!is.null(emb) && nrow(emb) >= 3L && ncol(emb) >= 2L, .tr("Coordonnées d'embedding insuffisantes.")))
      cls <- as.character(.get_sc_clusters(obj))
      if (nrow(emb) > 500L) {
        set.seed(42L)
        idx <- sort(sample.int(nrow(emb), 500L))
        emb <- emb[idx, 1:2, drop = FALSE]
        cls <- cls[idx]
      } else {
        emb <- emb[, 1:2, drop = FALSE]
      }
      validate(need(length(unique(cls[!is.na(cls)])) >= 2L, .tr("Au moins 2 clusters sont requis pour PAGA.")))
      k_val <- suppressWarnings(as.integer(input$w1b_paga_k %||% 10L)[1L])
      if (!is.finite(k_val) || k_val < 2L) k_val <- 10L
      pg <- ts_sc_paga_graph(as.matrix(emb), clusters = cls, k = k_val)
      .apply_sc_theme(ts_plot_sc_paga(pg))
    })

    output$qc_w1b_coldata_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_plot_sc_adaptive_coldata", mode = "function"))
      md <- tryCatch(obj@meta.data, error = function(e) NULL)
      validate(need(is.data.frame(md) && nrow(md) >= 1L, .tr("Métadonnées cellulaires indisponibles.")))
      xc <- input$w1b_coldata_x %||% ""
      yc <- input$w1b_coldata_y %||% ""
      validate(need(nzchar(xc) && nzchar(yc) && xc %in% names(md) && yc %in% names(md),
                    .tr("Sélectionnez deux colonnes de métadonnées valides.")))
      p <- ts_plot_sc_adaptive_coldata(md, x_col = xc, y_col = yc)
      .apply_sc_theme(p)
    })

    output$qc_w1b_oncoprint_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(obj, exists("ts_plot_sc_oncoprint", mode = "function"))
      mat <- .get_sc_expr_mat(obj, "data")
      if (is.null(mat) || nrow(mat) == 0L) mat <- .get_sc_expr_mat(obj, "counts")
      validate(need(!is.null(mat) && nrow(mat) >= 1L && ncol(mat) >= 2L, .tr("Matrice d'expression indisponible.")))
      raw_g <- trimws(strsplit(input$w1b_onco_genes %||% "", ",", fixed = TRUE)[[1L]])
      raw_g <- raw_g[nzchar(raw_g)]
      genes_ok <- if (length(raw_g) > 0L) {
        unique(raw_g[raw_g %in% rownames(mat)])
      } else {
        utils::head(rownames(mat), 10L)
      }
      validate(need(length(genes_ok) >= 1L, .tr("Aucun gène valide trouvé pour OncoPrint.")))
      genes_ok <- utils::head(genes_ok, 15L)
      cols_use <- seq_len(min(40L, ncol(mat)))
      sub_m <- as.matrix(mat[genes_ok, cols_use, drop = FALSE])
      z_m <- t(scale(t(sub_m)))
      z_m[!is.finite(z_m)] <- 0
      alt_m <- matrix("", nrow = nrow(z_m), ncol = ncol(z_m), dimnames = dimnames(z_m))
      alt_m[z_m > 1.8] <- "AMP"
      alt_m[z_m < -1.8] <- "DEL"
      .apply_sc_theme(ts_plot_sc_oncoprint(alt_m, title = .tr("OncoPrint (proxy z-score expression, SC-17)")))
    })

    # ── LIT-23 : Ambient RNA & Doublet QC ──────────────────────────────────
    output$qc_lw5_amb_dbl_plot <- renderPlot({
      obj <- global_data$sc_obj
      validate(need(!is.null(obj) && exists("ts_compute_ambient_doublet_qc", mode = "function"),
                    .tr("Chargez un objet Single-Cell pour afficher le diagnostic Ambiant & Doublets.")))
      meta <- obj@meta.data
      umap_df <- tryCatch({
        if ("umap" %in% names(obj@reductions)) as.data.frame(Seurat::Embeddings(obj, "umap")[, 1:2, drop = FALSE]) else NULL
      }, error = function(e) NULL)
      dcol <- if (nzchar(input$doublets_col %||% "")) input$doublets_col else NULL
      acol <- if (nzchar(input$ambient_col %||% "")) input$ambient_col else NULL
      res <- ts_compute_ambient_doublet_qc(meta, umap_df = umap_df, soup_col = acol, doublet_col = dcol)
      ts_plot_ambient_doublet_qc(res)
    })
  })
}
