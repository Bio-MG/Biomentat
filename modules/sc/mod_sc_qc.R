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
    h6(i18n$t("Diagnostics S-tier (gènes les plus exprimés, HVG, PCA elbow)"), style = "font-weight:bold;"),
    bslib::navset_tab(
      id = ns("qc_stier_tabs"),
      bslib::nav_panel(i18n$t("Top gènes exprimés"), plotOutput(ns("qc_highest_expr_plot"), height = "340px")),
      bslib::nav_panel(i18n$t("HVG (moyenne–variance)"), plotOutput(ns("qc_hvg_plot"), height = "340px")),
      bslib::nav_panel(i18n$t("PCA Elbow"), plotOutput(ns("qc_elbow_plot"), height = "320px"))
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

    observeEvent(global_data$sc_obj, {
      obj <- global_data$sc_obj
      req(obj)
      cols <- colnames(obj@meta.data)
      updateSelectInput(session, "sample_col", choices = cols,
                        selected = if ("orig.ident" %in% cols) "orig.ident" else cols[1L])
      opt_choices <- c("(aucune)" = "", stats::setNames(cols, cols))
      updateSelectInput(session, "doublets_col", choices = opt_choices, selected = "")
      updateSelectInput(session, "ambient_col", choices = opt_choices, selected = "")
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
        global_data$sc_obj <- res$object
        last_qc(res$qc_summary)
        showNotification(
          sprintf("%s: %d -> %d (-%d)", .tr("Filtrage donneur appliqué"), res$before_n, res$after_n, res$dropped_n),
          type = "message"
        )
      }
    })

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
  })
}
