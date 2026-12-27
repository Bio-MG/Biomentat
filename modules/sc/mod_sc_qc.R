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
      bslib::nav_panel(i18n$t("PCA Elbow"), plotOutput(ns("qc_elbow_plot"), height = "320px")),
      bslib::nav_panel(
        i18n$t("Vues avancées (S-tier)"),
        div(
          class = "d-flex align-items-center justify-content-between my-2",
          checkboxInput(ns("sc_dark_theme"), i18n$t("Thème sombre (SC-15)"), value = FALSE)
        ),
        fluidRow(
          column(
            6,
            tags$strong(i18n$t("Tracks d'expression (SC-02)")),
            fluidRow(
              column(8, textInput(ns("tracks_genes"), i18n$t("Gènes (séparés par des virgules)"), value = "")),
              column(4, numericInput(ns("tracks_max_cells"), i18n$t("Max cellules"), value = 300L, min = 20L, max = 2000L, step = 50L))
            ),
            plotOutput(ns("qc_tracks_plot"), height = "340px")
          ),
          column(
            6,
            tags$strong(i18n$t("Heatmap PCA (SC-05)")),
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
            tags$strong(i18n$t("Scatter cellules (SC-07)")),
            fluidRow(
              column(4, selectInput(ns("scatter_cell_a"), i18n$t("Cellule A"), choices = character(0))),
              column(4, selectInput(ns("scatter_cell_b"), i18n$t("Cellule B"), choices = character(0))),
              column(4, div(class = "pt-4", checkboxInput(ns("scatter_log"), i18n$t("Transformation log1p"), value = FALSE)))
            ),
            plotOutput(ns("qc_cell_scatter_plot"), height = "340px")
          ),
          column(
            6,
            tags$strong(i18n$t("Centroïdes de clusters (SC-15)")),
            plotOutput(ns("qc_centroids_plot"), height = "340px")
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
  })
}
