# =============================================================================
# modules/spatial/mod_spatial_viz_roi.R
# Sous-serveur ROI de la visualisation spatiale (scission W6.3 de
# modules/spatial/mod_spatial_viz.R — motif modules/bulk_de/).
# =============================================================================

.spatial_viz_roi_server <- function(input,
                                    output,
                                    session,
                                    global_data,
                                    shared_rv,
                                    roi_ids,
                                    highlighted_ids,
                                    combined_spatial_df,
                                    histology_overlay_plotly) {
  # Reset ROI state on active spatial dataset switch (see mod_spatial_viz.R).
  observeEvent(global_data$active_spatial_dataset, {
    roi_ids(NULL)
    shared_rv$roi_ids <- NULL
  }, ignoreInit = TRUE)

  observeEvent(input$btn_isolate_roi, {
    hl <- highlighted_ids()
    if (length(hl) == 0) {
      showNotification(.tr("Aucune sélection a isoler. Utilisez le lasso."), type = "warning")
      return()
    }
    roi_ids(hl)
    showNotification(.t_fmt(.tr("ROI isolee ({n} cellules)."), n = length(hl)), type = "message")
  })

  observeEvent(input$btn_clear_roi, {
    roi_ids(NULL)
    shared_rv$roi_ids <- NULL
  })

  roi_df <- reactive({
    ids <- roi_ids()
    req(ids, length(ids) > 0)
    df <- combined_spatial_df()
    df[df$id %in% ids, , drop = FALSE]
  })

  output$roi_summary_ui <- renderUI({
    global_data$language  # i18n: re-render on language switch
    ids <- roi_ids()
    if (is.null(ids) || length(ids) == 0) {
      return(
        div(
          class = "alert alert-warning mb-3",
          bsicons::bs_icon("exclamation-triangle"),
          " ",
          .tr("Aucune ROI isolee.")
        )
      )
    }

    total <- if (!is.null(global_data$spatial_obj$sketch)) ncol(global_data$spatial_obj$sketch) else NA
    pct <- if (!is.na(total) && total > 0) round(length(ids) / total * 100, 1) else NA

    div(
      class = "alert alert-success mb-3 d-flex justify-content-between align-items-center",
      div(
        strong(.t_fmt(.tr("ROI active : {n} spots"), n = length(ids))),
        if (!is.na(pct)) sprintf(" — %.1f%%", pct) else ""
      )
    )
  })

  output$roi_zoom_plot <- plotly::renderPlotly({
    df_roi <- roi_df()
    req(nrow(df_roi) > 0)
    df_roi$y_display <- -df_roi$y

    hist_ov <- histology_overlay_plotly()
    show_hist <- !is.null(hist_ov) && !is.null(hist_ov$data_uri) && isTRUE(input$show_histology)
    trace_type <- if (isTRUE(show_hist)) "scatter" else "scattergl"

    img_single <- if (show_hist) {
      make_plotly_histology_image(hist_ov = hist_ov, opacity = input$histology_opacity %||% 0.7)
    } else {
      NULL
    }
    plot_images <- if (!is.null(img_single)) list(img_single) else NULL

    xr <- range(df_roi$x, na.rm = TRUE)
    yr <- range(df_roi$y_display, na.rm = TRUE)
    xdiff <- max(diff(xr), 10)
    ydiff <- max(diff(yr), 10)
    x_range <- c(xr[1] - xdiff * 0.1, xr[2] + xdiff * 0.1)
    y_range <- c(yr[1] - ydiff * 0.1, yr[2] + ydiff * 0.1)

    pal <- cluster_palette(df_roi$cluster)

    p <- plotly::plot_ly() |>
      plotly::layout(
        margin = list(l = 10, r = 10, t = 10, b = 10),
        images = plot_images,
        plot_bgcolor = "rgba(0,0,0,0)",
        paper_bgcolor = "rgba(0,0,0,0)",
        xaxis = list(title = "", zeroline = FALSE, showgrid = FALSE, range = x_range),
        yaxis = list(title = "", zeroline = FALSE, showgrid = FALSE, scaleanchor = "x", scaleratio = 1, range = y_range)
      )

    for (cl in sort_cluster_labels(df_roi$cluster)) {
      sub_df <- df_roi[df_roi$cluster == cl, , drop = FALSE]
      hex_col <- if (!is.na(cl) && cl %in% names(pal)) pal[[cl]] else "#CCCCCC"
      p <- p |>
        plotly::add_trace(
          data = sub_df,
          x = ~x,
          y = ~y_display,
          key = ~id,
          type = trace_type,
          mode = "markers",
          name = cl,
          legendgroup = cl,
          marker = list(color = hex_col, size = input$pt_radius),
          text = ~paste0("ID: ", id, "<br>Cluster: ", cluster),
          hoverinfo = "text"
        )
    }
    p
  })

  output$roi_context_plot <- plotly::renderPlotly({
    global_data$language  # i18n: re-render on language switch
    df_all <- combined_spatial_df()
    req(nrow(df_all) > 0)
    ids_roi <- roi_ids()
    req(ids_roi)

    df_all$y_display <- -df_all$y
    df_all$is_roi <- df_all$id %in% ids_roi

    hist_ov <- histology_overlay_plotly()
    show_hist <- !is.null(hist_ov) && !is.null(hist_ov$data_uri) && isTRUE(input$show_histology)
    trace_type <- if (isTRUE(show_hist)) "scatter" else "scattergl"

    img_single <- if (show_hist) {
      make_plotly_histology_image(hist_ov = hist_ov, opacity = input$histology_opacity %||% 0.7)
    } else {
      NULL
    }
    plot_images <- if (!is.null(img_single)) list(img_single) else NULL

    spatial_ranges <- compute_spatial_ranges(df_all = df_all, hist_ov = hist_ov, show_hist = show_hist)

    p <- plotly::plot_ly() |>
      plotly::layout(
        margin = list(l = 10, r = 10, t = 10, b = 10),
        images = plot_images,
        plot_bgcolor = "rgba(0,0,0,0)",
        paper_bgcolor = "rgba(0,0,0,0)",
        xaxis = list(title = "", zeroline = FALSE, showgrid = FALSE, range = spatial_ranges$x),
        yaxis = list(title = "", zeroline = FALSE, showgrid = FALSE, scaleanchor = "x", scaleratio = 1, range = spatial_ranges$y)
      )

    df_bg <- df_all[!df_all$is_roi, , drop = FALSE]
    if (nrow(df_bg) > 0) {
      p <- p |>
        plotly::add_trace(
          data = df_bg,
          x = ~x,
          y = ~y_display,
          type = trace_type,
          mode = "markers",
          name = .tr("Reste"),
          marker = list(color = "rgba(180, 180, 180, 0.3)", size = max(1, input$pt_radius - 2)),
          hoverinfo = "none"
        )
    }

    df_fg <- df_all[df_all$is_roi, , drop = FALSE]
    if (nrow(df_fg) > 0) {
      pal <- cluster_palette(df_fg$cluster)
      for (cl in sort_cluster_labels(df_fg$cluster)) {
        sub_df <- df_fg[df_fg$cluster == cl, , drop = FALSE]
        hex_col <- if (!is.na(cl) && cl %in% names(pal)) pal[[cl]] else "#e41a1c"
        p <- p |>
          plotly::add_trace(
            data = sub_df,
            x = ~x,
            y = ~y_display,
            key = ~id,
            type = trace_type,
            mode = "markers",
            name = paste0("ROI: ", cl),
            marker = list(color = hex_col, size = input$pt_radius + 1),
            text = ~paste0("ID: ", id, "<br>Cluster: ", cluster),
            hoverinfo = "text"
          )
      }
    }
    p
  })

  # --------------------------------------------------------------------------
  # Marqueurs ROI (asynchrones)
  # --------------------------------------------------------------------------
  roi_log_file <- spatial_log_path(session, "roi_markers")
  roi_tracker <- create_reactive_tracker(session, roi_log_file)

  roi_markers_task <- ExtendedTask$new(function(sketch_path, roi_ids, log_file, bpcells_dir = NULL) {
    mirai::mirai(
      {
        bp_res <- NULL
        if (!is.null(bpcells_dir) && nzchar(bpcells_dir) && dir.exists(bpcells_dir) &&
            exists("spatial_roi_de_bpcells", mode = "function") &&
            requireNamespace("BPCells", quietly = TRUE)) {
          write_mirai_log(log_file, "Ouverture BPCells pleine resolution (ROI DE)...", 1, 4)
          bp_res <- tryCatch({
            mat <- BPCells::open_matrix_dir(bpcells_dir)
            write_mirai_log(log_file, "Calcul Wilcoxon ROI (spatial_roi_de_bpcells)...", 2, 4)
            out <- spatial_roi_de_bpcells(counts_mat = mat, roi_ids = roi_ids)$markers
            write_mirai_log(log_file, "Termine.", 4, 4)
            out
          }, error = function(e) NULL)
        }

        if (!is.null(bp_res) && is.data.frame(bp_res)) {
          return(bp_res)
        }

        write_mirai_log(log_file, "Chargement du sketch...", 1, 4)
        sk <- readRDS(sketch_path)

        write_mirai_log(log_file, "Preparation du test...", 2, 4)
        if (!"data" %in% SeuratObject::Layers(sk)) {
          sk <- Seurat::NormalizeData(sk, verbose = FALSE)
        }

        sk$roi_group <- ifelse(colnames(sk) %in% roi_ids, "ROI", "Reste")
        sk$roi_group <- factor(sk$roi_group, levels = c("ROI", "Reste"))

        write_mirai_log(log_file, "Calcul FindMarkers...", 3, 4)
        Seurat::Idents(sk) <- "roi_group"
        res <- Seurat::FindMarkers(
          sk,
          ident.1 = "ROI",
          ident.2 = "Reste",
          test.use = "wilcox",
          logfc.threshold = 0.25,
          min.pct = 0.1,
          verbose = FALSE
        )

        write_mirai_log(log_file, "Termine.", 4, 4)
        res$gene <- rownames(res)
        res
      },
      sketch_path = sketch_path,
      roi_ids = roi_ids,
      log_file = log_file,
      bpcells_dir = bpcells_dir,
      .timeout = MIRAI_TASK_TIMEOUT_MS
    )
  })
  bslib::bind_task_button(roi_markers_task, "btn_roi_markers")

  observeEvent(input$btn_roi_markers, {
    ids <- roi_ids()
    req(ids, length(ids) > 0, global_data$spatial_obj$sketch)
    reset_log(roi_log_file)
    tmp <- tempfile(fileext = ".rds")
    saveRDS(global_data$spatial_obj$sketch, tmp)
    roi_markers_task$invoke(
      sketch_path = tmp,
      roi_ids = ids,
      log_file = roi_log_file,
      bpcells_dir = global_data$spatial_obj$bpcells_dir
    )
  })

  roi_markers_res <- reactiveVal(NULL)

  observeEvent(roi_markers_task$status(), {
    if (identical(roi_markers_task$status(), "success")) {
      result <- roi_markers_task$result()
      roi_markers_res(result)

      if (is.null(result) || nrow(result) == 0L) {
        showNotification(
          .tr("Calcul terminé, mais aucun gène ne passe les seuils définis."),
          type = "warning",
          duration = 8
        )
      } else {
        showNotification(
          .t_fmt(.tr("{n} marqueurs ROI calculés."), n = nrow(result)),
          type = "message",
          duration = 4
        )
      }
    }

    if (identical(roi_markers_task$status(), "error")) {
      showNotification(
        .tr("Erreur lors du calcul des marqueurs ROI. Consultez le journal."),
        type = "error",
        duration = 10
      )
    }
  })

  output$roi_markers_progress_text <- renderText({
    global_data$language  # i18n: re-render on language switch
    lines <- roi_tracker()
    if (length(lines) == 0) return(.tr("En attente..."))
    paste(lines, collapse = "\n")
  })

  output$roi_markers_table <- DT::renderDT({
    global_data$language  # i18n: re-render on language switch
    res <- roi_markers_res()

    validate(
      need(
        !is.null(res) && nrow(res) > 0L,
        .tr("Aucun marqueur a afficher. Lancez le calcul ou ajustez les seuils.")
      )
    )

    p_cols <- intersect(c("p_val", "p_val_adj"), colnames(res))
    effect_cols <- intersect(c("avg_log2FC", "avg_logFC", "pct.1", "pct.2"), colnames(res))

    order_col <- match("p_val_adj", colnames(res))
    if (is.na(order_col)) order_col <- 1L

    tbl <- ts_datatable(
      res,
      page_length = 15L,
      filename_base = "spatial_roi_markers",
      class = "compact stripe hover",
      filter = "none",
      extra_options = list(
        lengthMenu = c(10, 15, 25, 50),
        autoWidth  = TRUE,
        order      = list(list(order_col - 1L, "asc"))
      )
    )

    if (length(effect_cols) > 0L) {
      tbl <- DT::formatRound(tbl, columns = effect_cols, digits = 3)
    }

    if (length(p_cols) > 0L) {
      tbl <- DT::formatSignif(tbl, columns = p_cols, digits = 3)
    }

    tbl
  })

  output$dl_roi_object <- downloadHandler(
    filename = function() paste0("spatial_roi_subset_", Sys.Date(), ".rds"),
    content = function(file) {
      ids <- roi_ids()
      validate(need(!is.null(ids) && length(ids) > 0, .tr("Aucune ROI sélectionnée.")))
      sub_obj <- materialize_seurat_subset(global_data$spatial_obj, cell_ids = ids)
      saveRDS(sub_obj, file)
    }
  )

  output$dl_roi_zoom_html <- downloadHandler(
    filename = function() paste0("spatial_roi_zoom_", Sys.Date(), ".html"),
    content = function(file) {
      df_roi <- tryCatch(roi_df(), error = function(e) NULL)
      if (is.null(df_roi) || nrow(df_roi) == 0L || !requireNamespace("htmlwidgets", quietly = TRUE)) {
        writeLines("<html><body><p>No ROI selected.</p></body></html>", file)
        return()
      }
      p <- plotly::plot_ly(df_roi, x = ~x, y = ~(-y), type = "scattergl", mode = "markers",
                           color = ~cluster, text = ~paste0("ID: ", id, "<br>Cluster: ", cluster),
                           hoverinfo = "text")
      htmlwidgets::saveWidget(p, file, selfcontained = TRUE)
    }
  )

  output$dl_roi_context_html <- downloadHandler(
    filename = function() paste0("spatial_roi_context_", Sys.Date(), ".html"),
    content = function(file) {
      df_all <- tryCatch(combined_spatial_df(), error = function(e) NULL)
      ids_roi <- tryCatch(roi_ids(), error = function(e) character(0))
      if (is.null(df_all) || nrow(df_all) == 0L || !requireNamespace("htmlwidgets", quietly = TRUE)) {
        writeLines("<html><body><p>No spatial context available.</p></body></html>", file)
        return()
      }
      df_all$in_roi <- ifelse(df_all$id %in% ids_roi, "ROI", "Background")
      p <- plotly::plot_ly(df_all, x = ~x, y = ~(-y), type = "scattergl", mode = "markers",
                           color = ~in_roi, hoverinfo = "text", text = ~paste0("ID: ", id))
      htmlwidgets::saveWidget(p, file, selfcontained = TRUE)
    }
  )
}
