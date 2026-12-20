# =============================================================================
# plotomics_widgets.R — F-03: plotomics 0.1.0 GPU/Canvas htmlwidgets adapter
# =============================================================================
# Wraps `plotomics` (Canvas/GPU htmlwidgets already locked in renv.lock) behind
# safe, contract-validated pure-R helpers with zero new dependencies.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Check whether the `plotomics` htmlwidgets package is available.
#'
#' @return Logical scalar (`TRUE` if `plotomics` can be loaded).
ts_plotomics_available <- function() {
  isTRUE(requireNamespace("plotomics", quietly = TRUE))
}

#' Build a validated data.frame for `plotomics::volcano()`.
#'
#' Extracts `x` (log2 fold change), `y` (`-log10(padj)`), and `label` (gene ID),
#' clamping `padj` at `1e-300` and dropping non-finite rows.
#'
#' @param res Data frame of differential expression results.
#' @param lfc_col Name of the log2 fold-change column.
#' @param padj_col Name of the adjusted p-value column.
#' @param gene_col Name of the gene identifier column (falls back to `rownames(res)`).
#' @return Data frame with columns `x`, `y`, and `label`.
ts_plotomics_volcano_df <- function(res,
                                    lfc_col = "log2FoldChange",
                                    padj_col = "padj",
                                    gene_col = "gene") {
  if (!is.data.frame(res) || nrow(res) == 0L) {
    stop(errorCondition("DE results must be a non-empty data.frame.",
                        class = "plotomics_widget_error"))
  }
  if (!lfc_col %in% names(res) || !padj_col %in% names(res)) {
    stop(errorCondition(
      sprintf("Missing required columns '%s' or '%s' in DE results.", lfc_col, padj_col),
      class = "plotomics_widget_error"
    ))
  }

  x <- suppressWarnings(as.numeric(res[[lfc_col]]))
  p <- suppressWarnings(as.numeric(res[[padj_col]]))
  y <- -log10(pmax(p, 1e-300))

  lbl <- if (gene_col %in% names(res)) {
    as.character(res[[gene_col]])
  } else if (!is.null(rownames(res))) {
    as.character(rownames(res))
  } else {
    paste0("Gene_", seq_len(nrow(res)))
  }

  keep <- is.finite(x) & is.finite(y)
  if (!any(keep)) {
    stop(errorCondition("No finite (log2FC, -log10 padj) rows available for plotomics::volcano().",
                        class = "plotomics_widget_error"))
  }

  data.frame(
    x = x[keep],
    y = y[keep],
    label = lbl[keep],
    stringsAsFactors = FALSE
  )
}

#' Render a GPU/Canvas Volcano widget via `plotomics::volcano()`.
#'
#' @param res Data frame of differential expression results.
#' @param lfc_thresh Numeric log2FC threshold (default `1`).
#' @param padj_thresh Numeric adjusted p-value threshold (default `0.05`).
#' @param colors Optional named vector/list `c(up = ..., down = ..., ns = ...)`.
#' @param label_top_n Integer count of top genes to label (default `12L`).
#' @param height Widget height in pixels (default `650L`).
#' @return A `plotomics` `volcano` `htmlwidget`.
ts_plotomics_volcano <- function(res,
                                 lfc_thresh = 1,
                                 padj_thresh = 0.05,
                                 colors = NULL,
                                 label_top_n = 12L,
                                 height = 650L) {
  if (!ts_plotomics_available()) {
    stop(errorCondition("Package 'plotomics' is not installed.",
                        class = "plotomics_widget_error"))
  }
  df <- ts_plotomics_volcano_df(res)
  plotomics::volcano(
    data = df,
    fc_threshold = as.numeric(lfc_thresh)[1L],
    p_threshold = as.numeric(padj_thresh)[1L],
    colors = colors,
    label_top_n = as.integer(label_top_n)[1L],
    height = height
  )
}

#' Render a GPU/Canvas 2D embedding widget via `plotomics::embedding()`.
#'
#' @param coords_df Data frame with numeric `x` and `y` columns (plus optional `group_col`).
#' @param group_col Optional column name for categorical/continuous coloring.
#' @param color_mode One of `"auto"`, `"categorical"`, `"continuous"`.
#' @param colormap One of `"viridis"`, `"rdbu"`.
#' @param point_size Numeric point size (default `3`).
#' @param height Widget height in pixels (default `600L`).
#' @return A `plotomics` `embedding` `htmlwidget`.
ts_plotomics_embedding <- function(coords_df,
                                   group_col = NULL,
                                   color_mode = c("auto", "categorical", "continuous"),
                                   colormap = c("viridis", "rdbu"),
                                   point_size = 3,
                                   height = 600L) {
  if (!ts_plotomics_available()) {
    stop(errorCondition("Package 'plotomics' is not installed.",
                        class = "plotomics_widget_error"))
  }
  if (!is.data.frame(coords_df) || nrow(coords_df) == 0L ||
      !all(c("x", "y") %in% names(coords_df))) {
    stop(errorCondition("coords_df must be a non-empty data.frame with 'x' and 'y' columns.",
                        class = "plotomics_widget_error"))
  }
  color_mode <- match.arg(color_mode)
  colormap <- match.arg(colormap)

  df <- data.frame(
    x = suppressWarnings(as.numeric(coords_df$x)),
    y = suppressWarnings(as.numeric(coords_df$y)),
    stringsAsFactors = FALSE
  )
  if (!is.null(group_col) && nzchar(group_col) && group_col %in% names(coords_df)) {
    vals <- coords_df[[group_col]]
    if (is.numeric(vals) && identical(color_mode, "continuous")) {
      df$value <- vals
    } else {
      df$group <- as.character(vals)
    }
  }
  keep <- is.finite(df$x) & is.finite(df$y)
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(errorCondition("No finite (x, y) coordinates for plotomics::embedding().",
                        class = "plotomics_widget_error"))
  }

  plotomics::embedding(
    data = df,
    point_size = as.numeric(point_size)[1L],
    color_mode = color_mode,
    colormap = colormap,
    height = height
  )
}

#' Render a faithful GPU/WebGL2 Volcano plot via Plotly `scattergl`.
#'
#' Replacement for the lossy `plotomics 0.1.0` canvas volcano (D5 / F-03):
#' preserves real `log2FoldChange` / `-log10(padj)` axes, Up/Down/NS colors,
#' legend, dashed threshold lines, hover tooltips, and top-gene labels.
#'
#' @param res Data frame of differential expression results.
#' @param lfc_thresh Numeric log2FC threshold (default `1`).
#' @param padj_thresh Numeric adjusted p-value threshold (default `0.05`).
#' @param colors Optional named vector/list (`Up`/`Down`/`NS` or `up`/`down`/`ns`).
#' @param label_top_n Integer count of top Up and top Down genes to label (default `12L`).
#' @param height Widget height in pixels (default `650L`).
#' @return A `plotly` `htmlwidget` with WebGL2 `scattergl` traces.
ts_webgl_volcano_plotly <- function(res,
                                    lfc_thresh = 1,
                                    padj_thresh = 0.05,
                                    colors = NULL,
                                    label_top_n = 12L,
                                    height = 650L) {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop(errorCondition("Package 'plotly' is required for WebGL2 volcano rendering.",
                        class = "plotomics_widget_error"))
  }

  df <- ts_plotomics_volcano_df(res)
  lfc_t <- suppressWarnings(as.numeric(lfc_thresh)[1L])
  if (!is.finite(lfc_t) || lfc_t < 0) lfc_t <- 1
  p_t <- suppressWarnings(as.numeric(padj_thresh)[1L])
  if (!is.finite(p_t) || p_t <= 0 || p_t > 1) p_t <- 0.05
  y_t <- -log10(pmax(p_t, 1e-300))

  default_cols <- c(Up = "#D55E00", Down = "#0072B2", NS = "#9E9E9E")
  pick_col <- function(keys, fallback) {
    if (is.null(colors)) return(fallback)
    for (k in keys) {
      if (k %in% names(colors)) {
        val <- as.character(colors[[k]])[1L]
        if (!is.na(val) && nzchar(val)) return(val)
      }
    }
    fallback
  }
  col_map <- c(
    Up   = pick_col(c("Up", "up"), default_cols[["Up"]]),
    Down = pick_col(c("Down", "down"), default_cols[["Down"]]),
    NS   = pick_col(c("NS", "ns"), default_cols[["NS"]])
  )

  df$status <- ifelse(
    df$y >= y_t & df$x >= lfc_t, "Up",
    ifelse(df$y >= y_t & df$x <= -lfc_t, "Down", "NS")
  )
  df$hover <- sprintf(
    "<b>%s</b><br>log2FC: %.3f<br>-log10(padj): %.3f<br>%s",
    df$label, df$x, df$y, df$status
  )

  p <- plotly::plot_ly(height = as.integer(height)[1L])
  for (st in c("NS", "Down", "Up")) {
    sub_df <- df[df$status == st, , drop = FALSE]
    if (nrow(sub_df) == 0L) next
    p <- plotly::add_trace(
      p,
      data = sub_df,
      x = ~x,
      y = ~y,
      type = "scattergl",
      mode = "markers",
      name = sprintf("%s (%d)", st, nrow(sub_df)),
      marker = list(
        color = col_map[[st]],
        size = if (identical(st, "NS")) 4 else 6,
        opacity = if (identical(st, "NS")) 0.45 else 0.85,
        line = list(width = 0)
      ),
      hovertext = ~hover,
      hoverinfo = "text"
    )
  }

  # Top gene label annotations (up to label_top_n Up and label_top_n Down)
  n_lbl <- suppressWarnings(as.integer(label_top_n)[1L])
  annots <- list()
  if (is.finite(n_lbl) && n_lbl > 0L) {
    up_df <- df[df$status == "Up", , drop = FALSE]
    dn_df <- df[df$status == "Down", , drop = FALSE]
    if (nrow(up_df) > 0L) up_df <- utils::head(up_df[order(-up_df$y), , drop = FALSE], n_lbl)
    if (nrow(dn_df) > 0L) dn_df <- utils::head(dn_df[order(-dn_df$y), , drop = FALSE], n_lbl)
    lbl_df <- rbind(up_df, dn_df)
    if (!is.null(lbl_df) && nrow(lbl_df) > 0L) {
      annots <- lapply(seq_len(nrow(lbl_df)), function(i) {
        list(
          x = lbl_df$x[i],
          y = lbl_df$y[i],
          text = lbl_df$label[i],
          showarrow = TRUE,
          arrowhead = 0,
          arrowwidth = 0.7,
          arrowcolor = "#64748b",
          ax = 0,
          ay = -14,
          font = list(size = 10, color = "#1e293b")
        )
      })
    }
  }

  x_lim <- max(abs(range(df$x, na.rm = TRUE)), lfc_t, 1) * 1.05
  y_max <- max(max(df$y, na.rm = TRUE), y_t, 1) * 1.08

  thresh_shapes <- list(
    list(type = "line", x0 = -lfc_t, x1 = -lfc_t, y0 = 0, y1 = y_max,
         line = list(color = "#64748b", width = 1, dash = "dash")),
    list(type = "line", x0 = lfc_t, x1 = lfc_t, y0 = 0, y1 = y_max,
         line = list(color = "#64748b", width = 1, dash = "dash")),
    list(type = "line", x0 = -x_lim, x1 = x_lim, y0 = y_t, y1 = y_t,
         line = list(color = "#64748b", width = 1, dash = "dash"))
  )

  plotly::layout(
    p,
    xaxis = list(title = "log2FoldChange", range = c(-x_lim, x_lim), zeroline = FALSE),
    yaxis = list(title = "-log10(padj)", range = c(0, y_max), zeroline = TRUE),
    shapes = thresh_shapes,
    annotations = annots,
    showlegend = TRUE,
    legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.06),
    hovermode = "closest"
  )
}
