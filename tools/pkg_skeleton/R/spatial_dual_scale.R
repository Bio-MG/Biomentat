# ==============================================================================
# tools/pkg_skeleton/R/spatial_dual_scale.R
# OUT-4 #14 : Spatial Dual-Scale Overlay & Auto-Zoom Niche Hulls
# Uses ggnewscale + ggforce + ggplot2. Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Build a dual-channel spatial overlay with optional niche hulls and ROI zoom.
#'
#' @param coords_df Data.frame containing x, y coordinates, two continuous signals,
#'   and optionally a niche/cluster column.
#' @param x_col X coordinate column name.
#' @param y_col Y coordinate column name.
#' @param signal_a_col First continuous signal column name (cyan scale).
#' @param signal_b_col Second continuous signal column name (magenta scale).
#' @param niche_col Optional column name for spatial niche hull annotations.
#' @param highlight_niches Optional character vector of niche names to outline.
#' @param zoom_xlim Optional numeric length-2 x-range for `ggforce::facet_zoom()`.
#' @param zoom_ylim Optional numeric length-2 y-range for `ggforce::facet_zoom()`.
#' @param title Plot title.
#' @return A `ggplot` object.
ts_spatial_dual_scale_plot <- function(coords_df,
                                       x_col = "x",
                                       y_col = "y",
                                       signal_a_col = "signal_a",
                                       signal_b_col = "signal_b",
                                       niche_col = NULL,
                                       highlight_niches = NULL,
                                       zoom_xlim = NULL,
                                       zoom_ylim = NULL,
                                       title = "Spatial Dual-Scale Overlay") {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("ggnewscale", quietly = TRUE)) {
    stop("ggplot2 and ggnewscale are required for ts_spatial_dual_scale_plot().", call. = FALSE)
  }
  if (!is.data.frame(coords_df) || nrow(coords_df) == 0L) {
    stop("coords_df must be a non-empty data.frame.", call. = FALSE)
  }
  miss <- setdiff(c(x_col, y_col, signal_a_col, signal_b_col), names(coords_df))
  if (length(miss) > 0L) {
    stop(sprintf("coords_df missing required columns: %s", paste(miss, collapse = ", ")), call. = FALSE)
  }

  df <- data.frame(
    .x = suppressWarnings(as.numeric(coords_df[[x_col]])),
    .y = suppressWarnings(as.numeric(coords_df[[y_col]])),
    .sig_a = suppressWarnings(as.numeric(coords_df[[signal_a_col]])),
    .sig_b = suppressWarnings(as.numeric(coords_df[[signal_b_col]])),
    stringsAsFactors = FALSE
  )
  if (!is.null(niche_col) && niche_col %in% names(coords_df)) {
    df$.niche <- as.character(coords_df[[niche_col]])
  }
  df <- df[is.finite(df$.x) & is.finite(df$.y), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("coords_df has no finite coordinates.", call. = FALSE)
  }

  # Layer 1: Signal A (cyan scale)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .x, y = .y)) +
    ggplot2::geom_point(ggplot2::aes(colour = .sig_a), size = 2.0, alpha = 0.85) +
    ggplot2::scale_colour_gradient(
      low = "#E6F4F9", high = "#0072B2", name = signal_a_col, na.value = "#F0F0F0"
    )

  # Reset color scale for Layer 2: Signal B (magenta scale)
  b_med <- stats::median(df$.sig_b[is.finite(df$.sig_b)], na.rm = TRUE)
  if (!is.finite(b_med)) b_med <- 0
  df_b <- df[is.finite(df$.sig_b) & df$.sig_b >= b_med, , drop = FALSE]
  if (nrow(df_b) > 0L) {
    p <- p +
      ggnewscale::new_scale_color() +
      ggplot2::geom_point(
        data = df_b,
        ggplot2::aes(x = .x, y = .y, colour = .sig_b),
        size = 1.6, alpha = 0.78, inherit.aes = FALSE
      ) +
      ggplot2::scale_colour_gradient(
        low = "#FCE4EC", high = "#CC0066", name = signal_b_col, na.value = NA
      )
  }

  # Optional niche hulls
  has_ggforce <- requireNamespace("ggforce", quietly = TRUE)
  if (has_ggforce && ".niche" %in% names(df)) {
    df_n <- df[!is.na(df$.niche) & nzchar(df$.niche), , drop = FALSE]
    if (!is.null(highlight_niches) && length(highlight_niches) > 0L) {
      df_n <- df_n[df_n$.niche %in% as.character(highlight_niches), , drop = FALSE]
    }
    if (nrow(df_n) > 0L) {
      counts <- table(df_n$.niche)
      keep_n <- names(counts[counts >= 3L])
      df_n <- df_n[df_n$.niche %in% keep_n, , drop = FALSE]
      if (nrow(df_n) > 0L) {
        p <- tryCatch(
          p + ggforce::geom_mark_hull(
            data = df_n,
            ggplot2::aes(x = .x, y = .y, group = .niche, label = .niche),
            fill = NA, colour = "#222222", linetype = "dashed",
            linewidth = 0.45, label.fontsize = 8, inherit.aes = FALSE
          ),
          error = function(e) {
            tryCatch(
              p + ggforce::geom_mark_ellipse(
                data = df_n,
                ggplot2::aes(x = .x, y = .y, group = .niche, label = .niche),
                fill = NA, colour = "#222222", linetype = "dashed",
                linewidth = 0.45, label.fontsize = 8, inherit.aes = FALSE
              ),
              error = function(e2) p
            )
          }
        )
      }
    }
  }

  # Optional ROI auto-zoom
  if (has_ggforce && (!is.null(zoom_xlim) || !is.null(zoom_ylim))) {
    p <- p + ggforce::facet_zoom(xlim = zoom_xlim, ylim = zoom_ylim, horizontal = TRUE)
  }

  p +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = x_col, y = y_col, title = title) +
    ggplot2::theme_minimal(base_size = 10)
}
