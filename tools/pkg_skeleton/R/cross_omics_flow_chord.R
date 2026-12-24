# ==============================================================================
# tools/pkg_skeleton/R/cross_omics_flow_chord.R
# OUT-4 Lot C (#8) : Cross-Omics Pathway/Regulator Alluvial (ggalluvial)
# and Chord (circlize) diagrams. Zero new dependencies, offline-strict.
# ==============================================================================

#' Build a 2-axis or 3-axis Cross-Omics Pathway Alluvial plot (ggalluvial)
#'
#' @param flow_df data.frame describing flows between axes.
#' @param axis1 Column name for first axis (e.g. source modality or cluster).
#' @param axis2 Column name for second axis (e.g. pathway).
#' @param axis3 Optional column name for third axis (e.g. regulator/target).
#' @param weight_col Column name with positive numeric flow weights.
#' @param top_n Maximum number of aggregated flows to display.
#' @param title Plot title.
#' @param palette Optional character vector of fill colors for axis1.
#' @return A `ggplot` object.
ts_cross_omics_pathway_alluvial <- function(flow_df,
                                            axis1 = "source",
                                            axis2 = "pathway",
                                            axis3 = NULL,
                                            weight_col = "weight",
                                            top_n = 25L,
                                            title = "Cross-Omics Pathway Alluvial",
                                            palette = NULL) {
  if (!requireNamespace("ggalluvial", quietly = TRUE)) {
    stop("ts_cross_omics_pathway_alluvial: package 'ggalluvial' is required.", call. = FALSE)
  }
  if (!is.data.frame(flow_df) || nrow(flow_df) == 0L) {
    stop("ts_cross_omics_pathway_alluvial: `flow_df` must be a non-empty data.frame.", call. = FALSE)
  }
  req_cols <- c(axis1, axis2, weight_col)
  if (!is.null(axis3)) req_cols <- c(req_cols, axis3)
  missing_cols <- setdiff(req_cols, names(flow_df))
  if (length(missing_cols) > 0L) {
    stop(sprintf("ts_cross_omics_pathway_alluvial: missing column(s): %s",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }

  work <- data.frame(
    a1 = as.character(flow_df[[axis1]]),
    a2 = as.character(flow_df[[axis2]]),
    wt = suppressWarnings(as.numeric(flow_df[[weight_col]])),
    stringsAsFactors = FALSE
  )
  has_a3 <- !is.null(axis3)
  if (has_a3) {
    work$a3 <- as.character(flow_df[[axis3]])
    work <- work[!is.na(work$a1) & nzchar(work$a1) &
                   !is.na(work$a2) & nzchar(work$a2) &
                   !is.na(work$a3) & nzchar(work$a3) &
                   is.finite(work$wt) & work$wt > 0, , drop = FALSE]
  } else {
    work <- work[!is.na(work$a1) & nzchar(work$a1) &
                   !is.na(work$a2) & nzchar(work$a2) &
                   is.finite(work$wt) & work$wt > 0, , drop = FALSE]
  }
  if (nrow(work) == 0L) {
    stop("ts_cross_omics_pathway_alluvial: no positive finite flows remaining.", call. = FALSE)
  }

  agg_by <- if (has_a3) list(a1 = work$a1, a2 = work$a2, a3 = work$a3) else list(a1 = work$a1, a2 = work$a2)
  agg <- stats::aggregate(work$wt, by = agg_by, FUN = sum)
  names(agg)[ncol(agg)] <- "wt"
  agg <- agg[order(-agg$wt), , drop = FALSE]

  top_n <- suppressWarnings(as.integer(top_n))
  if (is.finite(top_n) && top_n > 0L && nrow(agg) > top_n) {
    agg <- agg[seq_len(top_n), , drop = FALSE]
  }

  a1_lvls <- unique(agg$a1)
  base_pal <- c("#1F77B4", "#D62728", "#2CA02C", "#9467BD",
                "#FF7F0E", "#17BECF", "#8C564B", "#E377C2")
  cols <- if (!is.null(palette) && length(palette) >= length(a1_lvls)) {
    palette[seq_along(a1_lvls)]
  } else if (length(a1_lvls) <= length(base_pal)) {
    base_pal[seq_along(a1_lvls)]
  } else {
    grDevices::colorRampPalette(base_pal)(length(a1_lvls))
  }
  names(cols) <- a1_lvls

  aes_obj <- if (has_a3) {
    ggplot2::aes(axis1 = a1, axis2 = a2, axis3 = a3, y = wt)
  } else {
    ggplot2::aes(axis1 = a1, axis2 = a2, y = wt)
  }
  axis_labels <- if (has_a3) c(axis1, axis2, axis3) else c(axis1, axis2)

  ggplot2::ggplot(agg, aes_obj) +
    ggalluvial::geom_alluvium(ggplot2::aes(fill = a1), width = 1 / 6, alpha = 0.72) +
    ggalluvial::geom_stratum(width = 1 / 6, fill = "#F8F9FA", colour = "#495057") +
    ggplot2::geom_text(
      stat = ggalluvial::StatStratum,
      ggplot2::aes(label = ggplot2::after_stat(stratum)),
      size = 3
    ) +
    ggplot2::scale_x_discrete(limits = axis_labels, expand = c(0.08, 0.08)) +
    ggplot2::scale_fill_manual(values = cols, name = axis1) +
    ggplot2::labs(title = title, y = weight_col, x = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Aggregate pairwise links into a numeric adjacency matrix for circlize Chord
#'
#' @param links_df data.frame with source, target, and weight columns.
#' @param from_col Column name for source nodes.
#' @param to_col Column name for target nodes.
#' @param weight_col Column name with positive numeric link weights.
#' @param top_n Maximum number of aggregated links to keep.
#' @return Numeric matrix with rownames = unique sources and colnames = unique targets.
ts_cross_omics_chord_matrix <- function(links_df,
                                        from_col = "from",
                                        to_col = "to",
                                        weight_col = "weight",
                                        top_n = 30L) {
  if (!is.data.frame(links_df) || nrow(links_df) == 0L) {
    stop("ts_cross_omics_chord_matrix: `links_df` must be a non-empty data.frame.", call. = FALSE)
  }
  missing_cols <- setdiff(c(from_col, to_col, weight_col), names(links_df))
  if (length(missing_cols) > 0L) {
    stop(sprintf("ts_cross_omics_chord_matrix: missing column(s): %s",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }

  work <- data.frame(
    from = as.character(links_df[[from_col]]),
    to = as.character(links_df[[to_col]]),
    weight = suppressWarnings(as.numeric(links_df[[weight_col]])),
    stringsAsFactors = FALSE
  )
  work <- work[!is.na(work$from) & nzchar(work$from) &
                 !is.na(work$to) & nzchar(work$to) &
                 is.finite(work$weight) & work$weight > 0, , drop = FALSE]
  if (nrow(work) == 0L) {
    stop("ts_cross_omics_chord_matrix: no positive finite links remaining.", call. = FALSE)
  }

  agg <- stats::aggregate(work$weight, by = list(from = work$from, to = work$to), FUN = sum)
  names(agg)[3L] <- "weight"
  agg <- agg[order(-agg$weight), , drop = FALSE]

  top_n <- suppressWarnings(as.integer(top_n))
  if (is.finite(top_n) && top_n > 0L && nrow(agg) > top_n) {
    agg <- agg[seq_len(top_n), , drop = FALSE]
  }

  rows <- unique(agg$from)
  cols <- unique(agg$to)
  mat <- matrix(0, nrow = length(rows), ncol = length(cols),
                dimnames = list(rows, cols))
  for (i in seq_len(nrow(agg))) {
    mat[agg$from[i], agg$to[i]] <- agg$weight[i]
  }
  mat
}

#' Draw a Cross-Omics Chord diagram using circlize
#'
#' @param links_df data.frame with source, target, and weight columns.
#' @param from_col Column name for source nodes.
#' @param to_col Column name for target nodes.
#' @param weight_col Column name with positive numeric link weights.
#' @param top_n Maximum number of aggregated links to keep.
#' @param title Optional plot title.
#' @param grid_col Optional named vector of sector colors.
#' @return Invisibly returns the aggregated numeric chord matrix.
ts_cross_omics_chord_draw <- function(links_df,
                                      from_col = "from",
                                      to_col = "to",
                                      weight_col = "weight",
                                      top_n = 30L,
                                      title = "Cross-Omics Chord",
                                      grid_col = NULL) {
  if (!requireNamespace("circlize", quietly = TRUE)) {
    stop("ts_cross_omics_chord_draw: package 'circlize' is required.", call. = FALSE)
  }
  mat <- ts_cross_omics_chord_matrix(
    links_df,
    from_col = from_col,
    to_col = to_col,
    weight_col = weight_col,
    top_n = top_n
  )
  circlize::circos.clear()
  on.exit(circlize::circos.clear(), add = TRUE)
  circlize::chordDiagram(
    mat,
    grid.col = grid_col,
    transparency = 0.25,
    annotationTrack = c("name", "grid")
  )
  if (!is.null(title) && nzchar(title)) {
    graphics::title(main = title)
  }
  invisible(mat)
}
