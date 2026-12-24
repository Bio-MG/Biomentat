# ==============================================================================
# tools/pkg_skeleton/R/multitrack_dotplot.R
# OUT-4 #13 : Dendrogram-Aligned Multi-Track DotPlot (ggtree + aplot + ggplot2)
# Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Build a dendrogram-aligned multi-track DotPlot using ggtree and aplot.
#'
#' @param dot_df Data.frame with cluster, feature/gene, pct_expr, and avg_expr columns.
#' @param cluster_col Column name for clusters/cell types.
#' @param feature_col Column name for genes/features.
#' @param pct_col Column name for percent expressing (0-100 or 0-1).
#' @param avg_col Column name for mean/scaled expression.
#' @param cluster_props Optional data.frame with `cluster` and `proportion`.
#' @param qc_track Optional data.frame with `cluster` and `value`.
#' @param pathway_annot Optional data.frame with `gene` and `pathway`.
#' @param show_dendrogram Logical; draw left hierarchical clustering dendrogram if >= 3 clusters.
#' @return Composed `aplot` object (or `ggplot` if no auxiliary tracks attached).
ts_multitrack_dotplot <- function(dot_df,
                                  cluster_col = "cluster",
                                  feature_col = "gene",
                                  pct_col = "pct_expr",
                                  avg_col = "avg_expr",
                                  cluster_props = NULL,
                                  qc_track = NULL,
                                  pathway_annot = NULL,
                                  show_dendrogram = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for ts_multitrack_dotplot().", call. = FALSE)
  }
  if (!is.data.frame(dot_df) || nrow(dot_df) == 0L) {
    stop("dot_df must be a non-empty data.frame.", call. = FALSE)
  }
  req_cols <- c(cluster_col, feature_col, pct_col, avg_col)
  miss <- setdiff(req_cols, names(dot_df))
  if (length(miss) > 0L) {
    stop(sprintf("dot_df missing required columns: %s", paste(miss, collapse = ", ")), call. = FALSE)
  }

  df <- data.frame(
    cluster  = as.character(dot_df[[cluster_col]]),
    gene     = as.character(dot_df[[feature_col]]),
    pct_expr = suppressWarnings(as.numeric(dot_df[[pct_col]])),
    avg_expr = suppressWarnings(as.numeric(dot_df[[avg_col]])),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$pct_expr) & is.finite(df$avg_expr), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("dot_df has no finite expression rows.", call. = FALSE)
  }

  p_dot <- ggplot2::ggplot(df, ggplot2::aes(x = gene, y = cluster, size = pct_expr, colour = avg_expr)) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0) +
    ggplot2::labs(x = NULL, y = NULL, size = "% Expr", colour = "Avg Expr") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid.major = ggplot2::element_line(colour = "#EEEEEE")
    )

  has_aplot <- requireNamespace("aplot", quietly = TRUE)
  has_ggtree <- requireNamespace("ggtree", quietly = TRUE)
  if (!has_aplot) return(p_dot)

  out_plot <- p_dot

  # Left dendrogram track (when >= 3 clusters)
  cl_levels <- unique(df$cluster)
  g_levels  <- unique(df$gene)
  if (isTRUE(show_dendrogram) && has_ggtree && length(cl_levels) >= 3L && length(g_levels) >= 2L) {
    mat <- matrix(0, nrow = length(cl_levels), ncol = length(g_levels),
                  dimnames = list(cl_levels, g_levels))
    for (i in seq_len(nrow(df))) {
      mat[df$cluster[i], df$gene[i]] <- df$avg_expr[i]
    }
    hc <- stats::hclust(stats::dist(mat))
    p_tree <- ggtree::ggtree(hc) + ggtree::theme_tree()
    out_plot <- tryCatch(
      aplot::insert_left(out_plot, p_tree, width = 0.2),
      error = function(e) out_plot
    )
  }

  # Right cluster proportion bar track
  if (is.data.frame(cluster_props) && nrow(cluster_props) > 0L &&
      all(c("cluster", "proportion") %in% names(cluster_props))) {
    cp <- data.frame(
      cluster = as.character(cluster_props$cluster),
      proportion = suppressWarnings(as.numeric(cluster_props$proportion)),
      stringsAsFactors = FALSE
    )
    cp <- cp[is.finite(cp$proportion) & cp$cluster %in% cl_levels, , drop = FALSE]
    if (nrow(cp) > 0L) {
      p_prop <- ggplot2::ggplot(cp, ggplot2::aes(x = proportion, y = cluster)) +
        ggplot2::geom_col(fill = "#4E79A7", width = 0.7) +
        ggplot2::labs(x = "Prop.", y = NULL) +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
      out_plot <- tryCatch(
        aplot::insert_right(out_plot, p_prop, width = 0.22),
        error = function(e) out_plot
      )
    }
  }

  # Right QC track
  if (is.data.frame(qc_track) && nrow(qc_track) > 0L &&
      all(c("cluster", "value") %in% names(qc_track))) {
    qt <- data.frame(
      cluster = as.character(qc_track$cluster),
      value = suppressWarnings(as.numeric(qc_track$value)),
      stringsAsFactors = FALSE
    )
    qt <- qt[is.finite(qt$value) & qt$cluster %in% cl_levels, , drop = FALSE]
    if (nrow(qt) > 0L) {
      p_qc <- ggplot2::ggplot(qt, ggplot2::aes(x = value, y = cluster)) +
        ggplot2::geom_col(fill = "#59A14F", width = 0.7) +
        ggplot2::labs(x = "QC", y = NULL) +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
      out_plot <- tryCatch(
        aplot::insert_right(out_plot, p_qc, width = 0.22),
        error = function(e) out_plot
      )
    }
  }

  # Top pathway annotation bar
  if (is.data.frame(pathway_annot) && nrow(pathway_annot) > 0L &&
      all(c("gene", "pathway") %in% names(pathway_annot))) {
    pa <- data.frame(
      gene = as.character(pathway_annot$gene),
      pathway = as.character(pathway_annot$pathway),
      stringsAsFactors = FALSE
    )
    pa <- pa[pa$gene %in% g_levels, , drop = FALSE]
    if (nrow(pa) > 0L) {
      p_pw <- ggplot2::ggplot(pa, ggplot2::aes(x = gene, y = "Pathway", fill = pathway)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
        ggplot2::labs(x = NULL, y = NULL, fill = "Pathway") +
        ggplot2::theme_void(base_size = 9) +
        ggplot2::theme(legend.position = "top")
      out_plot <- tryCatch(
        aplot::insert_top(out_plot, p_pw, height = 0.14),
        error = function(e) out_plot
      )
    }
  }

  out_plot
}
