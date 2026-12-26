# =============================================================================
# tools/pkg_skeleton/R/sc_stier_ext.R — Single-Cell S-Tier Views (Extension)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SC-02 (Scanpy): TracksPlot — cluster-ordered filled area expression strips
#   - SC-05 (Seurat): DimHeatmap — top positive/negative driver genes per PC
#   - SC-07 (Seurat): CellScatter — direct expression scatter w/ Pearson r
#   - SC-15 (Seurat): DarkTheme & LabelClusters — dark theme & median centroids
#
# Zero Shiny symbols. Zero new package dependencies
# (base R, stats, utils, ggplot2).
# =============================================================================

.sc_se_stop <- function(msg) {
  errorCondition(msg, class = "sc_stier_ext_error")
}

.sc_se_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

# =============================================================================
# SC-02 — TracksPlot (Scanpy)
# =============================================================================

#' Plot cluster-ordered filled area expression tracks per gene (SC-02)
#'
#' Clean-room `scanpy.pl.tracksplot`-style figure showing per-cell expression
#' strips ordered by cluster and faceted vertically by gene.
#'
#' @param expr_mat Numeric matrix (genes x cells) with rownames.
#' @param genes Character vector of gene names to display.
#' @param clusters Vector (character, factor, or integer) of length `ncol(expr_mat)`.
#' @param max_cells Integer maximum number of cells to display (default `300L`).
#'   When `ncol(expr_mat) > max_cells`, cells are deterministically subsampled
#'   in cluster order.
#' @return A `ggplot` object.
ts_plot_sc_tracks <- function(expr_mat, genes, clusters, max_cells = 300L) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || is.null(rownames(expr_mat)) || ncol(expr_mat) < 1L) {
    stop(.sc_se_stop("'expr_mat' must be a numeric matrix with rownames and at least 1 column."))
  }
  if (!is.character(genes) || length(genes) < 1L) {
    stop(.sc_se_stop("'genes' must be a non-empty character vector."))
  }
  if (length(clusters) != ncol(expr_mat)) {
    stop(.sc_se_stop("length(clusters) must equal ncol(expr_mat)."))
  }

  genes_ok <- unique(genes[genes %in% rownames(expr_mat)])
  if (length(genes_ok) < 1L) {
    stop(.sc_se_stop("None of the requested 'genes' were found in rownames(expr_mat)."))
  }

  max_cells <- max(1L, as.integer(max_cells)[1L])
  cl_raw <- if (is.factor(clusters)) {
    clusters
  } else {
    cl_chr <- as.character(clusters)
    cl_chr[is.na(cl_chr)] <- "NA"
    factor(cl_chr, levels = sort(unique(cl_chr)))
  }

  # Order cells by cluster level.
  ord <- order(as.integer(cl_raw), seq_along(cl_raw))
  if (length(ord) > max_cells) {
    keep_pos <- unique(round(seq(1, length(ord), length.out = max_cells)))
    ord <- ord[keep_pos]
  }

  sub_mat <- expr_mat[genes_ok, ord, drop = FALSE]
  sub_mat[!is.finite(sub_mat)] <- 0
  cl_ord <- droplevels(cl_raw[ord])
  n_kept <- length(ord)
  n_genes <- length(genes_ok)

  long_df <- data.frame(
    cell_idx = rep(seq_len(n_kept), times = n_genes),
    cluster = rep(cl_ord, times = n_genes),
    gene = factor(rep(genes_ok, each = n_kept), levels = genes_ok),
    expr = as.numeric(t(sub_mat)),
    stringsAsFactors = FALSE
  )

  # Group by gene + cluster so ribbons never bridge across cluster boundaries.
  long_df$track_grp <- interaction(long_df$gene, long_df$cluster, drop = TRUE)

  ggplot2::ggplot(
    long_df,
    ggplot2::aes(
      x = .data$cell_idx,
      ymin = 0,
      ymax = .data$expr,
      fill = .data$cluster,
      group = .data$track_grp
    )
  ) +
    ggplot2::geom_ribbon(alpha = 0.88) +
    ggplot2::facet_grid(gene ~ ., scales = "free_y", switch = "y") +
    ggplot2::labs(
      title = sprintf("Expression tracks (%d genes, %d cells)", n_genes, n_kept),
      x = "Cells (ordered by cluster)",
      y = NULL,
      fill = "Cluster"
    ) +
    .sc_se_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1),
      strip.placement = "outside",
      panel.spacing.y = ggplot2::unit(0.15, "lines")
    )
}

# =============================================================================
# SC-05 — DimHeatmap (Seurat)
# =============================================================================

#' Plot heatmap of top positive and negative driver genes per PC (SC-05)
#'
#' Clean-room `Seurat::DimHeatmap`-style view displaying the top positive and
#' top negative loading genes across selected principal components.
#'
#' @param loadings_mat Numeric matrix (genes x PCs/dimensions) with rownames.
#' @param dims Integer indices or character column names of dimensions to plot
#'   (default `1:2`).
#' @param n_genes Integer number of top positive and top negative genes per PC
#'   (default `10L`).
#' @return A `ggplot` object.
ts_plot_sc_dim_heatmap <- function(loadings_mat, dims = 1:2, n_genes = 10L) {
  if (!is.matrix(loadings_mat) || !is.numeric(loadings_mat) ||
      is.null(rownames(loadings_mat)) || nrow(loadings_mat) < 1L || ncol(loadings_mat) < 1L) {
    stop(.sc_se_stop("'loadings_mat' must be a non-empty numeric matrix with rownames."))
  }
  if (is.null(colnames(loadings_mat))) {
    colnames(loadings_mat) <- paste0("PC", seq_len(ncol(loadings_mat)))
  }

  if (is.numeric(dims)) {
    dim_idx <- unique(as.integer(dims))
    dim_idx <- dim_idx[is.finite(dim_idx) & dim_idx >= 1L & dim_idx <= ncol(loadings_mat)]
  } else if (is.character(dims)) {
    dim_idx <- match(unique(dims), colnames(loadings_mat))
    dim_idx <- dim_idx[!is.na(dim_idx)]
  } else {
    stop(.sc_se_stop("'dims' must be an integer vector of indices or character vector of colnames."))
  }
  if (length(dim_idx) < 1L) {
    stop(.sc_se_stop("No valid dimensions found in 'loadings_mat'."))
  }

  n_genes <- max(1L, as.integer(n_genes)[1L])
  sub_load <- loadings_mat[, dim_idx, drop = FALSE]
  dim_names <- colnames(sub_load)

  selected_genes <- character(0)
  for (j in seq_len(ncol(sub_load))) {
    v <- sub_load[, j]
    ok <- which(is.finite(v))
    if (length(ok) == 0L) next
    k <- min(n_genes, length(ok))
    pos_ord <- ok[order(v[ok], decreasing = TRUE)][seq_len(k)]
    neg_ord <- ok[order(v[ok], decreasing = FALSE)][seq_len(k)]
    selected_genes <- unique(c(selected_genes, rownames(sub_load)[c(pos_ord, neg_ord)]))
  }
  if (length(selected_genes) < 1L) {
    stop(.sc_se_stop("No finite loading values found for the requested dimensions."))
  }

  mat_sel <- sub_load[selected_genes, , drop = FALSE]
  # Order genes vertically by loading on the first requested PC.
  g_ord <- order(mat_sel[, 1L], decreasing = FALSE, na.last = FALSE)
  gene_lvls <- rownames(mat_sel)[g_ord]

  long_df <- data.frame(
    gene = factor(rep(rownames(mat_sel), times = ncol(mat_sel)), levels = gene_lvls),
    dim = factor(rep(dim_names, each = nrow(mat_sel)), levels = dim_names),
    loading = as.numeric(mat_sel),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = .data$dim, y = .data$gene, fill = .data$loading)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.25) +
    ggplot2::scale_fill_gradient2(
      low = "#2563EB",
      mid = "#F8FAFC",
      high = "#DC2626",
      midpoint = 0,
      na.value = "#CBD5E1"
    ) +
    ggplot2::labs(
      title = sprintf("Dimension Loadings Heatmap (%s)", paste(dim_names, collapse = ", ")),
      x = "Component",
      y = "Driver gene",
      fill = "Loading"
    ) +
    .sc_se_theme()
}

# =============================================================================
# SC-07 — CellScatter (Seurat)
# =============================================================================

#' Plot direct expression scatter comparing two cells or samples (SC-07)
#'
#' Clean-room `Seurat::CellScatter`-style diagnostic scatter with identity line
#' and Pearson correlation reported in the subtitle.
#'
#' @param expr_mat Numeric matrix (features x cells/samples) with colnames.
#' @param id_a Character name of the first cell/sample (x-axis).
#' @param id_b Character name of the second cell/sample (y-axis).
#' @param log_transform Logical; if `TRUE`, apply `log1p(pmax(x, 0))` before
#'   plotting and computing Pearson correlation (default `FALSE`).
#' @return A `ggplot` object.
ts_plot_sc_cell_scatter <- function(expr_mat, id_a, id_b, log_transform = FALSE) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || is.null(colnames(expr_mat)) || nrow(expr_mat) < 1L) {
    stop(.sc_se_stop("'expr_mat' must be a numeric matrix with colnames and at least 1 row."))
  }
  if (!is.character(id_a) || length(id_a) != 1L || !id_a %in% colnames(expr_mat)) {
    stop(.sc_se_stop("'id_a' must be a single column name present in colnames(expr_mat)."))
  }
  if (!is.character(id_b) || length(id_b) != 1L || !id_b %in% colnames(expr_mat)) {
    stop(.sc_se_stop("'id_b' must be a single column name present in colnames(expr_mat)."))
  }

  xa <- as.numeric(expr_mat[, id_a])
  xb <- as.numeric(expr_mat[, id_b])
  if (isTRUE(log_transform)) {
    xa <- log1p(pmax(xa, 0))
    xb <- log1p(pmax(xb, 0))
  }

  ok <- is.finite(xa) & is.finite(xb)
  if (!any(ok)) {
    stop(.sc_se_stop("No finite paired expression values found for the selected cells/samples."))
  }

  df <- data.frame(
    x = xa[ok],
    y = xb[ok],
    stringsAsFactors = FALSE
  )

  r_val <- if (nrow(df) >= 2L && stats::sd(df$x) > 0 && stats::sd(df$y) > 0) {
    suppressWarnings(stats::cor(df$x, df$y, method = "pearson"))
  } else {
    NA_real_
  }

  r_txt <- if (is.finite(r_val)) sprintf("%.3f", r_val) else "NA"
  suffix <- if (isTRUE(log_transform)) " (log1p)" else ""
  subtitle_txt <- sprintf("Pearson r = %s (n = %d features)%s", r_txt, nrow(df), if (isTRUE(log_transform)) " [log1p]" else "")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
    ggplot2::geom_point(alpha = 0.65, size = 1.6, color = "#2563EB") +
    ggplot2::labs(
      title = sprintf("Cell scatter: %s vs %s", id_a, id_b),
      subtitle = subtitle_txt,
      x = paste0(id_a, suffix),
      y = paste0(id_b, suffix)
    ) +
    .sc_se_theme()
}

# =============================================================================
# SC-15 — DarkTheme & LabelClusters (Seurat)
# =============================================================================

#' Dark ggplot2 theme for high-contrast single-cell embeddings (SC-15)
#'
#' Clean-room `Seurat::DarkTheme`-style dark theme built on `ggplot2::theme_minimal()`.
#'
#' @param base_size Base font size in points (default `11`).
#' @return A `ggplot2` `theme` object.
ts_theme_dark <- function(base_size = 11) {
  base_size <- as.numeric(base_size)[1L]
  if (!is.finite(base_size) || base_size <= 0) {
    stop(.sc_se_stop("'base_size' must be a positive finite number."))
  }
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#0F172A", color = NA),
      panel.background = ggplot2::element_rect(fill = "#0F172A", color = NA),
      panel.grid.major = ggplot2::element_line(color = "#334155", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      text = ggplot2::element_text(color = "#F1F5F9"),
      plot.title = ggplot2::element_text(color = "#F8FAFC", face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "#CBD5E1"),
      axis.text = ggplot2::element_text(color = "#CBD5E1"),
      axis.title = ggplot2::element_text(color = "#E2E8F0"),
      legend.background = ggplot2::element_rect(fill = "#1E293B", color = NA),
      legend.key = ggplot2::element_rect(fill = "#1E293B", color = NA),
      legend.text = ggplot2::element_text(color = "#E2E8F0"),
      legend.title = ggplot2::element_text(color = "#F8FAFC"),
      strip.background = ggplot2::element_rect(fill = "#1E293B", color = NA),
      strip.text = ggplot2::element_text(color = "#F1F5F9", face = "bold")
    )
}

#' Compute median cluster label centroids for 2D embeddings (SC-15)
#'
#' Clean-room helper supporting `Seurat::LabelClusters`-style annotation layers.
#'
#' @param coords Data frame with 2D coordinates and a grouping column.
#' @param group_col Column name containing cluster/group labels.
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @return Data frame with columns `group_col`, `x_col`, `y_col`, and `n`
#'   holding median coordinates and observation counts per group.
ts_sc_label_centroids <- function(coords, group_col, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords)) {
    stop(.sc_se_stop("'coords' must be a data.frame."))
  }
  req_cols <- c(group_col, x_col, y_col)
  if (!all(req_cols %in% names(coords))) {
    stop(.sc_se_stop(sprintf("'coords' must contain columns: %s.", paste(req_cols, collapse = ", "))))
  }

  gx <- as.character(coords[[group_col]])
  xv <- as.numeric(coords[[x_col]])
  yv <- as.numeric(coords[[y_col]])
  ok <- !is.na(gx) & is.finite(xv) & is.finite(yv)
  if (!any(ok)) {
    stop(.sc_se_stop("No valid rows with non-NA group and finite coordinates found."))
  }

  df <- data.frame(group = gx[ok], x = xv[ok], y = yv[ok], stringsAsFactors = FALSE)
  grps <- sort(unique(df$group))

  med_x <- vapply(grps, function(g) stats::median(df$x[df$group == g]), numeric(1L))
  med_y <- vapply(grps, function(g) stats::median(df$y[df$group == g]), numeric(1L))
  cnt_n <- vapply(grps, function(g) sum(df$group == g), integer(1L))

  out <- data.frame(
    group = grps,
    x = as.numeric(med_x),
    y = as.numeric(med_y),
    n = as.integer(cnt_n),
    stringsAsFactors = FALSE
  )
  names(out) <- c(group_col, x_col, y_col, "n")
  rownames(out) <- NULL
  out
}
