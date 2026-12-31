# =============================================================================
# tools/pkg_skeleton/R/sc_stier_views.R — Single-Cell S-Tier Views (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SC-01 (Seurat v6): Dual-gene co-expression BlendPlot (2D color matrix)
#   - SC-03 (Scanpy):    highest_expr_genes QC boxplot (% total counts/cell)
#   - SC-04 (Seurat v6): VariableFeaturePlot (mean-variance HVG diagnostic)
#   - SC-06 (Seurat v6): ElbowPlot (PC variance scree w/ active PC cutoff)
#   - SC-08 (Pertpy):    Milo.plot_da_beeswarm (nhood DA logFC by cell type)
#   - A-SC-01 (CZ CELLxGENE): Histogram threshold brushing linked to embedding
#
# Zero Shiny symbols. Zero new package dependencies
# (base R, stats, utils, grDevices, ggplot2).
# =============================================================================

.sc_st_stop <- function(msg) {
  errorCondition(msg, class = "sc_stier_views_error")
}

.sc_st_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.sc_st_combine <- function(p1, p2, widths = c(1.5, 1)) {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(p1, p2, widths = widths)
  } else {
    NULL
  }
}

.sc_st_hex_blend <- function(a, b, col_low = "#E2E8F0", col_a = "#E11D48", col_b = "#2563EB") {
  rgb_low <- grDevices::col2rgb(col_low) / 255
  rgb_a   <- grDevices::col2rgb(col_a) / 255
  rgb_b   <- grDevices::col2rgb(col_b) / 255
  # Multiplicative-additive bilinear blend clipped to [0, 1].
  r <- pmin(1, pmax(0, rgb_low[1L] * (1 - a) * (1 - b) + rgb_a[1L] * a + rgb_b[1L] * b))
  g <- pmin(1, pmax(0, rgb_low[2L] * (1 - a) * (1 - b) + rgb_a[2L] * a + rgb_b[2L] * b))
  bl <- pmin(1, pmax(0, rgb_low[3L] * (1 - a) * (1 - b) + rgb_a[3L] * a + rgb_b[3L] * b))
  grDevices::rgb(r, g, bl)
}

# =============================================================================
# SC-01 — Dual-gene co-expression BlendPlot (2D color matrix) (Seurat v6)
# =============================================================================

#' Dual-gene co-expression BlendPlot over 2D embedding or spatial coords (SC-01)
#'
#' Maps two genes simultaneously onto a 2D blended color matrix and returns
#' the scatter plot, the 2D color legend tile plot, correlation metrics, and an
#' optional combined `patchwork` figure.
#'
#' @param coords Data frame with 2D coordinates (aligned to `expr_mat` columns).
#' @param expr_mat Numeric matrix (genes x cells/spots) with rownames.
#' @param gene_a First gene name (mapped to `col_a`).
#' @param gene_b Second gene name (mapped to `col_b`).
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param col_a Hex color for `gene_a` (default `"#E11D48"`).
#' @param col_b Hex color for `gene_b` (default `"#2563EB"`).
#' @param col_low Background hex color for double-negative cells (default `"#E2E8F0"`).
#' @param q_cap Upper quantile cap for scaling expression (default `0.98`).
#' @param point_size Point size (default `1.8`).
#' @param grid_n Resolution of 2D legend matrix (default `11L`).
#' @return List with `blend_plot`, `legend_plot`, `combined`, `stats`, and `data`.
ts_sc_blend_plot <- function(coords,
                             expr_mat,
                             gene_a,
                             gene_b,
                             x_col = "x",
                             y_col = "y",
                             col_a = "#E11D48",
                             col_b = "#2563EB",
                             col_low = "#E2E8F0",
                             q_cap = 0.98,
                             point_size = 1.8,
                             grid_n = 11L) {
  if (!is.data.frame(coords) || !all(c(x_col, y_col) %in% names(coords))) {
    stop(.sc_st_stop(sprintf("'coords' must be a data.frame containing '%s' and '%s'.", x_col, y_col)))
  }
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || is.null(rownames(expr_mat))) {
    stop(.sc_st_stop("'expr_mat' must be a numeric matrix with rownames."))
  }
  if (ncol(expr_mat) != nrow(coords)) {
    stop(.sc_st_stop("ncol(expr_mat) must equal nrow(coords)."))
  }
  if (!all(c(gene_a, gene_b) %in% rownames(expr_mat))) {
    stop(.sc_st_stop(sprintf("Both '%s' and '%s' must exist in rownames(expr_mat).", gene_a, gene_b)))
  }

  scale01 <- function(v) {
    v[!is.finite(v)] <- 0
    lo <- min(v, na.rm = TRUE)
    hi <- stats::quantile(v, probs = q_cap, na.rm = TRUE, names = FALSE)
    if (!is.finite(hi) || hi <= lo) hi <- max(v, na.rm = TRUE)
    if (!is.finite(hi) || hi <= lo) return(rep(0, length(v)))
    pmin(1, pmax(0, (v - lo) / (hi - lo)))
  }

  raw_a <- as.numeric(expr_mat[gene_a, ])
  raw_b <- as.numeric(expr_mat[gene_b, ])
  sc_a <- scale01(raw_a)
  sc_b <- scale01(raw_b)
  blend_hex <- .sc_st_hex_blend(sc_a, sc_b, col_low = col_low, col_a = col_a, col_b = col_b)

  df <- data.frame(
    x = as.numeric(coords[[x_col]]),
    y = as.numeric(coords[[y_col]]),
    gene_a_raw = raw_a,
    gene_b_raw = raw_b,
    gene_a_scaled = sc_a,
    gene_b_scaled = sc_b,
    color = blend_hex,
    stringsAsFactors = FALSE
  )
  # Draw higher co-expressing points on top for visual clarity.
  df <- df[order(df$gene_a_scaled + df$gene_b_scaled), , drop = FALSE]

  p_blend <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(color = df$color, size = point_size, alpha = 0.9) +
    ggplot2::labs(
      title = sprintf("Co-expression blend: %s & %s", gene_a, gene_b),
      x = x_col,
      y = y_col
    ) +
    .sc_st_theme()

  grid_n <- max(4L, as.integer(grid_n)[1L])
  vals <- seq(0, 1, length.out = grid_n)
  leg <- expand.grid(a = vals, b = vals)
  leg$color <- .sc_st_hex_blend(leg$a, leg$b, col_low = col_low, col_a = col_a, col_b = col_b)
  p_leg <- ggplot2::ggplot(leg, ggplot2::aes(x = .data$a, y = .data$b)) +
    ggplot2::geom_tile(fill = leg$color) +
    ggplot2::coord_fixed() +
    ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("Low", "Mid", "High")) +
    ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("Low", "Mid", "High")) +
    ggplot2::labs(
      title = "2D Blend Legend",
      x = gene_a,
      y = gene_b
    ) +
    .sc_st_theme()

  cor_val <- if (stats::sd(raw_a) > 0 && stats::sd(raw_b) > 0) {
    suppressWarnings(stats::cor(raw_a, raw_b, method = "pearson", use = "complete.obs"))
  } else {
    NA_real_
  }
  pos_a <- raw_a > 0
  pos_b <- raw_b > 0
  stats_out <- list(
    pearson_r = as.numeric(cor_val),
    pct_a_only = 100 * mean(pos_a & !pos_b, na.rm = TRUE),
    pct_b_only = 100 * mean(!pos_a & pos_b, na.rm = TRUE),
    pct_double_pos = 100 * mean(pos_a & pos_b, na.rm = TRUE),
    pct_double_neg = 100 * mean(!pos_a & !pos_b, na.rm = TRUE)
  )

  list(
    blend_plot = p_blend,
    legend_plot = p_leg,
    combined = .sc_st_combine(p_blend, p_leg, widths = c(2.0, 1.0)),
    stats = stats_out,
    data = df
  )
}

# =============================================================================
# SC-03 — highest_expr_genes QC boxplot (Scanpy)
# =============================================================================

#' Compute top genes capturing highest fraction of total counts per cell (SC-03)
#'
#' @param counts_mat Non-negative numeric count matrix (genes x cells).
#' @param n_top Integer number of top genes to return (default `20L`).
#' @return List with `summary` (gene, mean_pct, median_pct, max_pct) and
#'   `long` (per-cell % counts for plotting).
ts_sc_highest_expr_genes <- function(counts_mat, n_top = 20L) {
  if (!is.matrix(counts_mat) || !is.numeric(counts_mat) || nrow(counts_mat) < 1L || ncol(counts_mat) < 1L) {
    stop(.sc_st_stop("'counts_mat' must be a non-empty numeric matrix (genes x cells)."))
  }
  if (is.null(rownames(counts_mat))) {
    rownames(counts_mat) <- paste0("gene_", seq_len(nrow(counts_mat)))
  }
  lib_sizes <- colSums(pmax(counts_mat, 0), na.rm = TRUE)
  valid_cells <- is.finite(lib_sizes) & lib_sizes > 0
  if (!any(valid_cells)) {
    stop(.sc_st_stop("No cells with positive total counts found."))
  }
  sub <- pmax(counts_mat[, valid_cells, drop = FALSE], 0)
  lib_ok <- lib_sizes[valid_cells]
  pct_mat <- sweep(sub, 2L, lib_ok, FUN = "/") * 100

  mean_pct <- rowMeans(pct_mat, na.rm = TRUE)
  n_top <- max(1L, min(as.integer(n_top)[1L], nrow(pct_mat)))
  top_idx <- order(mean_pct, decreasing = TRUE)[seq_len(n_top)]
  top_genes <- rownames(pct_mat)[top_idx]

  sum_df <- data.frame(
    gene = top_genes,
    mean_pct = as.numeric(mean_pct[top_idx]),
    median_pct = as.numeric(apply(pct_mat[top_idx, , drop = FALSE], 1L, stats::median, na.rm = TRUE)),
    max_pct = as.numeric(apply(pct_mat[top_idx, , drop = FALSE], 1L, max, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )

  # Build long table in base R for zero extra deps.
  long_df <- data.frame(
    gene = rep(top_genes, each = ncol(pct_mat)),
    pct_counts = as.numeric(t(pct_mat[top_idx, , drop = FALSE])),
    stringsAsFactors = FALSE
  )
  long_df$gene <- factor(long_df$gene, levels = rev(top_genes))

  list(summary = sum_df, long = long_df, n_cells = ncol(pct_mat))
}

#' Plot highest-expressed genes QC horizontal boxplot (SC-03)
#'
#' @param he_res Output of `ts_sc_highest_expr_genes()`.
#' @return A `ggplot` object.
ts_plot_sc_highest_expr_genes <- function(he_res) {
  if (!is.list(he_res) || !is.data.frame(he_res$long)) {
    stop(.sc_st_stop("'he_res' must be the output of ts_sc_highest_expr_genes()."))
  }
  ggplot2::ggplot(he_res$long, ggplot2::aes(x = .data$pct_counts, y = .data$gene)) +
    ggplot2::geom_boxplot(fill = "#93C5FD", color = "#1E3A8A", outlier.size = 0.7, outlier.alpha = 0.45) +
    ggplot2::labs(
      title = sprintf("Highest expressed genes (top %d, n = %d cells)", nrow(he_res$summary), he_res$n_cells),
      x = "% of total counts per cell",
      y = NULL
    ) +
    .sc_st_theme()
}

# =============================================================================
# SC-04 — VariableFeaturePlot (mean-variance HVG diagnostic) (Seurat v6)
# =============================================================================

#' Compute mean-variance HVG diagnostics (SC-04)
#'
#' Clean-room Seurat-style variance-stabilizing HVG selection (log10 mean vs
#' log10 variance LOESS residual standardized variance).
#'
#' @param expr_mat Numeric matrix (genes x cells).
#' @param n_features Integer number of top HVGs to flag (default `2000L`).
#' @return Data frame with `feature`, `mean`, `variance`, `std_variance`,
#'   `is_hvg`, and `rank`.
ts_sc_variable_features <- function(expr_mat, n_features = 2000L) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 3L || ncol(expr_mat) < 3L) {
    stop(.sc_st_stop("'expr_mat' must be a numeric matrix with at least 3 rows and 3 columns."))
  }
  if (is.null(rownames(expr_mat))) {
    rownames(expr_mat) <- paste0("gene_", seq_len(nrow(expr_mat)))
  }
  mu <- rowMeans(expr_mat, na.rm = TRUE)
  va <- apply(expr_mat, 1L, stats::var, na.rm = TRUE)
  ok <- is.finite(mu) & is.finite(va) & mu > 0 & va > 0

  std_var <- rep(0, nrow(expr_mat))
  if (sum(ok) >= 5L) {
    lm_x <- log10(mu[ok])
    lm_y <- log10(va[ok])
    fit <- tryCatch(
      stats::loess(lm_y ~ lm_x, span = min(0.8, max(0.3, 10 / sum(ok)))),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      pred <- stats::predict(fit, newdata = lm_x)
      resid_v <- lm_y - pred
      sd_r <- stats::sd(resid_v, na.rm = TRUE)
      std_var[ok] <- if (is.finite(sd_r) && sd_r > 0) resid_v / sd_r else resid_v
    } else {
      std_var[ok] <- va[ok] / pmax(mu[ok], 1e-6)
    }
  } else {
    std_var[ok] <- va[ok] / pmax(mu[ok], 1e-6)
  }

  ord <- order(std_var, decreasing = TRUE)
  n_flag <- max(1L, min(as.integer(n_features)[1L], nrow(expr_mat)))
  is_hvg <- rep(FALSE, nrow(expr_mat))
  is_hvg[ord[seq_len(n_flag)]] <- TRUE
  rnk <- integer(nrow(expr_mat))
  rnk[ord] <- seq_len(nrow(expr_mat))

  df <- data.frame(
    feature = rownames(expr_mat),
    mean = as.numeric(mu),
    variance = as.numeric(va),
    std_variance = as.numeric(std_var),
    is_hvg = is_hvg,
    rank = rnk,
    stringsAsFactors = FALSE
  )
  df[ord, , drop = FALSE]
}

#' Plot mean-variance HVG diagnostic scatter (SC-04)
#'
#' @param vf_df Output of `ts_sc_variable_features()`.
#' @param label_top Integer number of top HVGs to label (default `10L`).
#' @return A `ggplot` object.
ts_plot_sc_variable_features <- function(vf_df, label_top = 10L) {
  if (!is.data.frame(vf_df) || !all(c("feature", "mean", "std_variance", "is_hvg") %in% names(vf_df))) {
    stop(.sc_st_stop("'vf_df' must be the output of ts_sc_variable_features()."))
  }
  df <- vf_df[is.finite(vf_df$mean) & is.finite(vf_df$std_variance) & vf_df$mean > 0, , drop = FALSE]
  df$status <- ifelse(df$is_hvg, "Variable", "Non-variable")
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$mean, y = .data$std_variance, color = .data$status)) +
    ggplot2::geom_point(alpha = 0.72, size = 1.6) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_color_manual(values = c("Variable" = "#DC2626", "Non-variable" = "#64748B")) +
    ggplot2::labs(
      title = sprintf("Variable features (%d HVGs / %d total)", sum(df$is_hvg), nrow(df)),
      x = "Average expression (log10 scale)",
      y = "Standardized variance",
      color = NULL
    ) +
    .sc_st_theme()

  label_top <- as.integer(label_top)[1L]
  if (is.finite(label_top) && label_top > 0L) {
    top_df <- utils::head(df[df$is_hvg, , drop = FALSE], label_top)
    if (nrow(top_df) > 0L) {
      p <- p + ggplot2::geom_text(
        data = top_df,
        ggplot2::aes(label = .data$feature),
        vjust = -0.6, size = 2.7, show.legend = FALSE
      )
    }
  }
  p
}

# =============================================================================
# SC-06 — ElbowPlot (PC variance scree w/ active PC cutoff) (Seurat v6)
# =============================================================================

#' Plot PC variance ElbowPlot with active PC cutoff line (SC-06)
#'
#' @param pca_or_sdev Either a `prcomp` object or a numeric vector of PC standard deviations.
#' @param ndims Integer maximum number of PCs to display (default `30L`).
#' @param active_pcs Optional integer active PC cutoff to mark with a dashed vertical line.
#' @param metric Either `"sdev"` (Seurat-style standard deviation) or `"var_pct"` (% variance).
#' @return A `ggplot` object.
ts_plot_sc_elbow <- function(pca_or_sdev,
                             ndims = 30L,
                             active_pcs = NULL,
                             metric = c("sdev", "var_pct")) {
  metric <- match.arg(metric)
  sdev <- if (inherits(pca_or_sdev, "prcomp")) {
    as.numeric(pca_or_sdev$sdev)
  } else if (is.numeric(pca_or_sdev)) {
    as.numeric(pca_or_sdev)
  } else {
    stop(.sc_st_stop("'pca_or_sdev' must be a prcomp object or numeric sdev vector."))
  }
  sdev <- sdev[is.finite(sdev) & sdev >= 0]
  if (length(sdev) < 2L) stop(.sc_st_stop("At least 2 PC standard deviations are required."))

  ndims <- max(2L, min(as.integer(ndims)[1L], length(sdev)))
  tot_var <- sum(sdev^2)
  df <- data.frame(
    pc = seq_len(ndims),
    sdev = sdev[seq_len(ndims)],
    var_pct = if (tot_var > 0) 100 * (sdev[seq_len(ndims)]^2) / tot_var else rep(0, ndims),
    stringsAsFactors = FALSE
  )
  y_col <- if (metric == "sdev") "sdev" else "var_pct"
  y_lab <- if (metric == "sdev") "Standard deviation" else "% Variance explained"

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pc, y = .data[[y_col]])) +
    ggplot2::geom_line(color = "#334155", linewidth = 0.6) +
    ggplot2::geom_point(color = "#2563EB", size = 2.4) +
    ggplot2::labs(
      title = "PC Elbow Plot",
      x = "Principal Component",
      y = y_lab
    ) +
    .sc_st_theme()

  if (!is.null(active_pcs) && is.finite(as.numeric(active_pcs)[1L])) {
    cut_v <- as.integer(active_pcs)[1L]
    p <- p +
      ggplot2::geom_vline(xintercept = cut_v, linetype = "dashed", color = "#DC2626", linewidth = 0.7) +
      ggplot2::annotate(
        "text",
        x = cut_v,
        y = max(df[[y_col]], na.rm = TRUE),
        label = sprintf("Active PCs = %d", cut_v),
        hjust = -0.1, vjust = 1.2, size = 3.0, color = "#DC2626"
      )
  }
  p
}

# =============================================================================
# SC-08 — Milo.plot_da_beeswarm (Pertpy)
# =============================================================================

#' Plot Milo neighborhood differential abundance beeswarm (SC-08)
#'
#' Clean-room `Pertpy::Milo.plot_da_beeswarm`-style plot showing neighborhood
#' `logFC` distributions grouped by cell type, highlighting significant
#' neighborhoods (SpatialFDR/FDR < `alpha`).
#'
#' @param da_results Data frame of Milo DA results containing `logFC`,
#'   `group_col`, and an optional FDR column (`SpatialFDR`, `FDR`, or `padj`).
#' @param group_col Column name containing cell-type annotations (default `"cell_type"`).
#' @param alpha Significance threshold (default `0.1`).
#' @param order_by_median Logical; sort groups by median `logFC` (default `TRUE`).
#' @return A `ggplot` object.
ts_plot_sc_milo_beeswarm <- function(da_results,
                                     group_col = "cell_type",
                                     alpha = 0.1,
                                     order_by_median = TRUE) {
  if (!is.data.frame(da_results) || nrow(da_results) == 0L) {
    stop(.sc_st_stop("'da_results' must be a non-empty data.frame."))
  }
  lfc_col <- intersect(c("logFC", "log2FC", "lfc"), names(da_results))[1L]
  if (is.na(lfc_col)) {
    stop(.sc_st_stop("'da_results' must contain a logFC/log2FC/lfc column."))
  }
  if (!group_col %in% names(da_results)) {
    stop(.sc_st_stop(sprintf("group_col '%s' not found in da_results.", group_col)))
  }
  fdr_col <- intersect(c("SpatialFDR", "FDR", "padj", "fdr"), names(da_results))[1L]
  fdr_vals <- if (!is.na(fdr_col)) as.numeric(da_results[[fdr_col]]) else rep(1, nrow(da_results))

  df <- data.frame(
    group = as.character(da_results[[group_col]]),
    logfc = as.numeric(da_results[[lfc_col]]),
    fdr = fdr_vals,
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$logfc) & !is.na(df$group), , drop = FALSE]
  if (nrow(df) == 0L) stop(.sc_st_stop("No finite logFC rows remain in da_results."))

  df$direction <- ifelse(
    is.finite(df$fdr) & df$fdr < alpha & df$logfc > 0, "Enriched",
    ifelse(is.finite(df$fdr) & df$fdr < alpha & df$logfc < 0, "Depleted", "NS")
  )
  df$direction <- factor(df$direction, levels = c("Enriched", "Depleted", "NS"))

  if (isTRUE(order_by_median)) {
    meds <- stats::aggregate(logfc ~ group, data = df, FUN = stats::median)
    lvls <- meds$group[order(meds$logfc)]
  } else {
    lvls <- sort(unique(df$group))
  }
  df$group_f <- factor(df$group, levels = lvls)

  ggplot2::ggplot(df, ggplot2::aes(x = .data$logfc, y = .data$group_f, color = .data$direction)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
    ggplot2::geom_jitter(height = 0.22, width = 0, size = 1.9, alpha = 0.85) +
    ggplot2::scale_color_manual(
      values = c("Enriched" = "#DC2626", "Depleted" = "#2563EB", "NS" = "#94A3B8"),
      drop = FALSE
    ) +
    ggplot2::labs(
      title = sprintf("Milo DA beeswarm (FDR < %.2f)", alpha),
      x = "Neighborhood log2 Fold Change",
      y = NULL,
      color = "Status"
    ) +
    .sc_st_theme()
}

# =============================================================================
# A-SC-01 — Histogram threshold brushing linked to embedding (CZ CELLxGENE)
# =============================================================================

#' Filter single-cell embedding coordinates by a brushed value range (A-SC-01)
#'
#' Computes inclusive `[min_val, max_val]` cell selection over a continuous
#' per-cell numeric vector (e.g. `nFeature_RNA`, `percent.mt`, or gene
#' expression), aligned to 2D embedding coordinates, plus optional per-group
#' breakdown of brushed cells.
#'
#' @param coords Data frame with 2D coordinates (1 row per cell).
#' @param values Numeric vector of length `nrow(coords)`.
#' @param min_val Optional lower threshold (inclusive). `NULL`/`NA` = data min.
#' @param max_val Optional upper threshold (inclusive). `NULL`/`NA` = data max.
#' @param x_col X coordinate column name in `coords` (default `"x"`).
#' @param y_col Y coordinate column name in `coords` (default `"y"`).
#' @param feature_name Display label for the brushed variable.
#' @param groups Optional cluster/cell-type vector of length `nrow(coords)`.
#' @return Named list with `data`, `feature_name`, `range`, `threshold`,
#'   `has_brush`, `selected_cells`, `n_total`, `n_selected`, `pct_selected`,
#'   and `group_summary`.
ts_sc_brush_threshold_filter <- function(coords,
                                         values,
                                         min_val = NULL,
                                         max_val = NULL,
                                         x_col = "x",
                                         y_col = "y",
                                         feature_name = "value",
                                         groups = NULL) {
  if (!is.data.frame(coords) || nrow(coords) == 0L || !all(c(x_col, y_col) %in% names(coords))) {
    stop(.sc_st_stop(sprintf("'coords' must be a non-empty data.frame containing '%s' and '%s'.", x_col, y_col)))
  }
  vals <- suppressWarnings(as.numeric(values))
  if (length(vals) != nrow(coords)) {
    stop(.sc_st_stop("'values' must have length equal to nrow(coords)."))
  }
  fin <- is.finite(vals)
  if (!any(fin)) {
    stop(.sc_st_stop("'values' must contain at least one finite numeric value."))
  }

  v_rng <- range(vals[fin])
  has_lo <- !is.null(min_val) && length(min_val) >= 1L && is.finite(suppressWarnings(as.numeric(min_val)[1L]))
  has_hi <- !is.null(max_val) && length(max_val) >= 1L && is.finite(suppressWarnings(as.numeric(max_val)[1L]))
  lo <- if (has_lo) as.numeric(min_val)[1L] else v_rng[1L]
  hi <- if (has_hi) as.numeric(max_val)[1L] else v_rng[2L]
  if (lo > hi) {
    stop(.sc_st_stop("'min_val' must be less than or equal to 'max_val'."))
  }

  brushed <- fin & vals >= lo & vals <= hi
  cids <- rownames(coords)
  if (is.null(cids) || length(cids) != nrow(coords) || any(!nzchar(cids))) {
    cids <- paste0("Cell_", seq_len(nrow(coords)))
  }

  df <- data.frame(
    cell_id  = cids,
    x        = as.numeric(coords[[x_col]]),
    y        = as.numeric(coords[[y_col]]),
    value    = vals,
    selected = brushed,
    stringsAsFactors = FALSE
  )

  grp_sum <- NULL
  if (!is.null(groups) && length(groups) == nrow(coords)) {
    g_chr <- as.character(groups)
    g_chr[is.na(g_chr) | !nzchar(g_chr)] <- "NA"
    df$group <- g_chr
    lvls <- sort(unique(g_chr))
    n_sel_tot <- sum(brushed)
    rows <- lapply(lvls, function(lv) {
      in_g <- g_chr == lv
      n_g <- sum(in_g)
      n_s <- sum(in_g & brushed)
      data.frame(
        group           = lv,
        n_total         = as.integer(n_g),
        n_selected      = as.integer(n_s),
        pct_in_group    = round(100 * n_s / max(1L, n_g), 2),
        pct_of_selected = if (n_sel_tot > 0L) round(100 * n_s / n_sel_tot, 2) else 0,
        stringsAsFactors = FALSE
      )
    })
    grp_sum <- do.call(rbind, rows)
    grp_sum <- grp_sum[order(-grp_sum$pct_in_group, -grp_sum$n_selected, grp_sum$group), , drop = FALSE]
    rownames(grp_sum) <- NULL
  }

  n_sel <- as.integer(sum(brushed))
  n_tot <- as.integer(nrow(df))
  list(
    data           = df,
    feature_name   = as.character(feature_name)[1L],
    range          = v_rng,
    threshold      = c(min = lo, max = hi),
    has_brush      = isTRUE(has_lo || has_hi),
    selected_cells = df$cell_id[brushed],
    n_total        = n_tot,
    n_selected     = n_sel,
    pct_selected   = round(100 * n_sel / max(1L, n_tot), 2),
    group_summary  = grp_sum
  )
}

#' Plot continuous feature histogram with brushed threshold window (A-SC-01)
#'
#' Designed for Shiny 1D x-axis `brushOpts(direction = "x")`: bars inside the
#' brushed range `[min, max]` are highlighted while unselected cells stay muted.
#'
#' @param brush_res Output list of [ts_sc_brush_threshold_filter()].
#' @param bins Number of histogram bins (clamped to `5..120`, default `40L`).
#' @param highlight_col Fill color for brushed bars (default `"#0D6EFD"`).
#' @param bg_col Fill color for unbrushed bars (default `"#CBD5E1"`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_sc_brush_histogram <- function(brush_res,
                                       bins = 40L,
                                       highlight_col = "#0D6EFD",
                                       bg_col = "#CBD5E1",
                                       title = NULL) {
  if (!is.list(brush_res) || !is.data.frame(brush_res$data) ||
      !all(c("value", "selected") %in% names(brush_res$data))) {
    stop(.sc_st_stop("'brush_res' must be a valid output of ts_sc_brush_threshold_filter()."))
  }
  df <- brush_res$data
  df <- df[is.finite(df$value), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(.sc_st_stop("No finite values available to render histogram."))
  }
  n_bins <- max(5L, min(120L, as.integer(bins)[1L]))
  df$status <- factor(ifelse(df$selected, "Selected", "Unselected"),
                      levels = c("Unselected", "Selected"))
  lo <- brush_res$threshold[["min"]]
  hi <- brush_res$threshold[["max"]]
  feat <- brush_res$feature_name

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$value, fill = .data$status))
  if (isTRUE(brush_res$has_brush)) {
    p <- p +
      ggplot2::annotate("rect", xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf,
                        fill = highlight_col, alpha = 0.12) +
      ggplot2::geom_vline(xintercept = c(lo, hi), linetype = "dashed",
                          color = highlight_col, linewidth = 0.7)
  }
  p +
    ggplot2::geom_histogram(bins = n_bins, color = "white", linewidth = 0.2, position = "stack") +
    ggplot2::scale_fill_manual(
      values = c("Unselected" = bg_col, "Selected" = highlight_col),
      drop = FALSE
    ) +
    ggplot2::labs(
      title = if (!is.null(title)) title else sprintf("Threshold Brush — %s", feat),
      subtitle = sprintf("Selected: %d / %d cells (%.1f%%) | Window [%.3g, %.3g]",
                         brush_res$n_selected, brush_res$n_total,
                         brush_res$pct_selected, lo, hi),
      x = feat,
      y = "Cells",
      fill = NULL
    ) +
    .sc_st_theme("minimal", 11) +
    ggplot2::theme(legend.position = "none")
}

#' Plot 2D SC embedding linked to histogram threshold brush selection (A-SC-01)
#'
#' Unselected cells render first as a muted grey cloud; brushed cells render on
#' top colored by the continuous brushed feature value (or solid highlight color
#' if constant). Uses deterministic stride capping above `max_points`.
#'
#' @param brush_res Output list of [ts_sc_brush_threshold_filter()].
#' @param reduction_label Display label for embedding axes (default `"UMAP"`).
#' @param highlight_col Solid highlight color when values are constant.
#' @param bg_col Muted color for unselected background cells (default `"#CBD5E1"`).
#' @param point_size Point size (default `1.4`).
#' @param max_points Deterministic display cap (default `50000L`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_sc_brush_embedding <- function(brush_res,
                                       reduction_label = "UMAP",
                                       highlight_col = "#0D6EFD",
                                       bg_col = "#CBD5E1",
                                       point_size = 1.4,
                                       max_points = 50000L,
                                       title = NULL) {
  if (!is.list(brush_res) || !is.data.frame(brush_res$data) ||
      !all(c("x", "y", "value", "selected") %in% names(brush_res$data))) {
    stop(.sc_st_stop("'brush_res' must be a valid output of ts_sc_brush_threshold_filter()."))
  }
  df <- brush_res$data
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(.sc_st_stop("No finite embedding coordinates available."))
  }

  cap_n <- max(100L, as.integer(max_points)[1L])
  subsampled <- FALSE
  if (nrow(df) > cap_n) {
    idx <- unique(round(seq(1, nrow(df), length.out = cap_n)))
    df <- df[idx, , drop = FALSE]
    subsampled <- TRUE
  }

  df_bg <- df[!df$selected, , drop = FALSE]
  df_fg <- df[df$selected, , drop = FALSE]
  feat <- brush_res$feature_name
  red_lbl <- as.character(reduction_label)[1L]

  p <- ggplot2::ggplot()
  if (nrow(df_bg) > 0L) {
    p <- p + ggplot2::geom_point(
      data = df_bg,
      ggplot2::aes(x = .data$x, y = .data$y),
      color = bg_col, size = point_size * 0.85, alpha = 0.30
    )
  }
  if (nrow(df_fg) > 0L) {
    val_spread <- diff(range(df_fg$value[is.finite(df_fg$value)]))
    if (is.finite(val_spread) && val_spread > 0) {
      p <- p +
        ggplot2::geom_point(
          data = df_fg,
          ggplot2::aes(x = .data$x, y = .data$y, color = .data$value),
          size = point_size, alpha = 0.88
        ) +
        ggplot2::scale_color_viridis_c(option = "plasma", name = feat)
    } else {
      p <- p + ggplot2::geom_point(
        data = df_fg,
        ggplot2::aes(x = .data$x, y = .data$y),
        color = highlight_col, size = point_size, alpha = 0.88
      )
    }
  }

  cap_txt <- if (isTRUE(subsampled)) {
    sprintf("Display capped deterministically to %d / %d cells.", nrow(df), brush_res$n_total)
  } else {
    NULL
  }
  sub_txt <- if (brush_res$n_selected == 0L) {
    "0 cells in brushed range"
  } else {
    sprintf("%d / %d cells highlighted (%.1f%%)",
            brush_res$n_selected, brush_res$n_total, brush_res$pct_selected)
  }

  p +
    ggplot2::labs(
      title = if (!is.null(title)) title else sprintf("%s — Brushed %s", red_lbl, feat),
      subtitle = sub_txt,
      caption = cap_txt,
      x = paste0(red_lbl, "_1"),
      y = paste0(red_lbl, "_2")
    ) +
    .sc_st_theme("minimal", 11)
}
