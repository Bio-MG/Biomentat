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
#   - A-SC-02 (CZ CELLxGENE): One-click color-by droplet metadata catalog
#   - A-SC-03 (CZ CELLxGENE): Tidy CSV custom gene-set preloader
#   - A-SC-07 (cellxgene VIP): Multi-UMAP side-by-side grid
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
    ggplot2::theme(
      legend.position = "none",
      plot.margin = ggplot2::margin(6, 10, 12, 8)
    )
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

# =============================================================================
# A-SC-02 — One-click color-by droplet metadata catalog (CZ CELLxGENE)
# =============================================================================

#' Build a ranked metadata catalog for one-click color-by droplet buttons (A-SC-02)
#'
#' Classifies eligible cell metadata columns into `"categorical"` and
#' `"continuous"`, filters out all-NA or overly high-cardinality ID columns,
#' formats compact cardinality/range badges, and marks the active column.
#'
#' @param meta_df Cell metadata `data.frame` (e.g. `obj@meta.data`).
#' @param active_col Currently active color-by column name (optional).
#' @param max_cat_levels Maximum unique levels for a categorical column (default `50L`).
#' @param exclude_cols Optional character vector of column names to omit.
#' @return A `data.frame(column, kind, n_unique, n_missing, summary_label, is_active, droplet_color)`.
ts_sc_metadata_droplet_catalog <- function(meta_df,
                                           active_col = NULL,
                                           max_cat_levels = 50L,
                                           exclude_cols = character(0)) {
  empty <- data.frame(
    column        = character(0),
    kind          = character(0),
    n_unique      = integer(0),
    n_missing     = integer(0),
    summary_label = character(0),
    is_active     = logical(0),
    droplet_color = character(0),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(meta_df) || nrow(meta_df) == 0L || ncol(meta_df) == 0L) {
    return(empty)
  }
  max_cat <- max(2L, as.integer(max_cat_levels)[1L])
  act <- if (!is.null(active_col) && length(active_col) == 1L && !is.na(active_col)) {
    as.character(active_col)
  } else ""
  excl <- as.character(exclude_cols)
  n_rows <- nrow(meta_df)

  rows <- list()
  for (cn in colnames(meta_df)) {
    if (cn %in% excl) next
    v <- meta_df[[cn]]
    if (is.numeric(v)) {
      fin <- is.finite(v)
      n_miss <- sum(!fin)
      if (!any(fin)) next
      v_fin <- v[fin]
      n_uniq <- length(unique(v_fin))
      rng <- range(v_fin)
      lbl <- sprintf("[%.3g, %.3g]", rng[1L], rng[2L])
      is_act <- identical(cn, act)
      rows[[length(rows) + 1L]] <- data.frame(
        column        = cn,
        kind          = "continuous",
        n_unique      = as.integer(n_uniq),
        n_missing     = as.integer(n_miss),
        summary_label = lbl,
        is_active     = is_act,
        droplet_color = if (is_act) "#0D6EFD" else "#6F42C1",
        stringsAsFactors = FALSE
      )
    } else if (is.character(v) || is.factor(v) || is.logical(v)) {
      vc <- as.character(v)
      ok <- !is.na(vc) & nzchar(trimws(vc))
      n_miss <- sum(!ok)
      if (!any(ok)) next
      n_uniq <- length(unique(vc[ok]))
      if (n_uniq > max_cat || (n_rows > 10L && n_uniq == n_rows)) next
      is_act <- identical(cn, act)
      rows[[length(rows) + 1L]] <- data.frame(
        column        = cn,
        kind          = "categorical",
        n_unique      = as.integer(n_uniq),
        n_missing     = as.integer(n_miss),
        summary_label = sprintf("%d lvl", n_uniq),
        is_active     = is_act,
        droplet_color = if (is_act) "#0D6EFD" else "#18BC9C",
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) return(empty)
  out <- do.call(rbind, rows)

  # Prioritize standard SC metadata columns first, then categorical, then continuous
  priority <- vapply(out$column, function(cn) {
    if (identical(cn, "seurat_clusters")) return(1L)
    if (identical(cn, "cell_type_manual") || grepl("^(SingleR_|cell_type|celltype|predicted\\.)", cn)) return(2L)
    if (cn %in% c("condition", "orig.ident", "sample", "sample_id")) return(3L)
    if (cn %in% c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent_mito")) return(4L)
    if (identical(out$kind[match(cn, out$column)], "categorical")) 5L else 6L
  }, integer(1))
  out <- out[order(priority, out$column), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# =============================================================================
# A-SC-03 — Tidy CSV Custom Gene-Set Preloader (CZ CELLxGENE)
# =============================================================================

.sc_st_confine_csv <- function(path, allowed_roots = NULL) {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path)))
    stop(.sc_st_stop("csv_input path must be a single non-empty character string."))
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path))
    stop(.sc_st_stop("csv_input path must not contain '..' traversal segments."))
  p_norm <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || !length(allowed_roots))
      stop(.sc_st_stop("allowed_roots must be a non-empty character vector."))
    rn <- vapply(allowed_roots, function(r) sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE)), character(1))
    cmp <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    if (!any(nzchar(cmp(rn)) & (cmp(p_norm) == cmp(rn) | startsWith(cmp(p_norm), paste0(cmp(rn), "/")))))
      stop(.sc_st_stop("csv_input path escapes allowed_roots confinement."))
  }
  p_norm
}

#' Parse a tidy CSV/TSV custom gene-set table and match against SC genes (A-SC-03)
#'
#' Accepts a confined `.csv`/`.tsv` file path or a `data.frame` in CELLxGENE
#' tidy long format (`gene_set, gene[, description]`), 2-column fallback, or
#' 1-column gene list. Matches gene symbols against `available_genes` (exact
#' match first, case-insensitive fallback returning canonical symbols).
#'
#' @param csv_input File path to a `.csv`/`.tsv` file or a `data.frame`.
#' @param available_genes Optional character vector of genes present in the SC object.
#' @param max_sets Maximum gene sets retained (default `100L`).
#' @param allowed_roots Optional character vector of permitted parent directories
#'   when `csv_input` is a file path.
#' @return Named list with `gene_sets`, `matched_sets`, `descriptions`, `summary`,
#'   `n_sets`, `n_unique_genes`, and `n_matched_unique`.
ts_sc_load_genesets_csv <- function(csv_input,
                                    available_genes = NULL,
                                    max_sets = 100L,
                                    allowed_roots = NULL) {
  if (is.data.frame(csv_input)) {
    df <- csv_input
  } else if (is.character(csv_input)) {
    p_abs <- .sc_st_confine_csv(csv_input, allowed_roots = allowed_roots)
    if (!file.exists(p_abs)) {
      stop(.sc_st_stop(sprintf("Gene-set CSV file not found: %s", p_abs)))
    }
    first_line <- tryCatch(readLines(p_abs, n = 1L, warn = FALSE, encoding = "UTF-8"), error = function(e) "")
    sep_use <- if (length(first_line) && grepl("\t", first_line[1L], fixed = TRUE)) {
      "\t"
    } else if (length(first_line) && grepl(";", first_line[1L], fixed = TRUE) && !grepl(",", first_line[1L], fixed = TRUE)) {
      ";"
    } else {
      ","
    }
    df <- tryCatch(
      utils::read.table(p_abs, sep = sep_use, header = TRUE, stringsAsFactors = FALSE,
                        check.names = FALSE, quote = "\"'", comment.char = "",
                        fill = TRUE, blank.lines.skip = TRUE),
      error = function(e) NULL
    )
    if (!is.data.frame(df)) {
      stop(.sc_st_stop("Failed to parse gene-set CSV/TSV file."))
    }
  } else {
    stop(.sc_st_stop("'csv_input' must be a file path or a data.frame."))
  }

  if (nrow(df) == 0L || ncol(df) == 0L) {
    stop(.sc_st_stop("Gene-set CSV table is empty."))
  }

  nms_low <- tolower(trimws(colnames(df)))
  set_idx <- which(nms_low %in% c("gene_set", "geneset", "set", "set_name", "pathway", "signature", "group", "name"))[1L]
  gene_idx <- which(nms_low %in% c("gene", "gene_symbol", "genes", "symbol", "feature", "feature_id", "marker"))[1L]
  desc_idx <- which(nms_low %in% c("description", "desc", "notes", "comment"))[1L]

  if (ncol(df) == 1L) {
    set_vec <- rep("Custom_Set", nrow(df))
    gene_vec <- as.character(df[[1L]])
    desc_vec <- rep("", nrow(df))
  } else {
    if (is.na(set_idx) && is.na(gene_idx)) {
      set_idx <- 1L
      gene_idx <- 2L
    } else if (is.na(set_idx)) {
      other <- setdiff(seq_len(ncol(df)), gene_idx)
      set_idx <- if (length(other)) other[1L] else NA_integer_
    } else if (is.na(gene_idx)) {
      other <- setdiff(seq_len(ncol(df)), set_idx)
      gene_idx <- if (length(other)) other[1L] else NA_integer_
    }
    if (is.na(gene_idx)) {
      stop(.sc_st_stop("Could not locate a gene column in gene-set CSV."))
    }
    set_vec <- if (!is.na(set_idx)) as.character(df[[set_idx]]) else rep("Custom_Set", nrow(df))
    gene_vec <- as.character(df[[gene_idx]])
    desc_vec <- if (!is.na(desc_idx)) as.character(df[[desc_idx]]) else rep("", nrow(df))
  }

  set_vec <- trimws(set_vec)
  gene_vec <- trimws(gene_vec)
  desc_vec <- trimws(ifelse(is.na(desc_vec), "", desc_vec))
  keep <- !is.na(set_vec) & nzchar(set_vec) & !is.na(gene_vec) & nzchar(gene_vec)
  if (!any(keep)) {
    stop(.sc_st_stop("No valid non-empty (gene_set, gene) entries found in CSV."))
  }
  set_vec <- set_vec[keep]
  gene_vec <- gene_vec[keep]
  desc_vec <- desc_vec[keep]

  cap_s <- max(1L, as.integer(max_sets)[1L])
  uniq_sets <- utils::head(unique(set_vec), cap_s)

  has_avail <- is.character(available_genes) && length(available_genes) > 0L
  avail_upper <- if (has_avail) stats::setNames(available_genes, toupper(available_genes)) else NULL

  gene_sets <- list()
  matched_sets <- list()
  descriptions <- character(length(uniq_sets))
  names(descriptions) <- uniq_sets
  sum_rows <- vector("list", length(uniq_sets))

  for (si in seq_along(uniq_sets)) {
    sn <- uniq_sets[si]
    idx <- which(set_vec == sn)
    gs <- unique(gene_vec[idx])
    gene_sets[[sn]] <- gs
    d_nonempty <- desc_vec[idx][nzchar(desc_vec[idx])]
    descriptions[[sn]] <- if (length(d_nonempty)) d_nonempty[1L] else ""

    if (has_avail) {
      m_gs <- character(0)
      for (g in gs) {
        if (g %in% available_genes) {
          m_gs <- c(m_gs, g)
        } else if (toupper(g) %in% names(avail_upper)) {
          m_gs <- c(m_gs, unname(avail_upper[[toupper(g)]]))
        }
      }
      m_gs <- unique(m_gs)
    } else {
      m_gs <- gs
    }
    matched_sets[[sn]] <- m_gs
    sum_rows[[si]] <- data.frame(
      gene_set    = sn,
      n_total     = as.integer(length(gs)),
      n_matched   = as.integer(length(m_gs)),
      pct_matched = round(100 * length(m_gs) / max(1L, length(gs)), 2),
      description = descriptions[[sn]],
      stringsAsFactors = FALSE
    )
  }

  summary_df <- do.call(rbind, sum_rows)
  rownames(summary_df) <- NULL

  list(
    gene_sets        = gene_sets,
    matched_sets     = matched_sets,
    descriptions     = descriptions,
    summary          = summary_df,
    n_sets           = as.integer(length(gene_sets)),
    n_unique_genes   = as.integer(length(unique(unlist(gene_sets)))),
    n_matched_unique = as.integer(length(unique(unlist(matched_sets))))
  )
}

# =============================================================================
# A-SC-07 — Multi-UMAP Side-by-Side Grid (cellxgene VIP)
# =============================================================================

#' Compose a synchronized Multi-UMAP side-by-side grid across metadata & genes (A-SC-07)
#'
#' Renders 1..12 heterogeneous variables (categorical metadata, continuous
#' metadata, and/or gene expression vectors) over shared 2D embedding
#' coordinates with synchronized axis limits and shared deterministic
#' subsampling when cell counts exceed `max_points`.
#'
#' @param coords Data frame containing 2D coordinates (`x_col`, `y_col`).
#' @param panel_values Named list of 1..12 vectors, each of length `nrow(coords)`.
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param reduction_label Display label for axes (default `"UMAP"`).
#' @param ncol Optional grid column count (`1..4`, auto-derived if `NULL`).
#' @param point_size Point size (default `1.1`).
#' @param alpha Point opacity (default `0.85`).
#' @param max_points Deterministic cell display cap shared across all panels (default `25000L`).
#' @param clip_quantiles Logical; clamp continuous scales to 1st–99th percentiles (default `FALSE`).
#' @param shared_axes Logical; enforce identical x/y limits across every panel (default `TRUE`).
#' @param title Optional overall grid title.
#' @return Named list with `combined` (patchwork/ggplot), `panels` (named list of ggplots),
#'   `n_panels`, `n_cells_plotted`, `n_cells_total`, `subsampled`, `panel_summary`.
ts_plot_sc_multi_umap_grid <- function(coords,
                                       panel_values,
                                       x_col = "x",
                                       y_col = "y",
                                       reduction_label = "UMAP",
                                       ncol = NULL,
                                       point_size = 1.1,
                                       alpha = 0.85,
                                       max_points = 25000L,
                                       clip_quantiles = FALSE,
                                       shared_axes = TRUE,
                                       title = NULL) {
  if (!is.data.frame(coords) || nrow(coords) == 0L || !all(c(x_col, y_col) %in% names(coords))) {
    stop(.sc_st_stop(sprintf("'coords' must be a non-empty data.frame containing '%s' and '%s'.", x_col, y_col)))
  }
  if (!is.list(panel_values) || length(panel_values) == 0L) {
    stop(.sc_st_stop("'panel_values' must be a non-empty named list of vectors matching nrow(coords)."))
  }
  if (length(panel_values) > 12L) {
    panel_values <- panel_values[seq_len(12L)]
  }
  pnms <- names(panel_values)
  if (is.null(pnms) || any(!nzchar(trimws(pnms)))) {
    pnms <- paste0("Panel_", seq_along(panel_values))
    names(panel_values) <- pnms
  }

  n_tot <- nrow(coords)
  for (nm in pnms) {
    if (length(panel_values[[nm]]) != n_tot) {
      stop(.sc_st_stop(sprintf("Panel '%s' length (%d) must equal nrow(coords) (%d).",
                               nm, length(panel_values[[nm]]), n_tot)))
    }
  }

  xv <- as.numeric(coords[[x_col]])
  yv <- as.numeric(coords[[y_col]])
  fin_xy <- which(is.finite(xv) & is.finite(yv))
  if (length(fin_xy) == 0L) {
    stop(.sc_st_stop("No finite 2D coordinates available for Multi-UMAP grid."))
  }

  cap_n <- max(100L, as.integer(max_points)[1L])
  subsampled <- FALSE
  if (length(fin_xy) > cap_n) {
    sel_pos <- unique(round(seq(1, length(fin_xy), length.out = cap_n)))
    keep_idx <- fin_xy[sel_pos]
    subsampled <- TRUE
  } else {
    keep_idx <- fin_xy
  }

  x_sub <- xv[keep_idx]
  y_sub <- yv[keep_idx]
  xlim_use <- range(x_sub)
  ylim_use <- range(y_sub)
  red_lbl <- as.character(reduction_label)[1L]
  base_pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                "#7F3C8D", "#11A579", "#3969AC", "#F2B701", "#E73F74", "#80BA5A")

  panels <- vector("list", length(pnms))
  names(panels) <- pnms
  sum_rows <- vector("list", length(pnms))

  for (pi in seq_along(pnms)) {
    nm <- pnms[pi]
    v_raw <- panel_values[[nm]][keep_idx]
    is_cont <- is.numeric(v_raw) && !is.factor(v_raw)

    if (is_cont) {
      v_num <- suppressWarnings(as.numeric(v_raw))
      v_fin <- v_num[is.finite(v_num)]
      if (isTRUE(clip_quantiles) && length(v_fin) >= 5L) {
        qs <- as.numeric(stats::quantile(v_fin, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE))
        if (all(is.finite(qs)) && qs[2L] > qs[1L]) {
          v_num <- pmin(qs[2L], pmax(qs[1L], v_num))
        }
      }
      ord <- order(v_num, na.last = FALSE)
      df_p <- data.frame(x = x_sub[ord], y = y_sub[ord], val = v_num[ord])
      p <- ggplot2::ggplot(df_p, ggplot2::aes(x = .data$x, y = .data$y, color = .data$val)) +
        ggplot2::geom_point(size = point_size, alpha = alpha) +
        ggplot2::scale_color_viridis_c(option = "plasma", na.value = "#E2E8F0", name = NULL) +
        ggplot2::labs(title = nm, x = paste0(red_lbl, "_1"), y = paste0(red_lbl, "_2")) +
        .sc_st_theme("minimal", 10) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 10.5))
      sum_rows[[pi]] <- data.frame(
        panel = nm, kind = "continuous",
        n_unique = as.integer(length(unique(v_fin))),
        n_missing = as.integer(sum(!is.finite(v_num))),
        stringsAsFactors = FALSE
      )
    } else {
      v_chr <- as.character(v_raw)
      v_chr[is.na(v_chr) | !nzchar(trimws(v_chr))] <- "NA"
      lvls <- sort(unique(v_chr))
      cols <- rep_len(base_pal, length(lvls))
      names(cols) <- lvls
      df_p <- data.frame(x = x_sub, y = y_sub, val = factor(v_chr, levels = lvls))
      p <- ggplot2::ggplot(df_p, ggplot2::aes(x = .data$x, y = .data$y, color = .data$val)) +
        ggplot2::geom_point(size = point_size, alpha = alpha) +
        ggplot2::scale_color_manual(values = cols, name = NULL) +
        ggplot2::labs(title = nm, x = paste0(red_lbl, "_1"), y = paste0(red_lbl, "_2")) +
        .sc_st_theme("minimal", 10) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold", size = 10.5),
          legend.position = if (length(lvls) <= 12L) "bottom" else "none",
          legend.text = ggplot2::element_text(size = 8)
        ) +
        ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 2.4, alpha = 1)))
      sum_rows[[pi]] <- data.frame(
        panel = nm, kind = "categorical",
        n_unique = as.integer(length(lvls)),
        n_missing = as.integer(sum(v_chr == "NA")),
        stringsAsFactors = FALSE
      )
    }

    if (isTRUE(shared_axes)) {
      p <- p + ggplot2::coord_cartesian(xlim = xlim_use, ylim = ylim_use)
    }
    panels[[pi]] <- p
  }

  ncol_use <- if (!is.null(ncol) && is.finite(suppressWarnings(as.integer(ncol)[1L]))) {
    max(1L, min(4L, as.integer(ncol)[1L]))
  } else {
    min(3L, max(1L, ceiling(sqrt(length(panels)))))
  }
  sub_txt <- sprintf(
    "%d panel%s | %d / %d cells%s",
    length(panels), if (length(panels) == 1L) "" else "s",
    length(keep_idx), n_tot,
    if (isTRUE(subsampled)) " (deterministic subsample)" else ""
  )

  combined <- if (length(panels) == 1L) {
    panels[[1L]]
  } else if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(panels, ncol = ncol_use) +
      patchwork::plot_annotation(
        title = if (!is.null(title)) title else sprintf("Multi-%s Grid", red_lbl),
        subtitle = sub_txt
      )
  } else {
    panels[[1L]]
  }

  panel_summary <- do.call(rbind, sum_rows)
  rownames(panel_summary) <- NULL

  list(
    combined        = combined,
    panels          = panels,
    n_panels        = as.integer(length(panels)),
    n_cells_plotted = as.integer(length(keep_idx)),
    n_cells_total   = as.integer(n_tot),
    subsampled      = isTRUE(subsampled),
    panel_summary   = panel_summary
  )
}

# =============================================================================
# A-AI-01 — Circular UMAP with Concentric Metadata Rings (OmicVerse plot1cell)
# =============================================================================

#' Compute polar geometry & concentric metadata rings for circular UMAP (A-AI-01)
#'
#' Clean-room pure-R implementation of `plot1cell` / OmicVerse circular UMAP:
#' centers and scales 2D embedding coordinates inside a central disk, sorts
#' clusters by their circular mean angle, allocates proportional angular
#' sectors, and converts cluster + metadata rings (categorical sub-arcs or
#' numeric cluster-mean intensity bands) into closed polar polygons for
#' `ggplot2::geom_polygon()`.
#'
#' @param coords Data frame with 2D coordinates (`x_col`, `y_col`), 1 row per cell.
#' @param meta_df Cell metadata `data.frame` aligned row-for-row with `coords`.
#' @param cluster_col Column name in `meta_df` defining cluster/cell-type sectors.
#' @param ring_cols Optional character vector (up to 4) of metadata columns for
#'   outer concentric rings (categorical and/or numeric).
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param inner_radius Radius enclosing scaled UMAP points (default `0.62`).
#' @param ring_width Radial thickness of each concentric ring (default `0.10`).
#' @param ring_gap Radial gap between inner disk and rings (default `0.03`).
#' @param max_points Deterministic subsampling cap for `points_df` (default `50000L`).
#' @param sector_pad Angular gap in radians between adjacent cluster sectors (default `0.025`).
#' @param arc_steps Number of vertices along outer/inner arcs per polygon (default `24L`).
#' @return Named list with `points_df`, `sectors_df`, `rings_df`, `labels_df`,
#'   `centroids_df`, `cluster_col`, `ring_cols`, `inner_radius`, `outer_radius`,
#'   `n_cells_total`, `n_cells_plotted`, `subsampled`, and `ring_meta`.
ts_sc_plot1cell_data <- function(coords,
                                 meta_df,
                                 cluster_col,
                                 ring_cols = character(0),
                                 x_col = "x",
                                 y_col = "y",
                                 inner_radius = 0.62,
                                 ring_width = 0.10,
                                 ring_gap = 0.03,
                                 max_points = 50000L,
                                 sector_pad = 0.025,
                                 arc_steps = 24L) {
  if (!is.data.frame(coords) || nrow(coords) == 0L || !all(c(x_col, y_col) %in% names(coords))) {
    stop(errorCondition(
      paste0("'coords' doit être un data.frame non vide contenant '", x_col, "' et '", y_col, "'."),
      class = "sc_plot1cell_error"
    ))
  }
  if (!is.data.frame(meta_df) || nrow(meta_df) != nrow(coords)) {
    stop(errorCondition(
      paste0("'meta_df' doit être un data.frame avec exactement nrow(coords) lignes."),
      class = "sc_plot1cell_error"
    ))
  }
  if (!is.character(cluster_col) || length(cluster_col) != 1L || !nzchar(trimws(cluster_col)) ||
      !(cluster_col %in% names(meta_df))) {
    stop(errorCondition(
      paste0("Colonne cluster_col introuvable dans meta_df : '", paste(cluster_col, collapse = ","), "'."),
      class = "sc_plot1cell_error"
    ))
  }

  ring_cols <- if (is.null(ring_cols)) character(0) else as.character(ring_cols)
  ring_cols <- unique(trimws(ring_cols[!is.na(ring_cols) & nzchar(trimws(ring_cols))]))
  ring_cols <- setdiff(ring_cols, cluster_col)
  if (length(ring_cols) > 4L) ring_cols <- utils::head(ring_cols, 4L)
  missing_rings <- setdiff(ring_cols, names(meta_df))
  if (length(missing_rings) > 0L) {
    stop(errorCondition(
      paste0("Colonne(s) d'anneau introuvable(s) dans meta_df : ", paste(missing_rings, collapse = ", "), "."),
      class = "sc_plot1cell_error"
    ))
  }

  inner_radius <- suppressWarnings(as.numeric(inner_radius)[1L])
  ring_width   <- suppressWarnings(as.numeric(ring_width)[1L])
  ring_gap     <- suppressWarnings(as.numeric(ring_gap)[1L])
  if (!is.finite(inner_radius) || inner_radius <= 0.1 || inner_radius >= 0.95) {
    stop(errorCondition(
      paste0("'inner_radius' doit être fini dans (0.1, 0.95)."),
      class = "sc_plot1cell_error"
    ))
  }
  if (!is.finite(ring_width) || ring_width <= 0.01) {
    stop(errorCondition(
      paste0("'ring_width' doit être fini et > 0.01."),
      class = "sc_plot1cell_error"
    ))
  }
  if (!is.finite(ring_gap) || ring_gap < 0) {
    stop(errorCondition(
      paste0("'ring_gap' doit être fini et >= 0."),
      class = "sc_plot1cell_error"
    ))
  }

  xv <- suppressWarnings(as.numeric(coords[[x_col]]))
  yv <- suppressWarnings(as.numeric(coords[[y_col]]))
  fin_idx <- which(is.finite(xv) & is.finite(yv))
  if (length(fin_idx) < 3L) {
    stop(errorCondition(
      paste0("Au moins 3 cellules avec coordonnées 2D finies sont requises pour plot1cell."),
      class = "sc_plot1cell_error"
    ))
  }

  xv <- xv[fin_idx]
  yv <- yv[fin_idx]
  meta_fin <- meta_df[fin_idx, , drop = FALSE]
  n_tot <- length(xv)

  cl_vec <- as.character(meta_fin[[cluster_col]])
  cl_vec[is.na(cl_vec) | !nzchar(trimws(cl_vec))] <- "NA"

  # Center and scale embedding isotropically inside radius <= inner_radius * 0.90
  dx <- xv - mean(range(xv))
  dy <- yv - mean(range(yv))
  r_max <- max(sqrt(dx^2 + dy^2))
  if (!is.finite(r_max) || r_max <= 0) r_max <- 1
  scale_f <- (inner_radius * 0.90) / r_max
  ux <- dx * scale_f
  uy <- dy * scale_f

  # Sort clusters by circular mean angle so ring sectors match spatial orientation
  uniq_cl <- unique(cl_vec)
  cl_angles <- vapply(uniq_cl, function(cl) {
    idx <- which(cl_vec == cl)
    th <- atan2(uy[idx], ux[idx])
    mx <- mean(cos(th))
    my <- mean(sin(th))
    if (!is.finite(mx) || !is.finite(my) || (mx == 0 && my == 0)) 0 else atan2(my, mx) %% (2 * pi)
  }, numeric(1))
  ord_cl <- uniq_cl[order(cl_angles, uniq_cl)]
  cl_angles_ord <- cl_angles[order(cl_angles, uniq_cl)]
  n_clusters <- length(ord_cl)

  cl_counts <- vapply(ord_cl, function(cl) sum(cl_vec == cl), integer(1))
  pad_eff <- if (n_clusters <= 1L) 0 else {
    min(max(0, as.numeric(sector_pad)[1L]), (pi * 0.8) / n_clusters)
  }
  usable_arc <- 2 * pi - n_clusters * pad_eff
  spans <- usable_arc * (cl_counts / sum(cl_counts))

  # Align first cluster sector midpoint to its dominant embedding angle
  offset <- (cl_angles_ord[1L] - spans[1L] / 2)
  t_starts <- numeric(n_clusters)
  t_ends   <- numeric(n_clusters)
  cur_t <- offset
  for (k in seq_len(n_clusters)) {
    t_starts[k] <- cur_t
    t_ends[k]   <- cur_t + spans[k]
    cur_t       <- t_ends[k] + pad_eff
  }
  t_mids <- 0.5 * (t_starts + t_ends)

  n_steps <- max(6L, as.integer(arc_steps)[1L])
  make_arc_poly <- function(r0, r1, t0, t1, poly_id) {
    th_out <- seq(t0, t1, length.out = n_steps)
    th_in  <- rev(th_out)
    px <- c(r1 * cos(th_out), r0 * cos(th_in), r1 * cos(th_out[1L]))
    py <- c(r1 * sin(th_out), r0 * sin(th_in), r1 * sin(th_out[1L]))
    data.frame(poly_id = rep(poly_id, length(px)), px = px, py = py, stringsAsFactors = FALSE)
  }

  # Inner cluster ring (ring_idx = 0)
  r0_cl <- inner_radius + ring_gap
  r1_cl <- r0_cl + ring_width
  sec_list <- vector("list", n_clusters)
  for (k in seq_len(n_clusters)) {
    pid <- paste0("sector_", k)
    poly <- make_arc_poly(r0_cl, r1_cl, t_starts[k], t_ends[k], pid)
    poly$cluster     <- ord_cl[k]
    poly$n_cells     <- cl_counts[k]
    poly$frac        <- cl_counts[k] / n_tot
    poly$theta_start <- t_starts[k]
    poly$theta_end   <- t_ends[k]
    poly$theta_mid   <- t_mids[k]
    poly$r0          <- r0_cl
    poly$r1          <- r1_cl
    sec_list[[k]] <- poly
  }
  sectors_df <- do.call(rbind, sec_list)
  rownames(sectors_df) <- NULL

  # Additional concentric metadata rings
  rings_list <- list()
  ring_meta_rows <- list()
  for (ri in seq_along(ring_cols)) {
    rc <- ring_cols[ri]
    v <- meta_fin[[rc]]
    r0_k <- r1_cl + ring_gap + (ri - 1L) * (ring_width + ring_gap)
    r1_k <- r0_k + ring_width
    is_num <- is.numeric(v) && !is.factor(v)

    if (is_num) {
      v_num <- suppressWarnings(as.numeric(v))
      cl_means <- vapply(ord_cl, function(cl) {
        vals <- v_num[cl_vec == cl]
        vals <- vals[is.finite(vals)]
        if (length(vals) == 0L) NA_real_ else mean(vals)
      }, numeric(1))
      fin_m <- cl_means[is.finite(cl_means)]
      rng_m <- if (length(fin_m) > 0L) range(fin_m) else c(0, 1)
      span_m <- rng_m[2L] - rng_m[1L]
      for (k in seq_len(n_clusters)) {
        mv <- cl_means[k]
        mnorm <- if (!is.finite(mv)) 0 else if (span_m <= 0) 0.5 else (mv - rng_m[1L]) / span_m
        pid <- paste0("ring", ri, "_cl", k)
        poly <- make_arc_poly(r0_k, r1_k, t_starts[k], t_ends[k], pid)
        poly$ring_idx     <- as.integer(ri)
        poly$ring_name    <- rc
        poly$ring_kind    <- "numeric"
        poly$cluster      <- ord_cl[k]
        poly$level        <- NA_character_
        poly$numeric_val  <- mv
        poly$numeric_norm <- mnorm
        poly$prop         <- 1
        poly$r0           <- r0_k
        poly$r1           <- r1_k
        poly$theta_start  <- t_starts[k]
        poly$theta_end    <- t_ends[k]
        rings_list[[length(rings_list) + 1L]] <- poly
      }
      ring_meta_rows[[ri]] <- data.frame(
        ring_idx = as.integer(ri), ring_name = rc, ring_kind = "numeric",
        n_levels = as.integer(n_clusters), r0 = r0_k, r1 = r1_k, stringsAsFactors = FALSE
      )
    } else {
      v_chr <- as.character(v)
      v_chr[is.na(v_chr) | !nzchar(trimws(v_chr))] <- "NA"
      all_lvls <- if (is.factor(v)) {
        base_l <- levels(v)
        c(base_l[base_l %in% v_chr], setdiff(sort(unique(v_chr)), base_l))
      } else {
        sort(unique(v_chr))
      }
      for (k in seq_len(n_clusters)) {
        sub_v <- v_chr[cl_vec == ord_cl[k]]
        n_cl <- length(sub_v)
        cur_sub_t <- t_starts[k]
        sec_span  <- t_ends[k] - t_starts[k]
        for (li in seq_along(all_lvls)) {
          lv <- all_lvls[li]
          cnt <- sum(sub_v == lv)
          if (cnt == 0L) next
          frac_lv <- cnt / n_cl
          sub_t1 <- cur_sub_t + sec_span * frac_lv
          pid <- paste0("ring", ri, "_cl", k, "_lv", li)
          poly <- make_arc_poly(r0_k, r1_k, cur_sub_t, sub_t1, pid)
          poly$ring_idx     <- as.integer(ri)
          poly$ring_name    <- rc
          poly$ring_kind    <- "categorical"
          poly$cluster      <- ord_cl[k]
          poly$level        <- lv
          poly$numeric_val  <- NA_real_
          poly$numeric_norm <- NA_real_
          poly$prop         <- frac_lv
          poly$r0           <- r0_k
          poly$r1           <- r1_k
          poly$theta_start  <- cur_sub_t
          poly$theta_end    <- sub_t1
          rings_list[[length(rings_list) + 1L]] <- poly
          cur_sub_t <- sub_t1
        }
      }
      ring_meta_rows[[ri]] <- data.frame(
        ring_idx = as.integer(ri), ring_name = rc, ring_kind = "categorical",
        n_levels = as.integer(length(all_lvls)), r0 = r0_k, r1 = r1_k, stringsAsFactors = FALSE
      )
    }
  }

  rings_df <- if (length(rings_list) > 0L) {
    out_r <- do.call(rbind, rings_list)
    rownames(out_r) <- NULL
    out_r
  } else {
    data.frame(
      poly_id = character(0), px = numeric(0), py = numeric(0),
      ring_idx = integer(0), ring_name = character(0), ring_kind = character(0),
      cluster = character(0), level = character(0), numeric_val = numeric(0),
      numeric_norm = numeric(0), prop = numeric(0), r0 = numeric(0), r1 = numeric(0),
      theta_start = numeric(0), theta_end = numeric(0), stringsAsFactors = FALSE
    )
  }

  ring_meta_df <- if (length(ring_meta_rows) > 0L) {
    do.call(rbind, ring_meta_rows)
  } else {
    data.frame(
      ring_idx = integer(0), ring_name = character(0), ring_kind = character(0),
      n_levels = integer(0), r0 = numeric(0), r1 = numeric(0), stringsAsFactors = FALSE
    )
  }

  outer_radius <- if (length(ring_cols) > 0L) {
    r1_cl + length(ring_cols) * (ring_width + ring_gap)
  } else {
    r1_cl
  }

  # Radial labels outside outermost ring
  r_lab <- outer_radius + ring_width * 0.45
  deg <- (t_mids * 180 / pi) %% 360
  labels_df <- data.frame(
    cluster = ord_cl,
    n_cells = cl_counts,
    theta_mid = t_mids,
    lx = r_lab * cos(t_mids),
    ly = r_lab * sin(t_mids),
    angle = ifelse(deg > 90 & deg < 270, deg - 180, deg),
    hjust = ifelse(deg > 90 & deg < 270, 1, 0),
    label = sprintf("%s (%d)", ord_cl, cl_counts),
    stringsAsFactors = FALSE
  )

  centroids_df <- data.frame(
    cluster = ord_cl,
    cx = vapply(ord_cl, function(cl) stats::median(ux[cl_vec == cl]), numeric(1)),
    cy = vapply(ord_cl, function(cl) stats::median(uy[cl_vec == cl]), numeric(1)),
    n_cells = cl_counts,
    stringsAsFactors = FALSE
  )

  # Deterministic subsampling of scatter points above max_points while retaining >= 1 cell per cluster
  cap_n <- max(100L, as.integer(max_points)[1L])
  subsampled <- FALSE
  if (n_tot > cap_n) {
    subsampled <- TRUE
    keep_pt <- integer(0)
    for (k in seq_len(n_clusters)) {
      idx_k <- which(cl_vec == ord_cl[k])
      alloc_k <- max(1L, round(cap_n * (length(idx_k) / n_tot)))
      if (length(idx_k) <= alloc_k) {
        keep_pt <- c(keep_pt, idx_k)
      } else {
        sel <- unique(round(seq(1, length(idx_k), length.out = alloc_k)))
        keep_pt <- c(keep_pt, idx_k[sel])
      }
    }
    keep_pt <- sort(unique(keep_pt))
    if (length(keep_pt) > cap_n) {
      keep_pt <- keep_pt[unique(round(seq(1, length(keep_pt), length.out = cap_n)))]
    }
  } else {
    keep_pt <- seq_len(n_tot)
  }

  cids <- rownames(coords)
  if (is.null(cids) || length(cids) != nrow(coords)) {
    cids <- paste0("Cell_", seq_len(nrow(coords)))
  }
  points_df <- data.frame(
    cell_id = cids[fin_idx[keep_pt]],
    x       = ux[keep_pt],
    y       = uy[keep_pt],
    cluster = factor(cl_vec[keep_pt], levels = ord_cl),
    stringsAsFactors = FALSE
  )
  sectors_df$cluster <- factor(sectors_df$cluster, levels = ord_cl)

  list(
    points_df       = points_df,
    sectors_df      = sectors_df,
    rings_df        = rings_df,
    labels_df       = labels_df,
    centroids_df    = centroids_df,
    cluster_col     = cluster_col,
    ring_cols       = ring_cols,
    inner_radius    = inner_radius,
    outer_radius    = outer_radius,
    n_cells_total   = as.integer(n_tot),
    n_cells_plotted = as.integer(nrow(points_df)),
    subsampled      = isTRUE(subsampled),
    ring_meta       = ring_meta_df
  )
}

#' Render circular UMAP with concentric metadata rings via pure ggplot2 (A-AI-01)
#'
#' Builds a layered `ggplot2` figure from [ts_sc_plot1cell_data()]: central
#' UMAP `geom_point()`, concentric `geom_polygon()` cluster & metadata tracks,
#' optional radial `geom_text()` labels, `coord_fixed()`, and `theme_void()`.
#'
#' @param p1c_data Output list of [ts_sc_plot1cell_data()].
#' @param palette Discrete palette name (default `"default"`).
#' @param manual_colors Optional named/unnamed vector of hex colors when `palette == "manual"`.
#' @param show_labels Logical; draw radial cluster labels outside outermost ring (default `TRUE`).
#' @param point_size Point size for central UMAP (default `1.1`).
#' @param alpha Point opacity (default `0.82`).
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_sc_plot1cell <- function(p1c_data,
                                 palette = "default",
                                 manual_colors = NULL,
                                 show_labels = TRUE,
                                 point_size = 1.1,
                                 alpha = 0.82,
                                 title = NULL) {
  if (!is.list(p1c_data) || !is.data.frame(p1c_data$points_df) ||
      !is.data.frame(p1c_data$sectors_df) || !is.data.frame(p1c_data$labels_df)) {
    stop(errorCondition(
      paste0("'p1c_data' doit être une sortie valide de ts_sc_plot1cell_data()."),
      class = "sc_plot1cell_error"
    ))
  }

  lvls <- levels(p1c_data$sectors_df$cluster)
  if (is.null(lvls)) lvls <- sort(unique(as.character(p1c_data$sectors_df$cluster)))

  cl_cols <- if (exists("sc_discrete_colors", mode = "function")) {
    tryCatch(sc_discrete_colors(lvls, palette = palette %||% "default", manual_colors = manual_colors),
             error = function(e) NULL)
  } else {
    NULL
  }
  if (is.null(cl_cols) || length(cl_cols) == 0L) {
    base_pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                  "#7F3C8D", "#11A579", "#3969AC", "#F2B701", "#E73F74", "#80BA5A")
    cl_cols <- stats::setNames(rep_len(base_pal, length(lvls)), lvls)
  }
  if (is.null(names(cl_cols))) {
    cl_cols <- stats::setNames(rep_len(cl_cols, length(lvls)), lvls)
  }

  th_circ <- seq(0, 2 * pi, length.out = 180L)
  r_in_frame <- p1c_data$inner_radius * 0.96
  r_out_frame <- p1c_data$outer_radius + 0.02
  frame_in <- data.frame(x = r_in_frame * cos(th_circ), y = r_in_frame * sin(th_circ))
  frame_out <- data.frame(x = r_out_frame * cos(th_circ), y = r_out_frame * sin(th_circ))

  p <- ggplot2::ggplot() +
    ggplot2::geom_path(data = frame_in, ggplot2::aes(x = .data$x, y = .data$y),
                       color = "#CBD5E1", linewidth = 0.45, linetype = "dashed") +
    ggplot2::geom_path(data = frame_out, ggplot2::aes(x = .data$x, y = .data$y),
                       color = "#94A3B8", linewidth = 0.40) +
    ggplot2::geom_point(
      data = p1c_data$points_df,
      ggplot2::aes(x = .data$x, y = .data$y, color = .data$cluster),
      size = point_size, alpha = alpha
    ) +
    ggplot2::geom_polygon(
      data = p1c_data$sectors_df,
      ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, fill = .data$cluster),
      color = "#FFFFFF", linewidth = 0.35
    ) +
    ggplot2::scale_color_manual(values = cl_cols, name = p1c_data$cluster_col) +
    ggplot2::scale_fill_manual(values = cl_cols, guide = "none")

  # Overlay concentric metadata rings with per-ring deterministic palettes
  rings_df <- p1c_data$rings_df
  ring_caption_parts <- character(0)
  if (is.data.frame(rings_df) && nrow(rings_df) > 0L) {
    ring_cat_pal <- c("#3B82F6", "#F59E0B", "#10B981", "#EF4444", "#8B5CF6", "#EC4899",
                      "#14B8A6", "#F97316", "#6366F1", "#84CC16", "#06B6D4", "#64748B")
    num_ramp <- grDevices::colorRampPalette(c("#F1F5F9", "#38BDF8", "#1D4ED8", "#0F172A"))(101L)
    ring_ids <- unique(rings_df$ring_idx)
    for (ri in ring_ids) {
      sub_r <- rings_df[rings_df$ring_idx == ri, , drop = FALSE]
      r_name <- sub_r$ring_name[1L]
      r_kind <- sub_r$ring_kind[1L]
      if (identical(r_kind, "numeric")) {
        idx_c <- pmin(101L, pmax(1L, as.integer(round(sub_r$numeric_norm * 100)) + 1L))
        idx_c[!is.finite(idx_c)] <- 1L
        fill_vec <- num_ramp[idx_c]
        ring_caption_parts <- c(ring_caption_parts, sprintf("Ring %d: %s (mean)", ri, r_name))
      } else {
        rlvls <- sort(unique(sub_r$level))
        # Shift starting color per ring so adjacent categorical rings stay visually distinct
        shift_pal <- ring_cat_pal[((seq_along(rlvls) - 1L + (ri - 1L) * 3L) %% length(ring_cat_pal)) + 1L]
        lv_map <- stats::setNames(shift_pal, rlvls)
        fill_vec <- unname(lv_map[sub_r$level])
        ring_caption_parts <- c(ring_caption_parts, sprintf("Ring %d: %s (%d lvl)", ri, r_name, length(rlvls)))
      }
      p <- p + ggplot2::geom_polygon(
        data = sub_r,
        ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
        fill = fill_vec,
        color = "#FFFFFF",
        linewidth = 0.25
      )
    }
  }

  if (isTRUE(show_labels) && nrow(p1c_data$labels_df) > 0L) {
    p <- p + ggplot2::geom_text(
      data = p1c_data$labels_df,
      ggplot2::aes(x = .data$lx, y = .data$ly, label = .data$label,
                   angle = .data$angle, hjust = .data$hjust),
      size = 3.0, fontface = "bold", color = "#1E293B"
    )
  }

  lim <- p1c_data$outer_radius + if (isTRUE(show_labels)) 0.42 else 0.12
  sub_txt <- sprintf(
    "%d / %d cells%s%s",
    p1c_data$n_cells_plotted, p1c_data$n_cells_total,
    if (isTRUE(p1c_data$subsampled)) " (subsampled)" else "",
    if (length(ring_caption_parts) > 0L) paste0(" | ", paste(ring_caption_parts, collapse = " | ")) else ""
  )

  p +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim), clip = "off") +
    ggplot2::labs(
      title = if (!is.null(title)) title else sprintf("Circular UMAP (plot1cell) — %s", p1c_data$cluster_col),
      subtitle = sub_txt
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(size = 8.5, color = "#475569", hjust = 0.5, margin = ggplot2::margin(b = 6)),
      legend.position = "right",
      plot.margin = ggplot2::margin(12, 16, 12, 16)
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1)))
}
