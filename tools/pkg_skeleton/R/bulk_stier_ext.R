# =============================================================================
# tools/pkg_skeleton/R/bulk_stier_ext.R — Bulk/Omics S-Tier Views (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - BE-01 (Omics Playground): Parallel coordinates across ordered conditions
#   - BE-02 (Omics Playground): Feature-space PCA projection of genes/features
#   - BE-03 (Omics Playground): Pure-R non-overlapping enrichment word cloud
#   - BE-04 (Clustergrammer):   Heatmap matrix reorder helper (hclust/var/mean)
#
# Zero Shiny symbols. Zero new package dependencies
# (base R, stats, utils, ggplot2).
# =============================================================================

.bulk_st_stop <- function(msg) {
  errorCondition(msg, class = "bulk_stier_ext_error")
}

.bulk_st_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.bulk_st_ensure_rownames <- function(mat, prefix = "Gene_") {
  if (is.null(rownames(mat))) {
    rownames(mat) <- paste0(prefix, seq_len(nrow(mat)))
  }
  mat
}

.bulk_st_ensure_colnames <- function(mat, prefix = "Sample_") {
  if (is.null(colnames(mat))) {
    colnames(mat) <- paste0(prefix, seq_len(ncol(mat)))
  }
  mat
}

# =============================================================================
# BE-01 — Parallel Coordinates (multi-axis gene trajectories)
# =============================================================================

#' Parallel coordinates plot of gene trajectories across ordered conditions (BE-01)
#'
#' Aggregates expression per gene within each ordered condition, optionally
#' z-scales each gene row across conditions, and draws multi-axis trajectories
#' with optional grouping and highlighted genes.
#'
#' @param expr_mat Numeric matrix (genes x samples).
#' @param conditions Vector of length `ncol(expr_mat)` giving the condition for
#'   each sample. Factor levels define axis order; otherwise order of first
#'   appearance is preserved.
#' @param group_vec Optional vector of group labels (length `nrow(expr_mat)`, or
#'   named by `rownames(expr_mat)`).
#' @param highlight_genes Optional character vector of gene names to emphasize.
#' @param z_scale Logical; if `TRUE` (default), row-wise z-score scale across
#'   aggregated conditions.
#' @return A `ggplot` object.
ts_plot_bulk_parallel_coords <- function(expr_mat,
                                         conditions,
                                         group_vec = NULL,
                                         highlight_genes = NULL,
                                         z_scale = TRUE) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat)) {
    stop(.bulk_st_stop("'expr_mat' must be a numeric matrix."))
  }
  if (nrow(expr_mat) < 1L || ncol(expr_mat) < 2L) {
    stop(.bulk_st_stop("'expr_mat' must have at least 1 row and 2 columns."))
  }
  if (length(conditions) != ncol(expr_mat)) {
    stop(.bulk_st_stop("length(conditions) must equal ncol(expr_mat)."))
  }
  if (any(is.na(conditions))) {
    stop(.bulk_st_stop("'conditions' must not contain NA values."))
  }

  expr_mat <- .bulk_st_ensure_rownames(expr_mat, "Gene_")
  genes <- rownames(expr_mat)

  cond_levels <- if (is.factor(conditions)) {
    levels(droplevels(conditions))
  } else {
    unique(as.character(conditions))
  }
  cond_chr <- as.character(conditions)
  if (length(cond_levels) < 2L) {
    stop(.bulk_st_stop("'conditions' must contain at least 2 distinct levels."))
  }

  # Resolve optional group vector aligned to rows.
  if (!is.null(group_vec)) {
    if (!is.null(names(group_vec)) && all(genes %in% names(group_vec))) {
      grp <- as.character(group_vec[genes])
    } else if (length(group_vec) == nrow(expr_mat)) {
      grp <- as.character(group_vec)
    } else {
      stop(.bulk_st_stop("'group_vec' must match nrow(expr_mat) or be named by rownames(expr_mat)."))
    }
    grp[is.na(grp)] <- "Unassigned"
  } else {
    grp <- rep("All", nrow(expr_mat))
  }

  # Aggregate mean expression per gene x ordered condition.
  agg <- vapply(cond_levels, function(lv) {
    idx <- which(cond_chr == lv)
    rowMeans(expr_mat[, idx, drop = FALSE], na.rm = TRUE)
  }, numeric(nrow(expr_mat)))
  if (!is.matrix(agg)) {
    agg <- matrix(agg, nrow = nrow(expr_mat), ncol = length(cond_levels))
  }
  rownames(agg) <- genes
  colnames(agg) <- cond_levels

  if (isTRUE(z_scale)) {
    agg <- t(apply(agg, 1L, function(v) {
      mu <- mean(v, na.rm = TRUE)
      sdv <- stats::sd(v, na.rm = TRUE)
      if (!is.finite(sdv) || sdv == 0) {
        rep(0, length(v))
      } else {
        (v - mu) / sdv
      }
    }))
    if (!is.matrix(agg)) {
      agg <- matrix(agg, nrow = nrow(expr_mat), ncol = length(cond_levels))
    }
    rownames(agg) <- genes
    colnames(agg) <- cond_levels
  }

  hl_set <- if (!is.null(highlight_genes)) {
    intersect(unique(as.character(highlight_genes)), genes)
  } else {
    character(0)
  }

  n_g <- nrow(agg)
  n_c <- ncol(agg)
  df <- data.frame(
    gene = rep(genes, times = n_c),
    condition = factor(rep(cond_levels, each = n_g), levels = cond_levels),
    x_pos = rep(seq_len(n_c), each = n_g),
    value = as.numeric(agg),
    group = rep(grp, times = n_c),
    highlighted = rep(genes %in% hl_set, times = n_c),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$value), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(.bulk_st_stop("No finite values available for parallel coordinates plot."))
  }

  df_bg <- df[!df$highlighted, , drop = FALSE]
  df_hl <- df[df$highlighted, , drop = FALSE]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["x_pos"]], y = .data[["value"]], group = .data[["gene"]])) +
    ggplot2::geom_vline(xintercept = seq_len(n_c), color = "#CBD5E1", linewidth = 0.5, linetype = "dashed")

  if (!is.null(group_vec)) {
    if (nrow(df_bg) > 0L) {
      bg_alpha <- if (length(hl_set) > 0L) 0.25 else 0.7
      p <- p +
        ggplot2::geom_line(data = df_bg, ggplot2::aes(color = .data[["group"]]), alpha = bg_alpha, linewidth = 0.6) +
        ggplot2::geom_point(data = df_bg, ggplot2::aes(color = .data[["group"]]), alpha = bg_alpha, size = 1.4)
    }
    if (nrow(df_hl) > 0L) {
      p <- p +
        ggplot2::geom_line(data = df_hl, ggplot2::aes(color = .data[["group"]]), alpha = 0.95, linewidth = 1.2) +
        ggplot2::geom_point(data = df_hl, ggplot2::aes(color = .data[["group"]]), alpha = 0.95, size = 2.4)
    }
    p <- p + ggplot2::labs(color = "Group")
  } else {
    if (nrow(df_bg) > 0L) {
      bg_col <- if (length(hl_set) > 0L) "#94A3B8" else "#2563EB"
      bg_alpha <- if (length(hl_set) > 0L) 0.35 else 0.6
      p <- p +
        ggplot2::geom_line(data = df_bg, color = bg_col, alpha = bg_alpha, linewidth = 0.55) +
        ggplot2::geom_point(data = df_bg, color = bg_col, alpha = bg_alpha, size = 1.2)
    }
    if (nrow(df_hl) > 0L) {
      p <- p +
        ggplot2::geom_line(data = df_hl, ggplot2::aes(color = .data[["gene"]]), alpha = 0.98, linewidth = 1.2) +
        ggplot2::geom_point(data = df_hl, ggplot2::aes(color = .data[["gene"]]), alpha = 0.98, size = 2.4) +
        ggplot2::labs(color = "Highlighted")
    }
  }

  if (nrow(df_hl) > 0L) {
    df_lbl <- df_hl[df_hl$x_pos == max(df_hl$x_pos), , drop = FALSE]
    if (nrow(df_lbl) > 0L) {
      p <- p + ggplot2::geom_text(
        data = df_lbl,
        ggplot2::aes(label = .data[["gene"]]),
        hjust = -0.1,
        size = 3.1,
        fontface = "bold",
        color = "#0F172A",
        show.legend = FALSE
      )
    }
  }

  y_label <- if (isTRUE(z_scale)) "Mean Expression (z-score)" else "Mean Expression"
  sub_txt <- sprintf("%d genes across %d ordered conditions%s",
                     n_g, n_c,
                     if (length(hl_set) > 0L) sprintf(" (%d highlighted)", length(hl_set)) else "")

  p +
    ggplot2::scale_x_continuous(
      breaks = seq_len(n_c),
      labels = cond_levels,
      expand = ggplot2::expansion(mult = c(0.05, if (nrow(df_hl) > 0L) 0.18 else 0.06))
    ) +
    ggplot2::labs(
      title = "Parallel Coordinates — Gene Trajectories",
      subtitle = sub_txt,
      x = "Condition",
      y = y_label
    ) +
    .bulk_st_theme("minimal", 11)
}

# =============================================================================
# BE-02 — Feature-Space Projection (PCA of genes across samples)
# =============================================================================

#' Compute feature-space PCA projecting genes by sample behavior (BE-02)
#'
#' Runs `stats::prcomp()` directly on `expr_mat` (genes as observations,
#' samples as variables), safely dropping non-finite rows and zero-variance
#' sample columns when `scale = TRUE`.
#'
#' @param expr_mat Numeric matrix (genes x samples).
#' @param n_pcs Integer number of principal components to return (default `2L`).
#' @param scale Logical; if `TRUE` (default), scale sample columns to unit
#'   variance before PCA.
#' @return A list with `coords`, `var_explained`, `var_pct`, `n_pcs`,
#'   `n_genes`, `n_samples_used`, `scaled`, and `pca`.
ts_bulk_feature_pca <- function(expr_mat, n_pcs = 2L, scale = TRUE) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat)) {
    stop(.bulk_st_stop("'expr_mat' must be a numeric matrix."))
  }
  if (nrow(expr_mat) < 3L || ncol(expr_mat) < 2L) {
    stop(.bulk_st_stop("'expr_mat' must have at least 3 rows and 2 columns."))
  }
  n_pcs <- as.integer(n_pcs)
  if (is.na(n_pcs) || n_pcs < 1L) {
    stop(.bulk_st_stop("'n_pcs' must be a positive integer."))
  }

  expr_mat <- .bulk_st_ensure_rownames(expr_mat, "Gene_")
  expr_mat <- .bulk_st_ensure_colnames(expr_mat, "Sample_")

  keep_rows <- apply(expr_mat, 1L, function(v) all(is.finite(v)))
  mat <- expr_mat[keep_rows, , drop = FALSE]
  if (nrow(mat) < 3L) {
    stop(.bulk_st_stop("Fewer than 3 genes with all finite values remain for feature-space PCA."))
  }

  if (isTRUE(scale)) {
    col_vars <- apply(mat, 2L, stats::var)
    keep_cols <- is.finite(col_vars) & col_vars > 0
    mat <- mat[, keep_cols, drop = FALSE]
    if (ncol(mat) < 2L) {
      stop(.bulk_st_stop("Fewer than 2 non-constant sample columns remain when scale = TRUE."))
    }
  }

  pca <- stats::prcomp(mat, center = TRUE, scale. = isTRUE(scale))
  max_pcs <- ncol(pca$x)
  n_use <- min(n_pcs, max_pcs)
  pc_cols <- paste0("PC", seq_len(n_use))

  coords <- data.frame(
    gene = rownames(mat),
    pca$x[, seq_len(n_use), drop = FALSE],
    stringsAsFactors = FALSE
  )
  names(coords) <- c("gene", pc_cols)

  tot_var <- sum(pca$sdev^2)
  var_exp <- if (tot_var > 0) (pca$sdev^2) / tot_var else rep(0, length(pca$sdev))

  list(
    coords = coords,
    var_explained = stats::setNames(var_exp, paste0("PC", seq_along(var_exp))),
    var_pct = stats::setNames(round(var_exp * 100, 2), paste0("PC", seq_along(var_exp))),
    n_pcs = n_use,
    n_genes = nrow(mat),
    n_samples_used = ncol(mat),
    scaled = isTRUE(scale),
    pca = pca
  )
}

#' Plot feature-space PCA projection of genes/features (BE-02)
#'
#' @param pca_res Output list from `ts_bulk_feature_pca()`.
#' @param highlight_genes Optional character vector of gene names to highlight
#'   and label.
#' @return A `ggplot` object.
ts_plot_bulk_feature_space <- function(pca_res, highlight_genes = NULL) {
  if (!is.list(pca_res) || !is.data.frame(pca_res$coords)) {
    stop(.bulk_st_stop("'pca_res' must be a list returned by ts_bulk_feature_pca()."))
  }
  coords <- pca_res$coords
  if (!all(c("gene", "PC1", "PC2") %in% names(coords))) {
    stop(.bulk_st_stop("'pca_res$coords' must contain columns 'gene', 'PC1', and 'PC2'."))
  }

  hl_set <- if (!is.null(highlight_genes)) {
    intersect(unique(as.character(highlight_genes)), coords$gene)
  } else {
    character(0)
  }

  df <- coords
  df$highlighted <- df$gene %in% hl_set
  df_bg <- df[!df$highlighted, , drop = FALSE]
  df_hl <- df[df$highlighted, , drop = FALSE]

  pct1 <- if (!is.null(pca_res$var_pct) && "PC1" %in% names(pca_res$var_pct)) {
    sprintf("PC1 (%.1f%%)", pca_res$var_pct[["PC1"]])
  } else {
    "PC1"
  }
  pct2 <- if (!is.null(pca_res$var_pct) && "PC2" %in% names(pca_res$var_pct)) {
    sprintf("PC2 (%.1f%%)", pca_res$var_pct[["PC2"]])
  } else {
    "PC2"
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["PC1"]], y = .data[["PC2"]])) +
    ggplot2::geom_hline(yintercept = 0, color = "#E2E8F0", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, color = "#E2E8F0", linetype = "dashed")

  if (nrow(df_bg) > 0L) {
    bg_alpha <- if (length(hl_set) > 0L) 0.45 else 0.7
    p <- p + ggplot2::geom_point(data = df_bg, color = "#64748B", alpha = bg_alpha, size = 1.9)
  }
  if (nrow(df_hl) > 0L) {
    p <- p +
      ggplot2::geom_point(data = df_hl, color = "#E11D48", alpha = 0.95, size = 3.2) +
      ggplot2::geom_text(
        data = df_hl,
        ggplot2::aes(label = .data[["gene"]]),
        vjust = -0.8,
        size = 3.2,
        fontface = "bold",
        color = "#0F172A"
      )
  }

  sub_txt <- sprintf("%d features projected%s",
                     nrow(df),
                     if (length(hl_set) > 0L) sprintf(" (%d highlighted)", length(hl_set)) else "")

  p +
    ggplot2::labs(
      title = "Feature-Space PCA Projection",
      subtitle = sub_txt,
      x = pct1,
      y = pct2
    ) +
    .bulk_st_theme("minimal", 11)
}

# =============================================================================
# BE-03 — Pure-R Non-Overlapping Enrichment Word Cloud
# =============================================================================

.bulk_st_boxes_overlap <- function(cand, placed) {
  if (nrow(placed) == 0L) return(FALSE)
  any(
    cand$xmin < placed$xmax &
      cand$xmax > placed$xmin &
      cand$ymin < placed$ymax &
      cand$ymax > placed$ymin
  )
}

#' Pure-R non-overlapping enrichment word cloud plot (BE-03)
#'
#' Places enrichment terms weighted by score magnitude using a deterministic
#' Archimedean spiral bounding-box layout with zero external word-cloud
#' dependencies (`ggwordcloud` is NOT used).
#'
#' @param terms Character vector of pathway/term labels.
#' @param scores Numeric vector of enrichment scores (e.g., `-log10(padj)` or
#'   `NES`) aligned to `terms`.
#' @param max_terms Maximum number of top terms (by `abs(scores)`) to draw
#'   (default `25L`).
#' @return A `ggplot` object whose `$data` contains placement columns
#'   (`term`, `score`, `x`, `y`, `size`, `xmin`, `xmax`, `ymin`, `ymax`).
ts_plot_enrichment_word_cloud <- function(terms, scores, max_terms = 25L) {
  if (is.null(terms) || is.null(scores) || length(terms) != length(scores)) {
    stop(.bulk_st_stop("'terms' and 'scores' must be vectors of equal length."))
  }
  if (!is.numeric(scores)) {
    stop(.bulk_st_stop("'scores' must be numeric."))
  }
  max_terms <- as.integer(max_terms)
  if (is.na(max_terms) || max_terms < 1L) {
    stop(.bulk_st_stop("'max_terms' must be a positive integer."))
  }

  terms_chr <- trimws(as.character(terms))
  valid <- !is.na(terms_chr) & nzchar(terms_chr) & is.finite(scores)
  terms_chr <- terms_chr[valid]
  scores_num <- as.numeric(scores[valid])

  if (length(terms_chr) == 0L) {
    stop(.bulk_st_stop("No valid (non-empty term, finite score) entries provided."))
  }

  # Keep top max_terms by absolute score magnitude (deterministic tie-break).
  ord <- order(-abs(scores_num), terms_chr)
  keep <- ord[seq_len(min(length(ord), max_terms))]
  terms_chr <- terms_chr[keep]
  scores_num <- scores_num[keep]

  mags <- abs(scores_num)
  mag_min <- min(mags)
  mag_max <- max(mags)
  norm_w <- if (mag_max > mag_min) (mags - mag_min) / (mag_max - mag_min) else rep(0.5, length(mags))
  sizes <- 3.0 + norm_w * 5.0

  # Approximate box dimensions in normalized layout units.
  # Slightly conservative padding ensures crisp readability and zero overlap.
  half_w <- (pmax(nchar(terms_chr), 4L) * sizes * 0.085) + 0.35
  half_h <- (sizes * 0.19) + 0.22

  n <- length(terms_chr)
  placed <- data.frame(
    term = character(0),
    score = numeric(0),
    x = numeric(0),
    y = numeric(0),
    size = numeric(0),
    xmin = numeric(0),
    xmax = numeric(0),
    ymin = numeric(0),
    ymax = numeric(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(n)) {
    hw <- half_w[i]
    hh <- half_h[i]
    found <- FALSE
    cx <- 0
    cy <- 0

    if (i == 1L) {
      found <- TRUE
    } else {
      # Deterministic Archimedean spiral search around origin.
      theta_step <- 0.35
      r_step <- 0.18
      max_steps <- 2400L
      for (k in seq_len(max_steps)) {
        theta <- k * theta_step
        r <- r_step * sqrt(k)
        tx <- r * cos(theta) * 1.35
        ty <- r * sin(theta) * 0.90
        cand <- list(xmin = tx - hw, xmax = tx + hw, ymin = ty - hh, ymax = ty + hh)
        if (!.bulk_st_boxes_overlap(cand, placed)) {
          cx <- tx
          cy <- ty
          found <- TRUE
          break
        }
      }
      # Guaranteed non-overlapping fallback slot below current bounding box.
      if (!found) {
        cx <- 0
        cy <- min(placed$ymin) - hh - 0.5
      }
    }

    placed <- rbind(
      placed,
      data.frame(
        term = terms_chr[i],
        score = scores_num[i],
        x = cx,
        y = cy,
        size = sizes[i],
        xmin = cx - hw,
        xmax = cx + hw,
        ymin = cy - hh,
        ymax = cy + hh,
        stringsAsFactors = FALSE
      )
    )
  }

  x_pad <- max(half_w) * 0.25 + 0.6
  y_pad <- max(half_h) * 0.35 + 0.6

  ggplot2::ggplot(placed, ggplot2::aes(x = .data[["x"]], y = .data[["y"]], label = .data[["term"]])) +
    ggplot2::geom_text(
      ggplot2::aes(size = .data[["size"]], color = .data[["score"]]),
      fontface = "bold",
      show.legend = c(size = FALSE, color = TRUE)
    ) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_color_gradient(low = "#64748B", high = "#1D4ED8", name = "Score") +
    ggplot2::coord_cartesian(
      xlim = c(min(placed$xmin) - x_pad, max(placed$xmax) + x_pad),
      ylim = c(min(placed$ymin) - y_pad, max(placed$ymax) + y_pad),
      expand = FALSE
    ) +
    ggplot2::labs(
      title = "Enrichment Word Cloud",
      subtitle = sprintf("Top %d non-overlapping terms (pure-R spiral layout)", nrow(placed))
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "#475569", margin = ggplot2::margin(b = 8)),
      legend.position = "right"
    )
}

# =============================================================================
# BE-04 — Heatmap Matrix Reorder Helper
# =============================================================================

.bulk_st_impute_for_dist <- function(mat) {
  out <- mat
  if (any(!is.finite(out))) {
    global_mean <- mean(out[is.finite(out)], na.rm = TRUE)
    if (!is.finite(global_mean)) global_mean <- 0
    for (r in seq_len(nrow(out))) {
      bad <- !is.finite(out[r, ])
      if (any(bad)) {
        rm <- mean(out[r, !bad], na.rm = TRUE)
        out[r, bad] <- if (is.finite(rm)) rm else global_mean
      }
    }
  }
  out
}

.bulk_st_resolve_explicit_order <- function(ord, n, dim_names, arg_name) {
  if (is.character(ord)) {
    if (is.null(dim_names)) {
      stop(.bulk_st_stop(sprintf("'%s' is character but matrix has no matching dimnames.", arg_name)))
    }
    if (length(ord) != n || !setequal(ord, dim_names)) {
      stop(.bulk_st_stop(sprintf("'%s' must be a permutation of the matrix dimnames.", arg_name)))
    }
    idx <- match(ord, dim_names)
  } else if (is.numeric(ord)) {
    idx <- as.integer(ord)
    if (length(idx) != n || any(is.na(idx)) || !setequal(idx, seq_len(n))) {
      stop(.bulk_st_stop(sprintf("'%s' must be a permutation of 1:%d.", arg_name, n)))
    }
  } else {
    stop(.bulk_st_stop(sprintf("'%s' must be an integer or character permutation vector.", arg_name)))
  }
  as.integer(idx)
}

#' Reorder rows and columns of a numeric matrix for heatmap display (BE-04)
#'
#' Supports hierarchical clustering (`"hclust"`), variance (`"variance"`),
#' mean (`"mean"`), identity (`"none"`), or explicit integer/name overrides.
#'
#' @param mat Numeric matrix to reorder.
#' @param row_method Row ordering strategy: `"hclust"`, `"variance"`, `"mean"`,
#'   or `"none"`.
#' @param col_method Column ordering strategy: `"none"`, `"hclust"`, or `"mean"`.
#' @param row_order Optional explicit row permutation (integer indices or
#'   matching rownames). Overrides `row_method`.
#' @param col_order Optional explicit column permutation (integer indices or
#'   matching colnames). Overrides `col_method`.
#' @return A list with `mat` (reordered matrix), `row_idx` (integer vector), and
#'   `col_idx` (integer vector).
ts_heatmap_reorder_matrix <- function(mat,
                                      row_method = c("hclust", "variance", "mean", "none"),
                                      col_method = c("none", "hclust", "mean"),
                                      row_order = NULL,
                                      col_order = NULL) {
  if (!is.matrix(mat) || !is.numeric(mat)) {
    stop(.bulk_st_stop("'mat' must be a numeric matrix."))
  }
  if (nrow(mat) < 1L || ncol(mat) < 1L) {
    stop(.bulk_st_stop("'mat' must have at least 1 row and 1 column."))
  }
  row_method <- match.arg(row_method)
  col_method <- match.arg(col_method)

  nr <- nrow(mat)
  nc <- ncol(mat)

  row_idx <- if (!is.null(row_order)) {
    .bulk_st_resolve_explicit_order(row_order, nr, rownames(mat), "row_order")
  } else if (row_method == "none" || nr == 1L) {
    seq_len(nr)
  } else if (row_method == "mean") {
    rm <- rowMeans(mat, na.rm = TRUE)
    rm[!is.finite(rm)] <- -Inf
    as.integer(order(rm, decreasing = TRUE))
  } else if (row_method == "variance") {
    rv <- apply(mat, 1L, stats::var, na.rm = TRUE)
    rv[!is.finite(rv)] <- -Inf
    as.integer(order(rv, decreasing = TRUE))
  } else {
    tmp <- .bulk_st_impute_for_dist(mat)
    d <- stats::dist(tmp)
    as.integer(stats::hclust(d)$order)
  }

  col_idx <- if (!is.null(col_order)) {
    .bulk_st_resolve_explicit_order(col_order, nc, colnames(mat), "col_order")
  } else if (col_method == "none" || nc == 1L) {
    seq_len(nc)
  } else if (col_method == "mean") {
    cm <- colMeans(mat, na.rm = TRUE)
    cm[!is.finite(cm)] <- -Inf
    as.integer(order(cm, decreasing = TRUE))
  } else {
    tmp <- .bulk_st_impute_for_dist(mat)
    d <- stats::dist(t(tmp))
    as.integer(stats::hclust(d)$order)
  }

  list(
    mat = mat[row_idx, col_idx, drop = FALSE],
    row_idx = row_idx,
    col_idx = col_idx
  )
}

# =============================================================================
# A-BE-12 (maftools) — Protein-Domain Mutation Hotspot Lollipop Plot
# =============================================================================

#' Parse amino-acid residue positions from HGVSp / MAF protein-change strings (A-BE-12)
#'
#' Handles standard notations such as `"p.R175H"`, `"p.Arg175His"`, `"p.V600E"`,
#' `"p.K117fs"`, `"p.Q61*"`, `"p.E746_A750del"`, `"R248W"`, and plain integer
#' strings (`"175"`). Returns `NA_integer_` for unparseable or empty entries.
#'
#' @param hgvsp Character or numeric vector of protein change / position values.
#' @return Integer vector of parsed amino-acid positions.
ts_parse_aa_position <- function(hgvsp) {
  if (is.null(hgvsp) || length(hgvsp) == 0L) return(integer(0))
  if (is.numeric(hgvsp) || is.integer(hgvsp)) {
    v <- suppressWarnings(as.integer(round(hgvsp)))
    v[!is.finite(v) | v < 1L] <- NA_integer_
    return(v)
  }
  s <- trimws(as.character(hgvsp))
  out <- rep(NA_integer_, length(s))
  valid <- !is.na(s) & nzchar(s)
  if (!any(valid)) return(out)
  sv <- s[valid]
  m <- regexpr("[0-9]+", sv)
  hit <- m > 0L
  if (any(hit)) {
    nums <- suppressWarnings(as.integer(regmatches(sv, m)))
    nums[is.na(nums) | nums < 1L] <- NA_integer_
    out[which(valid)[hit]] <- nums
  }
  out
}

#' Return a deterministic illustrative TP53 MAF mutation fixture for previewing A-BE-12
#'
#' @return Data frame in standard MAF columns (`Hugo_Symbol`, `HGVSp_Short`,
#'   `Variant_Classification`, `Tumor_Sample_Barcode`).
ts_mutation_lollipop_demo_data <- function() {
  changes <- c(
    rep("p.R175H", 11L), rep("p.R248Q", 9L), rep("p.R273H", 8L),
    rep("p.R248W", 6L), rep("p.G245S", 5L), rep("p.R282W", 5L),
    rep("p.Y220C", 4L), rep("p.R213*", 4L), rep("p.R196*", 3L),
    rep("p.C176F", 3L), rep("p.E285K", 2L), rep("p.P72fs", 2L),
    rep("p.T125splice", 2L), "p.Q104*", "p.L194R", "p.H179R", "p.S241F"
  )
  classes <- ifelse(
    grepl("\\*$", changes), "Nonsense_Mutation",
    ifelse(grepl("fs$", changes), "Frame_Shift_Del",
           ifelse(grepl("splice$", changes), "Splice_Site", "Missense_Mutation"))
  )
  data.frame(
    Hugo_Symbol = rep("TP53", length(changes)),
    HGVSp_Short = changes,
    Variant_Classification = classes,
    Tumor_Sample_Barcode = sprintf("TCGA-DEMO-%03d", seq_along(changes)),
    stringsAsFactors = FALSE
  )
}

.bulk_st_builtin_domains <- function(gene) {
  g <- toupper(trimws(as.character(gene %||% "")[1L]))
  presets <- list(
    TP53 = list(
      length = 393L,
      domains = data.frame(
        domain = c("TAD", "Pro-rich", "DNA-binding (P53)", "Tetramerization"),
        start  = c(1L, 61L, 102L, 325L),
        end    = c(60L, 94L, 292L, 356L),
        color  = c("#38BDF8", "#A78BFA", "#10B981", "#F59E0B"),
        stringsAsFactors = FALSE
      )
    ),
    KRAS = list(
      length = 189L,
      domains = data.frame(
        domain = c("P-loop", "Switch I", "Switch II", "Ras GTPase"),
        start  = c(10L, 30L, 60L, 100L),
        end    = c(17L, 38L, 76L, 166L),
        color  = c("#EF4444", "#F59E0B", "#10B981", "#3B82F6"),
        stringsAsFactors = FALSE
      )
    ),
    BRAF = list(
      length = 766L,
      domains = data.frame(
        domain = c("RBD", "C1_1", "Protein Kinase"),
        start  = c(155L, 234L, 457L),
        end    = c(227L, 280L, 717L),
        color  = c("#38BDF8", "#A78BFA", "#10B981"),
        stringsAsFactors = FALSE
      )
    ),
    EGFR = list(
      length = 1210L,
      domains = data.frame(
        domain = c("Recep_L1", "Furin-like", "Recep_L2", "Tyrosine Kinase"),
        start  = c(57L, 177L, 361L, 712L),
        end    = c(168L, 338L, 481L, 979L),
        color  = c("#38BDF8", "#F59E0B", "#60A5FA", "#10B981"),
        stringsAsFactors = FALSE
      )
    ),
    PIK3CA = list(
      length = 1068L,
      domains = data.frame(
        domain = c("p85-BD", "RBD", "C2", "Helical", "PI3K Kinase"),
        start  = c(16L, 187L, 330L, 517L, 765L),
        end    = c(105L, 289L, 487L, 694L, 1051L),
        color  = c("#38BDF8", "#A78BFA", "#F59E0B", "#EC4899", "#10B981"),
        stringsAsFactors = FALSE
      )
    )
  )
  presets[[g]]
}

#' Aggregate MAF / variant table into protein-domain mutation hotspot data (A-BE-12)
#'
#' @param mut_df Data frame with mutation records (MAF / TSV / CSV).
#' @param gene Optional target gene symbol (defaults to top mutated gene).
#' @param domains_df Optional domain table (`domain`, `start`, `end`, optional `color`).
#' @param protein_length Optional integer protein length in amino acids.
#' @param gene_col,pos_col,change_col,class_col Optional explicit column names.
#' @return A `ts_mutation_lollipop` list with `gene`, `protein_length`,
#'   `hotspots`, `domains`, `n_mutations`, `n_sites`, and `available_genes`.
ts_mutation_lollipop_data <- function(mut_df,
                                      gene = NULL,
                                      domains_df = NULL,
                                      protein_length = NULL,
                                      gene_col = NULL,
                                      pos_col = NULL,
                                      change_col = NULL,
                                      class_col = NULL) {
  if (!is.data.frame(mut_df) || nrow(mut_df) < 1L) {
    stop(.bulk_st_stop("'mut_df' must be a non-empty data.frame of mutations."))
  }
  cn <- colnames(mut_df)
  g_col <- if (!is.null(gene_col) && gene_col %in% cn) gene_col else {
    intersect(c("Hugo_Symbol", "gene", "Gene", "symbol", "SYMBOL"), cn)[1L]
  }
  p_col <- if (!is.null(pos_col) && pos_col %in% cn) pos_col else {
    intersect(c("aa_pos", "Protein_position", "pos", "AA_Position", "position"), cn)[1L]
  }
  ch_col <- if (!is.null(change_col) && change_col %in% cn) change_col else {
    intersect(c("HGVSp_Short", "Protein_Change", "AAChange", "aa_change", "HGVSp"), cn)[1L]
  }
  cl_col <- if (!is.null(class_col) && class_col %in% cn) class_col else {
    intersect(c("Variant_Classification", "consequence", "mutation_type", "class", "Type"), cn)[1L]
  }

  avail_genes <- character(0)
  sub_df <- mut_df
  target_gene <- as.character(gene %||% "")[1L]
  if (!is.na(g_col)) {
    g_vals <- trimws(as.character(mut_df[[g_col]]))
    tab_g <- sort(table(g_vals[!is.na(g_vals) & nzchar(g_vals)]), decreasing = TRUE)
    avail_genes <- names(tab_g)
    if (!nzchar(target_gene)) {
      if (length(avail_genes) < 1L) stop(.bulk_st_stop("No non-empty gene symbols found in 'mut_df'."))
      target_gene <- avail_genes[1L]
    }
    sub_df <- mut_df[toupper(g_vals) == toupper(target_gene), , drop = FALSE]
    if (nrow(sub_df) < 1L) {
      stop(.bulk_st_stop(sprintf("No mutations found for gene '%s'.", target_gene)))
    }
  } else if (!nzchar(target_gene)) {
    target_gene <- "Protein"
  }

  aa_pos <- if (!is.na(p_col)) {
    ts_parse_aa_position(sub_df[[p_col]])
  } else if (!is.na(ch_col)) {
    ts_parse_aa_position(sub_df[[ch_col]])
  } else {
    stop(.bulk_st_stop("Could not find an amino-acid position or HGVSp protein-change column."))
  }

  keep <- !is.na(aa_pos) & aa_pos >= 1L
  if (!any(keep)) {
    stop(.bulk_st_stop(sprintf("No parseable amino-acid mutation positions found for '%s'.", target_gene)))
  }
  aa_pos <- aa_pos[keep]
  aa_chg <- if (!is.na(ch_col)) as.character(sub_df[[ch_col]][keep]) else paste0("aa", aa_pos)
  aa_chg[is.na(aa_chg) | !nzchar(trimws(aa_chg))] <- paste0("aa", aa_pos[is.na(aa_chg) | !nzchar(trimws(aa_chg))])
  v_cls <- if (!is.na(cl_col)) as.character(sub_df[[cl_col]][keep]) else rep("Missense_Mutation", length(aa_pos))
  v_cls[is.na(v_cls) | !nzchar(trimws(v_cls))] <- "Other"

  # Aggregate per amino-acid position (total count, dominant variant class & change label)
  uniq_pos <- sort(unique(aa_pos))
  hs_rows <- lapply(uniq_pos, function(p) {
    idx <- which(aa_pos == p)
    cls_tab <- sort(table(v_cls[idx]), decreasing = TRUE)
    chg_tab <- sort(table(aa_chg[idx]), decreasing = TRUE)
    data.frame(
      aa_pos = as.integer(p),
      count = as.integer(length(idx)),
      variant_class = names(cls_tab)[1L],
      label = names(chg_tab)[1L],
      stringsAsFactors = FALSE
    )
  })
  hotspots <- do.call(rbind, hs_rows)
  hotspots <- hotspots[order(-hotspots$count, hotspots$aa_pos), , drop = FALSE]
  rownames(hotspots) <- NULL

  preset <- .bulk_st_builtin_domains(target_gene)
  dom_use <- NULL
  if (is.data.frame(domains_df) && nrow(domains_df) > 0L &&
      all(c("domain", "start", "end") %in% colnames(domains_df))) {
    dom_use <- data.frame(
      domain = as.character(domains_df$domain),
      start = suppressWarnings(as.integer(domains_df$start)),
      end = suppressWarnings(as.integer(domains_df$end)),
      color = if ("color" %in% colnames(domains_df)) as.character(domains_df$color) else "#10B981",
      stringsAsFactors = FALSE
    )
    dom_use <- dom_use[!is.na(dom_use$start) & !is.na(dom_use$end) & dom_use$end > dom_use$start, , drop = FALSE]
  } else if (!is.null(preset)) {
    dom_use <- preset$domains
  } else {
    dom_use <- data.frame(domain = character(0), start = integer(0), end = integer(0),
                          color = character(0), stringsAsFactors = FALSE)
  }

  pl_in <- suppressWarnings(as.integer(protein_length %||% NA_integer_)[1L])
  max_aa <- max(c(hotspots$aa_pos, dom_use$end, if (!is.null(preset)) preset$length else 0L), na.rm = TRUE)
  prot_len <- if (is.finite(pl_in) && pl_in >= max_aa) pl_in else as.integer(max(max_aa, ceiling(max(hotspots$aa_pos) * 1.08)))

  structure(
    list(
      gene = target_gene,
      protein_length = prot_len,
      hotspots = hotspots,
      domains = dom_use,
      n_mutations = as.integer(length(aa_pos)),
      n_sites = as.integer(nrow(hotspots)),
      available_genes = avail_genes
    ),
    class = c("ts_mutation_lollipop", "list")
  )
}

#' Plot a `maftools`-style protein-domain mutation hotspot lollipop (A-BE-12)
#'
#' @param lolli_obj Object returned by `ts_mutation_lollipop_data()`.
#' @param label_top Integer number of top hotspot sites to label (default `8L`).
#' @param show_domains Logical; draw colored protein domain blocks (default `TRUE`).
#' @param title Optional custom plot title.
#' @param theme_choice Biomentat theme identifier (default `"minimal"`).
#' @param base_size Base font size (default `11`).
#' @param tr Optional translation function.
#' @return A `ggplot` object.
ts_plot_mutation_lollipop <- function(lolli_obj,
                                      label_top = 8L,
                                      show_domains = TRUE,
                                      title = NULL,
                                      theme_choice = "minimal",
                                      base_size = 11,
                                      tr = NULL) {
  if (!inherits(lolli_obj, "ts_mutation_lollipop") || !is.data.frame(lolli_obj$hotspots)) {
    stop(.bulk_st_stop("'lolli_obj' must be created by ts_mutation_lollipop_data()."))
  }
  tr_fn <- if (is.function(tr)) tr else function(x) x
  hs <- lolli_obj$hotspots
  doms <- lolli_obj$domains
  plen <- lolli_obj$protein_length
  max_y <- max(hs$count, 1L)
  bar_h <- max(0.35, max_y * 0.085)

  cls_pal <- c(
    Missense_Mutation = "#009E73",
    Nonsense_Mutation = "#DC2626",
    Frame_Shift_Del   = "#2563EB",
    Frame_Shift_Ins   = "#1D4ED8",
    Splice_Site       = "#F59E0B",
    In_Frame_Del      = "#7C3AED",
    In_Frame_Ins      = "#9333EA",
    Other             = "#64748B"
  )
  extra_cls <- setdiff(unique(hs$variant_class), names(cls_pal))
  if (length(extra_cls) > 0L) {
    cls_pal <- c(cls_pal, stats::setNames(grDevices::hcl.colors(length(extra_cls), "Set 2"), extra_cls))
  }

  p <- ggplot2::ggplot() +
    ggplot2::annotate(
      "rect",
      xmin = 1, xmax = plen, ymin = -bar_h, ymax = 0,
      fill = "#E2E8F0", color = "#94A3B8", linewidth = 0.35
    )

  if (isTRUE(show_domains) && is.data.frame(doms) && nrow(doms) > 0L) {
    doms_plot <- doms
    doms_plot$ymin <- -bar_h * 1.15
    doms_plot$ymax <- bar_h * 0.15
    doms_plot$mid <- (doms_plot$start + doms_plot$end) / 2
    p <- p +
      ggplot2::geom_rect(
        data = doms_plot,
        ggplot2::aes(xmin = .data$start, xmax = .data$end, ymin = .data$ymin, ymax = .data$ymax, fill = .data$color),
        color = "#1E293B", linewidth = 0.3, alpha = 0.88, inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::scale_fill_identity() +
      ggplot2::geom_text(
        data = doms_plot,
        ggplot2::aes(x = .data$mid, y = -bar_h * 0.5, label = .data$domain),
        size = 2.7, fontface = "bold", color = "#0F172A", inherit.aes = FALSE
      )
  }

  p <- p +
    ggplot2::geom_segment(
      data = hs,
      ggplot2::aes(x = .data$aa_pos, xend = .data$aa_pos, y = 0, yend = .data$count),
      color = "#64748B", linewidth = 0.65
    ) +
    ggplot2::geom_point(
      data = hs,
      ggplot2::aes(x = .data$aa_pos, y = .data$count, color = .data$variant_class, size = .data$count),
      alpha = 0.94
    ) +
    ggplot2::scale_color_manual(values = cls_pal, name = "Class") +
    ggplot2::scale_size_continuous(range = c(2.6, 5.8), guide = "none")

  k_lbl <- max(0L, suppressWarnings(as.integer(label_top)[1L]) %||% 8L)
  if (k_lbl > 0L && nrow(hs) > 0L) {
    top_df <- utils::head(hs, min(k_lbl, nrow(hs)))
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = top_df,
        ggplot2::aes(x = .data$aa_pos, y = .data$count, label = .data$label),
        size = 2.9, color = "#0F172A", fontface = "bold",
        nudge_y = max(0.25, max_y * 0.06), max.overlaps = 20, box.padding = 0.3
      )
    } else {
      p <- p + ggplot2::geom_text(
        data = top_df,
        ggplot2::aes(x = .data$aa_pos, y = .data$count, label = .data$label),
        size = 2.9, color = "#0F172A", fontface = "bold", vjust = -0.7, check_overlap = TRUE
      )
    }
  }

  ttl <- title %||% sprintf("%s — Mutation Hotspot Lollipop", lolli_obj$gene)
  sub_txt <- sprintf("%d mutations · %d sites · %d aa", lolli_obj$n_mutations, lolli_obj$n_sites, plen)

  p +
    ggplot2::scale_x_continuous(limits = c(0, plen * 1.02), expand = c(0.01, 0.01)) +
    ggplot2::scale_y_continuous(limits = c(-bar_h * 1.35, max_y * 1.24),
                                breaks = pretty(c(0, max_y))) +
    ggplot2::labs(
      title = ttl,
      subtitle = sub_txt,
      x = tr_fn("Position acide aminé (aa)"),
      y = tr_fn("Nombre de mutations")
    ) +
    .bulk_st_theme(theme_choice, base_size) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(size = max(9, base_size - 2), color = "grey35")
    )
}
