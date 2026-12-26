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
