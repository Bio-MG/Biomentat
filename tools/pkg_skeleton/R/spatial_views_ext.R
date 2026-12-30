# =============================================================================
# tools/pkg_skeleton/R/spatial_views_ext.R — Spatial Views Ext (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - AM-SP-06 (Giotto Suite): Spatial Voronoi tessellation view
#   - AM-SP-08 (Giotto Suite): Cell proximity enrichment barplot (obs vs exp)
#   - AM-SP-10 (Giotto Suite): Multi-modal in situ hexbin density plot
#   - AM-SP-13 (spatialLIBD):  Multi-sample spatial cluster/gene grid
#   - AM-SP-14 (spatialLIBD):  Multi-gene composite score (z_score/pca/sparsity)
#   - AM-SP-16 (spatialLIBD):  Schema validation pre-flight (check_spe)
#
# Zero Shiny symbols. Zero new package dependencies (base R, stats, utils, ggplot2).
# =============================================================================

.sp_view_stop <- function(msg) {
  errorCondition(msg, class = "spatial_views_ext_error")
}

.sp_view_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.sp_view_check_coords <- function(coords, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords) || nrow(coords) < 2L) {
    stop(.sp_view_stop("'coords' must be a data.frame with at least 2 rows."))
  }
  if (!all(c(x_col, y_col) %in% names(coords))) {
    stop(.sp_view_stop(sprintf("Columns '%s' and '%s' must exist in 'coords'.", x_col, y_col)))
  }
  if (!is.numeric(coords[[x_col]]) || !is.numeric(coords[[y_col]])) {
    stop(.sp_view_stop(sprintf("Coordinate columns '%s' and '%s' must be numeric.", x_col, y_col)))
  }
  coords
}

# =============================================================================
# AM-SP-06 — Spatial Voronoi tessellation view (Giotto Suite)
# =============================================================================

#' Plot spatial Voronoi tessellation view (AM-SP-06)
#'
#' Uses exact Dirichlet polygons via `deldir` when installed; otherwise falls
#' back to a pure-R nearest-neighbor clipped raster tessellation so zero extra
#' packages are required.
#'
#' @param coords Data frame with spatial coordinates.
#' @param fill_col Column name in `coords` used to color tiles (discrete or continuous).
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param grid_res Resolution for pure-R fallback raster grid (default `90L`).
#' @param show_points Logical; overlay cell/spot centroids (default `TRUE`).
#' @return A `ggplot` object.
ts_plot_spatial_voronoi <- function(coords,
                                    fill_col,
                                    x_col = "x",
                                    y_col = "y",
                                    grid_res = 90L,
                                    show_points = TRUE) {
  coords <- .sp_view_check_coords(coords, x_col, y_col)
  if (!fill_col %in% names(coords)) {
    stop(.sp_view_stop(sprintf("fill_col '%s' not found in coords.", fill_col)))
  }
  ok <- is.finite(coords[[x_col]]) & is.finite(coords[[y_col]]) & !is.na(coords[[fill_col]])
  df <- coords[ok, , drop = FALSE]
  if (nrow(df) < 3L) {
    stop(.sp_view_stop("At least 3 valid spots are required for Voronoi tessellation."))
  }

  xv <- df[[x_col]]
  yv <- df[[y_col]]
  pad_x <- 0.04 * max(diff(range(xv)), 1e-6)
  pad_y <- 0.04 * max(diff(range(yv)), 1e-6)
  rw <- c(min(xv) - pad_x, max(xv) + pad_x, min(yv) - pad_y, max(yv) + pad_y)

  if (requireNamespace("deldir", quietly = TRUE)) {
    dd <- deldir::deldir(xv, yv, rw = rw, suppressMsge = TRUE)
    tiles <- deldir::tile.list(dd)
    poly_list <- lapply(seq_along(tiles), function(i) {
      t_i <- tiles[[i]]
      data.frame(
        id = i,
        px = t_i$x,
        py = t_i$y,
        val = df[[fill_col]][i],
        stringsAsFactors = FALSE
      )
    })
    poly_df <- do.call(rbind, poly_list)
    p <- ggplot2::ggplot(poly_df, ggplot2::aes(x = .data$px, y = .data$py, group = .data$id, fill = .data$val)) +
      ggplot2::geom_polygon(color = "white", linewidth = 0.25, alpha = 0.9)
    engine <- "deldir Voronoi"
  } else {
    grid_res <- max(25L, min(as.integer(grid_res)[1L], 200L))
    gx <- seq(rw[1L], rw[2L], length.out = grid_res)
    gy <- seq(rw[3L], rw[4L], length.out = grid_res)
    grd <- expand.grid(gx = gx, gy = gy)
    nn_idx <- vapply(seq_len(nrow(grd)), function(i) {
      which.min((xv - grd$gx[i])^2 + (yv - grd$gy[i])^2)
    }, integer(1L))
    grd$val <- df[[fill_col]][nn_idx]
    p <- ggplot2::ggplot(grd, ggplot2::aes(x = .data$gx, y = .data$gy, fill = .data$val)) +
      ggplot2::geom_raster(interpolate = FALSE)
    engine <- "nearest-neighbor tessellation"
  }

  if (isTRUE(show_points)) {
    p <- p + ggplot2::geom_point(
      data = df,
      ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]),
      color = "#0F172A", size = 0.9, alpha = 0.65,
      inherit.aes = FALSE
    )
  }

  p +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = sprintf("Spatial Voronoi view (%s)", fill_col),
      subtitle = sprintf("n = %d spots · %s", nrow(df), engine),
      x = x_col,
      y = y_col,
      fill = fill_col
    ) +
    .sp_view_theme()
}

# =============================================================================
# AM-SP-08 — Cell proximity enrichment barplot (obs vs exp) (Giotto Suite)
# =============================================================================

#' Compute spatial cell-type proximity enrichment via k-NN permutation (AM-SP-08)
#'
#' @param coords Data frame with spatial coordinates and cell-type labels.
#' @param label_col Column name containing discrete cell-type/cluster labels.
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param k Integer number of nearest neighbors per spot (default `6L`).
#' @param n_perm Integer number of label permutations (default `100L`).
#' @param seed Integer RNG seed for reproducible permutations (default `42L`).
#' @return Data frame with `pair`, `type_a`, `type_b`, `obs`, `exp`, `enrich_log2`,
#'   `z_score`, `p_value`, `fdr`, and `direction`.
ts_spatial_proximity_enrichment <- function(coords,
                                            label_col,
                                            x_col = "x",
                                            y_col = "y",
                                            k = 6L,
                                            n_perm = 100L,
                                            seed = 42L) {
  coords <- .sp_view_check_coords(coords, x_col, y_col)
  if (!label_col %in% names(coords)) {
    stop(.sp_view_stop(sprintf("label_col '%s' not found in coords.", label_col)))
  }
  ok <- is.finite(coords[[x_col]]) & is.finite(coords[[y_col]]) & !is.na(coords[[label_col]])
  df <- coords[ok, , drop = FALSE]
  n <- nrow(df)
  if (n < 6L) stop(.sp_view_stop("At least 6 valid spots are required for proximity enrichment."))
  k <- max(1L, min(as.integer(k)[1L], n - 1L))
  n_perm <- max(20L, as.integer(n_perm)[1L])

  labels <- as.character(df[[label_col]])
  types <- sort(unique(labels))
  if (length(types) < 2L) {
    stop(.sp_view_stop("At least 2 distinct cell types are required for proximity enrichment."))
  }

  dmat <- as.matrix(stats::dist(df[, c(x_col, y_col)]))
  diag(dmat) <- Inf
  src_idx <- integer(n * k)
  dst_idx <- integer(n * k)
  pos <- 1L
  for (i in seq_len(n)) {
    nbrs <- order(dmat[i, ])[seq_len(k)]
    rng <- pos:(pos + k - 1L)
    src_idx[rng] <- i
    dst_idx[rng] <- nbrs
    pos <- pos + k
  }
  # Keep undirected unique edges (i < j) to avoid double counting.
  a_e <- pmin(src_idx, dst_idx)
  b_e <- pmax(src_idx, dst_idx)
  ekey <- paste0(a_e, "_", b_e)
  keep <- !duplicated(ekey)
  ea <- a_e[keep]
  eb <- b_e[keep]

  pair_keys <- character(0L)
  pa_vec <- character(0L)
  pb_vec <- character(0L)
  for (i in seq_along(types)) {
    for (j in i:length(types)) {
      pa_vec <- c(pa_vec, types[i])
      pb_vec <- c(pb_vec, types[j])
      pair_keys <- c(pair_keys, paste0(types[i], "--", types[j]))
    }
  }
  count_pairs <- function(lbl) {
    la <- lbl[ea]
    lb <- lbl[eb]
    p1 <- ifelse(la <= lb, paste0(la, "--", lb), paste0(lb, "--", la))
    tab <- table(factor(p1, levels = pair_keys))
    as.numeric(tab)
  }

  obs_cnt <- count_pairs(labels)
  perm_mat <- matrix(0, nrow = length(pair_keys), ncol = n_perm)
  set.seed(seed)
  for (p_i in seq_len(n_perm)) {
    perm_mat[, p_i] <- count_pairs(sample(labels))
  }
  exp_mean <- rowMeans(perm_mat)
  exp_sd <- apply(perm_mat, 1L, stats::sd)
  eps <- 1e-6
  enrich_log2 <- log2((obs_cnt + 0.5) / (exp_mean + 0.5))
  z_score <- ifelse(exp_sd > eps, (obs_cnt - exp_mean) / exp_sd, 0)
  p_val <- vapply(seq_along(pair_keys), function(i) {
    (sum(abs(perm_mat[i, ] - exp_mean[i]) >= abs(obs_cnt[i] - exp_mean[i])) + 1) / (n_perm + 1)
  }, numeric(1L))
  fdr <- stats::p.adjust(p_val, method = "BH")

  out <- data.frame(
    pair = pair_keys,
    type_a = pa_vec,
    type_b = pb_vec,
    obs = obs_cnt,
    exp = exp_mean,
    enrich_log2 = enrich_log2,
    z_score = z_score,
    p_value = p_val,
    fdr = fdr,
    direction = ifelse(enrich_log2 >= 0, "Enriched", "Depleted"),
    stringsAsFactors = FALSE
  )
  out[order(abs(out$enrich_log2), decreasing = TRUE), , drop = FALSE]
}

#' Plot cell proximity enrichment diverging barplot (AM-SP-08)
#'
#' @param prox_df Output of `ts_spatial_proximity_enrichment()`.
#' @param top_n Maximum number of pairs to display (default `20L`).
#' @return A `ggplot` object.
ts_plot_spatial_proximity <- function(prox_df, top_n = 20L) {
  if (!is.data.frame(prox_df) || !all(c("pair", "enrich_log2", "direction", "fdr") %in% names(prox_df))) {
    stop(.sp_view_stop("'prox_df' must be the output of ts_spatial_proximity_enrichment()."))
  }
  df <- prox_df[order(abs(prox_df$enrich_log2), decreasing = TRUE), , drop = FALSE]
  df <- utils::head(df, max(1L, as.integer(top_n)[1L]))
  df$pair_f <- factor(df$pair, levels = df$pair[order(df$enrich_log2)])
  df$sig <- ifelse(is.finite(df$fdr) & df$fdr < 0.05, "*", "")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$enrich_log2, y = .data$pair_f, fill = .data$direction)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_vline(xintercept = 0, color = "#334155", linewidth = 0.5) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$sig),
      hjust = ifelse(df$enrich_log2 >= 0, -0.35, 1.35),
      size = 4.2, show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = c("Enriched" = "#DC2626", "Depleted" = "#2563EB")) +
    ggplot2::labs(
      title = "Cell proximity enrichment (obs vs exp)",
      subtitle = "* indicates BH FDR < 0.05",
      x = "log2(Observed / Expected)",
      y = "Cell-type pair",
      fill = NULL
    ) +
    .sp_view_theme()
}

# =============================================================================
# AM-SP-10 — Multi-modal in situ hexbin density plot (Giotto Suite)
# =============================================================================

#' Plot spatial in situ hexbin/2D-bin density (AM-SP-10)
#'
#' Uses `ggplot2::geom_hex()` when `hexbin` is installed; otherwise uses
#' `ggplot2::geom_bin_2d()` cleanly with zero extra dependencies.
#'
#' @param coords Data frame with spatial coordinates.
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param bins Integer number of bins per axis (default `30L`).
#' @param facet_col Optional column name to facet by (e.g., modality/gene).
#' @return A `ggplot` object.
ts_plot_spatial_hexbin <- function(coords,
                                   x_col = "x",
                                   y_col = "y",
                                   bins = 30L,
                                   facet_col = NULL) {
  coords <- .sp_view_check_coords(coords, x_col, y_col)
  ok <- is.finite(coords[[x_col]]) & is.finite(coords[[y_col]])
  df <- coords[ok, , drop = FALSE]
  bins <- max(5L, as.integer(bins)[1L])

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]))
  if (requireNamespace("hexbin", quietly = TRUE)) {
    p <- p + ggplot2::geom_hex(bins = bins)
    mode_lbl <- "hexbin"
  } else {
    p <- p + ggplot2::geom_bin_2d(bins = bins)
    mode_lbl <- "2D bin (install 'hexbin' for hexagons)"
  }
  p <- p +
    ggplot2::scale_fill_viridis_c(option = "C") +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Spatial in situ density",
      subtitle = sprintf("n = %d · %s · bins = %d", nrow(df), mode_lbl, bins),
      x = x_col,
      y = y_col,
      fill = "Count"
    ) +
    .sp_view_theme()
  if (!is.null(facet_col) && facet_col %in% names(df)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_col)))
  }
  p
}

# =============================================================================
# AM-SP-13 — Multi-sample spatial cluster/gene grid (spatialLIBD)
# =============================================================================

#' Plot multi-sample spatial cluster or gene grid (AM-SP-13)
#'
#' @param coords Data frame with spatial coordinates, sample ID, and value column.
#' @param value_col Column name to color spots by (discrete or continuous).
#' @param sample_col Column name identifying tissue sections/samples (default `"sample_id"`).
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param ncol Optional number of facet columns.
#' @param point_size Point size (default `1.6`).
#' @return A `ggplot` object.
ts_plot_spatial_multi_grid <- function(coords,
                                       value_col,
                                       sample_col = "sample_id",
                                       x_col = "x",
                                       y_col = "y",
                                       ncol = NULL,
                                       point_size = 1.6) {
  coords <- .sp_view_check_coords(coords, x_col, y_col)
  if (!all(c(value_col, sample_col) %in% names(coords))) {
    stop(.sp_view_stop(sprintf("Columns '%s' and '%s' must exist in 'coords'.", value_col, sample_col)))
  }
  p <- ggplot2::ggplot(
    coords,
    ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]], color = .data[[value_col]])
  ) +
    ggplot2::geom_point(size = point_size, alpha = 0.88) +
    ggplot2::facet_wrap(stats::as.formula(paste("~", sample_col)), ncol = ncol, scales = "free") +
    ggplot2::labs(
      title = sprintf("Multi-sample spatial grid: %s", value_col),
      x = x_col,
      y = y_col,
      color = value_col
    ) +
    .sp_view_theme()
  if (is.numeric(coords[[value_col]])) {
    p <- p + ggplot2::scale_color_viridis_c(option = "D")
  }
  p
}

# =============================================================================
# AM-SP-14 — Multi-gene composite score (z_score / pca / sparsity / mean)
# =============================================================================

#' Compute multi-gene spatial composite score (AM-SP-14)
#'
#' @param expr_mat Numeric expression matrix (genes x spots).
#' @param genes Character vector of gene identifiers present in `rownames(expr_mat)`.
#' @param method Scoring method: `"z_score"`, `"pca"`, `"sparsity"`, or `"mean"`.
#' @return List with `scores` (named numeric vector), `method`, `genes_used`,
#'   and `genes_missing`.
ts_spatial_composite_score <- function(expr_mat,
                                       genes,
                                       method = c("z_score", "pca", "sparsity", "mean")) {
  method <- match.arg(method)
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || is.null(rownames(expr_mat))) {
    stop(.sp_view_stop("'expr_mat' must be a numeric matrix with rownames."))
  }
  genes <- unique(as.character(genes))
  genes_used <- genes[genes %in% rownames(expr_mat)]
  genes_missing <- setdiff(genes, genes_used)
  if (length(genes_used) == 0L) {
    stop(.sp_view_stop("None of the requested genes were found in rownames(expr_mat)."))
  }
  sub <- expr_mat[genes_used, , drop = FALSE]

  scores <- switch(
    method,
    mean = colMeans(sub, na.rm = TRUE),
    sparsity = colMeans(is.finite(sub) & sub > 0, na.rm = TRUE),
    z_score = {
      zmat <- t(apply(sub, 1L, function(x) {
        sdx <- stats::sd(x, na.rm = TRUE)
        if (!is.finite(sdx) || sdx == 0) rep(0, length(x)) else (x - mean(x, na.rm = TRUE)) / sdx
      }))
      colMeans(zmat, na.rm = TRUE)
    },
    pca = {
      if (nrow(sub) == 1L) {
        as.numeric(scale(as.numeric(sub[1L, ])))
      } else {
        # Drop constant genes before PCA.
        sds <- apply(sub, 1L, stats::sd, na.rm = TRUE)
        keep <- is.finite(sds) & sds > 0
        if (!any(keep)) {
          rep(0, ncol(sub))
        } else {
          pca <- stats::prcomp(t(sub[keep, , drop = FALSE]), center = TRUE, scale. = TRUE)
          sc <- as.numeric(pca$x[, 1L])
          # Align sign with mean gene expression for intuitive direction.
          cm <- colMeans(sub[keep, , drop = FALSE], na.rm = TRUE)
          if (is.finite(stats::cor(sc, cm)) && stats::cor(sc, cm) < 0) sc <- -sc
          sc
        }
      }
    }
  )
  names(scores) <- colnames(expr_mat)

  list(
    scores = scores,
    method = method,
    genes_used = genes_used,
    genes_missing = genes_missing
  )
}

#' Plot spatial multi-gene composite score (AM-SP-14)
#'
#' @param coords Data frame with spatial coordinates (aligned to `expr_mat` columns).
#' @param score_res Output of `ts_spatial_composite_score()`.
#' @param x_col X coordinate column name (default `"x"`).
#' @param y_col Y coordinate column name (default `"y"`).
#' @param point_size Point size (default `2.0`).
#' @return A `ggplot` object.
ts_plot_spatial_composite_score <- function(coords,
                                            score_res,
                                            x_col = "x",
                                            y_col = "y",
                                            point_size = 2.0) {
  coords <- .sp_view_check_coords(coords, x_col, y_col)
  if (!is.list(score_res) || is.null(score_res$scores)) {
    stop(.sp_view_stop("'score_res' must be the output of ts_spatial_composite_score()."))
  }
  if (length(score_res$scores) != nrow(coords)) {
    stop(.sp_view_stop("Length of score_res$scores must match nrow(coords)."))
  }
  df <- coords
  df$composite_score <- as.numeric(score_res$scores)
  ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]], color = .data$composite_score)) +
    ggplot2::geom_point(size = point_size, alpha = 0.9) +
    ggplot2::scale_color_viridis_c(option = "B") +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = sprintf("Composite score (%s, %d genes)", score_res$method, length(score_res$genes_used)),
      x = x_col,
      y = y_col,
      color = score_res$method
    ) +
    .sp_view_theme()
}

# =============================================================================
# AM-SP-16 — Schema validation pre-flight (check_spe) (spatialLIBD)
# =============================================================================

#' Run pre-flight schema validation on spatial inputs (AM-SP-16)
#'
#' Clean-room `spatialLIBD::check_spe()`-style validator returning structured
#' pass/warn/error checks without mutating data.
#'
#' @param coords Data frame of spatial coordinates.
#' @param expr_mat Optional numeric expression matrix (genes x spots).
#' @param col_data Optional data frame of spot metadata.
#' @param x_col Expected X column name (default `"x"`).
#' @param y_col Expected Y column name (default `"y"`).
#' @param sample_col Optional sample column name (default `"sample_id"`).
#' @return List with `valid` (logical), `n_errors`, `n_warnings`, and `checks`
#'   (data.frame with `check`, `status`, `detail`).
ts_spatial_check_spe <- function(coords,
                                 expr_mat = NULL,
                                 col_data = NULL,
                                 x_col = "x",
                                 y_col = "y",
                                 sample_col = "sample_id") {
  checks <- list()
  add_chk <- function(name, status, detail) {
    checks[[length(checks) + 1L]] <<- data.frame(
      check = name, status = status, detail = detail, stringsAsFactors = FALSE
    )
  }

  if (!is.data.frame(coords) || nrow(coords) == 0L) {
    add_chk("coords_type", "ERROR", "coords must be a non-empty data.frame.")
    chk_df <- do.call(rbind, checks)
    return(list(valid = FALSE, n_errors = 1L, n_warnings = 0L, checks = chk_df))
  }
  add_chk("coords_type", "PASS", sprintf("coords data.frame with %d spots.", nrow(coords)))

  if (all(c(x_col, y_col) %in% names(coords)) && is.numeric(coords[[x_col]]) && is.numeric(coords[[y_col]])) {
    n_bad <- sum(!is.finite(coords[[x_col]]) | !is.finite(coords[[y_col]]))
    if (n_bad > 0L) {
      add_chk("coords_finite", "WARN", sprintf("%d spots have non-finite coordinates.", n_bad))
    } else {
      add_chk("coords_finite", "PASS", "All coordinates are finite numeric values.")
    }
    n_dup <- sum(duplicated(paste(coords[[x_col]], coords[[y_col]], sep = "_")))
    if (n_dup > 0L) {
      add_chk("coords_unique", "WARN", sprintf("%d duplicate (x, y) coordinate pairs detected.", n_dup))
    } else {
      add_chk("coords_unique", "PASS", "All (x, y) coordinates are unique.")
    }
  } else {
    add_chk("coords_columns", "ERROR", sprintf("Numeric columns '%s' and '%s' are required.", x_col, y_col))
  }

  if (sample_col %in% names(coords)) {
    n_s <- length(unique(stats::na.omit(coords[[sample_col]])))
    add_chk("sample_column", "PASS", sprintf("Found '%s' with %d sample(s).", sample_col, n_s))
  } else {
    add_chk("sample_column", "WARN", sprintf("No '%s' column found; assuming single sample.", sample_col))
  }

  if (!is.null(expr_mat)) {
    if (!is.matrix(expr_mat) || !is.numeric(expr_mat)) {
      add_chk("expr_matrix", "ERROR", "expr_mat must be a numeric matrix (genes x spots).")
    } else {
      if (ncol(expr_mat) != nrow(coords)) {
        add_chk("expr_alignment", "ERROR", sprintf(
          "ncol(expr_mat)=%d does not match nrow(coords)=%d.", ncol(expr_mat), nrow(coords)
        ))
      } else {
        add_chk("expr_alignment", "PASS", sprintf("expr_mat matches %d spots x %d genes.", ncol(expr_mat), nrow(expr_mat)))
      }
      if (is.null(rownames(expr_mat)) || any(!nzchar(rownames(expr_mat)))) {
        add_chk("expr_rownames", "WARN", "expr_mat is missing gene rownames.")
      } else {
        add_chk("expr_rownames", "PASS", "All gene rownames are present.")
      }
      if (any(expr_mat < 0, na.rm = TRUE)) {
        add_chk("expr_nonneg", "WARN", "expr_mat contains negative values (log-scaled or centered?).")
      } else {
        add_chk("expr_nonneg", "PASS", "expr_mat values are non-negative.")
      }
    }
  }

  if (!is.null(col_data)) {
    if (!is.data.frame(col_data)) {
      add_chk("col_data_type", "ERROR", "col_data must be a data.frame.")
    } else if (nrow(col_data) != nrow(coords)) {
      add_chk("col_data_alignment", "ERROR", sprintf(
        "nrow(col_data)=%d does not match nrow(coords)=%d.", nrow(col_data), nrow(coords)
      ))
    } else {
      add_chk("col_data_alignment", "PASS", sprintf("col_data aligned (%d spots, %d columns).", nrow(col_data), ncol(col_data)))
    }
  }

  chk_df <- do.call(rbind, checks)
  n_err <- sum(chk_df$status == "ERROR")
  n_warn <- sum(chk_df$status == "WARN")
  list(
    valid = n_err == 0L,
    n_errors = n_err,
    n_warnings = n_warn,
    checks = chk_df
  )
}
