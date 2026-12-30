# =============================================================================
# lit_wave3_diagnostics.R — LIT-Wave-3 Spatial Second-Order & Diagnostic Engines
# =============================================================================
# Zero new CRAN/Bioconductor dependencies (pure base R, stats, ggplot2,
# patchwork, and optional plotly / RANN when already loaded).
#
# Covers:
#   LIT-10 : Linked LISA Moran Quadrant (z vs Wz) + Empirical Semivariogram
#            & 4-sector Anisotropic Correlogram
#   LIT-11 : Spatial Deconvolution GoF (R^2 / RMSE), Normalized Shannon Entropy,
#            Top-2 Margin & Missing-Reference Residual Genes
#   LIT-12 : Multi-Scale Cross-L(r) / Conditional Co-Occurrence + SPATA2-style
#            Interface Gene-Gradient Heatmap (reuses SP-03 signed distances)
#            + Directional L-R Quiver Vector Field
# =============================================================================

# ── Internal safe helpers ────────────────────────────────────────────────────

.litw3_knn_idx <- function(x, y, k = 8L) {
  n <- length(x)
  k_use <- max(1L, min(as.integer(k), n - 1L))
  if (n <= 1L) return(matrix(integer(0), nrow = n, ncol = 0L))
  coords <- cbind(as.numeric(x), as.numeric(y))
  if (requireNamespace("RANN", quietly = TRUE)) {
    nn <- RANN::nn2(coords, coords, k = k_use + 1L)
    idx <- nn$nn.idx[, -1L, drop = FALSE]
    return(idx)
  }
  dmat <- as.matrix(stats::dist(coords))
  diag(dmat) <- Inf
  t(apply(dmat, 1L, function(r) order(r)[seq_len(k_use)]))
}

.litw3_empty_plot <- function(msg = "Insufficient data") {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg, color = "#64748b", size = 4) +
    ggplot2::theme_void()
}

.litw3_extract_spatial_expr <- function(so, gene) {
  if (is.null(so) || is.null(gene) || !nzchar(gene)) return(NULL)
  obj <- so$sketch %||% so$full
  if (is.null(obj)) return(NULL)
  # Seurat or matrix
  if (is.matrix(obj) || inherits(obj, "Matrix")) {
    if (!(gene %in% rownames(obj))) return(NULL)
    return(as.numeric(obj[gene, ]))
  }
  tryCatch({
    if (inherits(obj, "Seurat")) {
      mat <- tryCatch(
        SeuratObject::LayerData(obj, layer = "data"),
        error = function(e) tryCatch(SeuratObject::GetAssayData(obj, slot = "data"), error = function(e2) NULL)
      )
      if (!is.null(mat) && gene %in% rownames(mat)) {
        return(as.numeric(mat[gene, ]))
      }
    }
    NULL
  }, error = function(e) NULL)
}

# ── LIT-10 : LISA Moran Quadrant (z vs Wz) ───────────────────────────────────

#' Compute local Moran's I (LISA) and quadrant classification for a spatial vector.
#'
#' @param x,y Numeric spot coordinates.
#' @param z Numeric feature values (same length as x, y).
#' @param k Integer number of nearest spatial neighbors.
#' @param n_perm Integer permutations for local significance (0 = analytical z).
#' @param alpha Significance threshold for HH/LL/HL/LH vs NS when n_perm > 0.
#' @return List with `data` (data.frame), `global_I`, `k`, `n`, `slope`.
ts_compute_lisa_moran <- function(x, y, z, k = 8L, n_perm = 0L, alpha = 0.05) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  z <- suppressWarnings(as.numeric(z))
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  if (sum(ok) < 5L) return(NULL)
  x <- x[ok]; y <- y[ok]; z <- z[ok]
  n <- length(z)
  sd_z <- stats::sd(z)
  if (!is.finite(sd_z) || sd_z == 0) return(NULL)

  zs <- (z - mean(z)) / sd_z
  idx <- .litw3_knn_idx(x, y, k = k)
  k_use <- ncol(idx)
  if (k_use < 1L) return(NULL)

  wz <- rowMeans(matrix(zs[idx], nrow = n, ncol = k_use))
  lisa_i <- zs * wz
  global_i <- sum(lisa_i) / sum(zs^2)
  fit <- tryCatch(stats::lm(wz ~ zs), error = function(e) NULL)
  slope <- if (!is.null(fit)) unname(stats::coef(fit)[2L]) else global_i
  intercept <- if (!is.null(fit)) unname(stats::coef(fit)[1L]) else 0

  raw_quad <- ifelse(zs >= 0 & wz >= 0, "HH",
              ifelse(zs < 0 & wz < 0, "LL",
              ifelse(zs >= 0 & wz < 0, "HL", "LH")))

  p_val <- rep(NA_real_, n)
  quad <- raw_quad
  n_perm <- as.integer(n_perm %||% 0L)
  if (n_perm > 0L) {
    n_perm <- min(n_perm, 499L)
    set.seed(42L)
    exceed <- integer(n)
    for (b in seq_len(n_perm)) {
      zp <- sample(zs)
      wzp <- rowMeans(matrix(zp[idx], nrow = n, ncol = k_use))
      ip <- zs * wzp
      exceed <- exceed + (abs(ip) >= abs(lisa_i))
    }
    p_val <- (exceed + 1L) / (n_perm + 1L)
    quad <- ifelse(p_val <= alpha, raw_quad, "NS")
  }

  quad_levels <- c("HH", "LL", "HL", "LH", "NS")
  df <- data.frame(
    x = x, y = y, z = z, z_std = zs, wz = wz,
    local_I = lisa_i, p_value = p_val,
    quadrant = factor(quad, levels = quad_levels),
    raw_quad = raw_quad,
    stringsAsFactors = FALSE
  )

  list(
    data = df,
    global_I = global_i,
    slope = slope,
    intercept = intercept,
    k = k_use,
    n = n,
    n_perm = n_perm
  )
}

#' Plot linked LISA Moran scatterplot (z vs Wz) + spatial tissue quadrant map.
ts_plot_lisa_moran_cockpit <- function(lisa_res, feature_name = "feature") {
  if (is.null(lisa_res) || !is.data.frame(lisa_res$data) || nrow(lisa_res$data) == 0L) {
    return(.litw3_empty_plot("Insufficient data for LISA Moran analysis"))
  }
  df <- lisa_res$data
  pal <- c(
    "HH" = "#dc2626",
    "LL" = "#2563eb",
    "HL" = "#f59e0b",
    "LH" = "#06b6d4",
    "NS" = "#cbd5e1"
  )

  p_scat <- ggplot2::ggplot(df, ggplot2::aes(x = z_std, y = wz, color = quadrant)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#94a3b8", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#94a3b8", linewidth = 0.4) +
    ggplot2::geom_point(alpha = 0.72, size = 1.6) +
    ggplot2::geom_abline(slope = lisa_res$slope, intercept = lisa_res$intercept,
                         color = "#0f172a", linewidth = 0.7) +
    ggplot2::scale_color_manual(values = pal, drop = FALSE) +
    ggplot2::labs(
      title = sprintf("Moran Scatterplot — %s", feature_name),
      subtitle = sprintf("Global Moran's I = %.3f (k = %d, n = %d)",
                         lisa_res$global_I, lisa_res$k, lisa_res$n),
      x = "Standardized value (z)",
      y = "Spatial lag (Wz)",
      color = "LISA"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  p_map <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = quadrant)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.85) +
    ggplot2::scale_color_manual(values = pal, drop = FALSE) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = sprintf("LISA Spatial Map — %s", feature_name),
      subtitle = "HH: hot core · LL: cold core · HL/LH: spatial outliers",
      x = "X", y = "Y", color = "LISA"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  patchwork::wrap_plots(p_scat, p_map, ncol = 2L, guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# ── LIT-10 : Empirical Semivariogram & 4-Sector Anisotropy ───────────────────

#' Compute empirical semivariogram, Moran I(h) correlogram & directional facets.
#'
#' @param x,y Numeric spot coordinates.
#' @param z Numeric feature values.
#' @param n_bins Integer number of distance lag bins.
#' @param max_dist Optional maximum distance (defaults to 60% of span diagonal).
#' @param anisotropic Logical; compute 4-sector (0/45/90/135 deg) variograms.
#' @param max_points Integer deterministic subsample cap for fast O(n^2) pairing.
ts_compute_variogram <- function(x, y, z, n_bins = 12L, max_dist = NULL,
                                 anisotropic = TRUE, max_points = 350L) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  z <- suppressWarnings(as.numeric(z))
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  if (sum(ok) < 10L) return(NULL)
  x <- x[ok]; y <- y[ok]; z <- z[ok]
  sd_z <- stats::sd(z)
  if (!is.finite(sd_z) || sd_z == 0) return(NULL)

  n <- length(z)
  if (n > max_points) {
    set.seed(42L)
    keep <- sort(sample.int(n, max_points))
    x <- x[keep]; y <- y[keep]; z <- z[keep]
    n <- max_points
  }

  dx <- outer(x, x, "-")
  dy <- outer(y, y, "-")
  dist_mat <- sqrt(dx^2 + dy^2)
  ut <- upper.tri(dist_mat)
  d_vec <- dist_mat[ut]
  dx_vec <- dx[ut]
  dy_vec <- dy[ut]

  z_std <- (z - mean(z)) / sd_z
  z_diff_sq <- 0.5 * (outer(z, z, "-")[ut])^2
  z_prod <- outer(z_std, z_std, "*")[ut]

  if (is.null(max_dist) || !is.finite(max_dist) || max_dist <= 0) {
    span <- sqrt(diff(range(x))^2 + diff(range(y))^2)
    max_dist <- 0.6 * span
  }
  use <- d_vec > 0 & d_vec <= max_dist
  if (sum(use) < 20L) return(NULL)

  d_use <- d_vec[use]
  g_use <- z_diff_sq[use]
  m_use <- z_prod[use]

  n_bins <- max(4L, min(30L, as.integer(n_bins)))
  breaks <- seq(0, max_dist, length.out = n_bins + 1L)
  mids <- 0.5 * (breaks[-1L] + breaks[-length(breaks)])
  bin <- cut(d_use, breaks = breaks, include.lowest = TRUE, labels = FALSE)

  omni <- do.call(rbind, lapply(seq_len(n_bins), function(b) {
    sel <- which(bin == b)
    if (length(sel) == 0L) return(NULL)
    data.frame(
      dist = mids[b],
      gamma = mean(g_use[sel]),
      moran_h = mean(m_use[sel]),
      n_pairs = length(sel),
      stringsAsFactors = FALSE
    )
  }))
  if (is.null(omni) || nrow(omni) == 0L) return(NULL)

  sill <- stats::var(z)
  nugget <- omni$gamma[1L]
  range_idx <- which(omni$gamma >= 0.9 * sill)[1L]
  est_range <- if (!is.na(range_idx)) omni$dist[range_idx] else max_dist

  dir_df <- NULL
  if (isTRUE(anisotropic)) {
    ang <- (atan2(dy_vec[use], dx_vec[use]) * 180 / pi) %% 180
    sector <- ifelse(ang < 22.5 | ang >= 157.5, "0° (E-W)",
              ifelse(ang >= 22.5 & ang < 67.5, "45° (NE-SW)",
              ifelse(ang >= 67.5 & ang < 112.5, "90° (N-S)", "135° (NW-SE)")))
    sector_levels <- c("0° (E-W)", "45° (NE-SW)", "90° (N-S)", "135° (NW-SE)")
    dir_rows <- list()
    for (sec in sector_levels) {
      for (b in seq_len(n_bins)) {
        sel <- which(sector == sec & bin == b)
        if (length(sel) >= 5L) {
          dir_rows[[length(dir_rows) + 1L]] <- data.frame(
            sector = sec, dist = mids[b],
            gamma = mean(g_use[sel]), n_pairs = length(sel),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    if (length(dir_rows) > 0L) {
      dir_df <- do.call(rbind, dir_rows)
      dir_df$sector <- factor(dir_df$sector, levels = sector_levels)
    }
  }

  list(
    omni = omni,
    directional = dir_df,
    nugget = nugget,
    sill = sill,
    range = est_range,
    n_points = n
  )
}

#' Plot empirical semivariogram, Moran I(h) correlogram, and anisotropy facets.
ts_plot_variogram_suite <- function(vario_res, feature_name = "feature") {
  if (is.null(vario_res) || !is.data.frame(vario_res$omni) || nrow(vario_res$omni) == 0L) {
    return(.litw3_empty_plot("Insufficient data for variogram analysis"))
  }
  omni <- vario_res$omni

  p_var <- ggplot2::ggplot(omni, ggplot2::aes(x = dist, y = gamma)) +
    ggplot2::geom_hline(yintercept = vario_res$sill, linetype = "dashed", color = "#64748b", linewidth = 0.5) +
    ggplot2::geom_line(color = "#0f766e", linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(size = n_pairs), color = "#0f766e", alpha = 0.85) +
    ggplot2::scale_size_continuous(range = c(1.5, 4.5), guide = "none") +
    ggplot2::labs(
      title = sprintf("Empirical Semivariogram — %s", feature_name),
      subtitle = sprintf("Nugget = %.2f · Sill = %.2f · Range ≈ %.1f",
                         vario_res$nugget, vario_res$sill, vario_res$range),
      x = "Distance (h)", y = "Semivariance γ(h)"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  p_cor <- ggplot2::ggplot(omni, ggplot2::aes(x = dist, y = moran_h)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#94a3b8", linewidth = 0.5) +
    ggplot2::geom_line(color = "#1d4ed8", linewidth = 0.9) +
    ggplot2::geom_point(color = "#1d4ed8", size = 2.2) +
    ggplot2::labs(
      title = "Spatial Correlogram — Moran's I(h)",
      subtitle = sprintf("n = %d spots sampled", vario_res$n_points),
      x = "Distance (h)", y = "Moran's I(h)"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  top <- patchwork::wrap_plots(p_var, p_cor, ncol = 2L)
  if (!is.null(vario_res$directional) && nrow(vario_res$directional) > 0L) {
    p_dir <- ggplot2::ggplot(vario_res$directional,
                             ggplot2::aes(x = dist, y = gamma, color = sector)) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_point(size = 1.6) +
      ggplot2::facet_wrap(~ sector, nrow = 1L) +
      ggplot2::labs(
        title = "Directional Anisotropy (4 sectors)",
        x = "Distance (h)", y = "γ(h)", color = "Sector"
      ) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(legend.position = "none")
    return(patchwork::wrap_plots(top, p_dir, ncol = 1L, heights = c(1.15, 0.85)))
  }
  top
}

# ── LIT-11 : Spatial Deconvolution GoF, Entropy & Residual Genes ─────────────

#' Compute deconvolution quality metrics: Shannon entropy, top-2 margin,
#' effective cell types, and (when expr + sig matrices are provided) R^2/RMSE
#' plus residual genes systematically under-predicted in high-RMSE regions.
#'
#' @param props_df data.frame with `id` column and cell-type proportion columns.
#' @param coords_df Optional data.frame with spot coordinates (`id` or rownames + x/y).
#' @param expr_mat Optional genes x spots matrix (for reconstruction GoF).
#' @param sig_mat Optional genes x cell_types signature matrix (for reconstruction GoF).
ts_compute_deconv_qc <- function(props_df, coords_df = NULL, expr_mat = NULL, sig_mat = NULL) {
  if (is.null(props_df) || !is.data.frame(props_df) || nrow(props_df) == 0L) return(NULL)
  cts <- setdiff(colnames(props_df), "id")
  if (length(cts) < 2L) return(NULL)

  ids <- if ("id" %in% colnames(props_df)) as.character(props_df$id) else as.character(seq_len(nrow(props_df)))
  w <- as.matrix(props_df[, cts, drop = FALSE])
  w[!is.finite(w) | w < 0] <- 0
  rs <- rowSums(w)
  rs[rs == 0] <- 1
  w <- w / rs

  k <- ncol(w)
  eps <- 1e-12
  entropy <- -rowSums(w * log(pmax(w, eps)))
  norm_entropy <- entropy / log(k)
  eff_k <- exp(entropy)
  max_prop <- apply(w, 1L, max)
  sorted_w <- t(apply(w, 1L, sort, decreasing = TRUE))
  margin_top2 <- if (k >= 2L) sorted_w[, 1L] - sorted_w[, 2L] else sorted_w[, 1L]
  dominant <- cts[max.col(w, ties.method = "first")]

  spot_df <- data.frame(
    id = ids,
    norm_entropy = norm_entropy,
    eff_k = eff_k,
    max_prop = max_prop,
    margin_top2 = margin_top2,
    dominant = dominant,
    rmse = NA_real_,
    r2 = NA_real_,
    stringsAsFactors = FALSE
  )

  # Optional spatial coordinates merge
  if (!is.null(coords_df) && is.data.frame(coords_df) && nrow(coords_df) > 0L) {
    c_ids <- if ("id" %in% colnames(coords_df)) as.character(coords_df$id) else rownames(coords_df)
    x_col <- intersect(c("x", "imagecol", "coord_x", "imagerow_x"), colnames(coords_df))[1L]
    y_col <- intersect(c("y", "imagerow", "coord_y", "imagerow_y"), colnames(coords_df))[1L]
    if (!is.na(x_col) && !is.na(y_col) && !is.null(c_ids)) {
      m <- match(spot_df$id, c_ids)
      spot_df$x <- as.numeric(coords_df[[x_col]])[m]
      spot_df$y <- as.numeric(coords_df[[y_col]])[m]
    }
  }

  # Optional reconstruction GoF (R^2, RMSE, missing-reference residual genes)
  residual_genes <- NULL
  has_gof <- FALSE
  if (!is.null(expr_mat) && !is.null(sig_mat)) {
    common_g <- intersect(rownames(expr_mat), rownames(sig_mat))
    common_s <- intersect(ids, colnames(expr_mat))
    common_ct <- intersect(cts, colnames(sig_mat))
    if (length(common_g) >= 5L && length(common_s) >= 5L && length(common_ct) >= 2L) {
      y_obs <- as.matrix(expr_mat[common_g, common_s, drop = FALSE])
      s_sub <- as.matrix(sig_mat[common_g, common_ct, drop = FALSE])
      w_sub <- w[match(common_s, ids), common_ct, drop = FALSE]
      y_hat <- s_sub %*% t(w_sub)
      resid <- y_obs - y_hat

      rmse <- sqrt(colMeans(resid^2, na.rm = TRUE))
      y_var <- apply(y_obs, 2L, stats::var, na.rm = TRUE)
      ss_res <- colSums(resid^2, na.rm = TRUE)
      ss_tot <- pmax(y_var * (nrow(y_obs) - 1L), 1e-12)
      r2 <- pmax(pmin(1 - ss_res / ss_tot, 1), -1)

      pos <- match(common_s, spot_df$id)
      spot_df$rmse[pos] <- rmse
      spot_df$r2[pos] <- r2
      has_gof <- TRUE

      # Genes systematically under-predicted in top 15% RMSE spots
      thr <- stats::quantile(rmse, 0.85, na.rm = TRUE)
      hi <- which(rmse >= thr)
      if (length(hi) >= 2L) {
        mean_res <- rowMeans(resid[, hi, drop = FALSE], na.rm = TRUE)
        ord <- order(mean_res, decreasing = TRUE)
        top_n <- min(15L, length(ord))
        residual_genes <- data.frame(
          gene = common_g[ord[seq_len(top_n)]],
          mean_residual = as.numeric(mean_res[ord[seq_len(top_n)]]),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  list(
    spots = spot_df,
    residual_genes = residual_genes,
    has_gof = has_gof,
    has_coords = ("x" %in% colnames(spot_df)) && any(is.finite(spot_df$x)) && any(is.finite(spot_df$y)),
    n_celltypes = k
  )
}

#' Plot 3-panel synchronized deconvolution QC dashboard.
ts_plot_deconv_qc <- function(qc_res) {
  if (is.null(qc_res) || !is.data.frame(qc_res$spots) || nrow(qc_res$spots) == 0L) {
    return(.litw3_empty_plot("Run deconvolution first to inspect quality & uncertainty"))
  }
  df <- qc_res$spots

  # Panel 1: RMSE / R^2 map (or effective K if no signature matrix cached)
  if (isTRUE(qc_res$has_gof) && isTRUE(qc_res$has_coords)) {
    df_c <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
    p1 <- ggplot2::ggplot(df_c, ggplot2::aes(x = x, y = y, color = rmse)) +
      ggplot2::geom_point(size = 1.8, alpha = 0.88) +
      ggplot2::scale_color_viridis_c(option = "inferno") +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = "Reconstruction RMSE",
        subtitle = sprintf("Median R² = %.2f", stats::median(df$r2, na.rm = TRUE)),
        x = "X", y = "Y", color = "RMSE"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  } else if (isTRUE(qc_res$has_coords)) {
    df_c <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
    p1 <- ggplot2::ggplot(df_c, ggplot2::aes(x = x, y = y, color = eff_k)) +
      ggplot2::geom_point(size = 1.8, alpha = 0.88) +
      ggplot2::scale_color_viridis_c(option = "mako") +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = "Effective Cell Types (exp H)",
        subtitle = sprintf("K = %d reference types", qc_res$n_celltypes),
        x = "X", y = "Y", color = "eff. K"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  } else {
    p1 <- ggplot2::ggplot(df, ggplot2::aes(x = eff_k)) +
      ggplot2::geom_histogram(bins = 25L, fill = "#0284c7", color = "white", alpha = 0.85) +
      ggplot2::labs(
        title = "Effective Cell Types (exp H)",
        subtitle = sprintf("Median = %.2f / %d", stats::median(df$eff_k, na.rm = TRUE), qc_res$n_celltypes),
        x = "Effective K", y = "Spots"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  }

  # Panel 2: Normalized Shannon Entropy
  if (isTRUE(qc_res$has_coords)) {
    df_c <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
    p2 <- ggplot2::ggplot(df_c, ggplot2::aes(x = x, y = y, color = norm_entropy)) +
      ggplot2::geom_point(size = 1.8, alpha = 0.88) +
      ggplot2::scale_color_viridis_c(option = "viridis", limits = c(0, 1)) +
      ggplot2::coord_fixed() +
      ggplot2::labs(
        title = "Normalized Shannon Entropy",
        subtitle = sprintf("0 = pure · 1 = uniform (med = %.2f)", stats::median(df$norm_entropy, na.rm = TRUE)),
        x = "X", y = "Y", color = "H / log K"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  } else {
    p2 <- ggplot2::ggplot(df, ggplot2::aes(x = norm_entropy)) +
      ggplot2::geom_histogram(bins = 25L, fill = "#7c3aed", color = "white", alpha = 0.85) +
      ggplot2::labs(
        title = "Normalized Shannon Entropy",
        subtitle = sprintf("Median = %.2f (0=pure, 1=ambiguous)", stats::median(df$norm_entropy, na.rm = TRUE)),
        x = "H / log K", y = "Spots"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  }

  # Panel 3: Residual genes (when available) or Top-2 Margin distribution
  if (!is.null(qc_res$residual_genes) && nrow(qc_res$residual_genes) > 0L) {
    rg <- qc_res$residual_genes
    rg$gene <- factor(rg$gene, levels = rev(rg$gene))
    p3 <- ggplot2::ggplot(rg, ggplot2::aes(x = gene, y = mean_residual)) +
      ggplot2::geom_col(fill = "#dc2626", alpha = 0.85, width = 0.72) +
      ggplot2::coord_flip() +
      ggplot2::labs(
        title = "Under-predicted Genes (Top 15% RMSE)",
        subtitle = "Potential missing reference cell type markers",
        x = NULL, y = "Mean residual (obs − pred)"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  } else {
    p3 <- ggplot2::ggplot(df, ggplot2::aes(x = margin_top2)) +
      ggplot2::geom_histogram(bins = 25L, fill = "#059669", color = "white", alpha = 0.85) +
      ggplot2::geom_vline(xintercept = stats::median(df$margin_top2, na.rm = TRUE),
                          linetype = "dashed", color = "#0f172a") +
      ggplot2::labs(
        title = "Top-2 Assignment Margin",
        subtitle = sprintf("p₁ − p₂ · Median = %.2f (low = ambiguous)",
                           stats::median(df$margin_top2, na.rm = TRUE)),
        x = "Margin (p₁ − p₂)", y = "Spots"
      ) +
      ggplot2::theme_minimal(base_size = 10)
  }

  patchwork::wrap_plots(p1, p2, p3, ncol = 3L)
}

# ── LIT-12a : Multi-Scale Cross-L(r) & Conditional Co-Occurrence ─────────────

#' Compute multi-scale Cross-L(r) - r and log2 conditional co-occurrence with
#' a 95% CSR random-labeling permutation envelope.
ts_compute_cross_l <- function(x, y, labels, type_a, type_b,
                               n_radii = 15L, r_max = NULL, n_perm = 29L,
                               max_points = 600L) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  labels <- as.character(labels)
  ok <- is.finite(x) & is.finite(y) & !is.na(labels) & nzchar(labels)
  x <- x[ok]; y <- y[ok]; labels <- labels[ok]
  if (length(x) < 10L) return(NULL)
  if (!(type_a %in% labels) || !(type_b %in% labels)) return(NULL)

  n <- length(x)
  if (n > max_points) {
    set.seed(42L)
    keep <- sort(sample.int(n, max_points))
    x <- x[keep]; y <- y[keep]; labels <- labels[keep]
    n <- max_points
  }

  area <- max(diff(range(x)) * diff(range(y)), 1e-6)
  if (is.null(r_max) || !is.finite(r_max) || r_max <= 0) {
    r_max <- 0.35 * sqrt(area)
  }
  n_radii <- max(5L, min(30L, as.integer(n_radii)))
  radii <- seq(r_max / n_radii, r_max, length.out = n_radii)

  dmat <- as.matrix(stats::dist(cbind(x, y)))
  diag(dmat) <- Inf

  calc_curves <- function(lbl_vec) {
    ia <- which(lbl_vec == type_a)
    ib <- which(lbl_vec == type_b)
    na <- length(ia); nb <- length(ib)
    if (na < 2L || nb < 2L) return(list(L_r = rep(NA_real_, n_radii), cooc = rep(NA_real_, n_radii)))
    sub_d <- dmat[ia, ib, drop = FALSE]
    p_b <- nb / n
    l_vals <- numeric(n_radii)
    c_vals <- numeric(n_radii)
    for (ri in seq_along(radii)) {
      r <- radii[ri]
      cnt <- sum(sub_d <= r)
      k_hat <- (area / (na * nb)) * cnt
      l_vals[ri] <- sqrt(k_hat / pi) - r
      # Conditional probability P(B present within r of A)
      p_cond <- mean(rowSums(sub_d <= r) > 0L)
      c_vals[ri] <- log2((p_cond + 1e-4) / (p_b + 1e-4))
    }
    list(L_r = l_vals, cooc = c_vals)
  }

  obs <- calc_curves(labels)
  n_perm <- max(0L, min(as.integer(n_perm %||% 0L), 99L))
  l_lo <- rep(NA_real_, n_radii)
  l_hi <- rep(NA_real_, n_radii)
  if (n_perm >= 5L) {
    set.seed(42L)
    mat_p <- matrix(NA_real_, nrow = n_perm, ncol = n_radii)
    for (b in seq_len(n_perm)) {
      mat_p[b, ] <- calc_curves(sample(labels))$L_r
    }
    l_lo <- apply(mat_p, 2L, stats::quantile, probs = 0.025, na.rm = TRUE)
    l_hi <- apply(mat_p, 2L, stats::quantile, probs = 0.975, na.rm = TRUE)
  }

  df <- data.frame(
    r = radii,
    cross_L_minus_r = obs$L_r,
    csr_lo = l_lo,
    csr_hi = l_hi,
    log2_cooc = obs$cooc,
    stringsAsFactors = FALSE
  )

  list(data = df, type_a = type_a, type_b = type_b, n_perm = n_perm, n_points = n)
}

#' Plot Cross-L(r) - r envelope and log2 conditional co-occurrence curves.
ts_plot_cross_l <- function(cl_res) {
  if (is.null(cl_res) || !is.data.frame(cl_res$data) || nrow(cl_res$data) == 0L) {
    return(.litw3_empty_plot("Select two valid spatial cell types for Cross-L(r)"))
  }
  df <- cl_res$data
  lbl <- sprintf("%s → %s", cl_res$type_a, cl_res$type_b)

  p_l <- ggplot2::ggplot(df, ggplot2::aes(x = r, y = cross_L_minus_r)) +
    {
      if (any(is.finite(df$csr_lo))) {
        ggplot2::geom_ribbon(ggplot2::aes(ymin = csr_lo, ymax = csr_hi),
                             fill = "#cbd5e1", alpha = 0.55)
      }
    } +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
    ggplot2::geom_line(color = "#0f766e", linewidth = 0.95) +
    ggplot2::geom_point(color = "#0f766e", size = 1.8) +
    ggplot2::labs(
      title = sprintf("Cross-L(r) − r : %s", lbl),
      subtitle = "Above 95% CSR band = attraction · Below = exclusion",
      x = "Radius (r)", y = "Cross-L(r) − r"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  p_c <- ggplot2::ggplot(df, ggplot2::aes(x = r, y = log2_cooc)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
    ggplot2::geom_line(color = "#7c3aed", linewidth = 0.95) +
    ggplot2::geom_point(color = "#7c3aed", size = 1.8) +
    ggplot2::labs(
      title = "Conditional Co-Occurrence",
      subtitle = "log2( P(B | A, r) / P(B) )",
      x = "Radius (r)", y = "log2 ratio"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  patchwork::wrap_plots(p_l, p_c, ncol = 2L)
}

# ── LIT-12b : SPATA2-style Interface Gene-Gradient Screen ────────────────────

#' Screen genes for smooth spatial expression gradients along signed border
#' distances (designed to reuse SP-03 `ts_spatial_concentric_infiltration` output).
ts_compute_interface_gradients <- function(expr_mat, signed_dist, max_genes = 200L) {
  if (is.null(expr_mat) || is.null(signed_dist)) return(NULL)
  d <- suppressWarnings(as.numeric(signed_dist))
  ok <- is.finite(d)
  if (sum(ok) < 12L || length(d) != ncol(expr_mat)) return(NULL)
  d <- d[ok]
  mat <- as.matrix(expr_mat[, ok, drop = FALSE])
  if (nrow(mat) == 0L) return(NULL)

  # Keep top variable genes up to max_genes
  vars <- apply(mat, 1L, stats::var, na.rm = TRUE)
  vars[!is.finite(vars)] <- 0
  keep <- which(vars > 0)
  if (length(keep) == 0L) return(NULL)
  if (length(keep) > max_genes) {
    keep <- keep[order(vars[keep], decreasing = TRUE)[seq_len(max_genes)]]
  }
  mat <- mat[keep, , drop = FALSE]
  genes <- rownames(mat) %||% as.character(seq_len(nrow(mat)))

  d_grid <- seq(min(d), max(d), length.out = 25L)
  res_list <- lapply(seq_len(nrow(mat)), function(i) {
    y <- as.numeric(mat[i, ])
    if (sum(is.finite(y)) < 10L) return(NULL)
    fit <- tryCatch(stats::loess(y ~ d, span = 0.75), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    yhat <- stats::predict(fit, newdata = d)
    ss_res <- sum((y - yhat)^2, na.rm = TRUE)
    ss_tot <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
    r2 <- if (ss_tot > 0) max(0, 1 - ss_res / ss_tot) else 0
    g_pred <- stats::predict(fit, newdata = d_grid)
    pk <- which.max(g_pred)
    pk_d <- if (length(pk) == 1L && is.finite(g_pred[pk])) d_grid[pk] else 0
    dir_lbl <- if (pk_d < -0.1 * diff(range(d))) "Inside"
               else if (pk_d > 0.1 * diff(range(d))) "Outside"
               else "Border"
    data.frame(
      gene = genes[i],
      r2 = r2,
      peak_dist = pk_d,
      direction = dir_lbl,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, Filter(Negate(is.null), res_list))
  if (is.null(out) || nrow(out) == 0L) return(NULL)
  out <- out[order(-out$r2), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Plot peak-distance ordered gene expression heatmap across signed border distance.
ts_plot_interface_gradients <- function(grad_res, expr_mat, signed_dist, top_n = 15L, n_bins = 16L) {
  if (is.null(grad_res) || nrow(grad_res) == 0L || is.null(expr_mat) || is.null(signed_dist)) {
    return(.litw3_empty_plot("Insufficient data for interface gene-gradient heatmap"))
  }
  d <- suppressWarnings(as.numeric(signed_dist))
  ok <- is.finite(d)
  d <- d[ok]
  mat <- as.matrix(expr_mat[, ok, drop = FALSE])

  top_df <- utils::head(grad_res[grad_res$gene %in% rownames(mat), , drop = FALSE], as.integer(top_n))
  if (nrow(top_df) == 0L) return(.litw3_empty_plot("No valid gradient genes found"))
  top_df <- top_df[order(top_df$peak_dist), , drop = FALSE]

  breaks <- seq(min(d), max(d), length.out = n_bins + 1L)
  mids <- 0.5 * (breaks[-1L] + breaks[-length(breaks)])
  bins <- cut(d, breaks = breaks, include.lowest = TRUE, labels = FALSE)

  heat_rows <- list()
  for (g in top_df$gene) {
    vals <- as.numeric(mat[g, ])
    b_means <- vapply(seq_len(n_bins), function(b) {
      sel <- which(bins == b)
      if (length(sel) == 0L) NA_real_ else mean(vals[sel], na.rm = TRUE)
    }, numeric(1))
    sd_b <- stats::sd(b_means, na.rm = TRUE)
    z_b <- if (is.finite(sd_b) && sd_b > 0) (b_means - mean(b_means, na.rm = TRUE)) / sd_b else rep(0, n_bins)
    heat_rows[[length(heat_rows) + 1L]] <- data.frame(
      gene = g, dist_bin = mids, z_expr = z_b, stringsAsFactors = FALSE
    )
  }
  hdf <- do.call(rbind, heat_rows)
  hdf$gene <- factor(hdf$gene, levels = rev(top_df$gene))

  ggplot2::ggplot(hdf, ggplot2::aes(x = dist_bin, y = gene, fill = z_expr)) +
    ggplot2::geom_tile() +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#0f172a", linewidth = 0.6) +
    ggplot2::scale_fill_gradient2(low = "#2563eb", mid = "#f8fafc", high = "#dc2626", midpoint = 0) +
    ggplot2::labs(
      title = "Interface Gene-Gradient Heatmap",
      subtitle = "Ordered by peak expression distance (0 = ROI border)",
      x = "Signed distance to border", y = NULL, fill = "z-score"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

# ── LIT-12c : Directional L-R Quiver Vector Field ────────────────────────────

#' Compute smoothed directional sender -> receiver L-R signaling vectors.
ts_compute_lr_vector_field <- function(x, y, ligand_expr, receptor_expr,
                                       k = 8L, grid_n = 12L) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  lig <- suppressWarnings(as.numeric(ligand_expr))
  rec <- suppressWarnings(as.numeric(receptor_expr))
  ok <- is.finite(x) & is.finite(y) & is.finite(lig) & is.finite(rec)
  if (sum(ok) < 10L) return(NULL)
  x <- x[ok]; y <- y[ok]; lig <- lig[ok]; rec <- rec[ok]
  n <- length(x)

  idx <- .litw3_knn_idx(x, y, k = k)
  k_use <- ncol(idx)
  vx <- numeric(n)
  vy <- numeric(n)
  activity <- lig * rec

  for (i in seq_len(n)) {
    nb <- idx[i, ]
    dx <- x[nb] - x[i]
    dy <- y[nb] - y[i]
    dn <- sqrt(dx^2 + dy^2)
    dn[dn == 0] <- 1
    ux <- dx / dn
    uy <- dy / dn
    # Flux from sender (ligand at i) toward receiver (receptor at neighbor)
    w <- lig[i] * rec[nb]
    vx[i] <- mean(w * ux, na.rm = TRUE)
    vy[i] <- mean(w * uy, na.rm = TRUE)
  }

  # Smooth onto regular grid
  gx <- seq(min(x), max(x), length.out = grid_n)
  gy <- seq(min(y), max(y), length.out = grid_n)
  grid <- expand.grid(gx = gx, gy = gy)
  bw <- 0.14 * sqrt(diff(range(x))^2 + diff(range(y))^2)
  bw <- max(bw, 1e-6)

  g_vx <- numeric(nrow(grid))
  g_vy <- numeric(nrow(grid))
  g_w  <- numeric(nrow(grid))
  for (j in seq_len(nrow(grid))) {
    dsq <- (x - grid$gx[j])^2 + (y - grid$gy[j])^2
    wt <- exp(-dsq / (2 * bw^2))
    sw <- sum(wt)
    g_w[j] <- sw
    if (sw > 1e-6) {
      g_vx[j] <- sum(wt * vx) / sw
      g_vy[j] <- sum(wt * vy) / sw
    }
  }
  grid$vx <- g_vx
  grid$vy <- g_vy
  grid$mag <- sqrt(g_vx^2 + g_vy^2)
  keep <- g_w > stats::quantile(g_w, 0.2, na.rm = TRUE) & grid$mag > 0
  grid_keep <- grid[keep, , drop = FALSE]

  # Normalize arrow length to visual cell spacing
  step_x <- if (grid_n > 1L) diff(range(x)) / (grid_n - 1L) else 1
  max_mag <- max(grid_keep$mag, na.rm = TRUE)
  scale_f <- if (is.finite(max_mag) && max_mag > 0) 0.72 * step_x / max_mag else 0
  grid_keep$xend <- grid_keep$gx + grid_keep$vx * scale_f
  grid_keep$yend <- grid_keep$gy + grid_keep$vy * scale_f

  list(
    spots = data.frame(x = x, y = y, activity = activity, stringsAsFactors = FALSE),
    vectors = grid_keep
  )
}

#' Plot directional L-R signaling quiver vector field overlaid on tissue spots.
ts_plot_lr_vector_field <- function(vf_res, pair_name = "L-R") {
  if (is.null(vf_res) || !is.data.frame(vf_res$spots) || nrow(vf_res$spots) == 0L) {
    return(.litw3_empty_plot("Insufficient data for L-R vector field"))
  }
  p <- ggplot2::ggplot(vf_res$spots, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_point(ggplot2::aes(color = activity), size = 1.8, alpha = 0.78) +
    ggplot2::scale_color_viridis_c(option = "plasma") +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = sprintf("Directional L-R Vector Field — %s", pair_name),
      subtitle = "Arrows point from sender (ligand) toward receiver (receptor)",
      x = "X", y = "Y", color = "L × R"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  if (!is.null(vf_res$vectors) && nrow(vf_res$vectors) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = vf_res$vectors,
      ggplot2::aes(x = gx, y = gy, xend = xend, yend = yend),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.14, "cm"), type = "closed"),
      color = "#0f172a", linewidth = 0.55, alpha = 0.85,
      inherit.aes = FALSE
    )
  }
  p
}
