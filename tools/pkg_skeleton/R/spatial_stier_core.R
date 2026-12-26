# =============================================================================
# tools/pkg_skeleton/R/spatial_stier_core.R — Spatial S-Tier Core (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SP-01 (Xenium Explorer):     Auto-switching transcript points <-> density heatmap
#   - SP-03 (BioTuring SpatialX):  ROI concentric distance / infiltration density curves
#   - SP-04 (Vitessce):            Hierarchical observation-set treemap (pure-R layout)
#   - SP-12 (AtoMx SIP / Xenium):  Per-codeword / negative-probe & FOV outlier strip
#
# Zero Shiny symbols. Zero new package dependencies (base R, stats, utils, ggplot2).
# =============================================================================

.sp_core_stop <- function(msg) {
  errorCondition(msg, class = "spatial_stier_core_error")
}

.sp_core_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.sp_core_check_coords <- function(coords, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords) || nrow(coords) < 2L) {
    stop(.sp_core_stop("'coords' must be a data.frame with at least 2 rows."))
  }
  if (!all(c(x_col, y_col) %in% names(coords))) {
    stop(.sp_core_stop(sprintf("Columns '%s' and '%s' must exist in 'coords'.", x_col, y_col)))
  }
  if (!is.numeric(coords[[x_col]]) || !is.numeric(coords[[y_col]])) {
    stop(.sp_core_stop(sprintf("Coordinate columns '%s' and '%s' must be numeric.", x_col, y_col)))
  }
  coords
}

# =============================================================================
# SP-01 — Auto-Switching Transcript Points <-> Density Heatmap (Xenium Explorer)
# =============================================================================

#' Select spatial rendering mode based on point count threshold (SP-01)
#'
#' @param n_points Integer number of valid points/transcripts.
#' @param threshold Integer threshold above which density heatmap is selected.
#' @return Character scalar: `"points"` or `"density"`.
ts_spatial_density_mode <- function(n_points, threshold = 5000L) {
  n_pt <- as.integer(n_points)[1L]
  thr <- max(1L, as.integer(threshold)[1L])
  if (is.na(n_pt) || n_pt < 0L) {
    stop(.sp_core_stop("'n_points' must be a non-negative integer."))
  }
  if (n_pt <= thr) "points" else "density"
}

#' Auto-switching spatial points <-> binned density heatmap (SP-01)
#'
#' @param coords Data frame with numeric spatial coordinates.
#' @param x_col X coordinate column name.
#' @param y_col Y coordinate column name.
#' @param color_col Optional column name used to color points in `"points"` mode.
#' @param threshold Point count threshold for auto-switching to density heatmap.
#' @param bins Number of bins along each axis in `"density"` mode.
#' @param mode One of `"auto"`, `"points"`, or `"density"`.
#' @param point_size Point size in `"points"` mode.
#' @param point_alpha Point transparency in `"points"` mode.
#' @return A `ggplot` object with attribute `"ts_render_mode"`.
ts_plot_spatial_auto_density <- function(coords,
                                         x_col = "x",
                                         y_col = "y",
                                         color_col = NULL,
                                         threshold = 5000L,
                                         bins = 40L,
                                         mode = c("auto", "points", "density"),
                                         point_size = 0.9,
                                         point_alpha = 0.75) {
  coords <- .sp_core_check_coords(coords, x_col, y_col)
  mode <- match.arg(mode)
  ok <- is.finite(coords[[x_col]]) & is.finite(coords[[y_col]])
  df <- coords[ok, , drop = FALSE]
  if (nrow(df) < 2L) {
    stop(.sp_core_stop("At least 2 finite coordinate rows are required."))
  }

  thr <- max(1L, as.integer(threshold)[1L])
  bins <- max(5L, min(as.integer(bins)[1L], 200L))
  active_mode <- if (identical(mode, "auto")) {
    ts_spatial_density_mode(nrow(df), threshold = thr)
  } else {
    mode
  }

  rx <- range(df[[x_col]], na.rm = TRUE)
  ry <- range(df[[y_col]], na.rm = TRUE)
  dx <- max(diff(rx), 1e-6) / bins
  dy <- max(diff(ry), 1e-6) / bins
  bin_area <- dx * dy

  if (identical(active_mode, "points")) {
    if (!is.null(color_col) && nzchar(color_col) && color_col %in% names(df)) {
      p <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]], color = .data[[color_col]])
      ) +
        ggplot2::geom_point(size = point_size, alpha = point_alpha)
      if (is.numeric(df[[color_col]])) {
        p <- p + ggplot2::scale_color_viridis_c(option = "C")
      }
    } else {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]])) +
        ggplot2::geom_point(color = "#0284C7", size = point_size, alpha = point_alpha)
    }
    sub_txt <- sprintf(
      "Mode: points (n = %s <= threshold %s)",
      format(nrow(df), big.mark = ","),
      format(thr, big.mark = ",")
    )
  } else {
    # Pre-bin in pure R so legend shows true density (counts / unit area)
    bx <- pmin(bins, pmax(1L, as.integer(floor((df[[x_col]] - rx[1L]) / dx)) + 1L))
    by <- pmin(bins, pmax(1L, as.integer(floor((df[[y_col]] - ry[1L]) / dy)) + 1L))
    tab <- as.data.frame(table(bx = bx, by = by), stringsAsFactors = FALSE)
    tab$bx <- as.integer(tab$bx)
    tab$by <- as.integer(tab$by)
    tab <- tab[tab$Freq > 0L, , drop = FALSE]
    tab$cx <- rx[1L] + (tab$bx - 0.5) * dx
    tab$cy <- ry[1L] + (tab$by - 0.5) * dy
    tab$density <- tab$Freq / bin_area

    p <- ggplot2::ggplot(tab, ggplot2::aes(x = .data$cx, y = .data$cy, fill = .data$density)) +
      ggplot2::geom_tile(width = dx * 1.02, height = dy * 1.02) +
      ggplot2::scale_fill_viridis_c(option = "inferno", name = "counts / unit^2")
    sub_txt <- sprintf(
      "Mode: density heatmap (n = %s, threshold %s, %dx%d bins)",
      format(nrow(df), big.mark = ","),
      format(thr, big.mark = ","),
      bins, bins
    )
  }

  p <- p +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Spatial Auto-Switching View (SP-01)",
      subtitle = sub_txt,
      x = x_col,
      y = y_col
    ) +
    .sp_core_theme(base_size = 11)
  attr(p, "ts_render_mode") <- active_mode
  p
}

# =============================================================================
# SP-03 — ROI Concentric Distance / Infiltration Density Curves (SpatialX)
# =============================================================================

.sp_core_min_dist <- function(qx, qy, rx, ry, chunk_size = 256L) {
  nq <- length(qx)
  nr <- length(rx)
  if (nq == 0L || nr == 0L) return(rep(NA_real_, nq))
  out <- numeric(nq)
  starts <- seq.int(1L, nq, by = chunk_size)
  for (s in starts) {
    e <- min(nq, s + chunk_size - 1L)
    idx <- s:e
    d2 <- outer(qx[idx], rx, "-")^2 + outer(qy[idx], ry, "-")^2
    out[idx] <- sqrt(apply(d2, 1L, min))
  }
  out
}

#' Quantify cell/spot infiltration across concentric ROI distance bands (SP-03)
#'
#' Computes signed Euclidean distance to the ROI boundary: negative inside the
#' ROI, positive outside the ROI. Bins into concentric bands and computes counts,
#' relative densities, and optional group proportions.
#'
#' @param coords Data frame with spatial coordinates and ROI flag column.
#' @param roi_col Column name identifying ROI membership.
#' @param roi_value Value in `roi_col` considered inside the ROI (default `TRUE`).
#' @param x_col X coordinate column name.
#' @param y_col Y coordinate column name.
#' @param group_col Optional categorical metadata column for infiltration curves.
#' @param n_bins Number of concentric bins across the distance range.
#' @param max_dist Optional symmetric maximum absolute distance cutoff.
#' @return A list with `table`, `n_roi`, `n_outside`, `n_total`, `bin_width`.
ts_spatial_concentric_infiltration <- function(coords,
                                               roi_col,
                                               roi_value = TRUE,
                                               x_col = "x",
                                               y_col = "y",
                                               group_col = NULL,
                                               n_bins = 10L,
                                               max_dist = NULL) {
  coords <- .sp_core_check_coords(coords, x_col, y_col)
  if (!roi_col %in% names(coords)) {
    stop(.sp_core_stop(sprintf("roi_col '%s' not found in coords.", roi_col)))
  }
  ok <- is.finite(coords[[x_col]]) & is.finite(coords[[y_col]]) & !is.na(coords[[roi_col]])
  df <- coords[ok, , drop = FALSE]
  if (nrow(df) < 4L) {
    stop(.sp_core_stop("At least 4 valid rows are required for concentric ROI analysis."))
  }

  in_roi <- df[[roi_col]] %in% roi_value
  n_roi <- sum(in_roi)
  n_out <- sum(!in_roi)
  if (n_roi == 0L || n_out == 0L) {
    stop(.sp_core_stop("Both inside-ROI and outside-ROI spots are required."))
  }

  xv <- df[[x_col]]
  yv <- df[[y_col]]

  # Subsample reference sets if extremely large to stay responsive in pure R
  ref_cap <- 1500L
  roi_idx <- which(in_roi)
  out_idx <- which(!in_roi)
  ref_roi <- if (length(roi_idx) > ref_cap) {
    roi_idx[round(seq(1, length(roi_idx), length.out = ref_cap))]
  } else {
    roi_idx
  }
  ref_out <- if (length(out_idx) > ref_cap) {
    out_idx[round(seq(1, length(out_idx), length.out = ref_cap))]
  } else {
    out_idx
  }

  signed_d <- numeric(nrow(df))
  signed_d[in_roi] <- -.sp_core_min_dist(xv[in_roi], yv[in_roi], xv[ref_out], yv[ref_out])
  signed_d[!in_roi] <- .sp_core_min_dist(xv[!in_roi], yv[!in_roi], xv[ref_roi], yv[ref_roi])

  if (!is.null(max_dist) && is.finite(max_dist) && max_dist > 0) {
    keep <- abs(signed_d) <= max_dist
    df <- df[keep, , drop = FALSE]
    signed_d <- signed_d[keep]
    in_roi <- in_roi[keep]
    if (nrow(df) < 2L) {
      stop(.sp_core_stop("No spots remain within max_dist."))
    }
  }

  n_bins <- max(4L, min(as.integer(n_bins)[1L], 40L))
  dr <- range(signed_d, na.rm = TRUE)
  if (diff(dr) <= 0) dr <- c(-1, 1)
  breaks <- seq(dr[1L], dr[2L], length.out = n_bins + 1L)
  bin_width <- breaks[2L] - breaks[1L]
  mids <- 0.5 * (breaks[-length(breaks)] + breaks[-1L])
  bin_id <- cut(signed_d, breaks = breaks, include.lowest = TRUE, labels = FALSE)

  grp_vals <- if (!is.null(group_col) && nzchar(group_col) && group_col %in% names(df)) {
    as.character(df[[group_col]])
  } else {
    rep("All spots", nrow(df))
  }
  grp_vals[is.na(grp_vals) | !nzchar(grp_vals)] <- "Unassigned"

  bin_totals <- tabulate(bin_id, nbins = n_bins)
  groups <- sort(unique(grp_vals))

  rows <- lapply(groups, function(g) {
    g_mask <- grp_vals == g
    cnt <- tabulate(bin_id[g_mask], nbins = n_bins)
    prop <- ifelse(bin_totals > 0L, cnt / bin_totals, 0)
    data.frame(
      bin = seq_len(n_bins),
      dist_mid = mids,
      zone = ifelse(mids < 0, "Inside ROI", "Outside ROI"),
      group = g,
      count = as.integer(cnt),
      bin_total = as.integer(bin_totals),
      density = cnt / max(bin_width, 1e-6),
      proportion = prop,
      stringsAsFactors = FALSE
    )
  })
  tbl <- do.call(rbind, rows)
  rownames(tbl) <- NULL

  list(
    table = tbl,
    n_roi = as.integer(n_roi),
    n_outside = as.integer(n_out),
    n_total = as.integer(nrow(df)),
    bin_width = bin_width
  )
}

#' Plot ROI concentric distance / infiltration density curves (SP-03)
#'
#' @param infilt_res Output from `ts_spatial_concentric_infiltration()`.
#' @param metric One of `"density"`, `"count"`, or `"proportion"`.
#' @return A `ggplot` object.
ts_plot_spatial_concentric_infiltration <- function(infilt_res,
                                                    metric = c("density", "count", "proportion")) {
  if (!is.list(infilt_res) || !is.data.frame(infilt_res$table) || nrow(infilt_res$table) == 0L) {
    stop(.sp_core_stop("'infilt_res' must be a valid output of ts_spatial_concentric_infiltration()."))
  }
  metric <- match.arg(metric)
  tbl <- infilt_res$table
  y_label <- switch(
    metric,
    density = "Linear density (spots / distance unit)",
    count = "Spot / cell count",
    proportion = "Within-band proportion"
  )

  ggplot2::ggplot(tbl, ggplot2::aes(x = .data$dist_mid, y = .data[[metric]], color = .data$group)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.7) +
    ggplot2::geom_line(linewidth = 1.0) +
    ggplot2::geom_point(size = 2.1) +
    ggplot2::labs(
      title = "ROI Concentric Distance & Infiltration (SP-03)",
      subtitle = sprintf(
        "Inside ROI: n = %s | Outside ROI: n = %s | Negative = inside boundary, positive = outside",
        format(infilt_res$n_roi, big.mark = ","),
        format(infilt_res$n_outside, big.mark = ",")
      ),
      x = "Signed distance to ROI boundary",
      y = y_label,
      color = "Group"
    ) +
    .sp_core_theme(base_size = 11)
}

# =============================================================================
# SP-04 — Hierarchical Observation-Set Treemap (Vitessce)
# =============================================================================

.sp_core_slice_dice <- function(weights, x0, x1, y0, y1, horizontal = TRUE) {
  n <- length(weights)
  if (n == 0L) return(data.frame(xmin = numeric(0), xmax = numeric(0), ymin = numeric(0), ymax = numeric(0)))
  tot <- sum(weights)
  if (!is.finite(tot) || tot <= 0) weights <- rep(1, n)
  frac <- weights / sum(weights)
  cs <- c(0, cumsum(frac))
  if (isTRUE(horizontal)) {
    data.frame(
      xmin = x0 + cs[-length(cs)] * (x1 - x0),
      xmax = x0 + cs[-1L] * (x1 - x0),
      ymin = rep(y0, n),
      ymax = rep(y1, n)
    )
  } else {
    data.frame(
      xmin = rep(x0, n),
      xmax = rep(x1, n),
      ymin = y0 + cs[-length(cs)] * (y1 - y0),
      ymax = y0 + cs[-1L] * (y1 - y0)
    )
  }
}

#' Compute pure-R hierarchical observation-set treemap layout (SP-04)
#'
#' @param df Data frame of observations (spots/cells).
#' @param parent_col Top-level grouping column (e.g., niche or broad lineage).
#' @param child_col Optional second-level grouping column (e.g., cluster/subtype).
#' @param weight_col Optional positive numeric weight column (defaults to counts).
#' @return Data frame with rectangle coordinates (`xmin`, `xmax`, `ymin`, `ymax`),
#'   `parent`, `label`, `value`, and `pct`.
ts_spatial_treemap_layout <- function(df,
                                      parent_col,
                                      child_col = NULL,
                                      weight_col = NULL) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop(.sp_core_stop("'df' must be a non-empty data.frame."))
  }
  if (!parent_col %in% names(df)) {
    stop(.sp_core_stop(sprintf("parent_col '%s' not found in df.", parent_col)))
  }
  if (!is.null(child_col) && nzchar(child_col) && !child_col %in% names(df)) {
    stop(.sp_core_stop(sprintf("child_col '%s' not found in df.", child_col)))
  }

  w <- if (!is.null(weight_col) && nzchar(weight_col) && weight_col %in% names(df)) {
    val <- suppressWarnings(as.numeric(df[[weight_col]]))
    val[!is.finite(val) | val < 0] <- 0
    val
  } else {
    rep(1, nrow(df))
  }

  p_vec <- as.character(df[[parent_col]])
  p_vec[is.na(p_vec) | !nzchar(p_vec)] <- "Unassigned"
  p_agg <- stats::aggregate(w, by = list(parent = p_vec), FUN = sum)
  names(p_agg)[2L] <- "value"
  p_agg <- p_agg[order(-p_agg$value, p_agg$parent), , drop = FALSE]
  total_val <- sum(p_agg$value)
  if (total_val <= 0) stop(.sp_core_stop("Total treemap weight must be positive."))

  p_rects <- .sp_core_slice_dice(p_agg$value, 0, 100, 0, 100, horizontal = TRUE)

  if (is.null(child_col) || !nzchar(child_col) || identical(child_col, parent_col)) {
    out <- cbind(
      data.frame(
        parent = p_agg$parent,
        label = p_agg$parent,
        value = p_agg$value,
        pct = 100 * p_agg$value / total_val,
        stringsAsFactors = FALSE
      ),
      p_rects
    )
    rownames(out) <- NULL
    return(out)
  }

  c_vec <- as.character(df[[child_col]])
  c_vec[is.na(c_vec) | !nzchar(c_vec)] <- "Unassigned"
  c_agg <- stats::aggregate(w, by = list(parent = p_vec, label = c_vec), FUN = sum)
  names(c_agg)[3L] <- "value"

  child_rows <- lapply(seq_len(nrow(p_agg)), function(i) {
    par_name <- p_agg$parent[i]
    sub <- c_agg[c_agg$parent == par_name, , drop = FALSE]
    sub <- sub[order(-sub$value, sub$label), , drop = FALSE]
    pw <- p_rects$xmax[i] - p_rects$xmin[i]
    ph <- p_rects$ymax[i] - p_rects$ymin[i]
    cr <- .sp_core_slice_dice(
      sub$value,
      p_rects$xmin[i], p_rects$xmax[i],
      p_rects$ymin[i], p_rects$ymax[i],
      horizontal = (pw >= ph)
    )
    cbind(
      data.frame(
        parent = sub$parent,
        label = sub$label,
        value = sub$value,
        pct = 100 * sub$value / total_val,
        stringsAsFactors = FALSE
      ),
      cr
    )
  })
  out <- do.call(rbind, child_rows)
  rownames(out) <- NULL
  out
}

#' Plot hierarchical observation-set treemap (SP-04)
#'
#' @param layout_df Output data frame from `ts_spatial_treemap_layout()`.
#' @param title Plot title.
#' @return A `ggplot` object.
ts_plot_spatial_treemap <- function(layout_df,
                                    title = "Hierarchical Observation-Set Treemap (SP-04)") {
  req_cols <- c("xmin", "xmax", "ymin", "ymax", "parent", "label", "pct")
  if (!is.data.frame(layout_df) || !all(req_cols %in% names(layout_df)) || nrow(layout_df) == 0L) {
    stop(.sp_core_stop("'layout_df' must be a valid output of ts_spatial_treemap_layout()."))
  }

  ld <- layout_df
  ld$cx <- 0.5 * (ld$xmin + ld$xmax)
  ld$cy <- 0.5 * (ld$ymin + ld$ymax)
  ld$w <- ld$xmax - ld$xmin
  ld$h <- ld$ymax - ld$ymin
  ld$text_label <- ifelse(
    ld$pct >= 3 & ld$w >= 6 & ld$h >= 5,
    sprintf("%s\n(%.1f%%)", ld$label, ld$pct),
    ""
  )

  ggplot2::ggplot(
    ld,
    ggplot2::aes(
      xmin = .data$xmin, xmax = .data$xmax,
      ymin = .data$ymin, ymax = .data$ymax,
      fill = .data$parent
    )
  ) +
    ggplot2::geom_rect(color = "white", linewidth = 0.7, alpha = 0.9) +
    ggplot2::geom_text(
      ggplot2::aes(x = .data$cx, y = .data$cy, label = .data$text_label),
      size = 3.0, color = "#0F172A", fontface = "bold", lineheight = 0.92
    ) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("%d set(s) across %d parent group(s)", nrow(ld), length(unique(ld$parent))),
      fill = "Parent set"
    ) +
    .sp_core_theme(base_size = 11) +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
}

# =============================================================================
# SP-12 — Per-Codeword / Negative-Probe & FOV Outlier Flagging Strip
# =============================================================================

.sp_core_robust_z <- function(x) {
  med <- stats::median(x, na.rm = TRUE)
  md <- stats::mad(x, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(md) || md <= 0) {
    sdv <- stats::sd(x, na.rm = TRUE)
    if (!is.finite(sdv) || sdv <= 0) return(rep(0, length(x)))
    return((x - med) / sdv)
  }
  (x - med) / md
}

#' Flag noisy FOVs and negative-control codewords without dropping raw data (SP-12)
#'
#' @param df Data frame of observations or per-FOV metrics.
#' @param fov_col Optional column name grouping observations into FOVs.
#' @param metric_cols Character vector of numeric QC metric columns.
#' @param neg_probe_cols Character vector of negative-control probe/codeword columns.
#' @param z_thresh Robust MAD z-score threshold for outlier flagging (default `2.5`).
#' @return A list with `summary`, `long`, `n_flagged`, and `z_thresh`.
ts_spatial_qc_outlier_strip <- function(df,
                                        fov_col = NULL,
                                        metric_cols = NULL,
                                        neg_probe_cols = NULL,
                                        z_thresh = 2.5) {
  if (!is.data.frame(df) || nrow(df) < 2L) {
    stop(.sp_core_stop("'df' must be a data.frame with at least 2 rows."))
  }
  z_thresh <- max(0.5, as.numeric(z_thresh)[1L])

  num_cols <- names(df)[vapply(df, is.numeric, logical(1L))]
  if (is.null(metric_cols)) {
    metric_cols <- setdiff(num_cols, c("x", "y", "imagecol", "imagerow", "coord_x", "coord_y"))
    metric_cols <- head(metric_cols, 6L)
  } else {
    metric_cols <- intersect(metric_cols, num_cols)
  }
  neg_probe_cols <- if (!is.null(neg_probe_cols)) intersect(neg_probe_cols, num_cols) else character(0)
  all_cols <- unique(c(metric_cols, neg_probe_cols))
  if (length(all_cols) == 0L) {
    stop(.sp_core_stop("No numeric QC metric or negative-probe columns found."))
  }

  if (!is.null(fov_col) && nzchar(fov_col) && fov_col %in% names(df)) {
    grp <- as.character(df[[fov_col]])
    grp[is.na(grp) | !nzchar(grp)] <- "Unknown"
  } else {
    # Fallback: divide rows into deterministic FOV bins for strip inspection
    n_fov <- min(20L, max(4L, as.integer(floor(nrow(df) / 10L))))
    bins <- cut(seq_len(nrow(df)), breaks = n_fov, labels = FALSE)
    grp <- sprintf("FOV_%02d", bins)
  }

  agg_list <- lapply(all_cols, function(col) {
    stats::aggregate(df[[col]], by = list(fov = grp), FUN = function(v) {
      if (all(!is.finite(v))) NA_real_ else stats::median(v, na.rm = TRUE)
    })
  })

  fov_ids <- agg_list[[1L]]$fov
  long_rows <- lapply(seq_along(all_cols), function(i) {
    col <- all_cols[i]
    vals <- agg_list[[i]]$x
    rz <- .sp_core_robust_z(vals)
    flagged <- is.finite(rz) & abs(rz) >= z_thresh
    data.frame(
      fov = fov_ids,
      metric = col,
      kind = if (col %in% neg_probe_cols) "Negative probe" else "QC metric",
      value = vals,
      robust_z = rz,
      flagged = flagged,
      stringsAsFactors = FALSE
    )
  })
  long_df <- do.call(rbind, long_rows)
  rownames(long_df) <- NULL

  fov_flag <- tapply(long_df$flagged, long_df$fov, sum, na.rm = TRUE)
  max_abs_z <- tapply(abs(long_df$robust_z), long_df$fov, function(v) {
    if (all(!is.finite(v))) 0 else max(v, na.rm = TRUE)
  })
  summary_df <- data.frame(
    fov = names(fov_flag),
    n_metrics_flagged = as.integer(fov_flag),
    max_abs_z = as.numeric(max_abs_z[names(fov_flag)]),
    status = ifelse(as.integer(fov_flag) > 0L, "Flagged", "OK"),
    stringsAsFactors = FALSE
  )
  rownames(summary_df) <- NULL

  list(
    summary = summary_df,
    long = long_df,
    n_flagged = sum(summary_df$status == "Flagged"),
    z_thresh = z_thresh
  )
}

#' Plot per-codeword / negative-probe & FOV outlier flagging strip (SP-12)
#'
#' @param strip_res Output from `ts_spatial_qc_outlier_strip()`.
#' @param title Plot title.
#' @return A `ggplot` object.
ts_plot_spatial_qc_outlier_strip <- function(strip_res,
                                             title = "FOV & Negative-Probe Outlier Strip (SP-12)") {
  if (!is.list(strip_res) || !is.data.frame(strip_res$long) || nrow(strip_res$long) == 0L) {
    stop(.sp_core_stop("'strip_res' must be a valid output of ts_spatial_qc_outlier_strip()."))
  }
  ld <- strip_res$long
  ld$z_clip <- pmax(-5, pmin(5, ld$robust_z))

  ggplot2::ggplot(ld, ggplot2::aes(x = .data$fov, y = .data$metric, fill = .data$z_clip)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_point(
      data = ld[ld$flagged, , drop = FALSE],
      shape = 4, size = 2.6, stroke = 1.1, color = "#0F172A"
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2563EB", mid = "#F8FAFC", high = "#DC2626",
      midpoint = 0, limits = c(-5, 5), name = "Robust z"
    ) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf(
        "%d / %d FOV(s) flagged (|robust z| >= %.1f; X marks flagged cells; raw data preserved)",
        strip_res$n_flagged,
        nrow(strip_res$summary),
        strip_res$z_thresh
      ),
      x = "FOV / Strip bin",
      y = "Metric / Negative probe"
    ) +
    .sp_core_theme(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}
