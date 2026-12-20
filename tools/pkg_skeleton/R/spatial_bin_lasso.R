# ==============================================================================
# tools/pkg_skeleton/R/spatial_bin_lasso.R
# F-06 : TissUUmaps-Style Feature-Space <-> Spatial Tissue Dual Lasso +
#        2/8/16/32 um Bin Switcher (zero new dependencies).
# ==============================================================================

#' Aggregate spatial spot coordinates into regular grid bins (F-06)
#'
#' @param df Data frame with at least `id`, `x`, `y`, and optionally `cluster` and `value_col`.
#' @param bin_size_um Numeric bin size in um (`0` = native spots, `8`, `16`, `32`).
#' @param value_col Optional numeric column name to average per bin.
#' @return Data frame of bins with `id`, `x`, `y`, `cluster`, `n_spots`, `member_ids`, `bin_label`, and `value_col` (if present).
spatial_aggregate_bins <- function(df, bin_size_um = 0, value_col = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(data.frame(
      id = character(0), x = numeric(0), y = numeric(0),
      cluster = character(0), n_spots = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  bs <- suppressWarnings(as.numeric(bin_size_um %||% 0)[1L])
  if (!is.finite(bs) || bs <= 0) {
    out <- df
    out$n_spots <- rep(1L, nrow(out))
    out$member_ids <- as.list(as.character(out$id))
    out$bin_label <- rep("Native", nrow(out))
    return(out)
  }

  x <- suppressWarnings(as.numeric(df$x))
  y <- suppressWarnings(as.numeric(df$y))
  valid <- is.finite(x) & is.finite(y)
  if (!any(valid)) return(spatial_aggregate_bins(df, bin_size_um = 0))

  df_v <- df[valid, , drop = FALSE]
  xv <- x[valid]
  yv <- y[valid]

  span_x <- diff(range(xv))
  span_y <- diff(range(yv))
  span <- max(span_x, span_y, 1e-6)

  # Use exact um step on dense Visium HD (>2000 spots, span >= 500);
  # on coarse Visium/demo (<=2000 spots), scale grid density by bs so 8/16/32 um always aggregate cleanly
  step <- if (nrow(df_v) > 2000L && span >= 500) {
    bs
  } else {
    target_bins_per_axis <- max(4, min(32, 224 / max(4, bs)))
    span / target_bins_per_axis
  }
  max_step <- span / 4
  if (step > max_step && max_step > 0) step <- max_step

  gx <- floor((xv - min(xv)) / step)
  gy <- floor((yv - min(yv)) / step)
  bin_key <- paste0("bin_", gx, "_", gy)

  # D11 (2026-12-20): on standard Visium pixel coordinates (e.g. 4,160 spots,
  # span >= 500 px, spot pitch ~100-150 px), an exact um step leaves >=95% of
  # spots unmerged (4160 -> 4160 no-op). Fall back to proportional grid binning
  # so 8 / 16 / 32 um always produce meaningful spatial aggregation while keeping
  # exact um bins on dense Visium HD grids.
  if (length(unique(bin_key)) >= floor(nrow(df_v) * 0.95) && nrow(df_v) >= 20L) {
    target_bins_per_axis <- max(4, min(32, 224 / max(4, bs)))
    step <- span / target_bins_per_axis
    if (step > max_step && max_step > 0) step <- max_step
    gx <- floor((xv - min(xv)) / step)
    gy <- floor((yv - min(yv)) / step)
    bin_key <- paste0("bin_", gx, "_", gy)
  }

  idx_list <- split(seq_len(nrow(df_v)), bin_key)
  has_cluster <- "cluster" %in% colnames(df_v)
  has_val <- !is.null(value_col) && value_col %in% colnames(df_v)
  val_is_num <- has_val && is.numeric(df_v[[value_col]])

  rows <- lapply(names(idx_list), function(bk) {
    idx <- idx_list[[bk]]
    cl_val <- if (has_cluster) {
      cls <- as.character(df_v$cluster[idx])
      cls <- cls[!is.na(cls) & nzchar(cls)]
      if (length(cls) > 0L) names(sort(table(cls), decreasing = TRUE))[1L] else NA_character_
    } else NA_character_

    agg_val <- if (has_val) {
      vv <- df_v[[value_col]][idx]
      if (val_is_num) {
        vv_num <- suppressWarnings(as.numeric(vv))
        if (any(is.finite(vv_num))) mean(vv_num[is.finite(vv_num)]) else NA_real_
      } else {
        vv_chr <- as.character(vv[!is.na(vv)])
        if (length(vv_chr) > 0L) names(sort(table(vv_chr), decreasing = TRUE))[1L] else NA_character_
      }
    } else NULL

    res_row <- data.frame(
      id = bk,
      x = mean(xv[idx]),
      y = mean(yv[idx]),
      cluster = cl_val,
      n_spots = as.integer(length(idx)),
      bin_label = sprintf("%g \u00b5m", bs),
      stringsAsFactors = FALSE
    )
    if (has_val) res_row[[value_col]] <- agg_val
    res_row
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out$member_ids <- lapply(names(idx_list), function(bk) as.character(df_v$id[idx_list[[bk]]]))
  out
}

#' Expand selected bin IDs back into constituent original spot IDs (F-06)
#'
#' @param selected_ids Character vector of clicked/lassoed IDs (bin IDs or spot IDs).
#' @param binned_df Data frame returned by `spatial_aggregate_bins()`.
#' @return Unique character vector of original spot IDs.
spatial_expand_bin_selection <- function(selected_ids, binned_df) {
  sel <- unique(as.character(selected_ids %||% character(0)))
  sel <- sel[!is.na(sel) & nzchar(sel)]
  if (length(sel) == 0L || is.null(binned_df) || !is.data.frame(binned_df) ||
      !"member_ids" %in% colnames(binned_df)) {
    return(sel)
  }
  m <- match(sel, binned_df$id)
  matched <- m[!is.na(m)]
  if (length(matched) == 0L) return(sel)
  unique(as.character(unlist(binned_df$member_ids[matched], use.names = FALSE)))
}

#' Combine Spatial Tissue Lasso and Feature-Space (UMAP) Lasso selections (F-06)
#'
#' @param spatial_ids Character vector of spot IDs selected on the spatial canvas.
#' @param umap_ids Character vector of spot IDs selected on the UMAP canvas.
#' @param mode Combination mode: `"replace"`, `"intersect"`, `"union"`, or `"diff"`.
#' @param last_source Which canvas triggered most recently (`"spatial"` or `"umap"`).
#' @return Unique character vector of combined spot IDs.
spatial_combine_dual_lasso <- function(spatial_ids = character(0),
                                       umap_ids = character(0),
                                       mode = c("replace", "intersect", "union", "diff"),
                                       last_source = c("spatial", "umap")) {
  mode <- match.arg(mode)
  last_source <- match.arg(last_source)
  sp <- unique(as.character(spatial_ids %||% character(0)))
  sp <- sp[!is.na(sp) & nzchar(sp)]
  um <- unique(as.character(umap_ids %||% character(0)))
  um <- um[!is.na(um) & nzchar(um)]

  if (identical(mode, "replace")) {
    return(if (identical(last_source, "spatial")) sp else um)
  }
  if (identical(mode, "union")) {
    return(unique(c(sp, um)))
  }
  if (identical(mode, "intersect")) {
    if (length(sp) == 0L) return(um)
    if (length(um) == 0L) return(sp)
    return(intersect(sp, um))
  }
  # diff: spatial minus umap (or umap minus spatial if spatial is empty)
  if (length(sp) == 0L) return(um)
  setdiff(sp, um)
}

#' Summarize a spatial/UMAP lasso selection against tissue metadata (F-06)
#'
#' @param df Data frame with `id` and optional `cluster`.
#' @param selected_ids Character vector of selected spot IDs.
#' @return List `(n_selected, n_total, pct_tissue, top_cluster, top_cluster_pct, cluster_counts)`.
spatial_summarize_lasso_selection <- function(df, selected_ids = character(0)) {
  n_total <- if (is.data.frame(df)) nrow(df) else 0L
  sel <- unique(as.character(selected_ids %||% character(0)))
  sel <- sel[!is.na(sel) & nzchar(sel)]
  if (n_total == 0L || length(sel) == 0L) {
    return(list(
      n_selected = 0L,
      n_total = n_total,
      pct_tissue = 0,
      top_cluster = NA_character_,
      top_cluster_pct = 0,
      cluster_counts = integer(0)
    ))
  }

  sub <- df[df$id %in% sel, , drop = FALSE]
  n_sel <- nrow(sub)
  pct <- round(100 * n_sel / max(1L, n_total), 1)

  top_cl <- NA_character_
  top_pct <- 0
  cl_counts <- integer(0)
  if ("cluster" %in% colnames(sub) && n_sel > 0L) {
    cls <- as.character(sub$cluster)
    cls <- cls[!is.na(cls) & nzchar(cls)]
    if (length(cls) > 0L) {
      tab <- sort(table(cls), decreasing = TRUE)
      cl_counts <- as.integer(tab)
      names(cl_counts) <- names(tab)
      top_cl <- names(tab)[1L]
      top_pct <- round(100 * as.integer(tab[1L]) / n_sel, 1)
    }
  }

  list(
    n_selected = as.integer(n_sel),
    n_total = as.integer(n_total),
    pct_tissue = pct,
    top_cluster = top_cl,
    top_cluster_pct = top_pct,
    cluster_counts = cl_counts
  )
}
