# ==============================================================================
# tools/pkg_skeleton/R/raincloud_ridgeline.R
# OUT-4 Lot C (#7) : Raincloud (pure ggplot2 half-density + boxplot + jitter)
# and Ridgeline (ggridges) distribution plots.
# Note: ggdist is NOT installed in the local library; raincloud uses base
# stats::density() polygons + ggplot2 for zero new dependencies & offline use.
# ==============================================================================

#' Default colorblind-friendly palette for Lot C distribution plots
.ts_lotc_default_palette <- function(n) {
  base_pal <- c(
    "#1F77B4", "#D62728", "#2CA02C", "#9467BD",
    "#FF7F0E", "#17BECF", "#8C564B", "#E377C2"
  )
  if (n <= length(base_pal)) return(base_pal[seq_len(n)])
  grDevices::colorRampPalette(base_pal)(n)
}

#' Compute shifted half-density polygon coordinates per group (and optional facet)
.ts_raincloud_density_df <- function(df, value_col, group_col, feature_col = NULL,
                                     height = 0.38, y_offset = 0.08) {
  groups <- levels(df[[group_col]])
  if (is.null(groups)) groups <- unique(as.character(df[[group_col]]))
  feats <- if (!is.null(feature_col)) unique(as.character(df[[feature_col]])) else ".all"

  out <- list()
  idx <- 0L
  for (ft in feats) {
    sub_ft <- if (!is.null(feature_col)) {
      df[as.character(df[[feature_col]]) == ft, , drop = FALSE]
    } else {
      df
    }
    for (g_i in seq_along(groups)) {
      grp <- groups[g_i]
      vals <- sub_ft[[value_col]][as.character(sub_ft[[group_col]]) == grp]
      vals <- vals[is.finite(vals)]
      if (length(vals) == 0L) next
      if (length(unique(vals)) >= 2L && length(vals) >= 3L) {
        d <- stats::density(vals, n = 128L)
        x_seq <- d$x
        y_raw <- d$y
        y_max <- max(y_raw, na.rm = TRUE)
        y_scaled <- if (is.finite(y_max) && y_max > 0) (y_raw / y_max) * height else rep(0, length(y_raw))
      } else {
        m <- mean(vals)
        pad <- if (abs(m) > 0) abs(m) * 0.05 else 0.1
        x_seq <- c(m - pad, m, m + pad)
        y_scaled <- c(0, height * 0.5, 0)
      }
      base_y <- g_i + y_offset
      poly_df <- data.frame(
        x = c(x_seq[1L], x_seq, x_seq[length(x_seq)]),
        y = c(base_y, base_y + y_scaled, base_y),
        group_val = factor(grp, levels = groups),
        grp_idx = g_i,
        stringsAsFactors = FALSE
      )
      if (!is.null(feature_col)) {
        poly_df[[feature_col]] <- ft
      }
      idx <- idx + 1L
      out[[idx]] <- poly_df
    }
  }
  if (length(out) == 0L) return(data.frame())
  do.call(rbind, out)
}

#' Build a pure ggplot2 Raincloud plot (half-density + slim boxplot + jitter)
#'
#' @param df data.frame containing numeric values and group labels.
#' @param value_col Column name with numeric values.
#' @param group_col Column name with grouping factor/character.
#' @param feature_col Optional column name for faceting (e.g., gene symbol).
#' @param title Plot title.
#' @param subtitle Optional plot subtitle.
#' @param palette Optional character vector of fill colors.
#' @param show_points Logical; overlay jittered raw observations.
#' @param show_quantiles Logical; overlay median diamond markers.
#' @return A `ggplot` object.
ts_raincloud_plot <- function(df,
                              value_col = "value",
                              group_col = "group",
                              feature_col = NULL,
                              title = "Raincloud Distribution",
                              subtitle = NULL,
                              palette = NULL,
                              show_points = TRUE,
                              show_quantiles = TRUE,
                              x_label = value_col) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("ts_raincloud_plot: `df` must be a non-empty data.frame.", call. = FALSE)
  }
  req_cols <- c(value_col, group_col)
  if (!is.null(feature_col)) req_cols <- c(req_cols, feature_col)
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0L) {
    stop(sprintf("ts_raincloud_plot: missing column(s): %s", paste(missing_cols, collapse = ", ")),
         call. = FALSE)
  }

  work <- df
  work[[value_col]] <- suppressWarnings(as.numeric(work[[value_col]]))
  work <- work[is.finite(work[[value_col]]) & !is.na(work[[group_col]]), , drop = FALSE]
  if (nrow(work) == 0L) {
    stop("ts_raincloud_plot: no finite values remaining after filtering.", call. = FALSE)
  }

  grp_levels <- if (is.factor(work[[group_col]])) {
    droplevels(work[[group_col]])
  } else {
    factor(as.character(work[[group_col]]), levels = unique(as.character(work[[group_col]])))
  }
  work[[group_col]] <- grp_levels
  work$.grp_idx <- as.numeric(grp_levels)
  work$.val <- work[[value_col]]
  work$.grp <- grp_levels

  lvl_names <- levels(grp_levels)
  cols <- if (!is.null(palette) && length(palette) >= length(lvl_names)) {
    palette[seq_along(lvl_names)]
  } else {
    .ts_lotc_default_palette(length(lvl_names))
  }
  names(cols) <- lvl_names

  dens_df <- .ts_raincloud_density_df(work, ".val", ".grp", feature_col = feature_col,
                                      height = 0.36, y_offset = 0.10)

  p <- ggplot2::ggplot(work, ggplot2::aes(x = .val, y = .grp_idx, fill = .grp, colour = .grp))

  if (nrow(dens_df) > 0L) {
    p <- p + ggplot2::geom_polygon(
      data = dens_df,
      ggplot2::aes(x = x, y = y, fill = group_val, colour = group_val,
                   group = interaction(group_val, grp_idx)),
      alpha = 0.62,
      linewidth = 0.5,
      inherit.aes = FALSE
    )
  }

  p <- p + ggplot2::geom_boxplot(
    ggplot2::aes(group = .grp),
    width = 0.12,
    outlier.shape = NA,
    alpha = 0.35,
    colour = "#212529",
    linewidth = 0.45,
    orientation = "y"
  )

  if (isTRUE(show_points)) {
    set.seed(42L)
    work$.pt_y <- work$.grp_idx - 0.14 + stats::runif(nrow(work), -0.07, 0.07)
    p <- p + ggplot2::geom_point(
      data = work,
      ggplot2::aes(x = .val, y = .pt_y, colour = .grp),
      alpha = 0.55,
      size = 1.4,
      inherit.aes = FALSE
    )
  }

  if (isTRUE(show_quantiles)) {
    med_grp <- if (!is.null(feature_col)) {
      stats::aggregate(work$.val, by = list(.grp = work$.grp, .feat = work[[feature_col]]),
                       FUN = stats::median, na.rm = TRUE)
    } else {
      stats::aggregate(work$.val, by = list(.grp = work$.grp),
                       FUN = stats::median, na.rm = TRUE)
    }
    names(med_grp)[ncol(med_grp)] <- ".med"
    med_grp$.grp_idx <- as.numeric(med_grp$.grp)
    if (!is.null(feature_col)) names(med_grp)[names(med_grp) == ".feat"] <- feature_col
    p <- p + ggplot2::geom_point(
      data = med_grp,
      ggplot2::aes(x = .med, y = .grp_idx),
      shape = 23,
      size = 2.6,
      fill = "#FFFFFF",
      colour = "#212529",
      stroke = 0.8,
      inherit.aes = FALSE
    )
  }

  p <- p +
    ggplot2::scale_y_continuous(breaks = seq_along(lvl_names), labels = lvl_names) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::labs(title = title, subtitle = subtitle, x = x_label, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "none")

  if (!is.null(feature_col) && length(unique(as.character(work[[feature_col]]))) > 1L) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", feature_col)), scales = "free_x")
  }
  p
}

#' Build a Ridgeline distribution plot using ggridges
#'
#' @param df data.frame containing numeric values and group labels.
#' @param value_col Column name with numeric values.
#' @param group_col Column name with grouping factor/character.
#' @param title Plot title.
#' @param subtitle Optional plot subtitle.
#' @param quantile_lines Logical; draw median quantile line per ridge.
#' @param palette Optional character vector of fill colors.
#' @return A `ggplot` object.
ts_ridgeline_plot <- function(df,
                              value_col = "value",
                              group_col = "group",
                              title = "Ridgeline Distribution",
                              subtitle = NULL,
                              quantile_lines = TRUE,
                              palette = NULL,
                              x_label = value_col) {
  if (!requireNamespace("ggridges", quietly = TRUE)) {
    stop("ts_ridgeline_plot: package 'ggridges' is required.", call. = FALSE)
  }
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("ts_ridgeline_plot: `df` must be a non-empty data.frame.", call. = FALSE)
  }
  missing_cols <- setdiff(c(value_col, group_col), names(df))
  if (length(missing_cols) > 0L) {
    stop(sprintf("ts_ridgeline_plot: missing column(s): %s", paste(missing_cols, collapse = ", ")),
         call. = FALSE)
  }

  work <- df
  work[[value_col]] <- suppressWarnings(as.numeric(work[[value_col]]))
  work <- work[is.finite(work[[value_col]]) & !is.na(work[[group_col]]), , drop = FALSE]
  if (nrow(work) == 0L) {
    stop("ts_ridgeline_plot: no finite values remaining after filtering.", call. = FALSE)
  }

  grp_levels <- if (is.factor(work[[group_col]])) {
    levels(droplevels(work[[group_col]]))
  } else {
    unique(as.character(work[[group_col]]))
  }
  work$.val <- work[[value_col]]
  work$.grp <- factor(as.character(work[[group_col]]), levels = grp_levels)

  cols <- if (!is.null(palette) && length(palette) >= length(grp_levels)) {
    palette[seq_along(grp_levels)]
  } else {
    .ts_lotc_default_palette(length(grp_levels))
  }
  names(cols) <- grp_levels

  ggplot2::ggplot(work, ggplot2::aes(x = .val, y = .grp, fill = .grp)) +
    ggridges::geom_density_ridges(
      quantile_lines = isTRUE(quantile_lines),
      quantiles = 2,
      alpha = 0.78,
      scale = 1.2,
      colour = "#212529",
      linewidth = 0.4
    ) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::labs(title = title, subtitle = subtitle, x = x_label, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "none")
}
