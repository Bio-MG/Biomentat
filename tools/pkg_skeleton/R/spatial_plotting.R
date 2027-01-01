# =============================================================================
# tools/pkg_skeleton/R/spatial_plotting.R — Spatial visualization rendering helpers
# =============================================================================
# Extracted from modules/spatial/mod_spatial_viz.R (Block 6 refactor).
# Pure rendering functions: no Shiny reactivity, no module namespace.
# Called by mod_spatial_viz_server() and potentially by report/export code.
#
# Depends on: R/palettes.R (spatial_discrete_colors, spatial_continuous_scale,
#             spatial_diverging_scale, spatial_color_ramp_hex),
#             ggplot2, plotly, scattermore (optional).
# Sourced in app.R AFTER R/palettes.R and tools/pkg_skeleton/R/spatial_io.R,
# BEFORE modules/spatial/*.R.
# =============================================================================

get_available_resolutions <- function(hist_data) {
  if (is.null(hist_data)) return(character(0))
  
  # Cas 1 : structure avec une liste "images"
  if (!is.null(hist_data$images) && is.list(hist_data$images)) {
    return(names(hist_data$images))
  }
  
  # Cas 2 : éléments de premier niveau qui contiennent un raster ou rgba
  candidates <- names(hist_data)[
    vapply(hist_data, function(x) {
      is.list(x) && any(c("raster", "rgba") %in% names(x))
    }, logical(1))
  ]
  if (length(candidates) > 0) return(candidates)
  
  # Cas 3 : noms connus (fallback)
  known <- c("lowres", "hires")
  known <- known[known %in% names(hist_data)]
  if (length(known) > 0) return(known)
  
  character(0)
}

make_plotly_histology_image <- function(hist_ov, opacity = 0.7) {
  if (
    is.null(hist_ov) ||
    is.null(hist_ov$data_uri) ||
    !nzchar(hist_ov$data_uri) ||
    is.null(hist_ov$bounds)
  ) {
    return(NULL)
  }
  
  b <- hist_ov$bounds
  
  xmin <- b$x[1L]
  xmax <- b$x[2L]
  ymin <- b$y[1L]
  ymax <- b$y[2L]
  
  # Les points utilisent y_display = -y.
  # Les coordonnées de l'image Plotly doivent couvrir [-ymax, -ymin].
  # Avec yanchor = "bottom", y est le bord inférieur de l'image.
  list(
    source = hist_ov$data_uri,
    xref = "x",
    yref = "y",
    x = xmin,
    y = -ymax,
    sizex = xmax - xmin,
    sizey = ymax - ymin,
    xanchor = "left",
    yanchor = "bottom",
    sizing = "stretch",
    opacity = opacity,
    layer = "below"
  )
}

compute_spatial_ranges <- function(df_all, hist_ov = NULL, show_hist = FALSE) {
  x_vals <- df_all$x
  y_vals <- -df_all$y
  
  if (
    isTRUE(show_hist) &&
    !is.null(hist_ov) &&
    !is.null(hist_ov$bounds)
  ) {
    xmin <- hist_ov$bounds$x[1L]
    xmax <- hist_ov$bounds$x[2L]
    ymin <- hist_ov$bounds$y[1L]
    ymax <- hist_ov$bounds$y[2L]
    
    # FIX (audit step 3.12): a resolution switch can momentarily produce
    # non-finite or degenerate bounds (0-width/height) while the new
    # histology_overlay() is recomputing -- feeding those into
    # coord_fixed() crashed the static PNG preview (graphics::plot.new
    # error reported by user). Skip the histology contribution to the
    # range for that one frame rather than propagating garbage; the
    # points' own bounds are always used as a safe minimum.
    bounds_ok <- all(is.finite(c(xmin, xmax, ymin, ymax))) && xmax > xmin && ymax > ymin
    if (bounds_ok) {
      x_vals <- c(x_vals, xmin, xmax)
      y_vals <- c(y_vals, -ymax, -ymin)
    }
  }
  
  list(
    x = range(x_vals, na.rm = TRUE),
    y = range(y_vals, na.rm = TRUE)
  )
}

is_valid_histology_overlay <- function(hist_ov) {
  if (is.null(hist_ov) || is.null(hist_ov$bounds) || is.null(hist_ov$rgba)) {
    return(FALSE)
  }
  
  b <- hist_ov$bounds
  rgba_dim <- dim(hist_ov$rgba)
  
  if (
    length(rgba_dim) != 3L ||
    rgba_dim[1L] < 1L ||
    rgba_dim[2L] < 1L ||
    rgba_dim[3L] < 3L
  ) {
    return(FALSE)
  }
  
  if (
    is.null(b$x) ||
    is.null(b$y) ||
    length(b$x) != 2L ||
    length(b$y) != 2L
  ) {
    return(FALSE)
  }
  
  all(is.finite(c(b$x, b$y))) &&
    b$x[2L] > b$x[1L] &&
    b$y[2L] > b$y[1L]
}

safe_static_histology_raster <- function(hist_ov, max_pixels = 25000000L) {
  if (!is_valid_histology_overlay(hist_ov)) {
    return(NULL)
  }
  
  rgba <- hist_ov$rgba
  image_dim <- dim(rgba)
  n_pixels <- as.double(image_dim[1L]) * as.double(image_dim[2L])
  
  # Avoid allocating a very large character raster in RAM.
  if (!is.finite(n_pixels) || n_pixels < 1 || n_pixels > max_pixels) {
    return(NULL)
  }
  
  tryCatch({
    red <- pmin(1, pmax(0, rgba[, , 1L]))
    green <- pmin(1, pmax(0, rgba[, , 2L]))
    blue <- pmin(1, pmax(0, rgba[, , 3L]))
    
    alpha <- if (image_dim[3L] >= 4L) {
      pmin(1, pmax(0, rgba[, , 4L]))
    } else {
      matrix(1, nrow = image_dim[1L], ncol = image_dim[2L])
    }
    
    grDevices::as.raster(
      grDevices::rgb(
        red = as.vector(red),
        green = as.vector(green),
        blue = as.vector(blue),
        alpha = as.vector(alpha)
      )
    ) |>
      matrix(nrow = image_dim[1L], ncol = image_dim[2L])
  }, error = function(e) {
    NULL
  })
}

safe_plot_range <- function(x, fallback = c(0, 1)) {
  out <- suppressWarnings(range(x[is.finite(x)], na.rm = TRUE))
  
  if (length(out) != 2L || !all(is.finite(out))) {
    return(fallback)
  }
  
  if (identical(out[1L], out[2L])) {
    delta <- max(abs(out[1L]) * 0.02, 1)
    out <- out + c(-delta, delta)
  }
  
  out
}

build_histology_debug_text <- function(hist_ov) {
  if (is.null(hist_ov)) return("Histology overlay = NULL")
  d <- hist_ov$diag
  paste0(
    "Histology debug | data_uri: ", !is.null(hist_ov$data_uri),
    " | raster dims: ", paste(dim(hist_ov$raster_obj), collapse = " x "),
    " | x=[", paste(round(hist_ov$bounds$x, 2), collapse = ", "), "]",
    " | y=[", paste(round(hist_ov$bounds$y, 2), collapse = ", "), "]",
    if (!is.null(d)) {
      sprintf(
        " | pct_near_white=%.1f%% | n_unique_colors=%d | mean_rgb=[%s]",
        d$pct_near_white, d$n_unique_colors, paste(d$mean_rgb, collapse = ",")
      )
    } else ""
  )
}

.esc_js <- function(x) gsub("'", "\\'", x, fixed = TRUE)

scale_alpha_by_value <- function(v, alpha_range = c(0.15, 1)) {
  rng <- suppressWarnings(range(v[is.finite(v)]))
  if (!all(is.finite(rng)) || diff(rng) == 0) return(rep(alpha_range[2], length(v)))
  norm <- (v - rng[1]) / diff(rng)
  norm[!is.finite(norm)] <- 0
  alpha_range[1] + norm * diff(alpha_range)
}

sort_cluster_labels <- function(x) {
  x <- unique(stats::na.omit(as.character(x)))
  if (length(x) == 0) return(x)
  if (all(grepl("^[0-9]+$", x))) x[order(as.integer(x))] else sort(x)
}

#' BK-04 : borner un vecteur numérique aux quantiles (q1-q99 par défaut)
#'
#' @param values Vecteur (numérique ou non ; inchangé si non numérique ou si
#'   `clip_quantiles` est FALSE).
#' @param clip_quantiles Logique (défaut `FALSE`) : active le bornage.
#' @param probs Paire de probabilités `(low, high)` dans `[0, 1]`.
#' @return Vecteur de même longueur avec les valeurs finies hors `[q_low, q_high]`
#'   ramenées aux bornes (NA/Inf conservés).
spatial_clip_quantile_values <- function(values, clip_quantiles = FALSE,
                                         probs = c(0.01, 0.99)) {
  if (!isTRUE(clip_quantiles) || !is.numeric(values)) {
    return(values)
  }
  q <- if (exists("ts_clip_quantile_limits", mode = "function")) {
    ts_clip_quantile_limits(values, probs = probs)
  } else {
    fin_vals <- as.numeric(values[is.finite(values)])
    if (length(fin_vals) < 2L) NULL else {
      qs <- as.numeric(stats::quantile(fin_vals, probs = probs, na.rm = TRUE, names = FALSE))
      if (length(qs) == 2L && all(is.finite(qs)) && qs[1L] < qs[2L]) qs else NULL
    }
  }
  if (is.null(q)) return(values)
  fin <- is.finite(values)
  values[fin & values < q[1L]] <- q[1L]
  values[fin & values > q[2L]] <- q[2L]
  values
}

# =============================================================================
# SOTA A-Tier Wave 1 — Spatial Visualization & Leiden Heatmap Helpers
#   - A-SP-06 (TissUUmaps 4):      Point Z-order by table column
#   - A-SP-16 (SpatialData.js):    Transform-aware dynamic scale bar
#   - A-SP-17 (Vizgen Vizualizer): Normalized vs Z-scored Leiden heatmap
# =============================================================================

.sp_plot_stop <- function(msg) {
  errorCondition(msg, class = "spatial_plotting_error")
}

.sp_plot_theme <- function(theme_choice = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(theme_choice, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

# -----------------------------------------------------------------------------
# A-SP-06 — Point Z-order by table column (TissUUmaps 4)
# -----------------------------------------------------------------------------

#' Order spatial point rows by a table column to control Z-order (draw order)
#'
#' Both `plotly` and `ggplot2`/`scattermore` draw points sequentially from row 1
#' (bottom) to row N (top). Ordering ascending places the highest values on top;
#' ordering descending places the lowest values on top. Missing/non-finite
#' values are placed cleanly in the back (drawn first) or front (drawn last).
#'
#' @param df Data frame of spatial points.
#' @param z_col Optional column name in `df` (`NULL`, `""`, or `"none"` returns
#'   `df` unchanged).
#' @param direction `"asc"` (default: highest drawn on top) or `"desc"` (lowest
#'   drawn on top).
#' @param na_position `"back"` (default: NAs drawn first, underneath valid
#'   points) or `"front"` (NAs drawn last).
#' @return Reordered copy of `df` with attributes `z_order_col` and `z_order_dir`.
ts_spatial_order_points <- function(df,
                                    z_col = NULL,
                                    direction = c("asc", "desc"),
                                    na_position = c("back", "front")) {
  if (!is.data.frame(df)) {
    stop(.sp_plot_stop("'df' must be a data.frame."))
  }
  direction <- match.arg(direction)
  na_position <- match.arg(na_position)

  if (is.null(z_col) || length(z_col) != 1L || is.na(z_col)) {
    return(df)
  }
  z_col <- trimws(as.character(z_col))
  if (!nzchar(z_col) || identical(z_col, "none")) {
    return(df)
  }
  if (!(z_col %in% colnames(df))) {
    stop(.sp_plot_stop(sprintf("Z-order column '%s' not found in data.frame.", z_col)))
  }
  n <- nrow(df)
  if (n <= 1L) {
    attr(df, "z_order_col") <- z_col
    attr(df, "z_order_dir") <- direction
    return(df)
  }

  v <- df[[z_col]]
  na_last <- identical(na_position, "front")
  dec <- identical(direction, "desc")

  ord <- if (is.numeric(v) || is.integer(v) || is.logical(v)) {
    vn <- as.numeric(v)
    vn[!is.finite(vn)] <- NA_real_
    order(vn, decreasing = dec, na.last = na_last, method = "radix")
  } else {
    vc <- as.character(v)
    vc[!nzchar(vc)] <- NA_character_
    lv <- sort_cluster_labels(vc)
    rk <- match(vc, lv)
    order(rk, decreasing = dec, na.last = na_last, method = "radix")
  }

  out <- df[ord, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "z_order_col") <- z_col
  attr(out, "z_order_dir") <- direction
  out
}

# -----------------------------------------------------------------------------
# A-SP-16 — Transform-aware dynamic scale bar (SpatialData.js)
# -----------------------------------------------------------------------------

#' Extract rotation- and translation-invariant linear scale factor from a 2D transform
#'
#' Accepts a 3x3 homogeneous affine matrix, a `ts_spatial_coordsys_registry`
#' object (paired with `target_sys`), a numeric scalar scale factor, or `NULL`
#' (identity scale `1.0`).
#'
#' @param transform Optional 3x3 affine matrix, `ts_spatial_coordsys_registry`,
#'   or positive finite numeric scalar.
#' @param target_sys Coordinate system name when `transform` is a registry.
#' @param axis `"x"` (column-1 norm, default for horizontal scale bar), `"y"`
#'   (column-2 norm), or `"mean"` (geometric mean `sqrt(|det(A)|)`).
#' @return Positive finite numeric scalar linear scale factor.
ts_spatial_transform_scale_factor <- function(transform = NULL,
                                              target_sys = NULL,
                                              axis = c("x", "y", "mean")) {
  axis <- match.arg(axis)
  if (is.null(transform)) return(1.0)

  if (inherits(transform, "ts_spatial_coordsys_registry")) {
    if (is.null(target_sys) || !is.character(target_sys) || length(target_sys) != 1L ||
        !(target_sys %in% transform$systems)) {
      stop(.sp_plot_stop("Valid 'target_sys' is required when 'transform' is a coordsys registry."))
    }
    transform <- transform$transforms[[target_sys]]
  }

  if (is.numeric(transform) && !is.matrix(transform)) {
    if (length(transform) != 1L || !is.finite(transform) || transform <= 0) {
      stop(.sp_plot_stop("Numeric 'transform' scale factor must be a single positive finite value."))
    }
    return(as.numeric(transform))
  }

  if (!is.matrix(transform) || !is.numeric(transform) ||
      !identical(dim(transform), c(3L, 3L)) || any(!is.finite(transform))) {
    stop(.sp_plot_stop("'transform' must be NULL, a positive scalar, a 3x3 numeric matrix, or a coordsys registry."))
  }

  A <- transform[1:2, 1:2, drop = FALSE]
  sc <- switch(
    axis,
    x = sqrt(sum(A[, 1L]^2)),
    y = sqrt(sum(A[, 2L]^2)),
    mean = sqrt(abs(A[1L, 1L] * A[2L, 2L] - A[1L, 2L] * A[2L, 1L]))
  )
  if (!is.finite(sc) || sc <= 0) {
    stop(.sp_plot_stop("Degenerate affine transform has zero linear scale."))
  }
  as.numeric(sc)
}

.sp_nice_scale_length <- function(raw_len) {
  if (!is.finite(raw_len) || raw_len <= 0) return(1.0)
  exp10 <- floor(log10(raw_len))
  base <- 10^exp10
  frac <- raw_len / base
  nice <- if (frac < 1.5) 1 else if (frac < 3.5) 2 else if (frac < 7.5) 5 else 10
  nice * base
}

.sp_format_scale_unit <- function(phys_len, unit) {
  val <- phys_len
  u <- unit
  if (identical(unit, "nm") && val >= 1000) {
    val <- val / 1000
    u <- "um"
  }
  if (identical(u, "um") && val >= 1000) {
    val <- val / 1000
    u <- "mm"
  } else if (identical(u, "mm") && val < 1 && val >= 1e-3) {
    val <- val * 1000
    u <- "um"
  }
  u_disp <- if (identical(u, "um")) "\u00b5m" else u
  val_str <- if (abs(val - round(val)) < 1e-9) {
    sprintf("%.0f", round(val))
  } else {
    formatC(val, digits = 3, format = "fg", flag = "")
  }
  list(value = val, unit = u_disp, label = paste(val_str, u_disp))
}

#' Compute a transform-aware dynamic scale bar specification (A-SP-16)
#'
#' Computes a clean 1-2-5 physical scale bar anchored in displayed coordinates,
#' automatically accounting for 2D affine transforms (`transform`) and current
#' viewport bounds (`x_range`, `y_range`).
#'
#' @param x_range Length-2 numeric vector `c(xmin, xmax)` in displayed coords.
#' @param y_range Length-2 numeric vector `c(ymin, ymax)` in displayed coords.
#' @param units_per_coord Physical units per raw coordinate unit (e.g. µm/px).
#' @param unit Base unit string: `"um"` (default), `"mm"`, `"nm"`, or `"px"`.
#' @param transform Optional 3x3 affine matrix, `ts_spatial_coordsys_registry`,
#'   or positive numeric scale factor mapping raw -> displayed coordinates.
#' @param target_sys Coordinate system name when `transform` is a registry.
#' @param target_frac Target fraction of viewport width (default `0.18`).
#' @param position Corner anchor: `"bottomright"`, `"bottomleft"`,
#'   `"topright"`, or `"topleft"`.
#' @param pad_frac Corner margin fraction of viewport span (default `0.05`).
#' @return A `ts_spatial_scale_bar` list with segment & label coordinates.
ts_spatial_scale_bar_spec <- function(x_range,
                                      y_range,
                                      units_per_coord = 1.0,
                                      unit = c("um", "mm", "nm", "px"),
                                      transform = NULL,
                                      target_sys = NULL,
                                      target_frac = 0.18,
                                      position = c("bottomright", "bottomleft", "topright", "topleft"),
                                      pad_frac = 0.05) {
  unit <- match.arg(unit)
  position <- match.arg(position)

  if (!is.numeric(x_range) || length(x_range) != 2L || any(!is.finite(x_range)) ||
      !is.numeric(y_range) || length(y_range) != 2L || any(!is.finite(y_range))) {
    stop(.sp_plot_stop("'x_range' and 'y_range' must be length-2 finite numeric vectors."))
  }
  xr <- sort(as.numeric(x_range))
  yr <- sort(as.numeric(y_range))
  span_x <- xr[2L] - xr[1L]
  span_y <- yr[2L] - yr[1L]
  if (span_x <= 0 || span_y <= 0) {
    stop(.sp_plot_stop("'x_range' and 'y_range' must have strictly positive spans."))
  }
  if (!is.numeric(units_per_coord) || length(units_per_coord) != 1L ||
      !is.finite(units_per_coord) || units_per_coord <= 0) {
    stop(.sp_plot_stop("'units_per_coord' must be a single positive finite number."))
  }

  target_frac <- max(0.05, min(0.50, as.numeric(target_frac)[1L]))
  pad_frac <- max(0.01, min(0.20, as.numeric(pad_frac)[1L]))

  lin_scale <- ts_spatial_transform_scale_factor(transform, target_sys = target_sys, axis = "x")
  units_per_disp <- as.numeric(units_per_coord) / lin_scale
  raw_phys <- span_x * target_frac * units_per_disp
  phys_len <- .sp_nice_scale_length(raw_phys)
  bar_coords <- phys_len / units_per_disp

  # Keep bar strictly inside viewport even on extreme aspect ratios
  if (bar_coords > span_x * 0.65) {
    phys_len <- .sp_nice_scale_length(span_x * 0.25 * units_per_disp)
    bar_coords <- phys_len / units_per_disp
  }

  fmt <- .sp_format_scale_unit(phys_len, unit)
  px_pad <- span_x * pad_frac
  py_pad <- span_y * pad_frac

  is_right <- grepl("right$", position)
  is_top <- grepl("^top", position)

  x0 <- if (is_right) xr[2L] - px_pad - bar_coords else xr[1L] + px_pad
  x1 <- x0 + bar_coords
  y_bar <- if (is_top) yr[2L] - py_pad - 0.032 * span_y else yr[1L] + py_pad
  text_y <- if (is_top) y_bar + 0.022 * span_y else y_bar + 0.024 * span_y
  pad_box_x <- max(bar_coords * 0.14, span_x * 0.012)
  pad_box_y_bot <- span_y * 0.014
  pad_box_y_top <- span_y * 0.048

  structure(
    list(
      x0 = x0,
      x1 = x1,
      y0 = y_bar,
      y1 = y_bar,
      text_x = (x0 + x1) / 2,
      text_y = text_y,
      box_xmin = x0 - pad_box_x,
      box_xmax = x1 + pad_box_x,
      box_ymin = y_bar - pad_box_y_bot,
      box_ymax = y_bar + pad_box_y_top,
      bar_coords = bar_coords,
      physical_length = phys_len,
      display_value = fmt$value,
      display_unit = fmt$unit,
      label = fmt$label,
      linear_scale = lin_scale,
      units_per_coord = as.numeric(units_per_coord),
      units_per_disp_coord = units_per_disp,
      base_unit = unit,
      position = position
    ),
    class = c("ts_spatial_scale_bar", "list")
  )
}

#' Convert a `ts_spatial_scale_bar` spec to Plotly shapes & annotations (A-SP-16)
#'
#' @param spec Object returned by `ts_spatial_scale_bar_spec()`.
#' @param color Line and text color (default `"#111827"`).
#' @param bg_color Semi-transparent backdrop fill (default `"rgba(255,255,255,0.82)"`).
#' @return List with `shapes` and `annotations` ready for `plotly::layout()`.
ts_spatial_scale_bar_plotly <- function(spec,
                                        color = "#111827",
                                        bg_color = "rgba(255,255,255,0.82)") {
  if (!inherits(spec, "ts_spatial_scale_bar")) {
    stop(.sp_plot_stop("'spec' must be created by ts_spatial_scale_bar_spec()."))
  }
  shapes <- list(
    list(
      type = "rect",
      xref = "x", yref = "y",
      x0 = spec$box_xmin, x1 = spec$box_xmax,
      y0 = spec$box_ymin, y1 = spec$box_ymax,
      fillcolor = bg_color,
      line = list(color = "rgba(15,23,42,0.18)", width = 0.8),
      layer = "above",
      name = "ts_scalebar_bg"
    ),
    list(
      type = "line",
      xref = "x", yref = "y",
      x0 = spec$x0, x1 = spec$x1,
      y0 = spec$y0, y1 = spec$y1,
      line = list(color = color, width = 3.5),
      layer = "above",
      name = "ts_scalebar_line"
    )
  )
  annotations <- list(
    list(
      x = spec$text_x,
      y = spec$text_y,
      xref = "x", yref = "y",
      text = paste0("<b>", spec$label, "</b>"),
      showarrow = FALSE,
      yanchor = "bottom",
      font = list(size = 11, color = color),
      name = "ts_scalebar_label"
    )
  )
  list(shapes = shapes, annotations = annotations)
}

#' Convert a `ts_spatial_scale_bar` spec to ggplot2 annotation layers (A-SP-16)
#'
#' @param spec Object returned by `ts_spatial_scale_bar_spec()`.
#' @param color Line and text color (default `"#111827"`).
#' @param bg_fill Backdrop fill color (default `"white"`).
#' @param text_size Label text size in mm (default `3.2`).
#' @return A list of `ggplot2` annotation layers (`+`-addable to any ggplot).
ts_spatial_scale_bar_ggplot <- function(spec,
                                        color = "#111827",
                                        bg_fill = "white",
                                        text_size = 3.2) {
  if (!inherits(spec, "ts_spatial_scale_bar")) {
    stop(.sp_plot_stop("'spec' must be created by ts_spatial_scale_bar_spec()."))
  }
  list(
    ggplot2::annotate(
      "rect",
      xmin = spec$box_xmin, xmax = spec$box_xmax,
      ymin = spec$box_ymin, ymax = spec$box_ymax,
      fill = bg_fill, alpha = 0.80, color = "#CBD5E1", linewidth = 0.25
    ),
    ggplot2::annotate(
      "segment",
      x = spec$x0, xend = spec$x1,
      y = spec$y0, yend = spec$y1,
      color = color, linewidth = 1.2
    ),
    ggplot2::annotate(
      "text",
      x = spec$text_x, y = spec$text_y,
      label = spec$label,
      color = color, size = text_size, fontface = "bold", vjust = 0
    )
  )
}

# -----------------------------------------------------------------------------
# A-SP-17 — Normalized vs Z-scored Leiden cluster heatmap (Vizgen Vizualizer)
# -----------------------------------------------------------------------------

#' Build cluster-by-gene expression matrix in Normalized or row Z-score mode (A-SP-17)
#'
#' Aggregates normalized expression across Leiden/spatial clusters and supports
#' instant switching between `"normalized"` (mean cluster expression) and
#' `"zscore"` (row-wise Z-score across clusters, clamped to `[-z_clip, z_clip]`).
#'
#' @param expr_mat Numeric matrix or sparse Matrix (genes x cells/spots).
#' @param cluster_labels Named vector of cluster labels matching `colnames(expr_mat)`,
#'   or unnamed vector of length `ncol(expr_mat)`.
#' @param genes Optional character vector of genes to display.
#' @param markers_df Optional marker table (`cluster`, `gene`, optional `avg_log2FC`).
#' @param top_n_per_cluster Integer top markers per cluster when `genes` is NULL.
#' @param mode `"zscore"` (default) or `"normalized"`.
#' @param z_clip Positive numeric Z-score symmetric clip limit (default `2.5`).
#' @return A `ts_spatial_cluster_heatmap` list with `matrix`, `normalized_matrix`,
#'   `zscore_matrix`, `long_df`, `mode`, `n_genes`, `n_clusters`, `cluster_sizes`,
#'   `gene_source`, and `z_clip`.
ts_spatial_cluster_heatmap_matrix <- function(expr_mat,
                                              cluster_labels,
                                              genes = NULL,
                                              markers_df = NULL,
                                              top_n_per_cluster = 5L,
                                              mode = c("zscore", "normalized"),
                                              z_clip = 2.5) {
  mode <- match.arg(mode)
  if (is.null(expr_mat) || is.null(dim(expr_mat)) || length(dim(expr_mat)) != 2L ||
      nrow(expr_mat) < 1L || ncol(expr_mat) < 1L) {
    stop(.sp_plot_stop("'expr_mat' must be a non-empty 2D numeric or sparse matrix."))
  }
  rn <- rownames(expr_mat)
  cn <- colnames(expr_mat)
  if (is.null(rn) || is.null(cn)) {
    stop(.sp_plot_stop("'expr_mat' must have non-null rownames (genes) and colnames (cells/spots)."))
  }
  if (is.null(cluster_labels) || length(cluster_labels) < 1L) {
    stop(.sp_plot_stop("'cluster_labels' must be a non-empty vector."))
  }

  if (is.null(names(cluster_labels))) {
    if (length(cluster_labels) != ncol(expr_mat)) {
      stop(.sp_plot_stop("Unnamed 'cluster_labels' must match ncol(expr_mat)."))
    }
    lbl_aligned <- as.character(cluster_labels)
    keep_cells <- !is.na(lbl_aligned) & nzchar(lbl_aligned)
    cell_idx <- which(keep_cells)
    lbl_vec <- lbl_aligned[cell_idx]
  } else {
    common_ids <- intersect(cn, names(cluster_labels))
    if (length(common_ids) < 1L) {
      stop(.sp_plot_stop("No overlapping cell/spot IDs between 'expr_mat' and 'cluster_labels'."))
    }
    lbl_sub <- as.character(cluster_labels[common_ids])
    valid <- !is.na(lbl_sub) & nzchar(lbl_sub)
    common_ids <- common_ids[valid]
    lbl_vec <- lbl_sub[valid]
    cell_idx <- match(common_ids, cn)
  }

  if (length(cell_idx) < 1L) {
    stop(.sp_plot_stop("No valid non-NA cluster labels aligned to 'expr_mat'."))
  }

  clusters <- sort_cluster_labels(lbl_vec)
  n_cl <- length(clusters)
  if (n_cl < 1L) {
    stop(.sp_plot_stop("At least 1 valid cluster is required."))
  }

  top_n_per_cluster <- max(1L, min(50L, as.integer(top_n_per_cluster)[1L]))
  z_clip <- if (is.numeric(z_clip) && length(z_clip) == 1L && is.finite(z_clip) && z_clip > 0) {
    as.numeric(z_clip)
  } else {
    2.5
  }

  gene_source <- "explicit"
  sel_genes <- character(0)
  if (!is.null(genes) && length(genes) > 0L) {
    sel_genes <- unique(intersect(as.character(genes), rn))
  } else if (is.data.frame(markers_df) && nrow(markers_df) > 0L &&
             all(c("cluster", "gene") %in% colnames(markers_df))) {
    gene_source <- "markers"
    mdf <- markers_df[as.character(markers_df$gene) %in% rn, , drop = FALSE]
    if ("avg_log2FC" %in% colnames(mdf)) {
      mdf <- mdf[order(match(as.character(mdf$cluster), clusters), -mdf$avg_log2FC), , drop = FALSE]
    }
    for (cl in clusters) {
      sub_g <- as.character(mdf$gene[as.character(mdf$cluster) == cl])
      sel_genes <- c(sel_genes, utils::head(unique(sub_g), top_n_per_cluster))
    }
    sel_genes <- unique(sel_genes)
  }

  # Compute cluster means on candidate gene set (or all genes if selecting top variable)
  if (length(sel_genes) == 0L) {
    gene_source <- "top_variable"
    all_means <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = n_cl,
                        dimnames = list(rn, clusters))
    for (j in seq_len(n_cl)) {
      cols_j <- cell_idx[lbl_vec == clusters[j]]
      all_means[, j] <- if (length(cols_j) == 1L) {
        as.numeric(expr_mat[, cols_j])
      } else {
        as.numeric(Matrix::rowMeans(expr_mat[, cols_j, drop = FALSE], na.rm = TRUE))
      }
    }
    row_vars <- if (n_cl >= 2L) {
      apply(all_means, 1L, function(r) {
        r <- r[is.finite(r)]
        if (length(r) < 2L) 0 else stats::var(r)
      })
    } else {
      abs(all_means[, 1L])
    }
    row_vars[!is.finite(row_vars)] <- 0
    k_pick <- min(nrow(all_means), max(top_n_per_cluster * max(1L, n_cl), 10L), 40L)
    top_idx <- utils::head(order(row_vars, decreasing = TRUE), k_pick)
    mean_mat <- all_means[top_idx, , drop = FALSE]
    sel_genes <- rownames(mean_mat)
  } else {
    g_idx <- match(sel_genes, rn)
    sub_m <- expr_mat[g_idx, cell_idx, drop = FALSE]
    mean_mat <- matrix(NA_real_, nrow = length(g_idx), ncol = n_cl,
                       dimnames = list(rn[g_idx], clusters))
    for (j in seq_len(n_cl)) {
      cols_j <- which(lbl_vec == clusters[j])
      mean_mat[, j] <- if (length(cols_j) == 1L) {
        as.numeric(sub_m[, cols_j])
      } else {
        as.numeric(Matrix::rowMeans(sub_m[, cols_j, drop = FALSE], na.rm = TRUE))
      }
    }
  }

  mean_mat[!is.finite(mean_mat)] <- 0

  # Row-wise Z-score across clusters (safe 0 when sd == 0 or n_clusters < 2)
  z_mat <- matrix(0, nrow = nrow(mean_mat), ncol = ncol(mean_mat),
                  dimnames = dimnames(mean_mat))
  if (n_cl >= 2L) {
    for (i in seq_len(nrow(mean_mat))) {
      r <- mean_mat[i, ]
      sd_r <- stats::sd(r)
      if (is.finite(sd_r) && sd_r > 1e-12) {
        z_row <- (r - mean(r)) / sd_r
        z_mat[i, ] <- pmax(-z_clip, pmin(z_clip, z_row))
      }
    }
  }

  disp_mat <- if (identical(mode, "zscore")) z_mat else mean_mat
  cl_sizes <- stats::setNames(
    vapply(clusters, function(cl) sum(lbl_vec == cl), integer(1L)),
    clusters
  )

  # Order genes by peak cluster (clean diagonal block structure)
  peak_cl <- apply(disp_mat, 1L, which.max)
  gene_ord <- order(peak_cl, -apply(disp_mat, 1L, max))
  mean_mat <- mean_mat[gene_ord, , drop = FALSE]
  z_mat <- z_mat[gene_ord, , drop = FALSE]
  disp_mat <- disp_mat[gene_ord, , drop = FALSE]
  ord_genes <- rownames(disp_mat)

  long_df <- data.frame(
    gene = rep(ord_genes, times = n_cl),
    cluster = rep(clusters, each = length(ord_genes)),
    mean_expr = as.vector(mean_mat),
    z_score = as.vector(z_mat),
    value = as.vector(disp_mat),
    stringsAsFactors = FALSE
  )
  long_df$gene <- factor(long_df$gene, levels = rev(ord_genes))
  long_df$cluster <- factor(long_df$cluster, levels = clusters)

  structure(
    list(
      matrix = disp_mat,
      normalized_matrix = mean_mat,
      zscore_matrix = z_mat,
      long_df = long_df,
      mode = mode,
      n_genes = length(ord_genes),
      n_clusters = n_cl,
      cluster_sizes = cl_sizes,
      gene_source = gene_source,
      z_clip = z_clip
    ),
    class = c("ts_spatial_cluster_heatmap", "list")
  )
}

#' Plot a Leiden cluster heatmap in Normalized or Z-score mode (A-SP-17)
#'
#' @param hm_obj Object returned by `ts_spatial_cluster_heatmap_matrix()`.
#' @param palette Optional vector of fill colors.
#' @param show_values Logical; overlay numeric cell labels (default `FALSE`).
#' @param theme_choice Biomentat theme identifier (default `"minimal"`).
#' @param base_size Base font size (default `11`).
#' @param tr Optional translation function `function(key) ...`.
#' @return A `ggplot` object.
ts_plot_spatial_cluster_heatmap <- function(hm_obj,
                                            palette = NULL,
                                            show_values = FALSE,
                                            theme_choice = "minimal",
                                            base_size = 11,
                                            tr = NULL) {
  if (!inherits(hm_obj, "ts_spatial_cluster_heatmap") || !is.data.frame(hm_obj$long_df)) {
    stop(.sp_plot_stop("'hm_obj' must be created by ts_spatial_cluster_heatmap_matrix()."))
  }
  tr_fn <- if (is.function(tr)) tr else function(x) x
  df <- hm_obj$long_df
  is_z <- identical(hm_obj$mode, "zscore")

  x_labs <- stats::setNames(
    sprintf("%s\n(n=%d)", names(hm_obj$cluster_sizes), as.integer(hm_obj$cluster_sizes)),
    names(hm_obj$cluster_sizes)
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$cluster, y = .data$gene, fill = .data$value)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.25)

  if (isTRUE(show_values)) {
    df$val_lbl <- sprintf("%.2f", df$value)
    p <- p + ggplot2::geom_text(
      data = df,
      ggplot2::aes(x = .data$cluster, y = .data$gene, label = .data$val_lbl),
      size = 2.6, color = "#0F172A"
    )
  }

  if (is_z) {
    lim <- c(-hm_obj$z_clip, hm_obj$z_clip)
    cols <- if (!is.null(palette) && length(palette) >= 3L) palette else c("#2166AC", "#F7F7F7", "#B2182B")
    p <- p + ggplot2::scale_fill_gradient2(
      low = cols[1L], mid = cols[2L], high = cols[3L],
      midpoint = 0, limits = lim, oob = scales::squish,
      name = tr_fn("Z-score (ligne)")
    )
  } else {
    cols <- if (!is.null(palette) && length(palette) >= 2L) palette else c("#F8FAFC", "#38BDF8", "#1E3A8A")
    p <- p + ggplot2::scale_fill_gradientn(
      colours = cols,
      name = tr_fn("Expr. normalisée")
    )
  }

  mode_label <- if (is_z) tr_fn("Z-score (par gène)") else tr_fn("Normalisée (moyenne)")
  p +
    ggplot2::scale_x_discrete(labels = x_labs) +
    ggplot2::labs(
      title = tr_fn("Heatmap des clusters Leiden"),
      subtitle = sprintf("%s · %d gènes · %d clusters", mode_label, hm_obj$n_genes, hm_obj$n_clusters),
      x = tr_fn("Cluster"),
      y = NULL
    ) +
    .sp_plot_theme(theme_choice, base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = if (hm_obj$n_clusters > 6L) 35 else 0,
                                          hjust = if (hm_obj$n_clusters > 6L) 1 else 0.5),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(size = max(9, base_size - 2), color = "grey35")
    )
}

# -----------------------------------------------------------------------------
# A-SP-01 (TissUUmaps 3) — Spot Inspector (Raw Patch & Channel Trace)
# -----------------------------------------------------------------------------

#' Crop a local histology image patch centered on spatial spot `(x, y)` (A-SP-01)
#'
#' Maps spatial coordinates into image pixel rows/columns using `hist_ov$bounds`
#' and safely clamps the crop window inside the RGBA array bounds. Returns `NULL`
#' cleanly when `hist_ov` is absent or invalid.
#'
#' @param hist_ov Validated histology overlay list (`rgba`, `bounds`).
#' @param x,y Finite numeric spot coordinates in full-resolution coordinate space.
#' @param radius_coords Positive half-width of the square crop in coordinate units.
#' @return `NULL` or a list(`raster`, `x_bounds`, `y_bounds`, `center_x`, `center_y`, `px_dim`).
ts_spatial_spot_patch <- function(hist_ov, x, y, radius_coords = 50) {
  if (!is_valid_histology_overlay(hist_ov)) return(NULL)
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      !is.numeric(y) || length(y) != 1L || !is.finite(y)) {
    return(NULL)
  }
  rad <- suppressWarnings(as.numeric(radius_coords)[1L])
  if (!is.finite(rad) || rad <= 0) rad <- 50

  rgba <- hist_ov$rgba
  d <- dim(rgba)
  nr <- d[1L]
  nc <- d[2L]
  bx <- hist_ov$bounds$x
  by <- hist_ov$bounds$y
  span_x <- bx[2L] - bx[1L]
  span_y <- by[2L] - by[1L]
  if (span_x <= 0 || span_y <= 0) return(NULL)

  fx0 <- max(0, min(1, (x - rad - bx[1L]) / span_x))
  fx1 <- max(0, min(1, (x + rad - bx[1L]) / span_x))
  fy0 <- max(0, min(1, (y - rad - by[1L]) / span_y))
  fy1 <- max(0, min(1, (y + rad - by[1L]) / span_y))

  c0 <- max(1L, min(nc, as.integer(floor(fx0 * nc)) + 1L))
  c1 <- max(c0, min(nc, as.integer(ceiling(fx1 * nc))))
  r0 <- max(1L, min(nr, as.integer(floor(fy0 * nr)) + 1L))
  r1 <- max(r0, min(nr, as.integer(ceiling(fy1 * nr))))

  sub_rgba <- rgba[r0:r1, c0:c1, , drop = FALSE]
  sd <- dim(sub_rgba)
  if (sd[1L] < 1L || sd[2L] < 1L) return(NULL)

  red <- pmin(1, pmax(0, sub_rgba[, , 1L]))
  green <- pmin(1, pmax(0, sub_rgba[, , 2L]))
  blue <- pmin(1, pmax(0, sub_rgba[, , 3L]))
  alpha <- if (sd[3L] >= 4L) pmin(1, pmax(0, sub_rgba[, , 4L])) else matrix(1, nrow = sd[1L], ncol = sd[2L])
  ras <- matrix(
    grDevices::as.raster(grDevices::rgb(as.vector(red), as.vector(green), as.vector(blue), as.vector(alpha))),
    nrow = sd[1L], ncol = sd[2L]
  )

  list(
    raster = ras,
    x_bounds = c(bx[1L] + ((c0 - 1) / nc) * span_x, bx[1L] + (c1 / nc) * span_x),
    y_bounds = c(by[1L] + ((r0 - 1) / nr) * span_y, by[1L] + (r1 / nr) * span_y),
    center_x = as.numeric(x),
    center_y = as.numeric(y),
    px_dim = c(sd[1L], sd[2L])
  )
}

#' Assemble Spot Inspector payload (local patch, neighborhood & channel trace) (A-SP-01)
#'
#' @param spot_id Single character spot/cell ID present in `coords$id`.
#' @param coords Data frame with `id`, `x`, `y` columns.
#' @param expr_mat Optional numeric or sparse expression matrix (`genes x spots`).
#' @param qc_df Optional QC data.frame with `id` and numeric QC columns.
#' @param cluster_labels Optional named vector of cluster labels.
#' @param niche_labels Optional named vector of niche labels.
#' @param hist_ov Optional histology overlay list (`rgba`, `bounds`).
#' @param top_n_genes Integer max top expressed channels/genes to return (default `12L`).
#' @param patch_radius Optional half-width of crop/neighborhood window in coord units.
#' @return A `ts_spatial_spot_inspector` list.
ts_spatial_spot_inspector_data <- function(spot_id,
                                           coords,
                                           expr_mat = NULL,
                                           qc_df = NULL,
                                           cluster_labels = NULL,
                                           niche_labels = NULL,
                                           hist_ov = NULL,
                                           top_n_genes = 12L,
                                           patch_radius = NULL) {
  if (!is.character(spot_id) || length(spot_id) != 1L || !nzchar(trimws(spot_id))) {
    stop(.sp_plot_stop("'spot_id' must be a single non-empty character ID."))
  }
  if (!is.data.frame(coords) || !all(c("id", "x", "y") %in% colnames(coords)) || nrow(coords) < 1L) {
    stop(.sp_plot_stop("'coords' must be a non-empty data.frame with columns 'id', 'x', 'y'."))
  }
  idx <- match(spot_id, as.character(coords$id))
  if (is.na(idx)) {
    stop(.sp_plot_stop(sprintf("Spot ID '%s' not found in 'coords$id'.", spot_id)))
  }
  sx <- as.numeric(coords$x[idx])
  sy <- as.numeric(coords$y[idx])
  if (!is.finite(sx) || !is.finite(sy)) {
    stop(.sp_plot_stop(sprintf("Spot ID '%s' has non-finite spatial coordinates.", spot_id)))
  }

  span_x <- diff(safe_plot_range(coords$x))
  span_y <- diff(safe_plot_range(coords$y))
  rad <- if (is.null(patch_radius)) {
    max(1e-3, 0.06 * max(span_x, span_y))
  } else {
    r_in <- suppressWarnings(as.numeric(patch_radius)[1L])
    if (!is.finite(r_in) || r_in <= 0) max(1e-3, 0.06 * max(span_x, span_y)) else r_in
  }

  dists <- sqrt((as.numeric(coords$x) - sx)^2 + (as.numeric(coords$y) - sy)^2)
  nb_keep <- is.finite(dists) & dists <= rad * 1.4
  neighbors_df <- data.frame(
    id = as.character(coords$id[nb_keep]),
    x = as.numeric(coords$x[nb_keep]),
    y = as.numeric(coords$y[nb_keep]),
    dist = dists[nb_keep],
    is_target = as.character(coords$id[nb_keep]) == spot_id,
    stringsAsFactors = FALSE
  )

  top_k <- max(1L, min(40L, as.integer(top_n_genes)[1L]))
  channel_df <- data.frame(
    channel = character(0),
    spot_value = numeric(0),
    tissue_mean = numeric(0),
    log2_ratio = numeric(0),
    stringsAsFactors = FALSE
  )

  if (!is.null(expr_mat) && !is.null(dim(expr_mat)) && length(dim(expr_mat)) == 2L &&
      nrow(expr_mat) > 0L && ncol(expr_mat) > 0L &&
      !is.null(rownames(expr_mat)) && !is.null(colnames(expr_mat)) &&
      (spot_id %in% colnames(expr_mat))) {
    col_j <- match(spot_id, colnames(expr_mat))
    vals <- as.numeric(expr_mat[, col_j])
    vals[!is.finite(vals)] <- 0
    ord <- utils::head(order(vals, decreasing = TRUE), top_k)
    sub_m <- expr_mat[ord, , drop = FALSE]
    t_mean <- as.numeric(Matrix::rowMeans(sub_m, na.rm = TRUE))
    t_mean[!is.finite(t_mean)] <- 0
    sp_v <- vals[ord]
    channel_df <- data.frame(
      channel = rownames(expr_mat)[ord],
      spot_value = sp_v,
      tissue_mean = t_mean,
      log2_ratio = log2((sp_v + 0.1) / (t_mean + 0.1)),
      stringsAsFactors = FALSE
    )
  }

  qc_vals <- list()
  if (is.data.frame(qc_df) && "id" %in% colnames(qc_df)) {
    qm <- match(spot_id, as.character(qc_df$id))
    if (!is.na(qm)) {
      for (col in setdiff(colnames(qc_df), "id")) {
        qc_vals[[col]] <- qc_df[[col]][qm]
      }
    }
  }

  cl_val <- if (!is.null(cluster_labels) && spot_id %in% names(cluster_labels)) {
    as.character(cluster_labels[[spot_id]])[1L]
  } else NA_character_
  ni_val <- if (!is.null(niche_labels) && spot_id %in% names(niche_labels)) {
    as.character(niche_labels[[spot_id]])[1L]
  } else NA_character_

  patch <- ts_spatial_spot_patch(hist_ov, sx, sy, radius_coords = rad)

  structure(
    list(
      spot_id = spot_id,
      x = sx,
      y = sy,
      patch_radius = rad,
      cluster = cl_val,
      niche = ni_val,
      qc = qc_vals,
      patch = patch,
      neighbors_df = neighbors_df,
      channel_df = channel_df
    ),
    class = c("ts_spatial_spot_inspector", "list")
  )
}

#' Plot composite Spot Inspector (raw patch / local neighborhood + channel trace) (A-SP-01)
#'
#' @param insp_obj Object returned by `ts_spatial_spot_inspector_data()`.
#' @param theme_choice Biomentat theme identifier (default `"minimal"`).
#' @param base_size Base font size (default `10`).
#' @param tr Optional translation function.
#' @return A `ggplot` or `patchwork` object.
ts_plot_spatial_spot_inspector <- function(insp_obj,
                                           theme_choice = "minimal",
                                           base_size = 10,
                                           tr = NULL) {
  if (!inherits(insp_obj, "ts_spatial_spot_inspector")) {
    stop(.sp_plot_stop("'insp_obj' must be created by ts_spatial_spot_inspector_data()."))
  }
  tr_fn <- if (is.function(tr)) tr else function(x) x
  nb <- insp_obj$neighbors_df
  nb$y_disp <- -nb$y
  rad <- insp_obj$patch_radius
  xr <- c(insp_obj$x - rad, insp_obj$x + rad)
  yr <- c(-(insp_obj$y + rad), -(insp_obj$y - rad))

  p_patch <- ggplot2::ggplot(nb, ggplot2::aes(x = .data$x, y = .data$y_disp))
  if (!is.null(insp_obj$patch) && !is.null(insp_obj$patch$raster)) {
    pb <- insp_obj$patch
    p_patch <- p_patch + ggplot2::annotation_raster(
      raster = pb$raster,
      xmin = pb$x_bounds[1L], xmax = pb$x_bounds[2L],
      ymin = -pb$y_bounds[2L], ymax = -pb$y_bounds[1L],
      interpolate = TRUE
    )
  }
  p_patch <- p_patch +
    ggplot2::geom_point(
      data = nb[!nb$is_target, , drop = FALSE],
      color = "#64748B", alpha = 0.6, size = 2.0
    ) +
    ggplot2::geom_point(
      data = nb[nb$is_target, , drop = FALSE],
      shape = 21, fill = "#F59E0B", color = "#111827", stroke = 1.0, size = 4.2
    ) +
    ggplot2::geom_vline(xintercept = insp_obj$x, linetype = "dashed", color = "#EF4444", linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = -insp_obj$y, linetype = "dashed", color = "#EF4444", linewidth = 0.35) +
    ggplot2::coord_fixed(xlim = xr, ylim = yr, expand = FALSE) +
    ggplot2::labs(
      title = tr_fn("Patch histologique / voisinage local"),
      subtitle = sprintf("%s (x=%.1f, y=%.1f%s)",
                         insp_obj$spot_id, insp_obj$x, insp_obj$y,
                         if (!is.na(insp_obj$cluster)) paste0(" · Cl ", insp_obj$cluster) else ""),
      x = "x", y = "-y"
    ) +
    .sp_plot_theme(theme_choice, base_size)

  ch <- insp_obj$channel_df
  if (is.data.frame(ch) && nrow(ch) > 0L) {
    ch$channel_f <- factor(ch$channel, levels = rev(ch$channel))
    p_trace <- ggplot2::ggplot(ch, ggplot2::aes(y = .data$channel_f)) +
      ggplot2::geom_segment(
        ggplot2::aes(x = 0, xend = .data$spot_value, yend = .data$channel_f),
        color = "#2563EB", linewidth = 1.4, alpha = 0.85
      ) +
      ggplot2::geom_point(ggplot2::aes(x = .data$spot_value), color = "#1D4ED8", size = 3.0) +
      ggplot2::geom_point(ggplot2::aes(x = .data$tissue_mean), shape = 4, color = "#DC2626", size = 2.8, stroke = 1.0) +
      ggplot2::labs(
        title = tr_fn("Canaux / gènes les plus exprimés"),
        subtitle = "Spot (blue) vs tissue mean (red x)",
        x = "Expression", y = NULL
      ) +
      .sp_plot_theme(theme_choice, base_size)
  } else {
    p_trace <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No expression channels loaded", color = "grey45") +
      .sp_plot_theme(theme_choice, base_size) +
      ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                     axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
  }

  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(p_patch, p_trace, ncol = 2L, widths = c(1.0, 1.25))
  } else {
    p_trace
  }
}

# -----------------------------------------------------------------------------
# A-SP-04 (TissUUmaps 3) — Feature Space 2D/3D <-> Tissue Linked Brushing
# -----------------------------------------------------------------------------

.sp_resolve_feature_vec <- function(feat_key, ids, expr_mat = NULL, qc_df = NULL, deconv_df = NULL) {
  if (!is.character(feat_key) || length(feat_key) != 1L || !nzchar(trimws(feat_key))) return(NULL)
  k <- trimws(feat_key)
  if (startsWith(k, "qc:") && is.data.frame(qc_df) && "id" %in% colnames(qc_df)) {
    col <- sub("^qc:", "", k)
    if (col %in% colnames(qc_df)) return(suppressWarnings(as.numeric(qc_df[[col]][match(ids, as.character(qc_df$id))])))
  }
  if (startsWith(k, "deconv:") && is.data.frame(deconv_df) && "id" %in% colnames(deconv_df)) {
    col <- sub("^deconv:", "", k)
    if (col %in% colnames(deconv_df)) return(suppressWarnings(as.numeric(deconv_df[[col]][match(ids, as.character(deconv_df$id))])))
  }
  g_key <- if (startsWith(k, "gene:")) sub("^gene:", "", k) else k
  if (!is.null(expr_mat) && !is.null(rownames(expr_mat)) && !is.null(colnames(expr_mat)) &&
      (g_key %in% rownames(expr_mat))) {
    cm <- match(ids, colnames(expr_mat))
    out <- rep(NA_real_, length(ids))
    ok <- !is.na(cm)
    if (any(ok)) out[ok] <- as.numeric(expr_mat[g_key, cm[ok]])
    return(out)
  }
  if (is.data.frame(qc_df) && "id" %in% colnames(qc_df) && (k %in% colnames(qc_df))) {
    return(suppressWarnings(as.numeric(qc_df[[k]][match(ids, as.character(qc_df$id))])))
  }
  if (is.data.frame(deconv_df) && "id" %in% colnames(deconv_df) && (k %in% colnames(deconv_df))) {
    return(suppressWarnings(as.numeric(deconv_df[[k]][match(ids, as.character(deconv_df$id))])))
  }
  NULL
}

#' Build a 2D or 3D Feature Space data frame aligned with tissue spots (A-SP-04)
#'
#' @param coords Data frame with `id`, `x`, `y`.
#' @param expr_mat Optional numeric/sparse expression matrix (`genes x spots`).
#' @param qc_df Optional QC data.frame with `id` and numeric metrics.
#' @param deconv_df Optional deconvolution data.frame with `id` and proportions.
#' @param cluster_labels Optional named vector of cluster labels.
#' @param x_feat,y_feat Feature identifiers (gene name, `qc:<col>`, `deconv:<col>`, `gene:<name>`).
#' @param z_feat Optional 3rd feature identifier (`NULL` or `"none"` = 2D mode).
#' @param selected_ids Optional character vector of currently brushed spot IDs.
#' @return A `ts_spatial_feature_space` list.
ts_spatial_feature_space_df <- function(coords,
                                        expr_mat = NULL,
                                        qc_df = NULL,
                                        deconv_df = NULL,
                                        cluster_labels = NULL,
                                        x_feat,
                                        y_feat,
                                        z_feat = NULL,
                                        selected_ids = character(0)) {
  if (!is.data.frame(coords) || !all(c("id", "x", "y") %in% colnames(coords)) || nrow(coords) < 1L) {
    stop(.sp_plot_stop("'coords' must be a non-empty data.frame with 'id', 'x', 'y'."))
  }
  ids <- as.character(coords$id)
  vx <- .sp_resolve_feature_vec(x_feat, ids, expr_mat = expr_mat, qc_df = qc_df, deconv_df = deconv_df)
  vy <- .sp_resolve_feature_vec(y_feat, ids, expr_mat = expr_mat, qc_df = qc_df, deconv_df = deconv_df)
  if (is.null(vx)) stop(.sp_plot_stop(sprintf("Feature x '%s' could not be resolved.", as.character(x_feat)[1L])))
  if (is.null(vy)) stop(.sp_plot_stop(sprintf("Feature y '%s' could not be resolved.", as.character(y_feat)[1L])))

  use_z <- !is.null(z_feat) && is.character(z_feat) && length(z_feat) == 1L &&
    nzchar(trimws(z_feat)) && !identical(trimws(z_feat), "none")
  vz <- if (use_z) {
    v <- .sp_resolve_feature_vec(z_feat, ids, expr_mat = expr_mat, qc_df = qc_df, deconv_df = deconv_df)
    if (is.null(v)) stop(.sp_plot_stop(sprintf("Feature z '%s' could not be resolved.", as.character(z_feat)[1L])))
    v
  } else NULL

  keep <- is.finite(coords$x) & is.finite(coords$y) & is.finite(vx) & is.finite(vy)
  if (use_z) keep <- keep & is.finite(vz)
  if (!any(keep)) stop(.sp_plot_stop("No spots have finite coordinates and feature values."))

  sel_set <- unique(as.character(selected_ids))
  cl_vec <- if (!is.null(cluster_labels)) as.character(cluster_labels[ids[keep]]) else rep("All", sum(keep))
  cl_vec[is.na(cl_vec) | !nzchar(cl_vec)] <- "NA"

  df <- data.frame(
    id = ids[keep],
    x = as.numeric(coords$x[keep]),
    y = as.numeric(coords$y[keep]),
    fx = vx[keep],
    fy = vy[keep],
    cluster = cl_vec,
    selected = ids[keep] %in% sel_set,
    stringsAsFactors = FALSE
  )
  if (use_z) df$fz <- vz[keep]

  structure(
    list(
      df = df,
      is_3d = use_z,
      x_label = sub("^(qc|deconv|gene):", "", trimws(x_feat)),
      y_label = sub("^(qc|deconv|gene):", "", trimws(y_feat)),
      z_label = if (use_z) sub("^(qc|deconv|gene):", "", trimws(z_feat)) else NULL,
      n_total = as.integer(nrow(df)),
      n_selected = as.integer(sum(df$selected))
    ),
    class = c("ts_spatial_feature_space", "list")
  )
}

#' Filter tissue spot IDs by a 2D or 3D axis-aligned Feature Space brush (A-SP-04)
#'
#' @param fs_obj Object returned by `ts_spatial_feature_space_df()`.
#' @param x_range,y_range,z_range Optional length-2 numeric `[min, max]` intervals.
#' @return Character vector of matched tissue spot IDs.
ts_spatial_feature_space_brush <- function(fs_obj,
                                           x_range = NULL,
                                           y_range = NULL,
                                           z_range = NULL) {
  if (!inherits(fs_obj, "ts_spatial_feature_space") || !is.data.frame(fs_obj$df)) {
    stop(.sp_plot_stop("'fs_obj' must be created by ts_spatial_feature_space_df()."))
  }
  df <- fs_obj$df
  keep <- rep(TRUE, nrow(df))
  if (is.numeric(x_range) && length(x_range) == 2L && all(is.finite(x_range))) {
    xr <- sort(x_range)
    keep <- keep & df$fx >= xr[1L] & df$fx <= xr[2L]
  }
  if (is.numeric(y_range) && length(y_range) == 2L && all(is.finite(y_range))) {
    yr <- sort(y_range)
    keep <- keep & df$fy >= yr[1L] & df$fy <= yr[2L]
  }
  if (isTRUE(fs_obj$is_3d) && "fz" %in% colnames(df) &&
      is.numeric(z_range) && length(z_range) == 2L && all(is.finite(z_range))) {
    zr <- sort(z_range)
    keep <- keep & df$fz >= zr[1L] & df$fz <= zr[2L]
  }
  as.character(df$id[keep])
}

#' Render linked 2D (lasso-enabled) or 3D Plotly Feature Space plot (A-SP-04)
#'
#' @param fs_obj Object returned by `ts_spatial_feature_space_df()`.
#' @param palette Optional named vector of cluster colors.
#' @param source Plotly event source ID for `plotly_selected` brushing.
#' @return A `plotly` htmlwidget object.
ts_plot_spatial_feature_space_plotly <- function(fs_obj,
                                                 palette = NULL,
                                                 source = "sp_feat_space_src") {
  if (!inherits(fs_obj, "ts_spatial_feature_space") || !is.data.frame(fs_obj$df)) {
    stop(.sp_plot_stop("'fs_obj' must be created by ts_spatial_feature_space_df()."))
  }
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop(.sp_plot_stop("plotly is required for ts_plot_spatial_feature_space_plotly()."))
  }
  df <- fs_obj$df
  has_sel <- any(df$selected)
  cl_lvls <- sort_cluster_labels(df$cluster)
  pal <- if (!is.null(palette) && length(palette) > 0L) {
    palette
  } else {
    stats::setNames(grDevices::hcl.colors(max(1L, length(cl_lvls)), "Dark 3"), cl_lvls)
  }

  alphas <- if (has_sel) ifelse(df$selected, 0.96, 0.14) else rep(0.82, nrow(df))
  hex_vec <- unname(pal[as.character(df$cluster)])
  hex_vec[is.na(hex_vec) | !nzchar(hex_vec)] <- "#475569"
  rgb_m <- grDevices::col2rgb(hex_vec, alpha = FALSE)
  df$rgba_col <- sprintf("rgba(%d,%d,%d,%.3f)", rgb_m[1L, ], rgb_m[2L, ], rgb_m[3L, ], alphas)

  if (isTRUE(fs_obj$is_3d)) {
    p <- plotly::plot_ly(
      data = df,
      x = ~fx, y = ~fy, z = ~fz, key = ~id,
      type = "scatter3d", mode = "markers",
      marker = list(color = ~rgba_col, size = if (has_sel) ifelse(df$selected, 5.5, 2.8) else 4.0),
      text = ~sprintf("ID: %s<br>Cluster: %s<br>%s: %.3g<br>%s: %.3g<br>%s: %.3g",
                      id, cluster, fs_obj$x_label, fx, fs_obj$y_label, fy, fs_obj$z_label, fz),
      hoverinfo = "text",
      source = source
    ) |>
      plotly::layout(
        margin = list(l = 0, r = 0, t = 10, b = 0),
        scene = list(
          xaxis = list(title = fs_obj$x_label),
          yaxis = list(title = fs_obj$y_label),
          zaxis = list(title = fs_obj$z_label)
        )
      )
    return(p)
  }

  p <- plotly::plot_ly(
    data = df,
    x = ~fx, y = ~fy, key = ~id,
    type = "scattergl", mode = "markers",
    marker = list(color = ~rgba_col, size = if (has_sel) ifelse(df$selected, 7, 4) else 5.5),
    text = ~sprintf("ID: %s<br>Cluster: %s<br>%s: %.3g<br>%s: %.3g",
                    id, cluster, fs_obj$x_label, fx, fs_obj$y_label, fy),
    hoverinfo = "text",
    source = source
  ) |>
    plotly::layout(
      dragmode = "lasso",
      margin = list(l = 45, r = 10, t = 10, b = 45),
      xaxis = list(title = fs_obj$x_label, zeroline = FALSE),
      yaxis = list(title = fs_obj$y_label, zeroline = FALSE)
    )
  plotly::event_register(p, "plotly_selected")
}
