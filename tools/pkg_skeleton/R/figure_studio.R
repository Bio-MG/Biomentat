# ==============================================================================
# tools/pkg_skeleton/R/figure_studio.R
# OUT-4 #11 : Publication Figure Studio (patchwork + ggrastr + ggsci + svglite)
# Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Journal physical dimension presets (width x height in millimetres).
#' @return Named list of `list(label, width_mm, height_mm)`.
ts_figure_studio_presets <- function() {
  list(
    nature_single  = list(label = "Nature single column (89 x 89 mm)", width_mm = 89, height_mm = 89),
    nature_double  = list(label = "Nature double column (183 x 120 mm)", width_mm = 183, height_mm = 120),
    cell_single    = list(label = "Cell single column (85 x 85 mm)", width_mm = 85, height_mm = 85),
    cell_double    = list(label = "Cell double column (174 x 120 mm)", width_mm = 174, height_mm = 120),
    science_single = list(label = "Science single column (55 x 55 mm)", width_mm = 55, height_mm = 55),
    science_double = list(label = "Science double column (120 x 90 mm)", width_mm = 120, height_mm = 90)
  )
}

#' Return a discrete hex palette from ggsci (recycled cleanly if n > base).
#' @param name Palette name: "npg", "aaas", "nejm", "lancet", "jco", or "d3".
#' @param n Number of colors requested.
#' @return Character vector of hex colors of length `n`.
ts_figure_studio_palette <- function(name = "npg", n = 8L) {
  n_int <- max(1L, as.integer(n %||% 8L))
  nm <- tolower(as.character(name %||% "npg")[1L])
  fallback <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488",
                "#F39B7F", "#8491B4", "#91D1C2", "#DC0000")
  if (!requireNamespace("ggsci", quietly = TRUE)) {
    return(rep_len(fallback, n_int))
  }
  pal_fn <- switch(
    nm,
    npg    = ggsci::pal_npg(),
    aaas   = ggsci::pal_aaas(),
    nejm   = ggsci::pal_nejm(),
    lancet = ggsci::pal_lancet(),
    jco    = ggsci::pal_jco(),
    d3     = ggsci::pal_d3(),
    ggsci::pal_npg()
  )
  cols <- tryCatch(pal_fn(min(n_int, 10L)), error = function(e) fallback)
  cols <- cols[!is.na(cols)]
  if (length(cols) == 0L) cols <- fallback
  rep_len(cols, n_int)
}

#' Rasterize point layers of a ggplot using ggrastr (hybrid vector + raster).
#' @param p A ggplot object.
#' @param dpi Raster resolution in DPI (default 300L).
#' @return ggplot object with rasterized point layer, or original `p` on fallback.
ts_figure_studio_rasterize_layer <- function(p, dpi = 300L) {
  if (!inherits(p, "ggplot")) return(p)
  if (!requireNamespace("ggrastr", quietly = TRUE)) return(p)
  dpi_val <- max(72L, as.integer(dpi %||% 300L))
  has_point <- any(vapply(p$layers, function(ly) {
    inherits(ly$geom, "GeomPoint")
  }, logical(1)))
  if (!has_point) return(p)
  tryCatch(
    ggrastr::rasterise(p, layers = "Point", dpi = dpi_val, dev = "cairo"),
    error = function(e) {
      tryCatch(ggrastr::rasterise(p, layers = "Point", dpi = dpi_val),
               error = function(e2) p)
    }
  )
}

#' Compose 1 or more ggplot panels into a journal-ready multi-panel figure.
#' @param plots List of ggplot objects (or single ggplot).
#' @param ncol Optional number of columns.
#' @param nrow Optional number of rows.
#' @param tag_levels Patchwork tag levels (default "A").
#' @param title Optional overall title.
#' @param subtitle Optional overall subtitle.
#' @param palette Optional ggsci palette name applied to discrete color/fill scales.
#' @param rasterize_points Logical; if TRUE rasterize point layers via ggrastr.
#' @param dpi DPI used when `rasterize_points = TRUE`.
#' @return A `patchwork` / `ggplot` object.
ts_figure_studio_compose <- function(plots,
                                     ncol = NULL,
                                     nrow = NULL,
                                     tag_levels = "A",
                                     title = NULL,
                                     subtitle = NULL,
                                     palette = NULL,
                                     rasterize_points = FALSE,
                                     dpi = 300L) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("patchwork is required for ts_figure_studio_compose().", call. = FALSE)
  }
  if (inherits(plots, "ggplot")) plots <- list(plots)
  plots <- Filter(function(x) inherits(x, "ggplot"), plots)
  if (length(plots) == 0L) {
    stop("At least one ggplot object is required.", call. = FALSE)
  }

  if (!is.null(palette) && nzchar(as.character(palette)[1L])) {
    plots <- lapply(plots, function(p) {
      has_disc_scale <- function(pl, aes_name) {
        built <- tryCatch(ggplot2::ggplot_build(pl), error = function(e) NULL)
        if (is.null(built)) return(0L)
        sc <- built$plot$scales$get_scales(aes_name)
        if (is.null(sc)) return(0L)
        if (inherits(sc, "ScaleContinuous")) return(-1L)
        lim <- tryCatch(sc$get_limits(), error = function(e) NULL)
        if (is.null(lim)) 0L else length(lim)
      }
      n_col <- has_disc_scale(p, "colour")
      n_fil <- has_disc_scale(p, "fill")
      n_need <- max(10L, max(0L, n_col), max(0L, n_fil))
      pal_cols <- ts_figure_studio_palette(palette, n = n_need)
      tryCatch({
        out <- p
        if (n_col > 0L) out <- out + ggplot2::scale_color_manual(values = pal_cols, aesthetics = "colour")
        if (n_fil > 0L) out <- out + ggplot2::scale_fill_manual(values = pal_cols, aesthetics = "fill")
        out
      }, error = function(e) p)
    })
  }

  if (isTRUE(rasterize_points)) {
    plots <- lapply(plots, ts_figure_studio_rasterize_layer, dpi = dpi)
  }

  composed <- patchwork::wrap_plots(plots, ncol = ncol, nrow = nrow)
  composed <- composed + patchwork::plot_annotation(
    tag_levels = tag_levels,
    title = title,
    subtitle = subtitle
  )
  composed
}

#' Export a composed figure at exact journal physical dimensions (mm).
#' @param composed_plot A ggplot or patchwork object.
#' @param file Output path (`.svg`, `.pdf`, or `.png`).
#' @param preset Preset key from `ts_figure_studio_presets()`.
#' @param width_mm Optional width override in mm.
#' @param height_mm Optional height override in mm.
#' @param dpi Resolution in DPI (default 300L).
#' @return Invisible list with `path`, `preset`, `width_mm`, `height_mm`, `dpi`, `size_bytes`.
ts_figure_studio_export <- function(composed_plot,
                                    file,
                                    preset = "nature_double",
                                    width_mm = NULL,
                                    height_mm = NULL,
                                    dpi = 300L) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for ts_figure_studio_export().", call. = FALSE)
  }
  presets <- ts_figure_studio_presets()
  pr <- presets[[preset]] %||% presets$nature_double
  w_mm <- as.numeric(width_mm %||% pr$width_mm)
  h_mm <- as.numeric(height_mm %||% pr$height_mm)
  dpi_val <- max(72L, as.integer(dpi %||% 300L))

  parent <- dirname(file)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out_abs <- normalizePath(file, mustWork = FALSE)

  ext <- tolower(tools::file_ext(out_abs))
  device <- NULL
  if (identical(ext, "svg")) {
    if (!requireNamespace("svglite", quietly = TRUE)) {
      stop("svglite is required for SVG export in ts_figure_studio_export().", call. = FALSE)
    }
    device <- svglite::svglite
  }

  ggplot2::ggsave(
    filename = out_abs,
    plot = composed_plot,
    device = device,
    width = w_mm,
    height = h_mm,
    units = "mm",
    dpi = dpi_val,
    bg = "white"
  )

  invisible(list(
    path       = out_abs,
    preset     = preset,
    width_mm   = w_mm,
    height_mm  = h_mm,
    dpi        = dpi_val,
    size_bytes = as.numeric(file.info(out_abs)$size)
  ))
}
