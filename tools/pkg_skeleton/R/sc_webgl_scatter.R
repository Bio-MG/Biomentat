# =============================================================================
# tools/pkg_skeleton/R/sc_webgl_scatter.R — Track 3 (D2, D4, S1)
# =============================================================================
# Pure R functions (zero Shiny dependency) for:
#   - S1: BMNT v1 binary Float32Array encoder/decoder (magic "BMNT", uint32 n,
#         float32 vmin, float32 vmax, float32 x[n], y[n], val[n]).
#   - D4: Hybrid dual-mode scatter renderer selection ("plotly" / "webgl2" /
#         "scattermore_ragg").
# =============================================================================

#' Encode scatter coordinates and color vector into BMNT binary payload (Track 3 S1)
#'
#' Packs `(x, y, val)` into a compact little-endian binary buffer (`16 + 12 * N`
#' bytes) and base64-encodes it for zero-JSON-array transfer to WebGL2.
#'
#' @param coords_df data.frame containing coordinates.
#' @param x_col X column name (default `"x"`).
#' @param y_col Y column name (default `"y"`).
#' @param color_col Optional numeric or factor/character column for coloring.
#' @keywords internal
.ts_validate_scatter_coords <- function(coords_df, x_col, y_col, color_col = NULL,
                                        empty_msg = "Aucun point fini.") {
  if (!is.data.frame(coords_df) || nrow(coords_df) == 0L) {
    stop(errorCondition("coords_df doit etre un data.frame non vide.", class = "sc_webgl_error"))
  }
  if (!all(c(x_col, y_col) %in% colnames(coords_df))) {
    stop(errorCondition("Colonnes x_col / y_col introuvables dans coords_df.", class = "sc_webgl_error"))
  }
  xv <- as.numeric(coords_df[[x_col]])
  yv <- as.numeric(coords_df[[y_col]])
  if (!is.null(color_col) && color_col %in% colnames(coords_df)) {
    cv_raw <- coords_df[[color_col]]
    cv <- if (is.numeric(cv_raw)) as.numeric(cv_raw) else as.numeric(as.factor(cv_raw))
  } else {
    cv <- rep(0.5, nrow(coords_df))
  }
  ok <- is.finite(xv) & is.finite(yv) & is.finite(cv)
  xv <- xv[ok]; yv <- yv[ok]; cv <- cv[ok]
  n <- length(xv)
  if (n == 0L) {
    stop(errorCondition(empty_msg, class = "sc_webgl_error"))
  }
  list(xv = xv, yv = yv, cv = cv, n = n)
}

#' @return list(payload_b64, raw_bytes, n_cells, vmin, vmax, byte_length)
ts_encode_scatter_binary <- function(coords_df, x_col = "x", y_col = "y",
                                     color_col = NULL) {
  v <- .ts_validate_scatter_coords(coords_df, x_col, y_col, color_col,
                                   empty_msg = "Aucun point fini a encoder.")
  xv <- v$xv; yv <- v$yv; cv <- v$cv; n <- v$n

  vmin <- min(cv)
  vmax <- max(cv)
  con <- rawConnection(raw(0), open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(charToRaw("BMNT"), con)
  writeBin(as.integer(n), con, size = 4L, endian = "little")
  writeBin(c(vmin, vmax), con, size = 4L, endian = "little")
  writeBin(c(xv, yv, cv), con, size = 4L, endian = "little")
  raw_bytes <- rawConnectionValue(con)

  list(
    payload_b64 = jsonlite::base64_enc(raw_bytes),
    raw_bytes = raw_bytes,
    n_cells = n,
    vmin = vmin,
    vmax = vmax,
    byte_length = length(raw_bytes)
  )
}

#' Decode BMNT binary payload back to coordinates data.frame (round-trip check)
#'
#' @param payload Base64 string or raw vector produced by `ts_encode_scatter_binary()`.
#' @return list(n_cells, vmin, vmax, df)
ts_decode_scatter_binary <- function(payload) {
  raw_bytes <- if (is.character(payload)) jsonlite::base64_dec(payload) else payload
  if (!is.raw(raw_bytes) || length(raw_bytes) < 16L) {
    stop(errorCondition("Charge utile BMNT invalide ou trop courte.", class = "sc_webgl_error"))
  }
  magic <- rawToChar(raw_bytes[1:4])
  if (!identical(magic, "BMNT")) {
    stop(errorCondition(sprintf("En-tete BMNT invalide : '%s'.", magic), class = "sc_webgl_error"))
  }
  con <- rawConnection(raw_bytes[-(1:4)], open = "rb")
  on.exit(close(con), add = TRUE)
  n <- readBin(con, what = "integer", n = 1L, size = 4L, endian = "little")
  vbounds <- readBin(con, what = "numeric", n = 2L, size = 4L, endian = "little")
  vals <- readBin(con, what = "numeric", n = 3L * n, size = 4L, endian = "little")

  list(
    n_cells = n,
    vmin = vbounds[1L],
    vmax = vbounds[2L],
    df = data.frame(
      x = vals[seq_len(n)],
      y = vals[n + seq_len(n)],
      val = vals[2L * n + seq_len(n)]
    )
  )
}

#' Hybrid Dual-Mode Scatter Renderer Selection (Track 3 D4)
#'
#' Routes between `"plotly"` (< 50k cells), `"webgl2"` (>= 50k when WebGL2 is
#' available), and `"scattermore_ragg"` fallback (D1) when WebGL2 is absent.
#'
#' @param n_cells Number of cells to render.
#' @param has_webgl2 Logical indicating browser WebGL2 support.
#' @param webgl_min_cells Minimum cells to switch from Plotly to WebGL2/D1.
#' @return Character scalar: `"plotly"`, `"webgl2"`, or `"scattermore_ragg"`.
sc_select_scatter_renderer <- function(n_cells, has_webgl2 = TRUE,
                                       webgl_min_cells = 50000L) {
  n_cells <- as.numeric(n_cells)
  if (!is.finite(n_cells) || n_cells < webgl_min_cells) {
    return("plotly")
  }
  if (isTRUE(has_webgl2)) {
    return("webgl2")
  }
  "scattermore_ragg"
}

#' Build a 2D Quadtree spatial index for scatter Level-of-Detail (Track 3 D3)
#'
#' Organizes 2D embedding coordinates into a hierarchical Quadtree with a
#' stratified overview sample and spatial leaf tiles for viewport-scoped
#' progressive streaming on 1M–10M+ cells.
#'
#' @param coords_df data.frame containing `(x, y)` coordinates.
#' @param x_col X column name (default `"x"`).
#' @param y_col Y column name (default `"y"`).
#' @param color_col Optional numeric or factor/character column for coloring.
#' @param max_depth Maximum Quadtree recursion depth (default `6L`).
#' @param leaf_capacity Maximum points in a leaf before splitting (default `256L`).
#' @param overview_budget Maximum points in the coarse overview LOD (default `25000L`).
#' @return Object of class `"ts_scatter_quadtree"`.
ts_build_scatter_quadtree <- function(coords_df, x_col = "x", y_col = "y",
                                      color_col = NULL, max_depth = 6L,
                                      leaf_capacity = 256L,
                                      overview_budget = 25000L) {
  v <- .ts_validate_scatter_coords(coords_df, x_col, y_col, color_col,
                                   empty_msg = "Aucun point fini pour construire le Quadtree.")
  xv <- v$xv; yv <- v$yv; cv <- v$cv; n <- v$n

  max_depth <- max(1L, as.integer(max_depth))
  leaf_capacity <- max(16L, as.integer(leaf_capacity))
  overview_budget <- max(100L, as.integer(overview_budget))

  tiles <- list()
  split_node <- function(idx, xmin, xmax, ymin, ymax, depth, prefix) {
    if (length(idx) <= leaf_capacity || depth >= max_depth ||
        (xmax - xmin) < 1e-12 || (ymax - ymin) < 1e-12) {
      tiles[[length(tiles) + 1L]] <<- list(
        tile_id = prefix,
        depth = depth,
        xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax,
        n_points = length(idx),
        indices = idx
      )
      return(invisible(NULL))
    }
    xmid <- 0.5 * (xmin + xmax)
    ymid <- 0.5 * (ymin + ymax)
    left <- xv[idx] <= xmid
    bottom <- yv[idx] <= ymid
    q_idx <- list(
      sw = idx[left & bottom],
      se = idx[!left & bottom],
      nw = idx[left & !bottom],
      ne = idx[!left & !bottom]
    )
    q_bounds <- list(
      sw = c(xmin, xmid, ymin, ymid),
      se = c(xmid, xmax, ymin, ymid),
      nw = c(xmin, xmid, ymid, ymax),
      ne = c(xmid, xmax, ymid, ymax)
    )
    for (q in names(q_idx)) {
      if (length(q_idx[[q]]) > 0L) {
        b <- q_bounds[[q]]
        split_node(q_idx[[q]], b[1L], b[2L], b[3L], b[4L],
                   depth + 1L, paste0(prefix, "_", q))
      }
    }
  }

  b_xmin <- min(xv); b_xmax <- max(xv)
  b_ymin <- min(yv); b_ymax <- max(yv)
  split_node(seq_len(n), b_xmin, b_xmax, b_ymin, b_ymax, 0L, "root")

  overview_indices <- if (n <= overview_budget) {
    seq_len(n)
  } else {
    unique(as.integer(round(seq(1, n, length.out = overview_budget))))
  }

  structure(
    list(
      n_total = n,
      n_tiles = length(tiles),
      bounds = list(xmin = b_xmin, xmax = b_xmax, ymin = b_ymin, ymax = b_ymax),
      overview_indices = overview_indices,
      tiles = tiles,
      df = data.frame(x = xv, y = yv, val = cv)
    ),
    class = "ts_scatter_quadtree"
  )
}

#' Query a 2D Quadtree for viewport Level-of-Detail points (Track 3 D3)
#'
#' Returns either the coarse overview sample (low zoom) or all/sampled points
#' intersecting the requested viewport bounding box (high zoom).
#'
#' @param qt Object of class `"ts_scatter_quadtree"` from `ts_build_scatter_quadtree()`.
#' @param viewport Optional list `list(xmin, xmax, ymin, ymax)`.
#' @param zoom Numeric zoom factor (default `1`).
#' @param max_points Maximum points to return in the LOD slice (default `50000L`).
#' @return list(df, n_returned, n_total, lod_level, tiles_hit)
ts_query_scatter_lod <- function(qt, viewport = NULL, zoom = 1, max_points = 50000L) {
  if (!inherits(qt, "ts_scatter_quadtree")) {
    stop(errorCondition("qt doit etre un objet ts_scatter_quadtree.", class = "sc_webgl_error"))
  }
  max_points <- max(100L, as.integer(max_points))
  zoom <- as.numeric(if (is.null(zoom)) 1 else zoom)

  if (is.null(viewport) || zoom <= 1.2) {
    idx <- qt$overview_indices
    if (length(idx) > max_points) {
      idx <- idx[unique(as.integer(round(seq(1, length(idx), length.out = max_points))))]
    }
    return(list(
      df = qt$df[idx, , drop = FALSE],
      n_returned = length(idx),
      n_total = qt$n_total,
      lod_level = if (length(idx) >= qt$n_total) "full" else "overview",
      tiles_hit = qt$n_tiles
    ))
  }

  v_xmin <- as.numeric(if (is.null(viewport$xmin)) qt$bounds$xmin else viewport$xmin)
  v_xmax <- as.numeric(if (is.null(viewport$xmax)) qt$bounds$xmax else viewport$xmax)
  v_ymin <- as.numeric(if (is.null(viewport$ymin)) qt$bounds$ymin else viewport$ymin)
  v_ymax <- as.numeric(if (is.null(viewport$ymax)) qt$bounds$ymax else viewport$ymax)

  hits <- vapply(qt$tiles, function(tl) {
    !(tl$xmax < v_xmin || tl$xmin > v_xmax || tl$ymax < v_ymin || tl$ymin > v_ymax)
  }, logical(1L))
  hit_tiles <- qt$tiles[hits]
  cand <- unlist(lapply(hit_tiles, function(tl) tl$indices), use.names = FALSE)
  if (length(cand) > 0L) {
    sub_df <- qt$df[cand, , drop = FALSE]
    in_box <- sub_df$x >= v_xmin & sub_df$x <= v_xmax &
      sub_df$y >= v_ymin & sub_df$y <= v_ymax
    cand <- cand[in_box]
  }

  lod_level <- "viewport_full"
  if (length(cand) > max_points) {
    cand <- cand[unique(as.integer(round(seq(1, length(cand), length.out = max_points))))]
    lod_level <- "viewport_lod"
  }

  list(
    df = qt$df[cand, , drop = FALSE],
    n_returned = length(cand),
    n_total = qt$n_total,
    lod_level = lod_level,
    tiles_hit = length(hit_tiles)
  )
}

# =============================================================================
# H-24 — Fast Vector/Hybrid SVG & PDF Export for WebGL2 1M+ Cell Scatter
# =============================================================================

#' Escape special XML/SVG characters
#' @keywords internal
.ts_xml_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  gsub("'", "&apos;", x, fixed = TRUE)
}

#' Export high-cell-count WebGL2/embedding scatter to publication SVG or PDF (H-24)
#'
#' Produces a publication-ready SVG or PDF with editable vector axes, gridlines,
#' ticks, titles, and legend. In `"hybrid"` mode (default above
#' `pure_vector_max_cells`), the point cloud is rasterized at publication DPI
#' via `scattermore` + PNG base64 inside a vector SVG frame so 1M cells export
#' in well under 1 second (vs `plotomics` 747 ms). In `"pure_vector"` mode,
#' points are emitted as individual SVG `<circle>` elements.
#'
#' @param coords_df data.frame containing `(x, y)` coordinates and optional color column.
#' @param output_path Destination file path (`.svg` or `.pdf`).
#' @param format Output format: `"svg"` or `"pdf"`.
#' @param x_col,y_col Coordinate column names.
#' @param color_col Optional numeric, character, or factor column for coloring.
#' @param palette Optional character vector of hex colors.
#' @param is_discrete Optional logical override for discrete vs continuous color scale.
#' @param width_in,height_in Output dimensions in inches.
#' @param dpi Raster point-layer resolution in DPI for `"hybrid"` mode (default `300L`).
#' @param point_size Point size scale factor (default `1.2`).
#' @param alpha Point opacity in `[0, 1]` (default `0.85`).
#' @param title,x_lab,y_lab,legend_title Optional plot labels.
#' @param mode Rendering mode: `"auto"`, `"hybrid"`, or `"pure_vector"`.
#' @param pure_vector_max_cells Threshold below which `"auto"` emits pure SVG circles.
#' @return Named list with `path`, `format`, `mode`, `n_cells`, `width_in`,
#'   `height_in`, `dpi`, `elapsed_ms`, `file_bytes`.
ts_export_webgl_scatter_vector <- function(coords_df, output_path,
                                           format = c("svg", "pdf"),
                                           x_col = "x", y_col = "y",
                                           color_col = NULL, palette = NULL,
                                           is_discrete = NULL,
                                           width_in = 8, height_in = 6.5,
                                           dpi = 300L, point_size = 1.2,
                                           alpha = 0.85, title = NULL,
                                           x_lab = NULL, y_lab = NULL,
                                           legend_title = NULL,
                                           mode = c("auto", "hybrid", "pure_vector"),
                                           pure_vector_max_cells = 15000L) {
  t0 <- proc.time()[["elapsed"]]
  if (is.null(output_path) || !is.character(output_path) || length(output_path) != 1L || !nzchar(output_path)) {
    stop(errorCondition("output_path doit etre une chaine non vide.", class = "sc_webgl_error"))
  }
  format <- match.arg(format)
  mode <- match.arg(mode)

  v <- .ts_validate_scatter_coords(coords_df, x_col, y_col, color_col,
                                   empty_msg = "Aucun point fini a exporter.")
  xv <- v$xv; yv <- v$yv; cv <- v$cv; n <- v$n
  alpha <- max(0.05, min(1, as.numeric(alpha)))
  dpi <- max(72L, as.integer(dpi))
  width_in <- as.numeric(width_in)
  height_in <- as.numeric(height_in)

  resolved_mode <- if (identical(mode, "auto")) {
    if (n <= as.integer(pure_vector_max_cells)) "pure_vector" else "hybrid"
  } else {
    mode
  }

  out_dir <- dirname(output_path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Determine discrete vs continuous scale and retain labels
  has_color <- !is.null(color_col) && color_col %in% colnames(coords_df)
  raw_col <- if (has_color) coords_df[[color_col]] else NULL
  if (is.null(is_discrete)) {
    is_discrete <- if (has_color) !is.numeric(raw_col) else FALSE
  }

  alpha_int <- as.integer(round(alpha * 255))
  okabe_ito <- c(
    "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7",
    "#56B4E9", "#F0E442", "#1F77B4", "#FF7F0E", "#2CA02C",
    "#9467BD", "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF"
  )

  if (isTRUE(is_discrete)) {
    lvls <- if (has_color) levels(factor(raw_col)) else "All"
    k <- max(1L, length(lvls))
    pal_base <- if (!is.null(palette) && length(palette) > 0L) as.character(palette) else okabe_ito
    pal_hex <- if (length(pal_base) >= k) pal_base[seq_len(k)] else grDevices::colorRampPalette(pal_base)(k)
    col_idx <- pmax(1L, pmin(k, as.integer(round(cv))))
    pal_rgb <- rbind(grDevices::col2rgb(pal_hex), alpha_int)
    vmin <- NA_real_; vmax <- NA_real_
  } else {
    lvls <- NULL
    ramp_base <- if (!is.null(palette) && length(palette) >= 2L) {
      as.character(palette)
    } else {
      c("#440154", "#3B528B", "#21908C", "#5DC863", "#FDE725")
    }
    pal_hex <- grDevices::colorRampPalette(ramp_base)(256L)
    vmin <- min(cv); vmax <- max(cv)
    if (vmax > vmin) {
      col_idx <- pmax(1L, pmin(256L, as.integer(round((cv - vmin) / (vmax - vmin) * 255)) + 1L))
    } else {
      col_idx <- rep(128L, n)
    }
    pal_rgb <- rbind(grDevices::col2rgb(pal_hex), alpha_int)
  }

  # SVG canvas geometry (96 dpi CSS user units)
  w_px <- round(width_in * 96)
  h_px <- round(height_in * 96)
  m_left <- 72; m_right <- 156; m_top <- 52; m_bottom <- 56
  pw <- max(200, w_px - m_left - m_right)
  ph <- max(200, h_px - m_top - m_bottom)

  xr <- range(xv); yr <- range(yv)
  xpad <- if (diff(xr) > 0) 0.03 * diff(xr) else 1
  ypad <- if (diff(yr) > 0) 0.03 * diff(yr) else 1
  xlim <- c(xr[1L] - xpad, xr[2L] + xpad)
  ylim <- c(yr[1L] - ypad, yr[2L] + ypad)

  sx <- function(x) m_left + (x - xlim[1L]) / diff(xlim) * pw
  sy <- function(y) m_top + ph - (y - ylim[1L]) / diff(ylim) * ph

  xt <- pretty(xlim, n = 5L)
  xt <- xt[xt >= xlim[1L] & xt <= xlim[2L]]
  yt <- pretty(ylim, n = 5L)
  yt <- yt[yt >= ylim[1L] & yt <= ylim[2L]]

  # Point cloud layer
  if (identical(resolved_mode, "hybrid")) {
    if (!requireNamespace("scattermore", quietly = TRUE) ||
        !requireNamespace("png", quietly = TRUE) ||
        !requireNamespace("jsonlite", quietly = TRUE)) {
      stop(errorCondition("Paquets scattermore/png/jsonlite requis pour le mode hybrid.",
                          class = "sc_webgl_error"))
    }
    rw <- max(400L, as.integer(round(pw * dpi / 96)))
    rh <- max(400L, as.integer(round(ph * dpi / 96)))
    rgba_mat <- pal_rgb[, col_idx, drop = FALSE]
    cex_use <- if (n >= 200000L) 0 else max(0, round(as.numeric(point_size)))
    arr <- scattermore::scattermore(
      xy = cbind(xv, yv),
      size = c(rw, rh),
      xlim = xlim,
      ylim = ylim,
      rgba = rgba_mat,
      cex = cex_use,
      output.raster = FALSE
    )
    png_raw <- png::writePNG(arr / 255)
    b64 <- gsub("[\r\n]", "", jsonlite::base64_enc(png_raw))
    pts_svg <- sprintf(
      '<g id="point-layer"><image x="%.1f" y="%.1f" width="%.1f" height="%.1f" href="data:image/png;base64,%s" preserveAspectRatio="none"/></g>',
      m_left, m_top, pw, ph, b64
    )
  } else {
    cx <- sx(xv)
    cy <- sy(yv)
    r_px <- max(0.8, min(6, as.numeric(point_size) * 1.6))
    hex_vec <- pal_hex[col_idx]
    circles <- sprintf(
      '<circle cx="%.1f" cy="%.1f" r="%.2f" fill="%s" fill-opacity="%.2f"/>',
      cx, cy, r_px, hex_vec, alpha
    )
    pts_svg <- paste0('<g id="point-layer">', paste(circles, collapse = ""), '</g>')
  }

  # Vector gridlines & ticks
  grid_x <- if (length(xt) > 0L) {
    paste(sprintf(
      '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#E5E7EB" stroke-width="0.8"/>',
      sx(xt), m_top, sx(xt), m_top + ph
    ), collapse = "")
  } else ""
  grid_y <- if (length(yt) > 0L) {
    paste(sprintf(
      '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#E5E7EB" stroke-width="0.8"/>',
      m_left, sy(yt), m_left + pw, sy(yt)
    ), collapse = "")
  } else ""
  ticks_x <- if (length(xt) > 0L) {
    paste(sprintf(
      '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#374151" stroke-width="1"/><text x="%.1f" y="%.1f" text-anchor="middle" font-size="10" fill="#374151">%s</text>',
      sx(xt), m_top + ph, sx(xt), m_top + ph + 5,
      sx(xt), m_top + ph + 18, .ts_xml_escape(format(xt, trim = TRUE))
    ), collapse = "")
  } else ""
  ticks_y <- if (length(yt) > 0L) {
    paste(sprintf(
      '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#374151" stroke-width="1"/><text x="%.1f" y="%.1f" text-anchor="end" dominant-baseline="middle" font-size="10" fill="#374151">%s</text>',
      m_left - 5, sy(yt), m_left, sy(yt),
      m_left - 9, sy(yt), .ts_xml_escape(format(yt, trim = TRUE))
    ), collapse = "")
  } else ""

  xl_txt <- .ts_xml_escape(if (is.null(x_lab) || !nzchar(x_lab)) x_col else x_lab)
  yl_txt <- .ts_xml_escape(if (is.null(y_lab) || !nzchar(y_lab)) y_col else y_lab)
  ttl_txt <- .ts_xml_escape(if (is.null(title) || !nzchar(title)) "Single-Cell Embedding" else title)
  sub_txt <- .ts_xml_escape(sprintf(
    "n = %s cells | mode: %s | %d dpi",
    format(n, big.mark = ","), resolved_mode, dpi
  ))
  leg_hdr <- .ts_xml_escape(if (is.null(legend_title) || !nzchar(legend_title)) {
    if (has_color) color_col else "Density"
  } else legend_title)

  # Vector legend
  lx <- m_left + pw + 18
  ly <- m_top + 6
  defs_svg <- ""
  if (isTRUE(is_discrete)) {
    max_show <- 20L
    n_show <- min(length(lvls), max_show)
    swatches <- vapply(seq_len(n_show), function(i) {
      yy <- ly + 18 + (i - 1L) * 16
      sprintf(
        '<rect x="%.1f" y="%.1f" width="11" height="11" rx="2" fill="%s"/><text x="%.1f" y="%.1f" font-size="10" fill="#1F2937">%s</text>',
        lx, yy, pal_hex[i], lx + 16, yy + 9.2,
        .ts_xml_escape(substr(as.character(lvls[i]), 1L, 18L))
      )
    }, character(1L))
    extra_txt <- if (length(lvls) > max_show) {
      sprintf(
        '<text x="%.1f" y="%.1f" font-size="9.5" fill="#6B7280">... (+%d more)</text>',
        lx, ly + 18 + n_show * 16 + 8, length(lvls) - max_show
      )
    } else ""
    leg_svg <- paste0(
      '<g id="legend-group">',
      sprintf('<text x="%.1f" y="%.1f" font-size="11" font-weight="bold" fill="#111827">%s</text>', lx, ly + 8, leg_hdr),
      paste(swatches, collapse = ""), extra_txt,
      '</g>'
    )
  } else {
    grad_stops <- sprintf(
      '<stop offset="%.1f%%" stop-color="%s"/>',
      seq(0, 100, length.out = 5L),
      pal_hex[round(seq(1, 256, length.out = 5L))]
    )
    defs_svg <- paste0(
      '<defs><linearGradient id="bmnt-grad" x1="0" y1="1" x2="0" y2="0">',
      paste(grad_stops, collapse = ""),
      '</linearGradient></defs>'
    )
    cb_h <- 130
    vmid <- 0.5 * (vmin + vmax)
    leg_svg <- paste0(
      '<g id="legend-group">',
      sprintf('<text x="%.1f" y="%.1f" font-size="11" font-weight="bold" fill="#111827">%s</text>', lx, ly + 8, leg_hdr),
      sprintf('<rect x="%.1f" y="%.1f" width="16" height="%.1f" fill="url(#bmnt-grad)" stroke="#374151" stroke-width="0.6"/>', lx, ly + 18, cb_h),
      sprintf('<text x="%.1f" y="%.1f" font-size="9.5" fill="#374151">%s</text>', lx + 22, ly + 25, .ts_xml_escape(format(signif(vmax, 3)))),
      sprintf('<text x="%.1f" y="%.1f" font-size="9.5" fill="#374151">%s</text>', lx + 22, ly + 18 + cb_h / 2 + 3, .ts_xml_escape(format(signif(vmid, 3)))),
      sprintf('<text x="%.1f" y="%.1f" font-size="9.5" fill="#374151">%s</text>', lx + 22, ly + 18 + cb_h, .ts_xml_escape(format(signif(vmin, 3)))),
      '</g>'
    )
  }

  frame_svg <- paste0(
    '<g id="plot-frame">',
    sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#FFFFFF" stroke="#374151" stroke-width="1"/>', m_left, m_top, pw, ph),
    grid_x, grid_y, ticks_x, ticks_y,
    sprintf('<text x="%.1f" y="%.1f" text-anchor="middle" font-size="12" fill="#111827">%s</text>', m_left + pw / 2, h_px - 16, xl_txt),
    sprintf('<text x="%.1f" y="%.1f" text-anchor="middle" font-size="12" fill="#111827" transform="rotate(-90 %.1f %.1f)">%s</text>', 20, m_top + ph / 2, 20, m_top + ph / 2, yl_txt),
    '</g>'
  )

  title_svg <- paste0(
    '<g id="title-group">',
    sprintf('<text x="%.1f" y="%.1f" font-size="15" font-weight="bold" fill="#111827">%s</text>', m_left, 24, ttl_txt),
    sprintf('<text x="%.1f" y="%.1f" font-size="10.5" fill="#6B7280">%s</text>', m_left, 41, sub_txt),
    '</g>'
  )

  svg_str <- paste0(
    '<?xml version="1.0" encoding="UTF-8"?>\n',
    sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%.0f" height="%.0f" viewBox="0 0 %.0f %.0f" font-family="Arial, Helvetica, sans-serif">', w_px, h_px, w_px, h_px),
    defs_svg,
    sprintf('<rect x="0" y="0" width="%.0f" height="%.0f" fill="#FFFFFF"/>', w_px, h_px),
    frame_svg,
    pts_svg,
    sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="none" stroke="#374151" stroke-width="1"/>', m_left, m_top, pw, ph),
    title_svg,
    leg_svg,
    '</svg>\n'
  )

  svg_raw <- charToRaw(enc2utf8(svg_str))
  if (identical(format, "svg")) {
    writeBin(svg_raw, output_path)
  } else {
    if (!requireNamespace("rsvg", quietly = TRUE)) {
      stop(errorCondition("Paquet rsvg requis pour l'export PDF.", class = "sc_webgl_error"))
    }
    rsvg::rsvg_pdf(svg_raw, file = output_path)
  }

  elapsed_ms <- (proc.time()[["elapsed"]] - t0) * 1000
  fsize <- as.numeric(file.info(output_path)$size)
  list(
    path = output_path,
    format = format,
    mode = resolved_mode,
    n_cells = n,
    width_in = width_in,
    height_in = height_in,
    dpi = dpi,
    elapsed_ms = round(elapsed_ms, 2),
    file_bytes = fsize
  )
}

#' Benchmark H-24 SVG/PDF hybrid vector export vs plotomics (747 ms)
#'
#' @param n_cells Number of synthetic cells (default `1000000L`).
#' @param formats Formats to benchmark (default `c("svg", "pdf")`).
#' @param dpi Raster layer DPI (default `300L`).
#' @param seed RNG seed for deterministic clusters.
#' @return data.frame with timing and size metrics per format.
ts_benchmark_webgl_vector_export <- function(n_cells = 1000000L,
                                             formats = c("svg", "pdf"),
                                             dpi = 300L,
                                             seed = 42L) {
  set.seed(as.integer(seed))
  n_cells <- as.integer(n_cells)
  k <- 8L
  centers_x <- c(-8, -4, 0, 4, 8, -5, 1, 6)
  centers_y <- c(5, -4, 6, -3, 4, -8, 1, -6)
  cl <- sample.int(k, n_cells, replace = TRUE)
  coords_df <- data.frame(
    x = centers_x[cl] + stats::rnorm(n_cells, sd = 1.4),
    y = centers_y[cl] + stats::rnorm(n_cells, sd = 1.4),
    cluster = paste0("C", cl),
    stringsAsFactors = FALSE
  )

  rows <- lapply(formats, function(fmt) {
    tmp <- tempfile(fileext = paste0(".", fmt))
    on.exit(unlink(tmp), add = TRUE)
    res <- ts_export_webgl_scatter_vector(
      coords_df = coords_df,
      output_path = tmp,
      format = fmt,
      x_col = "x",
      y_col = "y",
      color_col = "cluster",
      dpi = dpi,
      title = sprintf("Benchmark %s cells", format(n_cells, big.mark = ",")),
      x_lab = "UMAP_1",
      y_lab = "UMAP_2",
      legend_title = "Cluster"
    )
    data.frame(
      n_cells = res$n_cells,
      format = res$format,
      mode = res$mode,
      dpi = res$dpi,
      elapsed_ms = res$elapsed_ms,
      file_bytes = res$file_bytes,
      vs_plotomics_ms = 747,
      faster_than_plotomics = res$elapsed_ms < 747,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
