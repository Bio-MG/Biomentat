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
#' @return list(payload_b64, raw_bytes, n_cells, vmin, vmax, byte_length)
ts_encode_scatter_binary <- function(coords_df, x_col = "x", y_col = "y",
                                     color_col = NULL) {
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
    stop(errorCondition("Aucun point fini a encoder.", class = "sc_webgl_error"))
  }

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
    stop(errorCondition("Aucun point fini pour construire le Quadtree.", class = "sc_webgl_error"))
  }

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
