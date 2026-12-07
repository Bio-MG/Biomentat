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
