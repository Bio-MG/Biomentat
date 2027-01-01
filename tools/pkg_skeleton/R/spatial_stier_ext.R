# =============================================================================
# tools/pkg_skeleton/R/spatial_stier_ext.R — Spatial S-Tier Extensions (Wave 2)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SP-02 (Xenium Explorer):     Concentric cell & nucleus boundary toggle
#   - SP-05 (Vitessce):            Boolean obsSets manager (AND / OR / NOT)
#   - SP-07 (Vitessce / SpatialX): Compact URL-safe view bookmark serializer
#   - SP-11 (AtoMx / Xenium):      Intensity histogram with contrast window
#
# Zero Shiny symbols. Zero new package dependencies (base R, stats, utils,
# ggplot2; jsonlite used opportunistically when installed, pure-R fallback).
# =============================================================================

.sp_ext_stop <- function(msg) {
  errorCondition(msg, class = "spatial_stier_ext_error")
}

.sp_ext_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.sp_ext_check_coords <- function(coords, x_col = "x", y_col = "y") {
  if (!is.data.frame(coords) || nrow(coords) < 1L) {
    stop(.sp_ext_stop("'coords' must be a data.frame with at least 1 row."))
  }
  if (!all(c(x_col, y_col) %in% names(coords))) {
    stop(.sp_ext_stop(sprintf("Columns '%s' and '%s' must exist in 'coords'.", x_col, y_col)))
  }
  if (!is.numeric(coords[[x_col]]) || !is.numeric(coords[[y_col]])) {
    stop(.sp_ext_stop(sprintf("Coordinate columns '%s' and '%s' must be numeric.", x_col, y_col)))
  }
  coords
}

# Pure-R base64url encoder/decoder (RFC 4648 §5, no padding)
.sp_ext_b64_alphabet <- c(LETTERS, letters, as.character(0:9), "-", "_")

.sp_ext_b64url_encode <- function(raw_vec) {
  raw_vec <- as.raw(raw_vec)
  n <- length(raw_vec)
  if (n == 0L) return("")
  ints <- as.integer(raw_vec)
  pad <- (3L - (n %% 3L)) %% 3L
  if (pad > 0L) ints <- c(ints, integer(pad))
  m <- matrix(ints, nrow = 3L)
  b1 <- bitwShiftR(m[1L, ], 2L)
  b2 <- bitwOr(bitwShiftL(bitwAnd(m[1L, ], 3L), 4L), bitwShiftR(m[2L, ], 4L))
  b3 <- bitwOr(bitwShiftL(bitwAnd(m[2L, ], 15L), 2L), bitwShiftR(m[3L, ], 6L))
  b4 <- bitwAnd(m[3L, ], 63L)
  idx <- as.integer(rbind(b1, b2, b3, b4)) + 1L
  chars <- .sp_ext_b64_alphabet[idx]
  if (pad > 0L) {
    chars <- chars[seq_len(length(chars) - pad)]
  }
  paste0(chars, collapse = "")
}

.sp_ext_b64url_decode <- function(txt) {
  if (!is.character(txt) || length(txt) != 1L || is.na(txt)) {
    stop(.sp_ext_stop("Base64url input must be a single non-NA character string."))
  }
  if (!nzchar(txt)) return(raw(0))
  chars <- strsplit(txt, "", fixed = TRUE)[[1L]]
  vals <- match(chars, .sp_ext_b64_alphabet) - 1L
  if (anyNA(vals)) {
    stop(.sp_ext_stop("Invalid character in URL-safe bookmark string."))
  }
  rem <- length(vals) %% 4L
  if (rem == 1L) {
    stop(.sp_ext_stop("Invalid length in URL-safe bookmark string."))
  }
  pad <- if (rem == 0L) 0L else 4L - rem
  if (pad > 0L) vals <- c(vals, integer(pad))
  m <- matrix(vals, nrow = 4L)
  r1 <- bitwOr(bitwShiftL(m[1L, ], 2L), bitwShiftR(m[2L, ], 4L))
  r2 <- bitwOr(bitwShiftL(bitwAnd(m[2L, ], 15L), 4L), bitwShiftR(m[3L, ], 2L))
  r3 <- bitwOr(bitwShiftL(bitwAnd(m[3L, ], 3L), 6L), m[4L, ])
  out <- as.integer(rbind(r1, r2, r3))
  if (pad > 0L) {
    out <- out[seq_len(length(out) - pad)]
  }
  as.raw(out)
}

# Pure-R fallback key=val serializer (type-tagged, URL-safe values)
.sp_ext_kv_encode <- function(state_list) {
  nms <- names(state_list)
  if (is.null(nms) || any(!nzchar(nms))) {
    stop(.sp_ext_stop("All elements of 'state_list' must be named."))
  }
  parts <- vapply(seq_along(state_list), function(i) {
    k <- utils::URLencode(nms[i], reserved = TRUE)
    v <- state_list[[i]]
    if (is.null(v)) {
      enc_v <- "z:"
    } else if (is.logical(v) && length(v) == 1L) {
      enc_v <- paste0("l:", if (is.na(v)) "NA" else if (v) "1" else "0")
    } else if (is.numeric(v) && length(v) == 1L) {
      enc_v <- paste0("n:", utils::URLencode(format(v, digits = 15), reserved = TRUE))
    } else if (is.character(v) && length(v) == 1L) {
      enc_v <- paste0("c:", if (is.na(v)) "__NA__" else utils::URLencode(v, reserved = TRUE))
    } else {
      enc_v <- paste0("c:", utils::URLencode(paste(as.character(v), collapse = ","), reserved = TRUE))
    }
    paste0(k, "=", enc_v)
  }, character(1))
  paste0(parts, collapse = "&")
}

.sp_ext_kv_decode <- function(payload) {
  if (!nzchar(payload)) return(list())
  pairs <- strsplit(payload, "&", fixed = TRUE)[[1L]]
  out <- list()
  for (pair in pairs) {
    eq <- regexpr("=", pair, fixed = TRUE)[1L]
    if (eq < 2L) {
      stop(.sp_ext_stop("Malformed key=value pair in bookmark payload."))
    }
    k <- utils::URLdecode(substr(pair, 1L, eq - 1L))
    raw_v <- substr(pair, eq + 1L, nchar(pair))
    tag <- substr(raw_v, 1L, 2L)
    body <- substr(raw_v, 3L, nchar(raw_v))
    val <- switch(
      tag,
      "z:" = NULL,
      "l:" = if (body == "NA") NA else identical(body, "1"),
      "n:" = as.numeric(utils::URLdecode(body)),
      "c:" = {
        dec <- utils::URLdecode(body)
        if (identical(dec, "__NA__")) NA_character_ else dec
      },
      stop(.sp_ext_stop(sprintf("Unknown value type tag '%s' in bookmark payload.", tag)))
    )
    out[[k]] <- val
  }
  out
}

# =============================================================================
# SP-02 — Concentric Cell & Nucleus Boundary Toggle (Xenium Explorer)
# =============================================================================

#' Build polygon vertex data.frame for circles centered at (x, y)
#' @keywords internal
.sp_ext_circle_polys <- function(df, x_col, y_col, fill_col, radius, n_verts = 24L, layer_name = "cell") {
  theta <- seq(0, 2 * pi, length.out = n_verts + 1L)[-(n_verts + 1L)]
  cx <- cos(theta) * radius
  cy <- sin(theta) * radius
  n <- nrow(df)
  poly_id <- rep(seq_len(n), each = n_verts)
  out <- data.frame(
    poly_id = poly_id,
    px = rep(df[[x_col]], each = n_verts) + rep(cx, times = n),
    py = rep(df[[y_col]], each = n_verts) + rep(cy, times = n),
    layer = rep(layer_name, n * n_verts),
    stringsAsFactors = FALSE
  )
  if (!is.null(fill_col)) {
    out[[fill_col]] <- rep(df[[fill_col]], each = n_verts)
  }
  out
}

#' Plot concentric cell and nucleus boundaries with rendering toggle (SP-02)
#'
#' @param coords Data frame containing numeric spatial coordinates.
#' @param fill_col Column name in `coords` used to color/fill cells and nuclei
#'   (or `NULL` for uniform styling).
#' @param mode Rendering mode: `"both"` (filled + outlined), `"filled"`, or
#'   `"outlined"`.
#' @param x_col X coordinate column name.
#' @param y_col Y coordinate column name.
#' @param cell_radius Radius of each outer cell boundary polygon.
#' @param nucleus_ratio Nucleus radius as a fraction of `cell_radius`, in `(0, 1)`.
#' @return A `ggplot` object with attribute `"ts_boundary_mode"`.
ts_plot_spatial_boundaries <- function(coords,
                                       fill_col,
                                       mode = c("both", "filled", "outlined"),
                                       x_col = "x",
                                       y_col = "y",
                                       cell_radius = 1.0,
                                       nucleus_ratio = 0.45) {
  coords <- .sp_ext_check_coords(coords, x_col, y_col)
  mode <- match.arg(mode)

  if (!is.null(fill_col)) {
    if (!is.character(fill_col) || length(fill_col) != 1L || !(fill_col %in% names(coords))) {
      stop(.sp_ext_stop(sprintf("Column '%s' must exist in 'coords'.", as.character(fill_col)[1L])))
    }
  }
  if (!is.numeric(cell_radius) || length(cell_radius) != 1L || !is.finite(cell_radius) || cell_radius <= 0) {
    stop(.sp_ext_stop("'cell_radius' must be a single positive finite number."))
  }
  if (!is.numeric(nucleus_ratio) || length(nucleus_ratio) != 1L || !is.finite(nucleus_ratio) ||
      nucleus_ratio <= 0 || nucleus_ratio >= 1) {
    stop(.sp_ext_stop("'nucleus_ratio' must be a single finite number strictly between 0 and 1."))
  }

  ok <- is.finite(coords[[x_col]]) & is.finite(coords[[y_col]])
  df <- coords[ok, , drop = FALSE]
  if (nrow(df) < 1L) {
    stop(.sp_ext_stop("At least 1 finite coordinate row is required."))
  }

  cell_df <- .sp_ext_circle_polys(df, x_col, y_col, fill_col, cell_radius, layer_name = "cell")
  nuc_df <- .sp_ext_circle_polys(
    df, x_col, y_col, fill_col, cell_radius * nucleus_ratio, layer_name = "nucleus"
  )

  has_fill <- !is.null(fill_col)
  is_num_fill <- has_fill && is.numeric(df[[fill_col]])

  p <- ggplot2::ggplot()

  if (identical(mode, "filled")) {
    if (has_fill) {
      p <- p +
        ggplot2::geom_polygon(
          data = cell_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, fill = .data[[fill_col]]),
          color = NA, alpha = 0.45
        ) +
        ggplot2::geom_polygon(
          data = nuc_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, fill = .data[[fill_col]]),
          color = NA, alpha = 0.90
        )
    } else {
      p <- p +
        ggplot2::geom_polygon(
          data = cell_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
          fill = "#0284C7", color = NA, alpha = 0.40
        ) +
        ggplot2::geom_polygon(
          data = nuc_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
          fill = "#0F172A", color = NA, alpha = 0.85
        )
    }
  } else if (identical(mode, "outlined")) {
    if (has_fill) {
      p <- p +
        ggplot2::geom_polygon(
          data = cell_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, color = .data[[fill_col]]),
          fill = NA, linewidth = 0.65
        ) +
        ggplot2::geom_polygon(
          data = nuc_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, color = .data[[fill_col]]),
          fill = NA, linewidth = 0.45, linetype = "dashed"
        )
    } else {
      p <- p +
        ggplot2::geom_polygon(
          data = cell_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
          fill = NA, color = "#0284C7", linewidth = 0.65
        ) +
        ggplot2::geom_polygon(
          data = nuc_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
          fill = NA, color = "#0F172A", linewidth = 0.45, linetype = "dashed"
        )
    }
  } else {
    # mode == "both"
    if (has_fill) {
      p <- p +
        ggplot2::geom_polygon(
          data = cell_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, fill = .data[[fill_col]]),
          color = "#1E293B", linewidth = 0.45, alpha = 0.40
        ) +
        ggplot2::geom_polygon(
          data = nuc_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id, fill = .data[[fill_col]]),
          color = "#0F172A", linewidth = 0.35, alpha = 0.85
        )
    } else {
      p <- p +
        ggplot2::geom_polygon(
          data = cell_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
          fill = "#0284C7", color = "#1E293B", linewidth = 0.45, alpha = 0.35
        ) +
        ggplot2::geom_polygon(
          data = nuc_df,
          ggplot2::aes(x = .data$px, y = .data$py, group = .data$poly_id),
          fill = "#0F172A", color = "#FFFFFF", linewidth = 0.30, alpha = 0.80
        )
    }
  }

  if (is_num_fill) {
    if (identical(mode, "outlined")) {
      p <- p + ggplot2::scale_color_viridis_c(option = "C")
    } else {
      p <- p + ggplot2::scale_fill_viridis_c(option = "C")
    }
  }

  p <- p +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Spatial cell & nucleus boundaries",
      subtitle = sprintf("Mode: %s | n = %d cells | r = %.2g (nucleus %.0f%%)",
                         mode, nrow(df), cell_radius, nucleus_ratio * 100),
      x = x_col,
      y = y_col,
      fill = if (has_fill && !identical(mode, "outlined")) fill_col else NULL,
      color = if (has_fill && identical(mode, "outlined")) fill_col else NULL
    ) +
    .sp_ext_theme("minimal")

  attr(p, "ts_boundary_mode") <- mode
  p
}

# =============================================================================
# SP-05 — Boolean obsSets Manager (Vitessce)
# =============================================================================

#' Combine observation sets via Boolean logic (SP-05)
#'
#' @param sets_list Non-empty list of either equal-length logical vectors or
#'   character/ID vectors.
#' @param op Boolean operator: `"AND"` (intersection), `"OR"` (union), or
#'   `"NOT"` (complement for 1 set using `universe`, or set difference
#'   `set1 \ (set2 U ...)` for >= 2 sets).
#' @param universe Optional character vector of all observation IDs (required
#'   when `op == "NOT"` with a single ID set; also restricts ID output when set).
#' @return Named list with `mask_or_ids`, `n_selected`, `op`, and `n_sets`.
ts_spatial_obsset_boolean <- function(sets_list,
                                      op = c("AND", "OR", "NOT"),
                                      universe = NULL) {
  op <- match.arg(op)
  if (!is.list(sets_list) || length(sets_list) < 1L) {
    stop(.sp_ext_stop("'sets_list' must be a non-empty list of logical or ID sets."))
  }

  n_sets <- length(sets_list)
  is_log <- vapply(sets_list, is.logical, logical(1))
  is_id <- vapply(sets_list, function(s) is.character(s) || is.factor(s) || is.integer(s), logical(1))

  if (all(is_log)) {
    lens <- vapply(sets_list, length, integer(1))
    if (length(unique(lens)) != 1L) {
      stop(.sp_ext_stop("All logical sets in 'sets_list' must have the same length."))
    }
    clean_sets <- lapply(sets_list, function(x) {
      x[is.na(x)] <- FALSE
      x
    })
    res <- switch(
      op,
      "AND" = Reduce(`&`, clean_sets),
      "OR" = Reduce(`|`, clean_sets),
      "NOT" = {
        if (n_sets == 1L) {
          !clean_sets[[1L]]
        } else {
          clean_sets[[1L]] & !Reduce(`|`, clean_sets[-1L])
        }
      }
    )
    n_sel <- as.integer(sum(res, na.rm = TRUE))
  } else if (all(is_id)) {
    id_sets <- lapply(sets_list, function(x) {
      unique(as.character(stats::na.omit(x)))
    })
    univ <- if (!is.null(universe)) unique(as.character(stats::na.omit(universe))) else NULL
    res <- switch(
      op,
      "AND" = Reduce(intersect, id_sets),
      "OR" = Reduce(union, id_sets),
      "NOT" = {
        if (n_sets == 1L) {
          if (is.null(univ)) {
            stop(.sp_ext_stop("'universe' is required for op = 'NOT' with a single ID set."))
          }
          setdiff(univ, id_sets[[1L]])
        } else {
          others <- unique(unlist(id_sets[-1L], use.names = FALSE))
          setdiff(id_sets[[1L]], others)
        }
      }
    )
    if (!is.null(univ)) {
      res <- intersect(univ, res)
    }
    n_sel <- as.integer(length(res))
  } else {
    stop(.sp_ext_stop("All sets in 'sets_list' must be uniformly logical or uniformly character/ID vectors."))
  }

  list(
    mask_or_ids = res,
    n_selected = n_sel,
    op = op,
    n_sets = n_sets
  )
}

# =============================================================================
# SP-07 — Compact Reversible URL-Safe View Bookmark Serializer
# =============================================================================

#' Encode a spatial view state list into a compact URL-safe string (SP-07)
#'
#' Uses `jsonlite` + base64url (`j1.`) when `jsonlite` is installed, and falls
#' back to a typed `key=val` + base64url (`k1.`) format otherwise.
#'
#' @param state_list Named list of view state parameters (e.g. `zoom`,
#'   `contrast`, `palette`, `opacity`, `active_roi`).
#' @return Single compact URL-safe character string.
ts_spatial_bookmark_encode <- function(state_list) {
  if (!is.list(state_list)) {
    stop(.sp_ext_stop("'state_list' must be a list."))
  }
  if (length(state_list) > 0L && (is.null(names(state_list)) || any(!nzchar(names(state_list))))) {
    stop(.sp_ext_stop("All elements of 'state_list' must be named."))
  }

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    json_txt <- as.character(jsonlite::toJSON(
      state_list,
      auto_unbox = TRUE,
      null = "null",
      digits = NA
    ))
    raw_bytes <- charToRaw(enc2utf8(json_txt))
    paste0("j1.", .sp_ext_b64url_encode(raw_bytes))
  } else {
    kv_txt <- .sp_ext_kv_encode(state_list)
    raw_bytes <- charToRaw(enc2utf8(kv_txt))
    paste0("k1.", .sp_ext_b64url_encode(raw_bytes))
  }
}

#' Decode a URL-safe spatial view bookmark string (SP-07)
#'
#' @param encoded Single character string produced by `ts_spatial_bookmark_encode()`.
#' @return Named list of decoded view state parameters.
ts_spatial_bookmark_decode <- function(encoded) {
  if (!is.character(encoded) || length(encoded) != 1L || is.na(encoded) || !nzchar(encoded)) {
    stop(.sp_ext_stop("'encoded' must be a non-empty single character string."))
  }
  prefix <- substr(encoded, 1L, 3L)
  body <- substr(encoded, 4L, nchar(encoded))

  if (identical(prefix, "j1.")) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop(.sp_ext_stop("Package 'jsonlite' is required to decode 'j1.' bookmarks."))
    }
    raw_bytes <- .sp_ext_b64url_decode(body)
    json_txt <- rawToChar(raw_bytes)
    Encoding(json_txt) <- "UTF-8"
    out <- tryCatch(
      jsonlite::fromJSON(json_txt, simplifyVector = TRUE),
      error = function(e) stop(.sp_ext_stop(paste0("Failed to parse JSON bookmark: ", conditionMessage(e))))
    )
    if (!is.list(out)) {
      stop(.sp_ext_stop("Decoded bookmark did not produce a list."))
    }
    out
  } else if (identical(prefix, "k1.")) {
    raw_bytes <- .sp_ext_b64url_decode(body)
    kv_txt <- rawToChar(raw_bytes)
    Encoding(kv_txt) <- "UTF-8"
    .sp_ext_kv_decode(kv_txt)
  } else {
    stop(.sp_ext_stop(sprintf("Unsupported bookmark format prefix '%s'.", prefix)))
  }
}

# =============================================================================
# SP-11 — Intensity Histogram with Contrast Window (AtoMx / Xenium)
# =============================================================================

#' Plot spatial intensity histogram with optional contrast window lines (SP-11)
#'
#' @param values Numeric vector of intensity/expression values.
#' @param scale X-axis scale: `"linear"` or `"log10"`.
#' @param window_low Optional lower contrast window threshold (in original scale).
#' @param window_high Optional upper contrast window threshold (in original scale).
#' @param bins Integer number of histogram bins.
#' @return A `ggplot` object with attributes `"ts_hist_scale"` and `"ts_window"`.
ts_plot_spatial_intensity_hist <- function(values,
                                           scale = c("linear", "log10"),
                                           window_low = NULL,
                                           window_high = NULL,
                                           bins = 40L) {
  scale <- match.arg(scale)
  if (!is.numeric(values) || length(values) < 1L) {
    stop(.sp_ext_stop("'values' must be a non-empty numeric vector."))
  }
  bins <- max(5L, min(as.integer(bins)[1L], 500L))

  if (!is.null(window_low)) {
    if (!is.numeric(window_low) || length(window_low) != 1L || !is.finite(window_low)) {
      stop(.sp_ext_stop("'window_low' must be a single finite numeric value or NULL."))
    }
  }
  if (!is.null(window_high)) {
    if (!is.numeric(window_high) || length(window_high) != 1L || !is.finite(window_high)) {
      stop(.sp_ext_stop("'window_high' must be a single finite numeric value or NULL."))
    }
  }
  if (!is.null(window_low) && !is.null(window_high) && window_low > window_high) {
    stop(.sp_ext_stop("'window_low' must be <= 'window_high'."))
  }

  fin <- values[is.finite(values)]
  if (length(fin) < 1L) {
    stop(.sp_ext_stop("'values' must contain at least 1 finite number."))
  }

  if (identical(scale, "log10")) {
    pos <- fin[fin > 0]
    if (length(pos) < 1L) {
      stop(.sp_ext_stop("No strictly positive finite values available for log10 scale."))
    }
    if (!is.null(window_low) && window_low <= 0) {
      stop(.sp_ext_stop("'window_low' must be > 0 for log10 scale."))
    }
    if (!is.null(window_high) && window_high <= 0) {
      stop(.sp_ext_stop("'window_high' must be > 0 for log10 scale."))
    }
    plot_vals <- log10(pos)
    w_low <- if (!is.null(window_low)) log10(window_low) else NULL
    w_high <- if (!is.null(window_high)) log10(window_high) else NULL
    x_lab <- "log10(Intensity)"
    sub_txt <- sprintf("Scale: log10 | n = %d positive values (dropped %d <= 0)",
                       length(pos), length(fin) - length(pos))
  } else {
    plot_vals <- fin
    w_low <- window_low
    w_high <- window_high
    x_lab <- "Intensity"
    sub_txt <- sprintf("Scale: linear | n = %d finite values", length(fin))
  }

  df <- data.frame(val = plot_vals)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$val)) +
    ggplot2::geom_histogram(
      bins = bins,
      fill = "#0284C7",
      color = "#FFFFFF",
      alpha = 0.85,
      linewidth = 0.25
    )

  if (!is.null(w_low)) {
    p <- p + ggplot2::geom_vline(
      xintercept = w_low,
      linetype = "dashed",
      color = "#DC2626",
      linewidth = 0.8
    )
  }
  if (!is.null(w_high)) {
    p <- p + ggplot2::geom_vline(
      xintercept = w_high,
      linetype = "dashed",
      color = "#D97706",
      linewidth = 0.8
    )
  }

  p <- p +
    ggplot2::labs(
      title = "Spatial intensity distribution",
      subtitle = sub_txt,
      x = x_lab,
      y = "Count"
    ) +
    .sp_ext_theme("minimal")

  attr(p, "ts_hist_scale") <- scale
  attr(p, "ts_window") <- list(low = window_low, high = window_high)
  p
}

# =============================================================================
# A-SP-09 — Lazy Load / Manual Unload Heavy Spatial Objects (TissUUmaps 4)
# =============================================================================

#' Inventory spatial datasets and their RAM / lazy-unload state (A-SP-09)
#'
#' @param spatial_datasets Named list of spatial dataset objects (each containing
#'   `sketch`, `bpcells_dir`, `coords`, etc.).
#' @param active_name Optional character name of the currently active dataset.
#' @return A `data.frame` summarizing each dataset's state, RAM footprint,
#'   sketch cell count, total cell count, disk backing, and reloadability.
ts_spatial_object_inventory <- function(spatial_datasets, active_name = NULL) {
  empty_df <- data.frame(
    dataset = character(0),
    is_active = logical(0),
    state = character(0),
    ram_mb = numeric(0),
    sketch_cells = integer(0),
    n_total = integer(0),
    has_bpcells_dir = logical(0),
    has_histology = logical(0),
    reloadable = logical(0),
    stringsAsFactors = FALSE
  )
  if (is.null(spatial_datasets) || length(spatial_datasets) == 0L) {
    return(empty_df)
  }
  if (!is.list(spatial_datasets)) {
    stop(errorCondition(
      paste0("'spatial_datasets' doit être une liste nommée."),
      class = "spatial_lazy_error"
    ))
  }

  nms <- names(spatial_datasets)
  if (is.null(nms)) {
    nms <- paste0("dataset_", seq_along(spatial_datasets))
  } else {
    bad <- is.na(nms) | !nzchar(nms)
    if (any(bad)) nms[bad] <- paste0("dataset_", which(bad))
  }

  eff_active <- if (!is.null(active_name) && length(active_name) >= 1L &&
                    !is.na(active_name[1L]) && nzchar(as.character(active_name[1L]))) {
    as.character(active_name[1L])
  } else {
    attr(spatial_datasets, "active_name")
  }

  rows <- lapply(seq_along(spatial_datasets), function(i) {
    nm <- nms[i]
    ds <- spatial_datasets[[i]]
    if (!is.list(ds)) {
      stop(errorCondition(
        paste0("Entrée spatiale invalide pour '", nm, "'."),
        class = "spatial_lazy_error"
      ))
    }
    has_sketch <- !is.null(ds$sketch)
    is_unloaded <- isTRUE(ds$unloaded)
    has_bp <- !is.null(ds$bpcells_dir) && is.character(ds$bpcells_dir) &&
      length(ds$bpcells_dir) == 1L && !is.na(ds$bpcells_dir) &&
      nzchar(ds$bpcells_dir) && dir.exists(ds$bpcells_dir)
    has_snap <- !is.null(ds$lazy_snapshot_path) && is.character(ds$lazy_snapshot_path) &&
      length(ds$lazy_snapshot_path) == 1L && !is.na(ds$lazy_snapshot_path) &&
      nzchar(ds$lazy_snapshot_path) && file.exists(ds$lazy_snapshot_path)
    has_hist <- !is.null(ds$histology) && length(ds$histology) > 0L

    state <- if (has_sketch && !is_unloaded) {
      "loaded"
    } else if (has_snap || has_bp) {
      "unloaded_disk"
    } else {
      "metadata_only"
    }

    sk_cells <- if (has_sketch) {
      val <- tryCatch(as.integer(ncol(ds$sketch))[1L], error = function(e) 0L)
      if (is.na(val)) 0L else val
    } else {
      0L
    }
    n_tot <- if (!is.null(ds$n_total) && length(ds$n_total) >= 1L &&
                 suppressWarnings(is.finite(as.numeric(ds$n_total[1L])))) {
      as.integer(ds$n_total[1L])
    } else {
      sk_cells
    }
    ram_mb <- round(as.numeric(utils::object.size(ds)) / (1024^2), 4)
    is_act <- (!is.null(eff_active) && identical(nm, eff_active)) || isTRUE(ds$is_active)

    data.frame(
      dataset = nm,
      is_active = is_act,
      state = state,
      ram_mb = ram_mb,
      sketch_cells = sk_cells,
      n_total = n_tot,
      has_bpcells_dir = isTRUE(has_bp),
      has_histology = isTRUE(has_hist),
      reloadable = isTRUE(has_snap || has_bp),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

#' Manually unload heavy RAM fields from an inactive spatial dataset (A-SP-09)
#'
#' Saves an optional compressed lazy-reload snapshot of `sketch` and `histology`
#' into a confined `cache_dir` (or alongside `bpcells_dir`), drops heavy RAM
#' fields (`sketch <- NULL`, clears `histology` pixel arrays), sets
#' `unloaded = TRUE`, and preserves lightweight metadata (`n_total`,
#' `bpcells_dir`, `raw_dir`, `coords`, `sample_name`).
#'
#' @param spatial_datasets Named list of spatial dataset objects.
#' @param name Character scalar naming the dataset to unload.
#' @param cache_dir Optional directory path for storing compressed lazy
#'   snapshots. Must not contain `..` path traversal.
#' @param allow_active Logical; if `FALSE` (default), refuses to unload the
#'   active dataset.
#' @param active_name Optional active dataset name override.
#' @return List with `spatial_datasets`, `freed_mb_est`, `state`,
#'   `snapshot_path`, and `dataset`.
.sp_lazy_get_dataset <- function(spatial_datasets, name, action_label = "décharger") {
  if (!is.list(spatial_datasets)) {
    stop(errorCondition(
      paste0("'spatial_datasets' doit être une liste nommée."),
      class = "spatial_lazy_error"
    ))
  }
  if (is.null(name) || !is.character(name) ||
      length(name) != 1L || is.na(name) || !nzchar(name)) {
    stop(errorCondition(
      paste0("Le nom du jeu de données spatial à ", action_label, " est requis."),
      class = "spatial_lazy_error"
    ))
  }
  if (!(name %in% names(spatial_datasets))) {
    stop(errorCondition(
      paste0("Jeu de données spatial introuvable : '", name, "'."),
      class = "spatial_lazy_error"
    ))
  }
  ds <- spatial_datasets[[name]]
  if (!is.list(ds)) {
    stop(errorCondition(
      paste0("Entrée spatiale invalide pour '", name, "'."),
      class = "spatial_lazy_error"
    ))
  }
  ds
}

ts_spatial_unload_dataset <- function(spatial_datasets,
                                      name,
                                      cache_dir = NULL,
                                      allow_active = FALSE,
                                      active_name = NULL) {
  if (missing(name)) name <- NULL
  ds <- .sp_lazy_get_dataset(spatial_datasets, name, action_label = "décharger")

  eff_active <- if (!is.null(active_name) && length(active_name) >= 1L &&
                    !is.na(active_name[1L]) && nzchar(as.character(active_name[1L]))) {
    as.character(active_name[1L])
  } else {
    attr(spatial_datasets, "active_name")
  }
  is_act <- (!is.null(eff_active) && identical(name, eff_active)) || isTRUE(ds$is_active)
  if (is_act && !isTRUE(allow_active)) {
    stop(errorCondition(
      paste0("Impossible de décharger l'échantillon spatial actif '", name, "' (activez allow_active = TRUE ou changez d'échantillon actif)."),
      class = "spatial_lazy_error"
    ))
  }

  snap_dir <- NULL
  if (!is.null(cache_dir)) {
    if (!is.character(cache_dir) || length(cache_dir) != 1L ||
        is.na(cache_dir) || !nzchar(cache_dir)) {
      stop(errorCondition(
        paste0("'cache_dir' doit être un chemin de répertoire non vide."),
        class = "spatial_lazy_error"
      ))
    }
    if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", cache_dir)) {
      stop(errorCondition(
        paste0("Chemin 'cache_dir' non autorisé (traversée '..' interdite) : ", cache_dir),
        class = "spatial_lazy_error"
      ))
    }
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(cache_dir)) {
      stop(errorCondition(
        paste0("Impossible de créer le répertoire de cache paresseux : ", cache_dir),
        class = "spatial_lazy_error"
      ))
    }
    snap_dir <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)
  } else if (!is.null(ds$bpcells_dir) && is.character(ds$bpcells_dir) &&
             length(ds$bpcells_dir) == 1L && !is.na(ds$bpcells_dir) &&
             nzchar(ds$bpcells_dir) &&
             !grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", ds$bpcells_dir) &&
             dir.exists(dirname(ds$bpcells_dir))) {
    snap_dir <- normalizePath(dirname(ds$bpcells_dir), winslash = "/", mustWork = TRUE)
  }

  if (isTRUE(ds$unloaded) && is.null(ds$sketch)) {
    has_disk <- (!is.null(ds$lazy_snapshot_path) && file.exists(ds$lazy_snapshot_path)) ||
      (!is.null(ds$bpcells_dir) && dir.exists(ds$bpcells_dir))
    return(list(
      spatial_datasets = spatial_datasets,
      freed_mb_est = 0,
      state = if (has_disk) "unloaded_disk" else "metadata_only",
      snapshot_path = ds$lazy_snapshot_path,
      dataset = name
    ))
  }

  has_bpcells <- !is.null(ds$bpcells_dir) && is.character(ds$bpcells_dir) &&
    length(ds$bpcells_dir) == 1L && !is.na(ds$bpcells_dir) &&
    nzchar(ds$bpcells_dir) &&
    !grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", ds$bpcells_dir) &&
    dir.exists(ds$bpcells_dir)
  has_existing_snap <- !is.null(ds$lazy_snapshot_path) && is.character(ds$lazy_snapshot_path) &&
    length(ds$lazy_snapshot_path) == 1L && !is.na(ds$lazy_snapshot_path) &&
    nzchar(ds$lazy_snapshot_path) && file.exists(ds$lazy_snapshot_path)

  if (is.null(snap_dir) && !has_bpcells && !has_existing_snap) {
    stop(errorCondition(
      paste0("Impossible de décharger '", name, "' sans copie sur disque : fournissez un 'cache_dir' valide ou un répertoire BPCells existant."),
      class = "spatial_lazy_error"
    ))
  }
  if (is.null(ds$sketch) && is.null(ds$histology) && !has_bpcells && !has_existing_snap) {
    stop(errorCondition(
      paste0("Impossible de décharger '", name, "' : aucune donnée rechargeable en RAM ni sur disque."),
      class = "spatial_lazy_error"
    ))
  }

  ram_before <- as.numeric(utils::object.size(ds)) / (1024^2)

  snapshot_path <- NULL
  if (!is.null(snap_dir) && (!is.null(ds$sketch) || !is.null(ds$histology))) {
    safe_slug <- gsub("[^A-Za-z0-9_.-]", "_", name)
    if (!nzchar(safe_slug)) safe_slug <- "spatial_dataset"
    snapshot_path <- file.path(snap_dir, paste0("lazy_snapshot_", safe_slug, ".rds"))
    norm_snap <- normalizePath(snapshot_path, winslash = "/", mustWork = FALSE)
    if (!startsWith(norm_snap, paste0(snap_dir, "/")) &&
        !identical(dirname(norm_snap), snap_dir)) {
      stop(errorCondition(
        paste0("Chemin de snapshot hors du répertoire confiné : ", snapshot_path),
        class = "spatial_lazy_error"
      ))
    }
    snap_payload <- list(
      schema = "biomentat-spatial-lazy/v1",
      name = name,
      sketch = ds$sketch,
      histology = ds$histology,
      saved_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )
    tryCatch(
      saveRDS(snap_payload, file = snapshot_path, compress = TRUE),
      error = function(e) {
        stop(errorCondition(
          paste0("Échec de l'écriture du snapshot paresseux pour '", name, "' : ", conditionMessage(e)),
          class = "spatial_lazy_error"
        ))
      }
    )
  }

  if (is.null(ds$n_total) && !is.null(ds$sketch)) {
    ds$n_total <- tryCatch(as.integer(ncol(ds$sketch)), error = function(e) NULL)
  }

  ds$sketch <- NULL
  if (!is.null(ds$histology)) ds$histology <- NULL
  if ("raw_bg_obj" %in% names(ds)) ds$raw_bg_obj <- NULL

  ds$unloaded <- TRUE
  ds$unloaded_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  if (!is.null(snapshot_path)) ds$lazy_snapshot_path <- snapshot_path

  ram_after <- as.numeric(utils::object.size(ds)) / (1024^2)
  freed_mb_est <- max(0, round(ram_before - ram_after, 4))

  spatial_datasets[[name]] <- ds
  has_disk <- (!is.null(ds$lazy_snapshot_path) && file.exists(ds$lazy_snapshot_path)) ||
    (!is.null(ds$bpcells_dir) && dir.exists(ds$bpcells_dir))

  list(
    spatial_datasets = spatial_datasets,
    freed_mb_est = freed_mb_est,
    state = if (has_disk) "unloaded_disk" else "metadata_only",
    snapshot_path = ds$lazy_snapshot_path,
    dataset = name
  )
}

#' Lazy-reload an unloaded spatial dataset from snapshot or BPCells disk store (A-SP-09)
#'
#' @param spatial_datasets Named list of spatial dataset objects.
#' @param name Character scalar naming the dataset to reload.
#' @return List with `spatial_datasets`, `source` (`"already_loaded"`,
#'   `"snapshot"`, or `"bpcells_dir"`), `state` (`"loaded"`), and `dataset`.
ts_spatial_reload_dataset <- function(spatial_datasets, name) {
  if (missing(name)) name <- NULL
  ds <- .sp_lazy_get_dataset(spatial_datasets, name, action_label = "recharger")

  if (!isTRUE(ds$unloaded) && !is.null(ds$sketch)) {
    return(list(
      spatial_datasets = spatial_datasets,
      source = "already_loaded",
      state = "loaded",
      dataset = name
    ))
  }

  snap_path <- ds$lazy_snapshot_path
  if (!is.null(snap_path) && is.character(snap_path) &&
      length(snap_path) == 1L && !is.na(snap_path) && nzchar(snap_path)) {
    if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", snap_path)) {
      stop(errorCondition(
        paste0("Chemin de snapshot invalide (traversée '..' interdite) : ", snap_path),
        class = "spatial_lazy_error"
      ))
    }
    if (file.exists(snap_path)) {
      snap <- tryCatch(
        readRDS(snap_path),
        error = function(e) {
          stop(errorCondition(
            paste0("Lecture du snapshot paresseux échouée pour '", name, "' : ", conditionMessage(e)),
            class = "spatial_lazy_error"
          ))
        }
      )
      if (is.list(snap) && !is.null(snap$sketch)) {
        ds$sketch <- snap$sketch
        if (!is.null(snap$histology)) ds$histology <- snap$histology
        ds$unloaded <- FALSE
        ds$reloaded_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
        spatial_datasets[[name]] <- ds
        return(list(
          spatial_datasets = spatial_datasets,
          source = "snapshot",
          state = "loaded",
          dataset = name
        ))
      }
    }
  }

  bp_dir <- ds$bpcells_dir
  if (!is.null(bp_dir) && is.character(bp_dir) &&
      length(bp_dir) == 1L && !is.na(bp_dir) && nzchar(bp_dir) &&
      !grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", bp_dir) &&
      dir.exists(bp_dir)) {
    if (!requireNamespace("BPCells", quietly = TRUE) ||
        !requireNamespace("SeuratObject", quietly = TRUE)) {
      stop(errorCondition(
        paste0("Packages 'BPCells' et 'SeuratObject' requis pour recharger '", name, "' depuis le disque."),
        class = "spatial_lazy_error"
      ))
    }
    bp_mat <- tryCatch(
      BPCells::open_matrix_dir(bp_dir),
      error = function(e) {
        stop(errorCondition(
          paste0("Ouverture BPCells impossible pour '", name, "' : ", conditionMessage(e)),
          class = "spatial_lazy_error"
        ))
      }
    )
    n_bp <- ncol(bp_mat)
    if (is.null(n_bp) || n_bp < 1L) {
      stop(errorCondition(
        paste0("Matrice BPCells vide pour '", name, "'."),
        class = "spatial_lazy_error"
      ))
    }
    max_sk <- 50000L
    sub_mat <- if (n_bp > max_sk) {
      idx <- unique(as.integer(round(seq.int(1L, n_bp, length.out = max_sk))))
      bp_mat[, idx, drop = FALSE]
    } else {
      bp_mat
    }
    counts_in <- tryCatch(methods::as(sub_mat, "dgCMatrix"), error = function(e) sub_mat)
    proj <- if (!is.null(ds$project) && length(ds$project) >= 1L &&
                nzchar(as.character(ds$project[1L]))) {
      as.character(ds$project[1L])
    } else {
      name
    }
    sk_obj <- tryCatch(
      SeuratObject::CreateSeuratObject(counts = counts_in, project = proj),
      error = function(e) {
        stop(errorCondition(
          paste0("Reconstruction du sketch Seurat échouée pour '", name, "' : ", conditionMessage(e)),
          class = "spatial_lazy_error"
        ))
      }
    )
    if (requireNamespace("Seurat", quietly = TRUE)) {
      sk_obj <- tryCatch(Seurat::NormalizeData(sk_obj, verbose = FALSE), error = function(e) sk_obj)
    }
    if (is.null(ds$n_total)) ds$n_total <- as.integer(n_bp)
    ds$sketch <- sk_obj
    ds$unloaded <- FALSE
    ds$reloaded_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    spatial_datasets[[name]] <- ds
    return(list(
      spatial_datasets = spatial_datasets,
      source = "bpcells_dir",
      state = "loaded",
      dataset = name
    ))
  }

  stop(errorCondition(
    paste0("Impossible de recharger '", name, "' : aucun snapshot paresseux ni répertoire BPCells valide sur disque."),
    class = "spatial_lazy_error"
  ))
}

#' Summarize RAM footprint and lazy-unload status across spatial datasets (A-SP-09)
#'
#' @param spatial_datasets Named list of spatial dataset objects.
#' @param active_name Optional character name of the active dataset.
#' @return List with `n_total_ds`, `n_loaded`, `n_unloaded`, `total_ram_mb`,
#'   `reclaimable_inactive_mb`, and `inventory`.
ts_spatial_memory_summary <- function(spatial_datasets, active_name = NULL) {
  inv <- ts_spatial_object_inventory(spatial_datasets, active_name = active_name)
  n_total_ds <- as.integer(nrow(inv))
  n_loaded <- as.integer(sum(inv$state == "loaded"))
  n_unloaded <- as.integer(sum(inv$state != "loaded"))
  total_ram_mb <- round(sum(inv$ram_mb, na.rm = TRUE), 4)
  reclaimable_inactive_mb <- round(
    sum(inv$ram_mb[inv$state == "loaded" & !inv$is_active], na.rm = TRUE),
    4
  )
  list(
    n_total_ds = n_total_ds,
    n_loaded = n_loaded,
    n_unloaded = n_unloaded,
    total_ram_mb = total_ram_mb,
    reclaimable_inactive_mb = reclaimable_inactive_mb,
    inventory = inv
  )
}

# =============================================================================
# AM-SP-07 — Spatial Deconvolution Pie-Chart Map per Spot (Giotto Suite)
# =============================================================================

.sp_ext_default_pie_palette <- c(
  "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7",
  "#56B4E9", "#F0E442", "#334155", "#0EA5E9", "#10B981",
  "#F59E0B", "#EF4444", "#8B5CF6", "#14B8A6", "#F97316",
  "#EC4899", "#6366F1", "#84CC16", "#64748B", "#A855F7"
)

.sp_ext_auto_pie_radius <- function(x, y) {
  n <- length(x)
  if (n < 2L) return(1.0)
  sub_idx <- if (n > 500L) {
    unique(as.integer(round(seq.int(1L, n, length.out = 500L))))
  } else {
    seq_len(n)
  }
  xs <- x[sub_idx]
  ys <- y[sub_idx]
  dx <- outer(xs, xs, "-")
  dy <- outer(ys, ys, "-")
  d2 <- dx * dx + dy * dy
  diag(d2) <- Inf
  nn <- sqrt(apply(d2, 1L, min))
  nn <- nn[is.finite(nn) & nn > 0]
  if (length(nn) > 0L) {
    return(0.42 * stats::median(nn))
  }
  span <- max(diff(range(x)), diff(range(y)), 1.0)
  0.03 * span
}

#' Build pie-wedge polygon data.frame for spatial deconvolution spots (AM-SP-07)
#'
#' Pure-R/ggplot2 implementation (no `scatterpie` dependency). Normalizes each
#' spot row of `prop_mat` to sum to 1, validates against negative or non-finite
#' values, gracefully drops all-NA / zero-sum rows with a warning, and returns
#' polygon vertices for each non-zero cell-type wedge centered at `(x, y)`.
#'
#' @param coords_df Data frame with numeric `x` and `y` columns.
#' @param prop_mat Numeric matrix or data.frame of spot-by-cell-type proportions
#'   (or non-negative weights).
#' @param radius Optional single positive finite numeric radius. When `NULL`,
#'   inferred as `0.42 * median(nearest-neighbor distance)`.
#' @param n_arc Integer number of arc segments for a full circle (`>= 2L`).
#' @param max_spots Maximum number of spots rendered; deterministically
#'   subsampled when exceeded (with a warning).
#' @return A `data.frame` with columns `poly_id`, `spot_id`, `x`, `y`,
#'   `cell_type`, `proportion`, `radius`, plus attributes `"ts_pie_radius"`,
#'   `"ts_n_spots"`, `"ts_n_cell_types"`, and `"ts_n_dropped_spots"`.
ts_spatial_pie_polygons <- function(coords_df,
                                    prop_mat,
                                    radius = NULL,
                                    n_arc = 16L,
                                    max_spots = 2000L) {
  coords_df <- .sp_ext_check_coords(coords_df, "x", "y")

  if (is.data.frame(prop_mat)) {
    if (!all(vapply(prop_mat, is.numeric, logical(1)))) {
      stop(.sp_ext_stop("All columns of 'prop_mat' must be numeric."))
    }
    prop_mat <- as.matrix(prop_mat)
  }
  if (!is.matrix(prop_mat) || !is.numeric(prop_mat)) {
    stop(.sp_ext_stop("'prop_mat' must be a numeric matrix or numeric data.frame."))
  }
  if (nrow(prop_mat) < 1L || ncol(prop_mat) < 1L) {
    stop(.sp_ext_stop("'prop_mat' must have at least 1 row and 1 column."))
  }
  if (nrow(prop_mat) != nrow(coords_df)) {
    stop(.sp_ext_stop("'prop_mat' and 'coords_df' must have the same number of rows."))
  }

  if (!is.numeric(n_arc) || length(n_arc) != 1L || !is.finite(n_arc) || n_arc < 2) {
    stop(.sp_ext_stop("'n_arc' must be a single finite integer >= 2."))
  }
  n_arc <- as.integer(round(n_arc))

  if (!is.numeric(max_spots) || length(max_spots) != 1L || !is.finite(max_spots) || max_spots < 1) {
    stop(.sp_ext_stop("'max_spots' must be a single finite integer >= 1."))
  }
  max_spots <- as.integer(round(max_spots))

  if (!is.null(radius)) {
    if (!is.numeric(radius) || length(radius) != 1L || !is.finite(radius) || radius <= 0) {
      stop(.sp_ext_stop("'radius' must be NULL or a single positive finite number."))
    }
  }

  # Align by rownames when both are non-empty and contain the exact same set
  rn_c <- rownames(coords_df)
  rn_p <- rownames(prop_mat)
  if (!is.null(rn_c) && !is.null(rn_p) && !identical(rn_c, rn_p) &&
      anyDuplicated(rn_c) == 0L && anyDuplicated(rn_p) == 0L &&
      all(rn_c %in% rn_p)) {
    prop_mat <- prop_mat[rn_c, , drop = FALSE]
  }

  ct_names <- colnames(prop_mat)
  if (is.null(ct_names)) {
    ct_names <- paste0("CT_", seq_len(ncol(prop_mat)))
  } else {
    bad_ct <- is.na(ct_names) | !nzchar(ct_names)
    if (any(bad_ct)) ct_names[bad_ct] <- paste0("CT_", which(bad_ct))
    ct_names <- make.unique(ct_names, sep = "_")
  }
  colnames(prop_mat) <- ct_names

  # Reject infinite values and negative proportions
  if (any(is.infinite(prop_mat))) {
    stop(.sp_ext_stop("Infinite values are not allowed in 'prop_mat'."))
  }
  if (any(prop_mat < 0, na.rm = TRUE)) {
    stop(.sp_ext_stop("Negative proportions are not allowed in 'prop_mat'."))
  }

  # Drop non-finite coordinates
  ok_coord <- is.finite(coords_df$x) & is.finite(coords_df$y)
  if (!all(ok_coord)) {
    warning(sprintf("Dropping %d spot(s) with non-finite coordinates.", sum(!ok_coord)),
            call. = FALSE)
  }

  # Identify all-NA and zero-sum rows
  all_na <- apply(prop_mat, 1L, function(r) all(is.na(r)))
  if (any(all_na & ok_coord)) {
    warning(sprintf("Dropping %d spot(s) with all-NA proportions.", sum(all_na & ok_coord)),
            call. = FALSE)
  }

  prop_clean <- prop_mat
  has_partial_na <- !all_na & ok_coord & apply(is.na(prop_clean), 1L, any)
  if (any(has_partial_na)) {
    warning(sprintf("Replacing partial NA values with 0 in %d spot row(s).", sum(has_partial_na)),
            call. = FALSE)
  }
  prop_clean[is.na(prop_clean)] <- 0
  row_sums <- rowSums(prop_clean)
  zero_row <- !all_na & ok_coord & (row_sums <= 0)
  if (any(zero_row)) {
    warning(sprintf("Dropping %d spot(s) with zero total proportion.", sum(zero_row)),
            call. = FALSE)
  }

  keep <- ok_coord & !all_na & (row_sums > 0)
  n_dropped <- as.integer(sum(!keep))
  if (!any(keep)) {
    stop(.sp_ext_stop("No valid spots remain after coordinate and proportion validation."))
  }

  coords_ok <- coords_df[keep, , drop = FALSE]
  prop_ok <- prop_clean[keep, , drop = FALSE]
  rs_ok <- row_sums[keep]
  spot_ids <- if (!is.null(rownames(coords_ok)) && all(nzchar(rownames(coords_ok)))) {
    rownames(coords_ok)
  } else {
    as.character(which(keep))
  }

  # Deterministic subsampling when exceeding max_spots
  if (nrow(coords_ok) > max_spots) {
    warning(sprintf("Subsampling %d spots down to max_spots = %d.", nrow(coords_ok), max_spots),
            call. = FALSE)
    sub_idx <- unique(as.integer(round(seq.int(1L, nrow(coords_ok), length.out = max_spots))))
    coords_ok <- coords_ok[sub_idx, , drop = FALSE]
    prop_ok <- prop_ok[sub_idx, , drop = FALSE]
    rs_ok <- rs_ok[sub_idx]
    spot_ids <- spot_ids[sub_idx]
  }

  # Normalize rows to sum to 1
  prop_norm <- prop_ok / rs_ok

  if (is.null(radius)) {
    radius <- .sp_ext_auto_pie_radius(coords_ok$x, coords_ok$y)
  }

  n_spots <- nrow(coords_ok)
  n_ct <- ncol(prop_norm)
  xs <- coords_ok$x
  ys <- coords_ok$y

  poly_chunks <- vector("list", length = 0L)
  chunk_i <- 0L
  pid_counter <- 0L

  # Reuse .sp_ext_circle_polys for pure single-cell-type spots
  max_p <- apply(prop_norm, 1L, max)
  is_full <- max_p >= (1 - 1e-12)
  if (any(is_full)) {
    full_idx <- which(is_full)
    dom_ct <- ct_names[max.col(prop_norm[full_idx, , drop = FALSE], ties.method = "first")]
    full_df <- data.frame(
      x = xs[full_idx],
      y = ys[full_idx],
      stringsAsFactors = FALSE
    )
    n_circ <- max(n_arc, 16L)
    circ <- .sp_ext_circle_polys(full_df, "x", "y", fill_col = NULL,
                                 radius = radius, n_verts = n_circ, layer_name = "pie")
    pid_vec <- seq_len(length(full_idx))
    chunk_i <- chunk_i + 1L
    poly_chunks[[chunk_i]] <- data.frame(
      poly_id = paste0("p", rep(pid_vec, each = n_circ)),
      spot_id = rep(spot_ids[full_idx], each = n_circ),
      x = circ$px,
      y = circ$py,
      cell_type = rep(dom_ct, each = n_circ),
      proportion = rep(1.0, length(full_idx) * n_circ),
      radius = rep(radius, length(full_idx) * n_circ),
      stringsAsFactors = FALSE
    )
    pid_counter <- length(full_idx)
  }

  wedge_spots <- which(!is_full)
  if (length(wedge_spots) > 0L) {
    # Pre-allocate upper bound list for wedges
    w_chunks <- vector("list", length = length(wedge_spots) * n_ct)
    wi <- 0L
    for (si in wedge_spots) {
      x0 <- xs[si]
      y0 <- ys[si]
      sid <- spot_ids[si]
      row_p <- prop_norm[si, ]
      pos_ct <- which(row_p > 0)
      theta_cur <- pi / 2
      for (ci in pos_ct) {
        frac <- row_p[ci]
        theta_next <- theta_cur - 2 * pi * frac
        n_steps <- max(2L, as.integer(ceiling(n_arc * frac)))
        theta <- seq(theta_cur, theta_next, length.out = n_steps + 1L)
        vx <- c(x0, x0 + radius * cos(theta))
        vy <- c(y0, y0 + radius * sin(theta))
        nv <- length(vx)
        pid_counter <- pid_counter + 1L
        wi <- wi + 1L
        w_chunks[[wi]] <- data.frame(
          poly_id = rep.int(paste0("p", pid_counter), nv),
          spot_id = rep.int(sid, nv),
          x = vx,
          y = vy,
          cell_type = rep.int(ct_names[ci], nv),
          proportion = rep.int(unname(frac), nv),
          radius = rep.int(radius, nv),
          stringsAsFactors = FALSE
        )
        theta_cur <- theta_next
      }
    }
    if (wi > 0L) {
      chunk_i <- chunk_i + 1L
      poly_chunks[[chunk_i]] <- do.call(rbind, w_chunks[seq_len(wi)])
    }
  }

  out <- do.call(rbind, poly_chunks[seq_len(chunk_i)])
  rownames(out) <- NULL
  out$cell_type <- factor(out$cell_type, levels = ct_names)

  attr(out, "ts_pie_radius") <- radius
  attr(out, "ts_n_spots") <- as.integer(n_spots)
  attr(out, "ts_n_cell_types") <- as.integer(n_ct)
  attr(out, "ts_n_dropped_spots") <- n_dropped
  out
}

#' Plot spatial deconvolution pie charts per spot (AM-SP-07)
#'
#' @param coords_df Data frame with numeric `x` and `y` columns.
#' @param prop_mat Numeric matrix or data.frame of spot-by-cell-type proportions.
#' @param radius Optional single positive finite numeric radius.
#' @param palette Optional named or unnamed character vector of fill colors.
#' @param title Plot title string.
#' @return A `ggplot` object with attributes `"ts_pie_polygons"` and
#'   `"ts_pie_radius"`.
ts_plot_spatial_deconv_pies <- function(coords_df,
                                        prop_mat,
                                        radius = NULL,
                                        palette = NULL,
                                        title = "Spatial Deconvolution Pie Map") {
  poly_df <- ts_spatial_pie_polygons(coords_df, prop_mat, radius = radius)
  ct_levels <- levels(poly_df$cell_type)
  n_ct <- length(ct_levels)

  if (is.null(palette)) {
    if (n_ct <= length(.sp_ext_default_pie_palette)) {
      fill_vals <- stats::setNames(.sp_ext_default_pie_palette[seq_len(n_ct)], ct_levels)
    } else {
      fill_vals <- stats::setNames(grDevices::hcl.colors(n_ct, palette = "Dynamic"), ct_levels)
    }
  } else {
    if (!is.character(palette) || length(palette) < 1L || anyNA(palette)) {
      stop(.sp_ext_stop("'palette' must be NULL or a non-empty character vector of colors without NA."))
    }
    if (!is.null(names(palette)) && all(nzchar(names(palette)))) {
      if (!all(ct_levels %in% names(palette))) {
        missing_ct <- setdiff(ct_levels, names(palette))
        stop(.sp_ext_stop(sprintf("Named 'palette' is missing colors for: %s.",
                                  paste(missing_ct, collapse = ", "))))
      }
      fill_vals <- palette[ct_levels]
    } else {
      if (length(palette) < n_ct) {
        stop(.sp_ext_stop(sprintf("'palette' length (%d) must be >= number of cell types (%d).",
                                  length(palette), n_ct)))
      }
      fill_vals <- stats::setNames(palette[seq_len(n_ct)], ct_levels)
    }
  }

  r_used <- attr(poly_df, "ts_pie_radius")
  n_spots <- attr(poly_df, "ts_n_spots")

  p <- ggplot2::ggplot(
    poly_df,
    ggplot2::aes(x = .data$x, y = .data$y, group = .data$poly_id, fill = .data$cell_type)
  ) +
    ggplot2::geom_polygon(color = "#FFFFFF", linewidth = 0.15) +
    ggplot2::scale_fill_manual(values = fill_vals, drop = FALSE) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("n = %d spots | %d cell types | r = %.3g", n_spots, n_ct, r_used),
      x = "x",
      y = "y",
      fill = "Cell type"
    ) +
    .sp_ext_theme("minimal")

  attr(p, "ts_pie_polygons") <- poly_df
  attr(p, "ts_pie_radius") <- r_used
  p
}

# =============================================================================
# AM-SP-11 — Transcript QV & Blank/Negative-Control Probe QC (Sopa)
# =============================================================================

#' Compute transcript quality-value (QV) and blank-probe QC metrics (AM-SP-11)
#'
#' @param tx_df Data frame of single transcripts containing QV and gene columns.
#' @param qv_col Column name containing numeric quality values (QV).
#' @param gene_col Column name containing gene / feature identifiers.
#' @param qv_thresh Minimum passing QV threshold (inclusive).
#' @param blank_pattern Perl regular expression identifying blank or
#'   negative-control features.
#' @return A structured list (class `c("ts_spatial_qv_qc", "list")`) with
#'   `summary`, `blank_summary`, `filtered_df`, `qv_hist`, and `flags`.
ts_spatial_transcript_qv_qc <- function(
  tx_df,
  qv_col = "qv",
  gene_col = "feature_name",
  qv_thresh = 20,
  blank_pattern = "(?i)^(NegControl|Blank|BLANK_|Unassigned|DEPRECATED)"
) {
  if (!is.data.frame(tx_df)) {
    stop(.sp_ext_stop("'tx_df' must be a data.frame."))
  }
  if (!is.character(qv_col) || length(qv_col) != 1L || is.na(qv_col) || !(qv_col %in% names(tx_df))) {
    stop(.sp_ext_stop(sprintf("Column '%s' must exist in 'tx_df'.", as.character(qv_col)[1L])))
  }
  if (!is.character(gene_col) || length(gene_col) != 1L || is.na(gene_col) || !(gene_col %in% names(tx_df))) {
    stop(.sp_ext_stop(sprintf("Column '%s' must exist in 'tx_df'.", as.character(gene_col)[1L])))
  }
  if (!is.numeric(tx_df[[qv_col]])) {
    stop(.sp_ext_stop(sprintf("Column '%s' must be numeric.", qv_col)))
  }
  if (!is.numeric(qv_thresh) || length(qv_thresh) != 1L || !is.finite(qv_thresh)) {
    stop(.sp_ext_stop("'qv_thresh' must be a single finite numeric value."))
  }
  if (!is.character(blank_pattern) || length(blank_pattern) != 1L ||
      is.na(blank_pattern) || !nzchar(blank_pattern)) {
    stop(.sp_ext_stop("'blank_pattern' must be a single non-empty character regex."))
  }
  tryCatch(
    suppressWarnings(grepl(blank_pattern, "", perl = TRUE)),
    error = function(e) {
      stop(.sp_ext_stop(paste0("Invalid 'blank_pattern' regex: ", conditionMessage(e))))
    }
  )

  n_total <- as.integer(nrow(tx_df))
  qv_vals <- as.numeric(tx_df[[qv_col]])
  gene_vals <- as.character(tx_df[[gene_col]])

  is_blank <- if (n_total > 0L) !is.na(gene_vals) & grepl(blank_pattern, gene_vals, perl = TRUE) else logical(0)
  is_na_qv <- !is.finite(qv_vals)
  is_low_qv <- !is_na_qv & (qv_vals < qv_thresh)
  pass_qv <- !is_na_qv & (qv_vals >= qv_thresh)
  pass_qc <- pass_qv & !is_blank

  n_retained <- as.integer(sum(pass_qc))
  n_low_qv <- as.integer(sum(is_low_qv))
  n_na_qv <- as.integer(sum(is_na_qv))
  n_blank <- as.integer(sum(is_blank))
  n_blank_pass_qv <- as.integer(sum(is_blank & pass_qv))

  pct <- function(k, denom) if (denom > 0L) round(100 * k / denom, 4) else NA_real_
  safe_med <- function(x) {
    fx <- x[is.finite(x)]
    if (length(fx) > 0L) as.numeric(stats::median(fx)) else NA_real_
  }

  summary_list <- list(
    n_total = n_total,
    n_retained = n_retained,
    n_low_qv = n_low_qv,
    n_na_qv = n_na_qv,
    n_blank = n_blank,
    n_blank_pass_qv = n_blank_pass_qv,
    pct_retained = pct(n_retained, n_total),
    pct_low_qv = pct(n_low_qv, n_total),
    pct_na_qv = pct(n_na_qv, n_total),
    pct_blank = pct(n_blank, n_total),
    blank_false_pos_rate = if (n_blank > 0L) round(n_blank_pass_qv / n_blank, 6) else NA_real_,
    qv_thresh = as.numeric(qv_thresh),
    qv_median_all = safe_med(qv_vals),
    qv_median_target = safe_med(qv_vals[!is_blank]),
    qv_median_blank = safe_med(qv_vals[is_blank]),
    qv_col = qv_col,
    gene_col = gene_col,
    blank_pattern = blank_pattern
  )

  # Per-gene negative-control summary
  if (n_blank > 0L) {
    b_genes <- gene_vals[is_blank]
    b_qv <- qv_vals[is_blank]
    b_pass <- pass_qv[is_blank]
    b_low <- is_low_qv[is_blank]
    u_genes <- unique(b_genes)
    b_rows <- lapply(u_genes, function(g) {
      m <- b_genes == g
      ng <- as.integer(sum(m))
      np <- as.integer(sum(b_pass[m]))
      nl <- as.integer(sum(b_low[m]))
      fq <- b_qv[m]
      fq <- fq[is.finite(fq)]
      data.frame(
        gene = g,
        n_total = ng,
        n_pass_qv = np,
        n_low_qv = nl,
        pct_pass_qv = pct(np, ng),
        qv_mean = if (length(fq) > 0L) mean(fq) else NA_real_,
        qv_median = if (length(fq) > 0L) stats::median(fq) else NA_real_,
        stringsAsFactors = FALSE
      )
    })
    blank_summary <- do.call(rbind, b_rows)
    blank_summary <- blank_summary[order(-blank_summary$n_total, blank_summary$gene), , drop = FALSE]
    rownames(blank_summary) <- NULL
  } else {
    blank_summary <- data.frame(
      gene = character(0),
      n_total = integer(0),
      n_pass_qv = integer(0),
      n_low_qv = integer(0),
      pct_pass_qv = numeric(0),
      qv_mean = numeric(0),
      qv_median = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  # Binned QV histogram for target vs blank probes
  fin_mask <- !is_na_qv
  if (any(fin_mask)) {
    fin_qv <- qv_vals[fin_mask]
    rng <- range(fin_qv)
    if (rng[1L] == rng[2L]) {
      breaks <- c(rng[1L] - 0.5, rng[2L] + 0.5)
    } else {
      n_bins <- min(40L, max(10L, as.integer(ceiling(grDevices::nclass.Sturges(fin_qv)))))
      breaks <- seq(rng[1L], rng[2L], length.out = n_bins + 1L)
    }
    mids <- 0.5 * (breaks[-length(breaks)] + breaks[-1L])
    widths <- diff(breaks)
    targ_vals <- qv_vals[fin_mask & !is_blank]
    blank_vals <- qv_vals[fin_mask & is_blank]
    h_targ_counts <- if (length(targ_vals) > 0L) {
      graphics::hist(targ_vals, breaks = breaks, plot = FALSE)$counts
    } else {
      integer(length(mids))
    }
    h_blank_counts <- if (length(blank_vals) > 0L) {
      graphics::hist(blank_vals, breaks = breaks, plot = FALSE)$counts
    } else {
      integer(length(mids))
    }
    n_fin <- sum(fin_mask)
    qv_hist <- rbind(
      data.frame(
        bin_mid = mids,
        bin_min = breaks[-length(breaks)],
        bin_max = breaks[-1L],
        probe_type = rep("target", length(mids)),
        count = as.integer(h_targ_counts),
        density = as.numeric(h_targ_counts) / (n_fin * widths),
        stringsAsFactors = FALSE
      ),
      data.frame(
        bin_mid = mids,
        bin_min = breaks[-length(breaks)],
        bin_max = breaks[-1L],
        probe_type = rep("blank", length(mids)),
        count = as.integer(h_blank_counts),
        density = as.numeric(h_blank_counts) / (n_fin * widths),
        stringsAsFactors = FALSE
      )
    )
    qv_hist$probe_type <- factor(qv_hist$probe_type, levels = c("target", "blank"))
    rownames(qv_hist) <- NULL
  } else {
    qv_hist <- data.frame(
      bin_mid = numeric(0),
      bin_min = numeric(0),
      bin_max = numeric(0),
      probe_type = factor(character(0), levels = c("target", "blank")),
      count = integer(0),
      density = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  flags <- data.frame(
    is_blank = is_blank,
    is_low_qv = is_low_qv,
    is_na_qv = is_na_qv,
    pass_qv = pass_qv,
    pass_qc = pass_qc,
    stringsAsFactors = FALSE
  )

  res <- list(
    summary = summary_list,
    blank_summary = blank_summary,
    filtered_df = tx_df[pass_qc, , drop = FALSE],
    qv_hist = qv_hist,
    flags = flags
  )
  class(res) <- c("ts_spatial_qv_qc", "list")
  res
}

#' Plot transcript QV distribution histogram with threshold & blank annotation (AM-SP-11)
#'
#' @param res Output list produced by `ts_spatial_transcript_qv_qc()`.
#' @return A `ggplot` object.
ts_plot_spatial_qv_qc <- function(res) {
  if (!is.list(res) || is.null(res$summary) || is.null(res$qv_hist)) {
    stop(.sp_ext_stop("'res' must be a result list from ts_spatial_transcript_qv_qc()."))
  }
  s <- res$summary
  h <- res$qv_hist
  qv_thr <- s$qv_thresh

  sub_txt <- if (s$n_total > 0L) {
    sprintf(
      "n = %d | Retained: %d (%.1f%%) | Low QV: %d (%.1f%%) | Blank: %d (%.1f%%)",
      s$n_total, s$n_retained, s$pct_retained, s$n_low_qv, s$pct_low_qv, s$n_blank, s$pct_blank
    )
  } else {
    "n = 0 transcripts"
  }

  p <- ggplot2::ggplot()
  if (nrow(h) > 0L) {
    bin_w <- stats::median(h$bin_max - h$bin_min)
    if (!is.finite(bin_w) || bin_w <= 0) bin_w <- 1.0
    p <- p + ggplot2::geom_col(
      data = h,
      ggplot2::aes(x = .data$bin_mid, y = .data$count, fill = .data$probe_type),
      width = bin_w * 0.92,
      position = "stack",
      alpha = 0.88
    ) +
      ggplot2::scale_fill_manual(
        values = c(target = "#0284C7", blank = "#DC2626"),
        labels = c(target = "Target", blank = "Blank / NegControl"),
        drop = FALSE
      )
    y_totals <- tapply(h$count, h$bin_mid, sum)
    y_top <- max(as.numeric(y_totals), 1)
    annot_txt <- if (s$n_blank > 0L && is.finite(s$blank_false_pos_rate)) {
      sprintf("QV >= %g\nBlank: %d (%.1f%%)\nBlank pass rate: %.1f%%",
              qv_thr, s$n_blank, s$pct_blank, 100 * s$blank_false_pos_rate)
    } else {
      sprintf("QV >= %g\nBlank: %d", qv_thr, s$n_blank)
    }
    p <- p + ggplot2::annotate(
      "label",
      x = qv_thr,
      y = y_top * 0.95,
      label = annot_txt,
      hjust = -0.05,
      vjust = 1,
      size = 3.1,
      fill = "#FFFFFF",
      alpha = 0.90,
      color = "#0F172A",
      linewidth = 0.25
    )
  }

  p <- p +
    ggplot2::geom_vline(
      xintercept = qv_thr,
      linetype = "dashed",
      color = "#0F172A",
      linewidth = 0.8
    ) +
    ggplot2::labs(
      title = "Transcript Quality Value (QV) & Blank Probe QC",
      subtitle = sub_txt,
      x = "Quality Value (QV)",
      y = "Transcript count",
      fill = "Probe type"
    ) +
    .sp_ext_theme("minimal")

  p
}

# =============================================================================
# AM-SP-17 — Lightweight Cluster-Only Import / Export (spatialLIBD)
# =============================================================================

.sp_ext_json_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub("\"", "\\\"", x, fixed = TRUE)
  x <- gsub("\n", "\\n", x, fixed = TRUE)
  x <- gsub("\r", "\\r", x, fixed = TRUE)
  x <- gsub("\t", "\\t", x, fixed = TRUE)
  paste0("\"", x, "\"")
}

.sp_ext_clusters_to_json <- function(df, metadata = list()) {
  meta_txt <- "{}"
  if (length(metadata) > 0L && !is.null(names(metadata))) {
    m_parts <- vapply(seq_along(metadata), function(i) {
      k <- .sp_ext_json_escape(names(metadata)[i])
      v <- metadata[[i]]
      v_txt <- if (is.null(v)) {
        "null"
      } else if (is.logical(v) && length(v) == 1L) {
        if (is.na(v)) "null" else if (v) "true" else "false"
      } else if (is.numeric(v) && length(v) == 1L) {
        if (!is.finite(v)) "null" else format(v, digits = 15)
      } else if (length(v) == 1L) {
        if (is.na(v)) "null" else .sp_ext_json_escape(v)
      } else {
        arr <- vapply(v, function(el) if (is.na(el)) "null" else .sp_ext_json_escape(el), character(1))
        paste0("[", paste(arr, collapse = ", "), "]")
      }
      paste0(k, ": ", v_txt)
    }, character(1))
    meta_txt <- paste0("{", paste(m_parts, collapse = ", "), "}")
  }

  rows_txt <- vapply(seq_len(nrow(df)), function(i) {
    bc_txt <- .sp_ext_json_escape(df$barcode[i])
    cl_txt <- if (is.na(df$cluster[i])) "null" else .sp_ext_json_escape(df$cluster[i])
    paste0("    {\"barcode\": ", bc_txt, ", \"cluster\": ", cl_txt, "}")
  }, character(1))

  n_cl <- length(unique(stats::na.omit(df$cluster)))
  paste0(
    "{\n",
    "  \"schema\": \"biomentat-spatial-clusters/v1\",\n",
    "  \"metadata\": ", meta_txt, ",\n",
    "  \"n_barcodes\": ", nrow(df), ",\n",
    "  \"n_clusters\": ", n_cl, ",\n",
    "  \"clusters\": [\n",
    paste(rows_txt, collapse = ",\n"), "\n",
    "  ]\n",
    "}\n"
  )
}

.sp_ext_clusters_from_json_fallback <- function(txt) {
  # Pure-R fallback extractor for biomentat-spatial-clusters/v1 JSON
  m_arr <- regmatches(
    txt,
    regexpr("\"clusters\"\\s*:\\s*\\[(?s:.*?)\\]", txt, perl = TRUE)
  )
  if (length(m_arr) == 0L || !nzchar(m_arr)) {
    stop(.sp_ext_stop("JSON file missing required 'clusters' array."))
  }
  pair_pat <- "\\{\\s*\"barcode\"\\s*:\\s*\"((?:\\\\.|[^\"\\\\])*)\"\\s*,\\s*\"cluster\"\\s*:\\s*(null|\"(?:\\\\.|[^\"\\\\])*\")\\s*\\}"
  hits <- gregexpr(pair_pat, m_arr, perl = TRUE)
  matched <- regmatches(m_arr, hits)[[1L]]
  if (length(matched) == 0L) {
    return(list(
      clusters = data.frame(barcode = character(0), cluster = character(0), stringsAsFactors = FALSE),
      metadata = list()
    ))
  }
  unescape <- function(s) {
    parts <- gregexpr("\\\\[\\\\\"nrt]", s, perl = TRUE)
    m <- regmatches(s, parts)
    if (length(m[[1L]]) == 0L) return(s)
    repl <- c("\\\\" = "\\", "\\\"" = "\"", "\\n" = "\n", "\\r" = "\r", "\\t" = "\t")
    m[[1L]] <- unname(repl[m[[1L]]])
    regmatches(s, parts) <- m
    s
  }
  bc <- vapply(matched, function(x) {
    sub(pair_pat, "\\1", x, perl = TRUE)
  }, character(1), USE.NAMES = FALSE)
  cl_raw <- vapply(matched, function(x) {
    sub(pair_pat, "\\2", x, perl = TRUE)
  }, character(1), USE.NAMES = FALSE)
  bc <- vapply(bc, unescape, character(1), USE.NAMES = FALSE)
  cl <- vapply(cl_raw, function(v) {
    if (identical(v, "null")) NA_character_ else unescape(substr(v, 2L, nchar(v) - 1L))
  }, character(1), USE.NAMES = FALSE)
  list(
    clusters = data.frame(barcode = bc, cluster = cl, stringsAsFactors = FALSE),
    metadata = list()
  )
}

.sp_ext_check_cluster_path <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(trimws(path))) {
    stop(.sp_ext_stop("'path' must be a single non-empty character string."))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path)) {
    stop(.sp_ext_stop(sprintf("Path traversal ('..') is not allowed in 'path': %s", path)))
  }
  path
}

#' Export lightweight barcode-to-cluster mapping without full spatial object (AM-SP-17)
#'
#' @param labels Atomic vector of cluster labels.
#' @param barcodes Character vector of cell/spot barcodes (defaults to `names(labels)`).
#' @param path Output file path (no `..` traversal allowed).
#' @param format Output format: `"csv"`, `"tsv"`, or `"json"`.
#' @param metadata Optional named list of metadata (stored in JSON envelope).
#' @return Normalized output file path (character, invisibly) with summary
#'   statistics attached in `attr(, "summary")`.
ts_spatial_export_clusters <- function(labels,
                                       barcodes = names(labels),
                                       path,
                                       format = c("csv", "tsv", "json"),
                                       metadata = list()) {
  format <- match.arg(format)
  path <- .sp_ext_check_cluster_path(path)

  if (!is.atomic(labels) || is.null(labels) || length(labels) < 1L) {
    stop(.sp_ext_stop("'labels' must be a non-empty atomic vector."))
  }
  labels_chr <- as.character(labels)

  if (is.null(barcodes) || !is.atomic(barcodes)) {
    stop(.sp_ext_stop("'barcodes' must be provided as a character/atomic vector (or names(labels))."))
  }
  bc_chr <- as.character(barcodes)
  if (length(bc_chr) != length(labels_chr)) {
    stop(.sp_ext_stop("'barcodes' and 'labels' must have the same length."))
  }
  if (anyNA(bc_chr) || any(!nzchar(bc_chr))) {
    stop(.sp_ext_stop("'barcodes' must not contain NA or empty strings."))
  }
  if (anyDuplicated(bc_chr) > 0L) {
    dup <- unique(bc_chr[duplicated(bc_chr)])
    stop(.sp_ext_stop(sprintf("Duplicate barcodes detected: %s.",
                              paste(utils::head(dup, 5L), collapse = ", "))))
  }
  if (!is.list(metadata)) {
    stop(.sp_ext_stop("'metadata' must be a list."))
  }
  if (length(metadata) > 0L && (is.null(names(metadata)) || any(!nzchar(names(metadata))))) {
    stop(.sp_ext_stop("All elements of 'metadata' must be named."))
  }

  parent_dir <- dirname(path)
  if (!dir.exists(parent_dir)) {
    dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(parent_dir)) {
    stop(.sp_ext_stop(sprintf("Failed to create parent directory: %s", parent_dir)))
  }

  df <- data.frame(barcode = bc_chr, cluster = labels_chr, stringsAsFactors = FALSE)

  if (identical(format, "csv")) {
    utils::write.csv(df, file = path, row.names = FALSE, quote = TRUE)
  } else if (identical(format, "tsv")) {
    utils::write.table(df, file = path, sep = "\t", row.names = FALSE,
                       col.names = TRUE, quote = TRUE, qmethod = "double")
  } else {
    n_cl <- length(unique(stats::na.omit(labels_chr)))
    if (requireNamespace("jsonlite", quietly = TRUE)) {
      payload <- list(
        schema = "biomentat-spatial-clusters/v1",
        metadata = metadata,
        n_barcodes = as.integer(nrow(df)),
        n_clusters = as.integer(n_cl),
        clusters = df
      )
      jsonlite::write_json(payload, path = path, auto_unbox = TRUE,
                           pretty = TRUE, na = "null")
    } else {
      json_txt <- .sp_ext_clusters_to_json(df, metadata = metadata)
      writeLines(enc2utf8(json_txt), con = path, useBytes = TRUE)
    }
  }

  norm_path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  summary_stats <- list(
    path = norm_path,
    format = format,
    n_exported = as.integer(nrow(df)),
    n_clusters = as.integer(length(unique(stats::na.omit(labels_chr)))),
    n_na_labels = as.integer(sum(is.na(labels_chr))),
    metadata = metadata
  )
  out <- norm_path
  attr(out, "summary") <- summary_stats
  invisible(out)
}

#' Import lightweight barcode-to-cluster mapping and align to targets (AM-SP-17)
#'
#' @param path Input file path (CSV, TSV, or JSON; no `..` traversal allowed).
#' @param target_barcodes Optional character vector of barcodes to align onto.
#' @param format Optional format override (`"csv"`, `"tsv"`, `"json"`); inferred
#'   from file extension when `NULL`.
#' @return Named list with `labels` (named character vector), `n_imported`,
#'   `n_matched`, `n_missing`, `n_extra`, `match_rate`, `n_clusters`, `format`,
#'   `metadata`, and `path`.
ts_spatial_import_clusters <- function(path,
                                       target_barcodes = NULL,
                                       format = NULL) {
  path <- .sp_ext_check_cluster_path(path)
  if (!file.exists(path)) {
    stop(.sp_ext_stop(sprintf("Cluster file not found: %s", path)))
  }

  if (is.null(format)) {
    ext <- tolower(tools::file_ext(path))
    format <- switch(
      ext,
      "csv" = "csv",
      "tsv" = "tsv",
      "txt" = "tsv",
      "json" = "json",
      stop(.sp_ext_stop(sprintf("Cannot infer format from extension '.%s'; specify 'format'.", ext)))
    )
  } else {
    if (!is.character(format) || length(format) != 1L || is.na(format)) {
      stop(.sp_ext_stop("'format' must be NULL or one of 'csv', 'tsv', 'json'."))
    }
    format <- match.arg(tolower(format), c("csv", "tsv", "json"))
  }

  meta <- list()
  if (identical(format, "csv")) {
    df <- tryCatch(
      utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character"),
      error = function(e) stop(.sp_ext_stop(paste0("Failed to read CSV cluster file: ", conditionMessage(e))))
    )
  } else if (identical(format, "tsv")) {
    df <- tryCatch(
      utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character"),
      error = function(e) stop(.sp_ext_stop(paste0("Failed to read TSV cluster file: ", conditionMessage(e))))
    )
  } else {
    if (requireNamespace("jsonlite", quietly = TRUE)) {
      parsed <- tryCatch(
        jsonlite::fromJSON(path, simplifyVector = TRUE),
        error = function(e) stop(.sp_ext_stop(paste0("Failed to parse JSON cluster file: ", conditionMessage(e))))
      )
      if (is.data.frame(parsed)) {
        df <- parsed
      } else if (is.list(parsed) && is.data.frame(parsed$clusters)) {
        df <- parsed$clusters
        if (is.list(parsed$metadata)) meta <- parsed$metadata
      } else if (is.list(parsed) && !is.null(parsed$clusters) && length(parsed$clusters) == 0L) {
        df <- data.frame(barcode = character(0), cluster = character(0), stringsAsFactors = FALSE)
        if (is.list(parsed$metadata)) meta <- parsed$metadata
      } else {
        stop(.sp_ext_stop("JSON cluster file must contain a 'clusters' table with 'barcode' and 'cluster' columns."))
      }
    } else {
      raw_txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
      parsed <- .sp_ext_clusters_from_json_fallback(raw_txt)
      df <- parsed$clusters
      meta <- parsed$metadata
    }
  }

  if (!is.data.frame(df) || !all(c("barcode", "cluster") %in% names(df))) {
    stop(.sp_ext_stop("Cluster file must contain required columns 'barcode' and 'cluster'."))
  }

  bc <- as.character(df[["barcode"]])
  cl <- as.character(df[["cluster"]])

  if (anyNA(bc) || any(!nzchar(bc))) {
    stop(.sp_ext_stop("Imported cluster file contains NA or empty barcodes."))
  }
  if (anyDuplicated(bc) > 0L) {
    dup <- unique(bc[duplicated(bc)])
    stop(.sp_ext_stop(sprintf("Duplicate barcodes detected in imported file: %s.",
                              paste(utils::head(dup, 5L), collapse = ", "))))
  }

  raw_labels <- stats::setNames(cl, bc)

  if (is.null(target_barcodes)) {
    aligned_labels <- raw_labels
    n_matched <- as.integer(length(raw_labels))
    n_missing <- 0L
    n_extra <- 0L
    match_rate <- if (length(raw_labels) > 0L) 1.0 else NA_real_
  } else {
    if (!is.atomic(target_barcodes)) {
      stop(.sp_ext_stop("'target_barcodes' must be NULL or an atomic character vector."))
    }
    tb <- as.character(target_barcodes)
    if (anyNA(tb) || any(!nzchar(tb))) {
      stop(.sp_ext_stop("'target_barcodes' must not contain NA or empty strings."))
    }
    if (anyDuplicated(tb) > 0L) {
      stop(.sp_ext_stop("'target_barcodes' must not contain duplicate barcodes."))
    }
    idx <- match(tb, bc)
    aligned_labels <- stats::setNames(cl[idx], tb)
    n_matched <- as.integer(sum(!is.na(idx)))
    n_missing <- as.integer(sum(is.na(idx)))
    n_extra <- as.integer(sum(!(bc %in% tb)))
    match_rate <- if (length(tb) > 0L) n_matched / length(tb) else NA_real_
  }

  list(
    labels = aligned_labels,
    n_imported = as.integer(length(raw_labels)),
    n_matched = n_matched,
    n_missing = n_missing,
    n_extra = n_extra,
    match_rate = match_rate,
    n_clusters = as.integer(length(unique(stats::na.omit(aligned_labels)))),
    format = format,
    metadata = meta,
    path = normalizePath(path, winslash = "/", mustWork = TRUE)
  )
}
