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
