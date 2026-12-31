# =============================================================================
# tools/pkg_skeleton/R/cross_omics_ai_views.R — Cross-Omics AI Views (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - AM-AI-08 (PaintOmics AI): Gridded multi-condition pathway node heatmap (B-G-R)
#   - AM-AI-09 (PaintOmics AI): Outlier-bounded 10th-90th percentile color defaults
#   - AM-AI-13 (FlowAgent):     Workflow plan diff view (flowagent diff)
#   - A-SC-09  (KANA):          Snapshot Comparison Gallery Panel
#
# Zero Shiny symbols. Zero new package dependencies (base R, stats, utils, ggplot2).
# =============================================================================

.co_ai_stop <- function(msg) {
  errorCondition(msg, class = "cross_omics_ai_views_error")
}

.co_ai_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

# =============================================================================
# AM-AI-09 — Outlier-bounded 10th-90th percentile color defaults (PaintOmics AI)
# =============================================================================

#' Compute outlier-bounded percentile color scale limits (AM-AI-09)
#'
#' Computes robust display limits using the specified lower/upper quantiles
#' (default 10th-90th percentile) so extreme outliers do not wash out mid-range
#' signal in diverging heatmaps or feature plots.
#'
#' @param x Numeric vector or matrix.
#' @param probs Length-2 numeric vector of quantiles in `[0, 1]` (default `c(0.10, 0.90)`).
#' @param symmetric Logical; if `TRUE`, symmetrizes limits around `center`.
#' @param center Numeric center for symmetric diverging scales (default `0`).
#' @return A list with `limits`, `clipped`, `n_low_clipped`, `n_high_clipped`,
#'   `probs`, and `symmetric`.
ts_quantile_color_bounds <- function(x,
                                     probs = c(0.10, 0.90),
                                     symmetric = TRUE,
                                     center = 0) {
  vals <- as.numeric(x)
  fin <- vals[is.finite(vals)]
  if (length(fin) == 0L) {
    stop(.co_ai_stop("'x' must contain at least one finite numeric value."))
  }
  if (!is.numeric(probs) || length(probs) != 2L || any(!is.finite(probs)) ||
      probs[1L] < 0 || probs[2L] > 1 || probs[1L] >= probs[2L]) {
    stop(.co_ai_stop("'probs' must be a length-2 numeric vector with 0 <= p1 < p2 <= 1."))
  }

  qs <- as.numeric(stats::quantile(fin, probs = probs, na.rm = TRUE, names = FALSE))
  if (isTRUE(symmetric)) {
    half <- max(abs(qs - center))
    if (!is.finite(half) || half <= 0) half <- 1
    lims <- c(center - half, center + half)
  } else {
    lims <- qs
    if (lims[1L] == lims[2L]) lims <- lims + c(-0.5, 0.5)
  }

  clipped <- pmax(lims[1L], pmin(lims[2L], vals))
  list(
    limits = lims,
    raw_quantiles = qs,
    clipped = if (is.matrix(x)) matrix(clipped, nrow = nrow(x), ncol = ncol(x), dimnames = dimnames(x)) else clipped,
    n_low_clipped = sum(is.finite(vals) & vals < lims[1L]),
    n_high_clipped = sum(is.finite(vals) & vals > lims[2L]),
    probs = probs,
    symmetric = isTRUE(symmetric),
    center = center
  )
}

# =============================================================================
# AM-AI-08 — Gridded multi-condition pathway node heatmap (B-G-R)
# =============================================================================

#' Plot gridded multi-condition pathway node heatmap (AM-AI-08)
#'
#' Displays pathway nodes across conditions and/or omics layers as a clean
#' Blue-Grey-Red (B-G-R) diverging grid, optionally applying AM-AI-09
#' outlier-bounded 10th-90th percentile clipping.
#'
#' @param mat Numeric matrix with pathway nodes as rows and conditions as columns.
#' @param omics_layer Optional character vector naming the omics layer per column
#'   (same length as `ncol(mat)`).
#' @param probs Quantile bounds passed to `ts_quantile_color_bounds()`.
#' @param use_quantile_bounds Logical; apply AM-AI-09 clipping (default `TRUE`).
#' @param title Plot title.
#' @return A `ggplot` object with attribute `"ts_color_limits"`.
ts_plot_pathway_node_grid <- function(mat,
                                      omics_layer = NULL,
                                      probs = c(0.10, 0.90),
                                      use_quantile_bounds = TRUE,
                                      title = "Multi-Condition Pathway Node Heatmap (AM-AI-08)") {
  if (is.data.frame(mat)) mat <- as.matrix(mat)
  if (!is.matrix(mat) || !is.numeric(mat) || nrow(mat) < 1L || ncol(mat) < 1L) {
    stop(.co_ai_stop("'mat' must be a non-empty numeric matrix."))
  }
  rn <- rownames(mat) %||% sprintf("Node_%d", seq_len(nrow(mat)))
  cn <- colnames(mat) %||% sprintf("Cond_%d", seq_len(ncol(mat)))

  if (isTRUE(use_quantile_bounds)) {
    qb <- ts_quantile_color_bounds(mat, probs = probs, symmetric = TRUE, center = 0)
    vals_plot <- qb$clipped
    lims <- qb$limits
    clip_note <- sprintf(
      "Color bounded %.0f%%-%.0f%% [%.2f, %.2f] (clipped: %d low, %d high)",
      probs[1L] * 100, probs[2L] * 100, lims[1L], lims[2L],
      qb$n_low_clipped, qb$n_high_clipped
    )
  } else {
    vals_plot <- mat
    half <- max(abs(range(mat[is.finite(mat)], na.rm = TRUE)), 1e-6)
    lims <- c(-half, half)
    clip_note <- sprintf("Full range [%.2f, %.2f] (unclipped)", lims[1L], lims[2L])
  }

  layer_vec <- if (!is.null(omics_layer) && length(omics_layer) == ncol(mat)) {
    as.character(omics_layer)
  } else {
    rep("Multi-Omics", ncol(mat))
  }

  df <- expand.grid(row_idx = seq_len(nrow(mat)), col_idx = seq_len(ncol(mat)))
  df$node <- factor(rn[df$row_idx], levels = rev(rn))
  df$condition <- factor(cn[df$col_idx], levels = cn)
  df$layer <- factor(layer_vec[df$col_idx], levels = unique(layer_vec))
  df$value <- as.numeric(vals_plot[cbind(df$row_idx, df$col_idx)])
  df$raw_value <- as.numeric(mat[cbind(df$row_idx, df$col_idx)])

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$condition, y = .data$node, fill = .data$value)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.6) +
    ggplot2::scale_fill_gradient2(
      low = "#2563EB", mid = "#CBD5E1", high = "#DC2626",
      midpoint = 0, limits = lims, na.value = "#F1F5F9",
      name = "logFC / z"
    ) +
    ggplot2::labs(
      title = title,
      subtitle = clip_note,
      x = "Condition",
      y = "Pathway node"
    ) +
    .co_ai_theme(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))

  if (length(unique(layer_vec)) > 1L) {
    p <- p + ggplot2::facet_grid(. ~ layer, scales = "free_x", space = "free_x")
  }
  attr(p, "ts_color_limits") <- lims
  p
}

# =============================================================================
# AM-AI-13 — Workflow plan diff view (flowagent diff)
# =============================================================================

.co_ai_fmt_val <- function(x) {
  if (is.null(x)) return("<NULL>")
  if (length(x) == 0L) return("<empty>")
  if (length(x) > 1L) return(paste(as.character(x), collapse = ", "))
  as.character(x)
}

#' Compare two workflow plans and return a structured diff table (AM-AI-13)
#'
#' @param plan_a Baseline workflow plan (named list of step/parameter values).
#' @param plan_b Candidate workflow plan (named list of step/parameter values).
#' @return A list with `diff` data.frame (`key`, `status`, `before`, `after`),
#'   `n_added`, `n_removed`, `n_changed`, `n_unchanged`.
ts_workflow_plan_diff <- function(plan_a, plan_b) {
  if (!is.list(plan_a) || !is.list(plan_b)) {
    stop(.co_ai_stop("'plan_a' and 'plan_b' must be named lists."))
  }
  keys_a <- names(plan_a) %||% character(0)
  keys_b <- names(plan_b) %||% character(0)
  all_keys <- sort(unique(c(keys_a, keys_b)))
  all_keys <- all_keys[nzchar(all_keys)]

  if (length(all_keys) == 0L) {
    empty <- data.frame(
      key = character(0), status = character(0),
      before = character(0), after = character(0),
      stringsAsFactors = FALSE
    )
    return(list(diff = empty, n_added = 0L, n_removed = 0L, n_changed = 0L, n_unchanged = 0L))
  }

  rows <- lapply(all_keys, function(k) {
    in_a <- k %in% keys_a
    in_b <- k %in% keys_b
    va <- if (in_a) .co_ai_fmt_val(plan_a[[k]]) else ""
    vb <- if (in_b) .co_ai_fmt_val(plan_b[[k]]) else ""
    status <- if (!in_a && in_b) {
      "added"
    } else if (in_a && !in_b) {
      "removed"
    } else if (!identical(va, vb)) {
      "changed"
    } else {
      "unchanged"
    }
    data.frame(key = k, status = status, before = va, after = vb, stringsAsFactors = FALSE)
  })
  diff_df <- do.call(rbind, rows)
  rownames(diff_df) <- NULL

  list(
    diff = diff_df,
    n_added = sum(diff_df$status == "added"),
    n_removed = sum(diff_df$status == "removed"),
    n_changed = sum(diff_df$status == "changed"),
    n_unchanged = sum(diff_df$status == "unchanged")
  )
}

#' Format a workflow plan diff as compact readable text (AM-AI-13)
#'
#' @param diff_res Output from `ts_workflow_plan_diff()`.
#' @return Character scalar formatted like a concise CLI plan diff.
ts_format_workflow_plan_diff <- function(diff_res) {
  if (!is.list(diff_res) || !is.data.frame(diff_res$diff)) {
    stop(.co_ai_stop("'diff_res' must be a valid output of ts_workflow_plan_diff()."))
  }
  df <- diff_res$diff
  header <- sprintf(
    "Workflow plan diff: +%d added | -%d removed | ~%d changed | =%d unchanged",
    diff_res$n_added, diff_res$n_removed, diff_res$n_changed, diff_res$n_unchanged
  )
  if (nrow(df) == 0L) return(header)

  lines <- vapply(seq_len(nrow(df)), function(i) {
    st <- df$status[i]
    k <- df$key[i]
    b <- df$before[i]
    a <- df$after[i]
    switch(
      st,
      added = sprintf("+ %s: %s", k, a),
      removed = sprintf("- %s: %s", k, b),
      changed = sprintf("~ %s: %s -> %s", k, b, a),
      sprintf("= %s: %s", k, a)
    )
  }, character(1L))
  paste(c(header, lines), collapse = "\n")
}

# =============================================================================
# A-SC-09 — Snapshot Comparison Gallery Panel (KANA)
# =============================================================================

.co_ai_html_escape <- function(x) {
  s <- as.character(x)
  s[is.na(s)] <- ""
  s <- gsub("&", "&amp;", s, fixed = TRUE)
  s <- gsub("<", "&lt;", s, fixed = TRUE)
  s <- gsub(">", "&gt;", s, fixed = TRUE)
  s <- gsub("\"", "&quot;", s, fixed = TRUE)
  gsub("'", "&#39;", s, fixed = TRUE)
}

.co_ai_valid_thumb_uri <- function(uri) {
  if (!is.character(uri) || length(uri) != 1L || is.na(uri) || !nzchar(uri)) return(NULL)
  if (!grepl("^data:image/(png|jpeg|svg\\+xml);base64,[A-Za-z0-9+/=\\r\\n]+$", uri)) return(NULL)
  gsub("[\\r\\n]", "", uri)
}

.co_ai_confine_path <- function(path, allowed_roots = NULL) {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path)))
    stop(.co_ai_stop("Path must be a single non-empty character string."))
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path))
    stop(.co_ai_stop("Path must not contain '..' traversal segments."))
  p_norm <- sub("/+$", "", normalizePath(path, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || !length(allowed_roots))
      stop(.co_ai_stop("allowed_roots must be a non-empty character vector."))
    r_norm <- vapply(allowed_roots, function(r) sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE)), character(1))
    cmp <- if (identical(.Platform$OS.type, "windows")) tolower else identity
    if (!any(nzchar(cmp(r_norm)) & (cmp(p_norm) == cmp(r_norm) | startsWith(cmp(p_norm), paste0(cmp(r_norm), "/")))))
      stop(.co_ai_stop("Path escapes allowed_roots confinement."))
  }
  p_norm
}

#' Initialize an empty KANA-style Snapshot Comparison Gallery (A-SC-09)
#'
#' @return A versioned gallery list (`schema = "biomentat-snapshot-gallery/v1"`,
#'   `items = list()`).
ts_snapshot_gallery_new <- function() {
  list(
    schema = "biomentat-snapshot-gallery/v1",
    items  = list()
  )
}

#' Append a snapshot entry to a Snapshot Comparison Gallery (A-SC-09)
#'
#' Pure immutable-style update storing a labeled analysis snapshot with numeric
#' or scalar metrics, parameter state (diffable via [ts_workflow_plan_diff()]),
#' optional validated base64 image thumbnail, and SHA-256 content fingerprint.
#'
#' @param gallery Gallery list from [ts_snapshot_gallery_new()] (or `NULL`).
#' @param label Human-readable snapshot title (non-empty).
#' @param domain Omics domain badge (default `"Cross-Omics"`).
#' @param metrics Optional named list of scalar summary metrics.
#' @param params Optional named list of pipeline/session parameters.
#' @param notes Optional free-text annotation note.
#' @param thumb_b64 Optional validated `data:image/(png|jpeg|svg+xml);base64,...` URI.
#' @param snapshot_id Optional explicit unique snapshot ID.
#' @param created_utc Optional ISO-8601 UTC timestamp string.
#' @param max_items Maximum gallery entries retained (evicts oldest; default `24L`).
#' @return Updated gallery list.
ts_snapshot_gallery_add <- function(gallery,
                                    label,
                                    domain = "Cross-Omics",
                                    metrics = list(),
                                    params = list(),
                                    notes = "",
                                    thumb_b64 = NULL,
                                    snapshot_id = NULL,
                                    created_utc = NULL,
                                    max_items = 24L) {
  gal <- if (is.null(gallery)) ts_snapshot_gallery_new() else gallery
  if (!is.list(gal) || !is.list(gal$items)) {
    stop(.co_ai_stop("'gallery' must be NULL or a valid snapshot gallery list."))
  }
  lbl <- trimws(as.character(label)[1L])
  if (is.na(lbl) || !nzchar(lbl)) {
    stop(.co_ai_stop("'label' must be a non-empty string."))
  }
  max_n <- as.integer(max_items)[1L]
  if (is.na(max_n) || max_n < 1L) {
    stop(.co_ai_stop("'max_items' must be an integer >= 1."))
  }

  dom <- trimws(as.character(domain)[1L])
  if (is.na(dom) || !nzchar(dom)) dom <- "Cross-Omics"
  notes_txt <- if (is.null(notes) || length(notes) == 0L || is.na(notes[1L])) "" else trimws(as.character(notes)[1L])
  ts_utc <- if (is.null(created_utc) || !nzchar(as.character(created_utc)[1L])) {
    format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  } else {
    as.character(created_utc)[1L]
  }

  clean_named_scalars <- function(x) {
    if (!is.list(x) || length(x) == 0L) return(list())
    nms <- names(x)
    if (is.null(nms)) nms <- paste0("item_", seq_along(x))
    out <- list()
    for (i in seq_along(x)) {
      k <- trimws(nms[i])
      if (!nzchar(k)) next
      v <- x[[i]]
      if (is.null(v) || length(v) == 0L) next
      out[[k]] <- if (is.numeric(v) && length(v) == 1L && is.finite(v)) {
        as.numeric(v)
      } else if (is.logical(v) && length(v) == 1L && !is.na(v)) {
        isTRUE(v)
      } else {
        paste(as.character(v), collapse = ", ")
      }
    }
    out
  }
  m_clean <- clean_named_scalars(metrics)
  p_clean <- clean_named_scalars(params)
  thumb_clean <- .co_ai_valid_thumb_uri(thumb_b64)

  existing_ids <- vapply(gal$items, function(it) as.character(it$snapshot_id)[1L], character(1))
  if (is.null(snapshot_id) || !nzchar(trimws(as.character(snapshot_id)[1L]))) {
    idx <- length(existing_ids) + 1L
    sid <- sprintf("snap_%03d", idx)
    while (sid %in% existing_ids) {
      idx <- idx + 1L
      sid <- sprintf("snap_%03d", idx)
    }
  } else {
    sid <- gsub("[^A-Za-z0-9_.-]+", "_", trimws(as.character(snapshot_id)[1L]))
    if (!nzchar(sid)) stop(.co_ai_stop("'snapshot_id' must contain alphanumeric characters."))
    if (sid %in% existing_ids) {
      stop(.co_ai_stop(sprintf("Snapshot ID '%s' already exists in gallery.", sid)))
    }
  }

  fp <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(list(label = lbl, domain = dom, metrics = m_clean, params = p_clean), algo = "sha256"))
  } else {
    NA_character_
  }

  entry <- list(
    snapshot_id = sid,
    label       = lbl,
    domain      = dom,
    created_utc = ts_utc,
    notes       = notes_txt,
    metrics     = m_clean,
    params      = p_clean,
    thumb_b64   = thumb_clean,
    sha256      = fp
  )

  items_new <- c(gal$items, list(entry))
  names(items_new) <- vapply(items_new, function(it) it$snapshot_id, character(1))
  if (length(items_new) > max_n) {
    items_new <- items_new[seq.int(length(items_new) - max_n + 1L, length(items_new))]
  }

  list(
    schema = "biomentat-snapshot-gallery/v1",
    items  = items_new
  )
}

#' Remove a snapshot entry from a Snapshot Comparison Gallery by ID (A-SC-09)
#'
#' @param gallery Gallery list.
#' @param snapshot_id Character scalar ID to remove.
#' @return Updated gallery list.
ts_snapshot_gallery_remove <- function(gallery, snapshot_id) {
  if (is.null(gallery) || !is.list(gallery$items)) return(ts_snapshot_gallery_new())
  sid <- as.character(snapshot_id)[1L]
  keep <- vapply(gallery$items, function(it) !identical(it$snapshot_id, sid), logical(1))
  items_new <- gallery$items[keep]
  if (length(items_new) > 0L) {
    names(items_new) <- vapply(items_new, function(it) it$snapshot_id, character(1))
  } else {
    items_new <- list()
  }
  list(schema = "biomentat-snapshot-gallery/v1", items = items_new)
}

#' Summarize a Snapshot Comparison Gallery as a tidy data.frame (A-SC-09)
#'
#' @param gallery Gallery list (or `NULL`).
#' @return A `data.frame` with 1 row per snapshot (0 rows if empty).
ts_snapshot_gallery_summary <- function(gallery) {
  empty <- data.frame(
    snapshot_id = character(0),
    label       = character(0),
    domain      = character(0),
    created_utc = character(0),
    n_metrics   = integer(0),
    n_params    = integer(0),
    has_thumb   = logical(0),
    sha256      = character(0),
    notes       = character(0),
    stringsAsFactors = FALSE
  )
  if (is.null(gallery) || !is.list(gallery$items) || length(gallery$items) == 0L) {
    return(empty)
  }
  rows <- lapply(gallery$items, function(it) {
    data.frame(
      snapshot_id = as.character(it$snapshot_id)[1L],
      label       = as.character(it$label)[1L],
      domain      = as.character(it$domain)[1L],
      created_utc = as.character(it$created_utc)[1L],
      n_metrics   = as.integer(length(it$metrics)),
      n_params    = as.integer(length(it$params)),
      has_thumb   = !is.null(it$thumb_b64) && nzchar(as.character(it$thumb_b64)[1L]),
      sha256      = if (is.null(it$sha256) || is.na(it$sha256)) NA_character_ else as.character(it$sha256)[1L],
      notes       = if (is.null(it$notes)) "" else as.character(it$notes)[1L],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Compare two snapshots side by side: metric deltas + workflow param diff (A-SC-09)
#'
#' @param gallery Gallery list containing both `id_a` and `id_b`.
#' @param id_a Reference snapshot ID.
#' @param id_b Compared snapshot ID.
#' @return Named list with `snapshot_a`, `snapshot_b`, `metrics_diff`,
#'   `params_diff`, and `summary_text`.
ts_snapshot_gallery_compare <- function(gallery, id_a, id_b) {
  if (!is.list(gallery) || !is.list(gallery$items) || length(gallery$items) == 0L) {
    stop(.co_ai_stop("Gallery is empty; capture snapshots before comparing."))
  }
  find_snap <- function(sid) {
    sid <- as.character(sid)[1L]
    hit <- Filter(function(it) identical(it$snapshot_id, sid), gallery$items)
    if (length(hit) == 0L) stop(.co_ai_stop(sprintf("Snapshot '%s' not found in gallery.", sid)))
    hit[[1L]]
  }
  sa <- find_snap(id_a)
  sb <- find_snap(id_b)

  all_metrics <- sort(unique(c(names(sa$metrics), names(sb$metrics))))
  if (length(all_metrics) == 0L) {
    metrics_diff <- data.frame(
      metric = character(0), value_a = character(0), value_b = character(0),
      delta = numeric(0), pct_change = numeric(0), status = character(0),
      stringsAsFactors = FALSE
    )
  } else {
    m_rows <- lapply(all_metrics, function(mk) {
      in_a <- mk %in% names(sa$metrics)
      in_b <- mk %in% names(sb$metrics)
      va <- if (in_a) sa$metrics[[mk]] else NULL
      vb <- if (in_b) sb$metrics[[mk]] else NULL
      num_a <- if (is.numeric(va) && length(va) == 1L && is.finite(va)) as.numeric(va) else NA_real_
      num_b <- if (is.numeric(vb) && length(vb) == 1L && is.finite(vb)) as.numeric(vb) else NA_real_
      delta <- if (is.finite(num_a) && is.finite(num_b)) num_b - num_a else NA_real_
      pct <- if (is.finite(delta) && num_a != 0) round(100 * delta / abs(num_a), 2) else NA_real_
      st <- if (!in_a && in_b) {
        "added"
      } else if (in_a && !in_b) {
        "removed"
      } else if (is.finite(delta)) {
        if (delta > 0) "increased" else if (delta < 0) "decreased" else "unchanged"
      } else if (identical(as.character(va), as.character(vb))) {
        "unchanged"
      } else {
        "changed"
      }
      data.frame(
        metric     = mk,
        value_a    = if (in_a) .co_ai_fmt_val(va) else "",
        value_b    = if (in_b) .co_ai_fmt_val(vb) else "",
        delta      = delta,
        pct_change = pct,
        status     = st,
        stringsAsFactors = FALSE
      )
    })
    metrics_diff <- do.call(rbind, m_rows)
    rownames(metrics_diff) <- NULL
  }

  params_diff <- ts_workflow_plan_diff(sa$params, sb$params)
  header <- sprintf("Snapshot Compare: [%s] %s  vs  [%s] %s",
                    sa$snapshot_id, sa$label, sb$snapshot_id, sb$label)
  summary_text <- paste(c(header, ts_format_workflow_plan_diff(params_diff)), collapse = "\n")

  list(
    snapshot_a   = sa,
    snapshot_b   = sb,
    metrics_diff = metrics_diff,
    params_diff  = params_diff,
    summary_text = summary_text
  )
}

#' Save a Snapshot Comparison Gallery to a confined JSON file (A-SC-09)
#'
#' @param gallery Gallery list.
#' @param file Destination `.json` path.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Invisible list with `path`, `n_items`, `sha256`.
ts_snapshot_gallery_save_json <- function(gallery, file, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.co_ai_stop("jsonlite package is required for ts_snapshot_gallery_save_json()."))
  }
  if (!is.list(gallery) || !is.list(gallery$items)) {
    stop(.co_ai_stop("'gallery' must be a valid snapshot gallery list."))
  }
  p_abs <- .co_ai_confine_path(file, allowed_roots = allowed_roots)
  parent <- dirname(p_abs)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    schema = "biomentat-snapshot-gallery/v1",
    items  = unname(gallery$items)
  )
  jsonlite::write_json(payload, path = p_abs, auto_unbox = TRUE, pretty = TRUE, null = "null")
  sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = p_abs, algo = "sha256", serialize = FALSE))
  } else {
    NA_character_
  }
  invisible(list(path = p_abs, n_items = as.integer(length(gallery$items)), sha256 = sha))
}

#' Load and sanitize a Snapshot Comparison Gallery from a confined JSON file (A-SC-09)
#'
#' @param file Path to a `.json` file written by [ts_snapshot_gallery_save_json()].
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Validated gallery list (with any invalid thumbnail URIs stripped).
ts_snapshot_gallery_load_json <- function(file, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(.co_ai_stop("jsonlite package is required for ts_snapshot_gallery_load_json()."))
  }
  p_abs <- .co_ai_confine_path(file, allowed_roots = allowed_roots)
  if (!file.exists(p_abs)) {
    stop(.co_ai_stop(sprintf("Snapshot gallery JSON not found: %s", p_abs)))
  }
  raw <- tryCatch(jsonlite::fromJSON(p_abs, simplifyVector = FALSE), error = function(e) NULL)
  if (!is.list(raw) || !identical(raw$schema, "biomentat-snapshot-gallery/v1") || !is.list(raw$items)) {
    stop(.co_ai_stop("Invalid or unsupported snapshot gallery JSON schema."))
  }
  gal <- ts_snapshot_gallery_new()
  for (it in raw$items) {
    if (!is.list(it) || is.null(it$label)) next
    gal <- ts_snapshot_gallery_add(
      gallery     = gal,
      label       = it$label,
      domain      = if (is.null(it$domain)) "Cross-Omics" else it$domain,
      metrics     = if (is.list(it$metrics)) it$metrics else list(),
      params      = if (is.list(it$params)) it$params else list(),
      notes       = if (is.null(it$notes)) "" else it$notes,
      thumb_b64   = it$thumb_b64,
      snapshot_id = it$snapshot_id,
      created_utc = it$created_utc
    )
  }
  gal
}

#' Capture a structured snapshot payload from session/app state (A-SC-09)
#'
#' Pure helper accepting a plain list (or isolated snapshot of `global_data`)
#' and extracting cross-omics metrics and pipeline parameters cleanly.
#'
#' @param state_list Named list with optional `sc_obj`, `bulk_obj`, `spatial_obj`,
#'   `gene_scratchpad`, `language`, `global_palette`, `active_bulk_de_method`.
#' @param label Optional snapshot label.
#' @param notes Optional note string.
#' @param bulk_de Optional Bulk DE data.frame for significant gene count.
#' @return Named list with `label`, `domain`, `metrics`, `params`, `notes`.
ts_snapshot_capture_session_state <- function(state_list = list(),
                                              label = NULL,
                                              notes = "",
                                              bulk_de = NULL) {
  st <- if (is.list(state_list)) state_list else list()
  sc_obj <- st$sc_obj
  bk_obj <- st$bulk_obj
  sp_obj <- st$spatial_obj
  pad    <- st$gene_scratchpad

  has_sc <- !is.null(sc_obj) && (inherits(sc_obj, "Seurat") || is.list(sc_obj))
  has_bk <- is.list(bk_obj) && !is.null(bk_obj$counts)
  has_sp <- !is.null(sp_obj)

  sc_cells <- if (inherits(sc_obj, "Seurat")) as.integer(ncol(sc_obj)) else 0L
  sc_genes <- if (inherits(sc_obj, "Seurat")) as.integer(nrow(sc_obj)) else 0L
  sc_clust <- if (inherits(sc_obj, "Seurat") && "seurat_clusters" %in% colnames(sc_obj@meta.data)) {
    as.integer(length(unique(sc_obj@meta.data$seurat_clusters)))
  } else 0L
  sc_reds <- if (inherits(sc_obj, "Seurat")) paste(names(sc_obj@reductions), collapse = ",") else ""

  bk_genes <- if (has_bk && length(dim(bk_obj$counts)) == 2L) as.integer(nrow(bk_obj$counts)) else 0L
  bk_samps <- if (has_bk && length(dim(bk_obj$counts)) == 2L) as.integer(ncol(bk_obj$counts)) else 0L
  bk_sig <- if (is.data.frame(bulk_de) && "padj" %in% names(bulk_de)) {
    as.integer(sum(is.finite(bulk_de$padj) & bulk_de$padj < 0.05, na.rm = TRUE))
  } else 0L

  sp_spots <- if (inherits(sp_obj, "Seurat")) {
    as.integer(ncol(sp_obj))
  } else if (is.list(sp_obj) && !is.null(sp_obj$coords) && is.data.frame(sp_obj$coords)) {
    as.integer(nrow(sp_obj$coords))
  } else 0L

  cart_n <- if (is.list(pad) && is.character(pad$genes)) as.integer(length(unique(pad$genes))) else 0L

  active_doms <- c(if (has_sc) "SC", if (has_bk) "Bulk", if (has_sp) "Spatial")
  dom <- if (length(active_doms) == 1L) {
    switch(active_doms[1L], SC = "Single-Cell", Bulk = "Bulk", Spatial = "Spatial", "Cross-Omics")
  } else {
    "Cross-Omics"
  }

  lbl <- if (!is.null(label) && nzchar(trimws(as.character(label)[1L]))) {
    trimws(as.character(label)[1L])
  } else {
    sprintf("Snapshot %s", format(Sys.time(), "%H:%M:%S"))
  }

  list(
    label   = lbl,
    domain  = dom,
    notes   = if (is.null(notes)) "" else trimws(as.character(notes)[1L]),
    metrics = list(
      sc_cells      = sc_cells,
      sc_genes      = sc_genes,
      sc_clusters   = sc_clust,
      bulk_genes    = bk_genes,
      bulk_samples  = bk_samps,
      bulk_de_sig   = bk_sig,
      spatial_spots = sp_spots,
      cart_genes    = cart_n
    ),
    params = list(
      domains_active = if (length(active_doms) > 0L) paste(active_doms, collapse = "+") else "none",
      palette        = if (!is.null(st$global_palette)) as.character(st$global_palette)[1L] else "default",
      language       = if (!is.null(st$language)) as.character(st$language)[1L] else "en",
      sc_reductions  = if (nzchar(sc_reds)) sc_reds else "none"
    )
  )
}

#' Render a ggplot object as a compact base64 PNG data URI thumbnail (A-SC-09)
#'
#' @param plot_obj A `ggplot` object (returns `NULL` if invalid or `base64enc` absent).
#' @param width_px Width in pixels (clamped to `120..800`, default `320L`).
#' @param height_px Height in pixels (clamped to `80..600`, default `180L`).
#' @return Character scalar `"data:image/png;base64,..."` or `NULL`.
ts_snapshot_render_thumb_b64 <- function(plot_obj, width_px = 320L, height_px = 180L) {
  if (!inherits(plot_obj, "ggplot") || !requireNamespace("base64enc", quietly = TRUE)) {
    return(NULL)
  }
  w <- max(120L, min(800L, as.integer(width_px)[1L]))
  h <- max(80L, min(600L, as.integer(height_px)[1L]))
  tmp <- tempfile("biomentat_snap_thumb_", fileext = ".png")
  on.exit(unlink(tmp, force = TRUE), add = TRUE)
  ok <- tryCatch({
    grDevices::png(filename = tmp, width = w, height = h, res = 96, bg = "white")
    dev_id <- grDevices::dev.cur()
    tryCatch(
      print(plot_obj),
      finally = {
        if (dev_id %in% grDevices::dev.list()) grDevices::dev.off(which = dev_id)
      }
    )
    file.exists(tmp) && isTRUE(file.info(tmp)$size > 0)
  }, error = function(e) FALSE)
  if (!isTRUE(ok)) return(NULL)
  b64 <- base64enc::base64encode(tmp)
  paste0("data:image/png;base64,", b64)
}
