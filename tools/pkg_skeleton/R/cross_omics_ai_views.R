# =============================================================================
# tools/pkg_skeleton/R/cross_omics_ai_views.R — Cross-Omics AI Views (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - AM-AI-08 (PaintOmics AI): Gridded multi-condition pathway node heatmap (B-G-R)
#   - AM-AI-09 (PaintOmics AI): Outlier-bounded 10th-90th percentile color defaults
#   - AM-AI-13 (FlowAgent):     Workflow plan diff view (flowagent diff)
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
