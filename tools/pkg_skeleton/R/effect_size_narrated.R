# ==============================================================================
# tools/pkg_skeleton/R/effect_size_narrated.R
# OUT-4 Lot C (#17) : Effect-Size Dumbbell & Diverging Lollipop plots with
# ggtext auto-narrated inline-colored Markdown subtitles.
# Zero new dependencies, offline-strict.
# ==============================================================================

#' Build a ggtext Markdown/HTML narrated subtitle with inline colored labels
#'
#' @param up_label Label for positive/target group.
#' @param down_label Label for negative/reference group.
#' @param up_n Integer count for `up_label`.
#' @param down_n Integer count for `down_label`.
#' @param up_col Hex color for `up_label`.
#' @param down_col Hex color for `down_label`.
#' @param context Optional trailing context string.
#' @return Single character string suitable for `ggtext::element_markdown()`.
ts_ggtext_narrated_subtitle <- function(up_label = "Up",
                                        down_label = "Down",
                                        up_n = 0L,
                                        down_n = 0L,
                                        up_col = "#D62728",
                                        down_col = "#1F77B4",
                                        context = NULL) {
  base_txt <- sprintf(
    "<b style='color:%s;'>%s</b> (%d) vs <b style='color:%s;'>%s</b> (%d)",
    up_col, up_label, as.integer(up_n),
    down_col, down_label, as.integer(down_n)
  )
  if (!is.null(context) && nzchar(trimws(context))) {
    return(sprintf("%s &mdash; %s", base_txt, trimws(context)))
  }
  base_txt
}

#' Build a Diverging Lollipop effect-size plot with ggtext narrated subtitle
#'
#' Accepts Bulk DE tables, Generic Omics results, or SC DA (scCODA/Milo) tables.
#'
#' @param df data.frame with feature labels and signed effect sizes.
#' @param label_col Optional label column (auto-detected if NULL).
#' @param effect_col Optional numeric effect column (auto-detected if NULL).
#' @param sig_col Optional significance column (auto-detected if NULL).
#' @param top_n Maximum number of features ordered by `abs(effect)`.
#' @param title Plot title.
#' @param up_col Hex color for positive effects.
#' @param down_col Hex color for negative effects.
#' @param context Optional subtitle context note.
#' @return A `ggplot` object.
ts_diverging_lollipop_plot <- function(df,
                                       label_col = NULL,
                                       effect_col = NULL,
                                       sig_col = NULL,
                                       top_n = 20L,
                                       title = "Effect-Size Diverging Lollipop",
                                       up_col = "#D62728",
                                       down_col = "#1F77B4",
                                       context = NULL) {
  if (!requireNamespace("ggtext", quietly = TRUE)) {
    stop("ts_diverging_lollipop_plot: package 'ggtext' is required.", call. = FALSE)
  }
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("ts_diverging_lollipop_plot: `df` must be a non-empty data.frame.", call. = FALSE)
  }

  if (is.null(label_col)) {
    cand_lbl <- intersect(c("gene", "feature", "cell_type", "term", "label"), names(df))
    label_col <- if (length(cand_lbl) > 0L) cand_lbl[1L] else NA_character_
  }
  if (is.null(effect_col)) {
    cand_eff <- intersect(c("log2FoldChange", "log2FC", "logFC", "effect", "final_parameter", "log_fc"),
                          names(df))
    if (length(cand_eff) == 0L) {
      stop("ts_diverging_lollipop_plot: could not auto-detect `effect_col`.", call. = FALSE)
    }
    effect_col <- cand_eff[1L]
  } else if (!(effect_col %in% names(df))) {
    stop(sprintf("ts_diverging_lollipop_plot: missing effect column '%s'.", effect_col), call. = FALSE)
  }
  if (is.null(sig_col)) {
    cand_sig <- intersect(c("padj", "p_val_adj", "FDR", "is_credible"), names(df))
    sig_col <- if (length(cand_sig) > 0L) cand_sig[1L] else NULL
  }

  labels <- if (!is.na(label_col) && label_col %in% names(df)) {
    as.character(df[[label_col]])
  } else if (!is.null(rownames(df))) {
    rownames(df)
  } else {
    paste0("feature_", seq_len(nrow(df)))
  }

  eff <- suppressWarnings(as.numeric(df[[effect_col]]))
  work <- data.frame(
    label = labels,
    effect = eff,
    stringsAsFactors = FALSE
  )
  if (!is.null(sig_col) && sig_col %in% names(df)) {
    work$sig <- df[[sig_col]]
  }
  work <- work[!is.na(work$label) & nzchar(work$label) & is.finite(work$effect), , drop = FALSE]
  if (nrow(work) == 0L) {
    stop("ts_diverging_lollipop_plot: no finite effect values remaining.", call. = FALSE)
  }

  work <- work[order(-abs(work$effect)), , drop = FALSE]
  top_n <- suppressWarnings(as.integer(top_n))
  if (is.finite(top_n) && top_n > 0L && nrow(work) > top_n) {
    work <- work[seq_len(top_n), , drop = FALSE]
  }
  work <- work[!duplicated(work$label), , drop = FALSE]
  work <- work[order(work$effect), , drop = FALSE]
  work$label <- factor(work$label, levels = work$label)
  work$direction <- ifelse(work$effect >= 0, "Up", "Down")
  has_sig <- "sig" %in% names(work) && !all(is.na(work$sig))
  if (has_sig) {
    if (is.logical(work$sig)) {
      work$is_sig <- !is.na(work$sig) & work$sig
    } else {
      sig_num <- suppressWarnings(as.numeric(work$sig))
      work$is_sig <- is.finite(sig_num) & sig_num < 0.05
    }
  } else {
    work$is_sig <- TRUE
  }

  up_n <- sum(work$direction == "Up")
  down_n <- sum(work$direction == "Down")
  ctx_eff <- context
  if (has_sig && any(!work$is_sig)) {
    n_ns <- sum(!work$is_sig)
    ns_note <- sprintf("%d NS (hollow)", n_ns)
    ctx_eff <- if (!is.null(ctx_eff) && nzchar(ctx_eff)) paste(ctx_eff, "·", ns_note) else ns_note
  }
  sub_txt <- ts_ggtext_narrated_subtitle(
    up_label = "Up", down_label = "Down",
    up_n = up_n, down_n = down_n,
    up_col = up_col, down_col = down_col,
    context = ctx_eff
  )

  p <- ggplot2::ggplot(work, ggplot2::aes(y = label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#6C757D", linewidth = 0.5) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = effect, yend = label, colour = direction, alpha = is_sig),
      linewidth = 0.9
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = effect, colour = direction, shape = is_sig, alpha = is_sig),
      size = 3.2,
      fill = "white",
      stroke = 1.0
    ) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    ggplot2::scale_alpha_manual(values = c(`TRUE` = 1.0, `FALSE` = 0.45), guide = "none")
  p +
    ggplot2::scale_colour_manual(values = c(Up = up_col, Down = down_col)) +
    ggplot2::labs(title = title, subtitle = sub_txt, x = effect_col, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.subtitle = ggtext::element_markdown(size = 10),
      legend.position = "none"
    )
}

#' Build a Condition Shift Dumbbell plot with ggtext auto-narrated subtitle
#'
#' @param df data.frame containing label and two numeric endpoint columns.
#' @param label_col Column name with feature labels.
#' @param start_col Column name for reference/start values.
#' @param end_col Column name for target/end values.
#' @param start_label Display label for `start_col`.
#' @param end_label Display label for `end_col`.
#' @param start_col_hex Hex color for `start_col`.
#' @param end_col_hex Hex color for `end_col`.
#' @param top_n Maximum number of features ranked by `abs(end - start)`.
#' @param title Plot title.
#' @param context Optional trailing subtitle context string.
#' @return A `ggplot` object.
ts_effect_dumbbell_plot <- function(df,
                                    label_col = "feature",
                                    start_col = "group_a",
                                    end_col = "group_b",
                                    start_label = "Reference",
                                    end_label = "Target",
                                    start_col_hex = "#1F77B4",
                                    end_col_hex = "#D62728",
                                    top_n = 20L,
                                    title = "Condition Shift (Dumbbell)",
                                    context = NULL) {
  if (!requireNamespace("ggtext", quietly = TRUE)) {
    stop("ts_effect_dumbbell_plot: package 'ggtext' is required.", call. = FALSE)
  }
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("ts_effect_dumbbell_plot: `df` must be a non-empty data.frame.", call. = FALSE)
  }
  missing_cols <- setdiff(c(label_col, start_col, end_col), names(df))
  if (length(missing_cols) > 0L) {
    stop(sprintf("ts_effect_dumbbell_plot: missing column(s): %s",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }

  work <- data.frame(
    label = as.character(df[[label_col]]),
    start = suppressWarnings(as.numeric(df[[start_col]])),
    end = suppressWarnings(as.numeric(df[[end_col]])),
    stringsAsFactors = FALSE
  )
  work <- work[!is.na(work$label) & nzchar(work$label) &
                 is.finite(work$start) & is.finite(work$end), , drop = FALSE]
  if (nrow(work) == 0L) {
    stop("ts_effect_dumbbell_plot: no finite pairs remaining.", call. = FALSE)
  }
  work$delta <- work$end - work$start
  work <- work[order(-abs(work$delta)), , drop = FALSE]

  top_n <- suppressWarnings(as.integer(top_n))
  if (is.finite(top_n) && top_n > 0L && nrow(work) > top_n) {
    work <- work[seq_len(top_n), , drop = FALSE]
  }
  work <- work[!duplicated(work$label), , drop = FALSE]
  work <- work[order(work$delta), , drop = FALSE]
  work$label <- factor(work$label, levels = work$label)

  up_n <- sum(work$delta >= 0)
  down_n <- sum(work$delta < 0)
  sub_txt <- ts_ggtext_narrated_subtitle(
    up_label = end_label, down_label = start_label,
    up_n = up_n, down_n = down_n,
    up_col = end_col_hex, down_col = start_col_hex,
    context = context
  )

  ggplot2::ggplot(work, ggplot2::aes(y = label)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = start, xend = end, yend = label),
      colour = "#ADB5BD",
      linewidth = 1.0
    ) +
    ggplot2::geom_point(ggplot2::aes(x = start), colour = start_col_hex, size = 3.0) +
    ggplot2::geom_point(ggplot2::aes(x = end), colour = end_col_hex, size = 3.0) +
    ggplot2::labs(title = title, subtitle = sub_txt, x = "Value", y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.subtitle = ggtext::element_markdown(size = 10),
      legend.position = "none"
    )
}
