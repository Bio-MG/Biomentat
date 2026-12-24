# ==============================================================================
# tools/pkg_skeleton/R/meta_analysis_plots.R
# OUT-4 #15 : Multi-Study Meta-Analysis Visual Suite (metafor + ggplot2)
# Forest Plot, Funnel Plot (Egger asymmetry), Inter-Cohort Concordance Quadrant.
# Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Fit a random-effects meta-analysis for a single gene across >= 2 studies.
#'
#' @param study_df Data.frame with `study`, `log2FC` (effect), and `se` (standard error).
#' @param study_col Study name column.
#' @param yi_col Effect size column (e.g. log2FC).
#' @param sei_col Standard error column (> 0).
#' @param method Estimator passed to `metafor::rma()` (default `"REML"`, fallback `"DL"`).
#' @return Structured list with pooled estimate, CI, Q, I2, tau2, optional Egger test.
ts_meta_fit_gene <- function(study_df,
                             study_col = "study",
                             yi_col = "log2FC",
                             sei_col = "se",
                             method = "REML") {
  if (!requireNamespace("metafor", quietly = TRUE)) {
    stop("metafor is required for ts_meta_fit_gene().", call. = FALSE)
  }
  if (!is.data.frame(study_df) || nrow(study_df) < 2L) {
    stop("study_df must contain at least 2 studies.", call. = FALSE)
  }
  miss <- setdiff(c(study_col, yi_col, sei_col), names(study_df))
  if (length(miss) > 0L) {
    stop(sprintf("study_df missing required columns: %s", paste(miss, collapse = ", ")), call. = FALSE)
  }

  df <- data.frame(
    study = as.character(study_df[[study_col]]),
    yi    = suppressWarnings(as.numeric(study_df[[yi_col]])),
    sei   = suppressWarnings(as.numeric(study_df[[sei_col]])),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$yi) & is.finite(df$sei) & df$sei > 0, , drop = FALSE]
  if (nrow(df) < 2L) {
    stop("At least 2 studies with finite effect and positive SE are required.", call. = FALSE)
  }
  df$ci_lb <- df$yi - 1.96 * df$sei
  df$ci_ub <- df$yi + 1.96 * df$sei

  fit <- tryCatch(
    metafor::rma(yi = df$yi, sei = df$sei, slab = df$study, method = method),
    error = function(e) {
      metafor::rma(yi = df$yi, sei = df$sei, slab = df$study, method = "DL")
    }
  )

  egger_z <- NA_real_
  egger_p <- NA_real_
  if (nrow(df) >= 3L) {
    eg <- tryCatch(metafor::regtest(fit), error = function(e) NULL)
    if (!is.null(eg)) {
      egger_z <- as.numeric(eg$zval)[1L]
      egger_p <- as.numeric(eg$pval)[1L]
    }
  }

  list(
    fit      = fit,
    estimate = as.numeric(fit$b)[1L],
    ci_lb    = as.numeric(fit$ci.lb)[1L],
    ci_ub    = as.numeric(fit$ci.ub)[1L],
    pval     = as.numeric(fit$pval)[1L],
    Q        = as.numeric(fit$QE)[1L],
    Qp       = as.numeric(fit$QEp)[1L],
    I2       = as.numeric(fit$I2)[1L],
    tau2     = as.numeric(fit$tau2)[1L],
    k        = as.integer(fit$k),
    egger_z  = egger_z,
    egger_p  = egger_p,
    study_df = df
  )
}

#' Publication Forest Plot from a `ts_meta_fit_gene()` result.
#' @param meta_fit Result list from `ts_meta_fit_gene()`.
#' @param gene_label Gene name shown in the title.
#' @param title Optional custom title.
#' @return A `ggplot` object.
ts_meta_forest_plot <- function(meta_fit, gene_label = "Gene", title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for ts_meta_forest_plot().", call. = FALSE)
  }
  df <- meta_fit$study_df
  df$is_pooled <- FALSE
  pooled_row <- data.frame(
    study     = sprintf("Pooled (%d studies)", meta_fit$k),
    yi        = meta_fit$estimate,
    sei       = (meta_fit$ci_ub - meta_fit$ci_lb) / (2 * 1.96),
    ci_lb     = meta_fit$ci_lb,
    ci_ub     = meta_fit$ci_ub,
    is_pooled = TRUE,
    stringsAsFactors = FALSE
  )
  plot_df <- rbind(df, pooled_row)
  plot_df$study_f <- factor(plot_df$study, levels = rev(plot_df$study))

  ttl <- title %||% sprintf("Forest Plot — %s", gene_label)
  sub <- sprintf("Pooled log2FC = %.2f [%.2f, %.2f] | p = %.2e | I2 = %.1f%% | Q = %.2f (p = %.2e)",
                 meta_fit$estimate, meta_fit$ci_lb, meta_fit$ci_ub,
                 meta_fit$pval, meta_fit$I2, meta_fit$Q, meta_fit$Qp)

  ggplot2::ggplot(plot_df, ggplot2::aes(x = yi, y = study_f, colour = is_pooled)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_lb, xmax = ci_ub), orientation = "y", width = 0.2, linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(shape = is_pooled, size = is_pooled)) +
    ggplot2::scale_colour_manual(values = c("FALSE" = "#2166AC", "TRUE" = "#B2182B"), guide = "none") +
    ggplot2::scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 18), guide = "none") +
    ggplot2::scale_size_manual(values = c("FALSE" = 3.0, "TRUE" = 4.5), guide = "none") +
    ggplot2::labs(x = "Effect Size (log2FC, 95% CI)", y = NULL, title = ttl, subtitle = sub) +
    ggplot2::theme_minimal(base_size = 10)
}

#' Publication Funnel Plot with 95% pseudo-CI triangle and Egger p-value.
#' @param meta_fit Result list from `ts_meta_fit_gene()`.
#' @param gene_label Gene name shown in the title.
#' @param title Optional custom title.
#' @return A `ggplot` object.
ts_meta_funnel_plot <- function(meta_fit, gene_label = "Gene", title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for ts_meta_funnel_plot().", call. = FALSE)
  }
  df <- meta_fit$study_df
  se_max <- max(df$sei, na.rm = TRUE) * 1.15
  est <- meta_fit$estimate
  tri <- data.frame(
    x = c(est - 1.96 * se_max, est, est + 1.96 * se_max),
    y = c(se_max, 0, se_max)
  )

  ttl <- title %||% sprintf("Funnel Plot — %s", gene_label)
  sub <- if (is.finite(meta_fit$egger_p)) {
    sprintf("Egger asymmetry test: z = %.2f, p = %.3f (k = %d)",
            meta_fit$egger_z, meta_fit$egger_p, meta_fit$k)
  } else {
    sprintf("Egger test requires k >= 3 studies (k = %d)", meta_fit$k)
  }

  ggplot2::ggplot(df, ggplot2::aes(x = yi, y = sei)) +
    ggplot2::geom_polygon(data = tri, ggplot2::aes(x = x, y = y),
                          fill = "#EAF2F8", colour = "#999999", linetype = "dashed", inherit.aes = FALSE) +
    ggplot2::geom_vline(xintercept = est, colour = "#B2182B", linetype = "dotted", linewidth = 0.7) +
    ggplot2::geom_point(size = 3.0, colour = "#2166AC", alpha = 0.85) +
    ggplot2::scale_y_reverse(limits = c(se_max, 0)) +
    ggplot2::labs(x = "Effect Size (log2FC)", y = "Standard Error (SE)", title = ttl, subtitle = sub) +
    ggplot2::theme_minimal(base_size = 10)
}

#' Inter-cohort log2FC concordance quadrant scatter plot.
#' @param df_a First study DE data.frame.
#' @param df_b Second study DE data.frame.
#' @param gene_col Gene identifier column.
#' @param lfc_col log2FC column.
#' @param label_a Axis label for study A.
#' @param label_b Axis label for study B.
#' @return A `ggplot` object.
ts_meta_concordance_quadrant <- function(df_a, df_b,
                                         gene_col = "gene",
                                         lfc_col = "log2FC",
                                         label_a = "Study A",
                                         label_b = "Study B") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for ts_meta_concordance_quadrant().", call. = FALSE)
  }
  a <- data.frame(gene = as.character(df_a[[gene_col]]),
                  lfc_a = suppressWarnings(as.numeric(df_a[[lfc_col]])),
                  stringsAsFactors = FALSE)
  b <- data.frame(gene = as.character(df_b[[gene_col]]),
                  lfc_b = suppressWarnings(as.numeric(df_b[[lfc_col]])),
                  stringsAsFactors = FALSE)
  m <- merge(a, b, by = "gene")
  m <- m[is.finite(m$lfc_a) & is.finite(m$lfc_b), , drop = FALSE]
  if (nrow(m) == 0L) {
    stop("No shared finite genes between Study A and Study B.", call. = FALSE)
  }
  m$concordant <- sign(m$lfc_a) == sign(m$lfc_b)
  pct_same <- 100 * mean(m$concordant)
  r_val <- if (nrow(m) >= 3L && stats::sd(m$lfc_a) > 0 && stats::sd(m$lfc_b) > 0) {
    stats::cor(m$lfc_a, m$lfc_b, method = "pearson")
  } else {
    NA_real_
  }
  sub <- if (is.finite(r_val)) {
    sprintf("n = %d shared genes | Pearson r = %.3f | %.1f%% same direction", nrow(m), r_val, pct_same)
  } else {
    sprintf("n = %d shared genes | %.1f%% same direction", nrow(m), pct_same)
  }

  ggplot2::ggplot(m, ggplot2::aes(x = lfc_a, y = lfc_b, colour = concordant)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#666666") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666") +
    ggplot2::geom_point(alpha = 0.78, size = 2.2) +
    ggplot2::scale_colour_manual(values = c("TRUE" = "#1B7837", "FALSE" = "#D73027"),
                                 labels = c("TRUE" = "Same dir.", "FALSE" = "Opposite"),
                                 name = NULL) +
    ggplot2::labs(x = paste0(label_a, " (log2FC)"), y = paste0(label_b, " (log2FC)"),
                  title = sprintf("Concordance: %s vs %s", label_a, label_b),
                  subtitle = sub) +
    ggplot2::theme_minimal(base_size = 10)
}
