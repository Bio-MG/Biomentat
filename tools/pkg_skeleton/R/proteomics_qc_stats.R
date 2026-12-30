# =============================================================================
# tools/pkg_skeleton/R/proteomics_qc_stats.R — Proteomics QC & Stats (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - AM-PM-01 (MSstatsShiny): Sample size & power curve (designSampleSize)
#   - AM-PM-02 (MSstatsShiny): 95% CI log2FC comparison error-bar plot
#   - AM-PM-03 (MSstatsShiny): Model-based residual & Q-Q diagnostic QC plots
#   - AM-PM-04 (DEP / DEP2):   Detection-limit MNAR vs MAR plot (plot_detect)
#   - AM-PM-05 (DEP / DEP2):   Significant contrast overlap frequency plot
#   - AM-PM-08 (scp/QFeatures): medianCVperCell QC vs blank + CV guardrail
#
# Zero Shiny symbols. Zero new package dependencies (base R, stats, utils, ggplot2).
# =============================================================================

.proteo_qc_stop <- function(msg) {
  errorCondition(msg, class = "proteomics_qc_stats_error")
}

.proteo_qc_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

#' Estimate proteomics sample size & statistical power curve (AM-PM-01)
#'
#' Clean-room `designSampleSize`-style calculation based on feature-wise
#' pooled within-group SD (or user-supplied `sigma`). Supports both modes:
#' computing required `n` per group across fold changes, or power across `n`.
#'
#' @param expr_mat Optional numeric log-intensity matrix (features x samples).
#' @param groups Optional vector of group labels matching `ncol(expr_mat)`.
#' @param desired_fc Numeric vector of target linear fold changes (> 1).
#' @param power Target statistical power (default `0.8`).
#' @param fdr Target FDR / alpha level (default `0.05`).
#' @param sigma Optional explicit within-group SD on the log2 scale. If `NULL`,
#'   the median pooled within-group SD from `expr_mat` is used.
#' @param num_sample Optional integer vector of sample sizes per group for the
#'   power curve grid.
#' @return List with `sample_size` (required `n` per group per FC),
#'   `power_curve` (power vs `n` and FC), `sigma_used`, `fdr`, and `power`.
ts_proteo_sample_size <- function(expr_mat = NULL,
                                  groups = NULL,
                                  desired_fc = c(1.25, 1.5, 2.0, 3.0),
                                  power = 0.8,
                                  fdr = 0.05,
                                  sigma = NULL,
                                  num_sample = c(3L, 4L, 6L, 8L, 10L, 15L, 20L, 30L)) {
  if (is.null(sigma)) {
    if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || ncol(expr_mat) < 4L) {
      stop(.proteo_qc_stop("Provide either numeric 'sigma' or 'expr_mat' with >= 4 samples."))
    }
    if (is.null(groups) || length(groups) != ncol(expr_mat)) {
      stop(.proteo_qc_stop("'groups' must have length equal to ncol(expr_mat)."))
    }
    grp_f <- as.factor(groups)
    sds <- apply(expr_mat, 1L, function(x) {
      ok <- is.finite(x)
      if (sum(ok) < 3L) return(NA_real_)
      g_ok <- droplevels(grp_f[ok])
      if (nlevels(g_ok) < 2L) return(stats::sd(x[ok]))
      df_tot <- 0L
      ss_tot <- 0
      for (lv in levels(g_ok)) {
        v <- x[ok][g_ok == lv]
        if (length(v) >= 2L) {
          df_tot <- df_tot + (length(v) - 1L)
          ss_tot <- ss_tot + sum((v - mean(v))^2)
        }
      }
      if (df_tot > 0L) sqrt(ss_tot / df_tot) else NA_real_
    })
    sigma <- stats::median(sds[is.finite(sds) & sds > 0], na.rm = TRUE)
    if (!is.finite(sigma) || sigma <= 0) {
      stop(.proteo_qc_stop("Could not estimate a positive pooled SD from expr_mat."))
    }
  } else {
    sigma <- as.numeric(sigma)[1L]
    if (!is.finite(sigma) || sigma <= 0) {
      stop(.proteo_qc_stop("'sigma' must be a positive finite number."))
    }
  }

  fcs <- sort(unique(as.numeric(desired_fc)))
  fcs <- fcs[is.finite(fcs) & fcs > 1]
  if (length(fcs) == 0L) {
    stop(.proteo_qc_stop("'desired_fc' must contain at least one finite value > 1."))
  }
  ns <- sort(unique(as.integer(num_sample)))
  ns <- ns[is.finite(ns) & ns >= 2L]

  ss_rows <- lapply(fcs, function(fc) {
    delta <- log2(fc)
    res <- tryCatch(
      stats::power.t.test(delta = delta, sd = sigma, sig.level = fdr, power = power,
                          type = "two.sample", alternative = "two.sided"),
      error = function(e) NULL
    )
    n_req <- if (!is.null(res) && is.finite(res$n)) as.integer(ceiling(res$n)) else NA_integer_
    data.frame(
      desired_fc = fc,
      log2_fc = delta,
      n_per_group = n_req,
      power = power,
      fdr = fdr,
      sigma = sigma,
      stringsAsFactors = FALSE
    )
  })
  ss_df <- do.call(rbind, ss_rows)

  grid <- expand.grid(desired_fc = fcs, n_per_group = ns, stringsAsFactors = FALSE)
  grid$power <- vapply(seq_len(nrow(grid)), function(i) {
    res <- tryCatch(
      stats::power.t.test(n = grid$n_per_group[i], delta = log2(grid$desired_fc[i]),
                          sd = sigma, sig.level = fdr,
                          type = "two.sample", alternative = "two.sided"),
      error = function(e) NULL
    )
    if (!is.null(res) && is.finite(res$power)) res$power else NA_real_
  }, numeric(1))
  grid$fc_label <- factor(sprintf("%.2gx", grid$desired_fc), levels = sprintf("%.2gx", fcs))

  list(
    sample_size = ss_df,
    power_curve = grid,
    sigma_used = sigma,
    fdr = fdr,
    power = power
  )
}

#' Plot proteomics power vs sample size curve (AM-PM-01)
#'
#' @param ss_res Output of [ts_proteo_sample_size()].
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_sample_size <- function(ss_res, title = NULL) {
  if (!is.list(ss_res) || !is.data.frame(ss_res$power_curve) || nrow(ss_res$power_curve) == 0L) {
    stop(.proteo_qc_stop("ss_res must be a valid output of ts_proteo_sample_size()."))
  }
  df <- ss_res$power_curve
  target_p <- ss_res$power %||% 0.8
  ggplot2::ggplot(df, ggplot2::aes(x = .data$n_per_group, y = .data$power, color = .data$fc_label)) +
    ggplot2::geom_hline(yintercept = target_p, linetype = "dashed", color = "#6B7280") +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Proteomics Sample Size & Power Curve",
      subtitle = sprintf("Median pooled SD = %.3f | alpha = %g | Target power = %.0f%%",
                         ss_res$sigma_used %||% NA_real_, ss_res$fdr %||% 0.05, 100 * target_p),
      x = "Replicates per Group (n)",
      y = "Statistical Power",
      color = "Fold Change"
    )
}

#' Plot 95% CI log2FC comparison error-bars (AM-PM-02)
#'
#' Renders forest/error-bar intervals for differential abundance contrasts.
#' Accepts either precomputed `ci_low`/`ci_high` columns or `se` (standard error)
#' columns to derive `log2FC +/- t_crit * SE`.
#'
#' @param comp_df `data.frame` with `label` (or `contrast`/`feature_id`),
#'   `log2FC` (or `log2FoldChange`), optional `se`, `ci_low`, `ci_high`, `padj`.
#' @param top_n Maximum rows to plot.
#' @param conf_level Confidence level (default `0.95`).
#' @param padj_thresh Significance threshold for highlighting.
#' @param df Optional residual degrees of freedom for Student-t intervals
#'   (when `NULL`, falls back to asymptotic normal `qnorm()`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_comparison_ci <- function(comp_df,
                                         top_n = 25L,
                                         conf_level = 0.95,
                                         padj_thresh = 0.05,
                                         df = NULL,
                                         title = NULL) {
  if (!is.data.frame(comp_df) || nrow(comp_df) == 0L) {
    stop(.proteo_qc_stop("comp_df must be a non-empty data.frame."))
  }
  df_tbl <- comp_df
  lfc_col <- intersect(c("log2FC", "log2FoldChange", "logFC"), colnames(df_tbl))[1L]
  if (is.na(lfc_col)) {
    stop(.proteo_qc_stop("comp_df must contain a log2FC / log2FoldChange / logFC column."))
  }
  lbl_col <- intersect(c("label", "contrast", "feature_id", "protein", "gene"), colnames(df_tbl))[1L]
  df_tbl$.label <- if (!is.na(lbl_col)) as.character(df_tbl[[lbl_col]]) else rownames(df_tbl)
  df_tbl$.lfc <- suppressWarnings(as.numeric(df_tbl[[lfc_col]]))

  crit <- if (!is.null(df) && is.numeric(df) && length(df) == 1L && is.finite(df) && df > 0) {
    stats::qt(1 - (1 - conf_level) / 2, df = df)
  } else {
    stats::qnorm(1 - (1 - conf_level) / 2)
  }
  if (all(c("ci_low", "ci_high") %in% colnames(df_tbl))) {
    df_tbl$.lo <- as.numeric(df_tbl$ci_low)
    df_tbl$.hi <- as.numeric(df_tbl$ci_high)
  } else if ("se" %in% colnames(df_tbl)) {
    se <- as.numeric(df_tbl$se)
    df_tbl$.lo <- df_tbl$.lfc - crit * se
    df_tbl$.hi <- df_tbl$.lfc + crit * se
  } else if ("lfcSE" %in% colnames(df_tbl)) {
    se <- as.numeric(df_tbl$lfcSE)
    df_tbl$.lo <- df_tbl$.lfc - crit * se
    df_tbl$.hi <- df_tbl$.lfc + crit * se
  } else {
    stop(.proteo_qc_stop("comp_df must contain either ('ci_low', 'ci_high') or 'se'/'lfcSE'."))
  }

  df <- df_tbl
  df <- df[is.finite(df$.lfc) & is.finite(df$.lo) & is.finite(df$.hi), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(.proteo_qc_stop("No finite log2FC confidence intervals to plot."))
  }
  df$.padj <- if ("padj" %in% colnames(df)) suppressWarnings(as.numeric(df$padj)) else NA_real_
  df$.sig <- ifelse(!is.na(df$.padj) & df$.padj <= padj_thresh, "Significant", "NS")
  df <- df[order(df$.padj, -abs(df$.lfc)), , drop = FALSE]
  df <- utils::head(df, as.integer(top_n))
  df$.label <- factor(df$.label, levels = rev(unique(df$.label)))

  ggplot2::ggplot(df, ggplot2::aes(x = .data$.lfc, y = .data$.label, color = .data$.sig)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#6B7280") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$.lo, xmax = .data$.hi), orientation = "y", width = 0.25, linewidth = 0.8) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_color_manual(
      values = c("Significant" = "#B2182B", "NS" = "#6B7280"),
      name = sprintf("FDR <= %g", padj_thresh)
    ) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% sprintf("%.0f%% CI log2FC Comparison Plot", 100 * conf_level),
      x = expression(log[2]("Fold Change") ~ "(with CI)"),
      y = NULL
    )
}

#' Model-based residual vs fitted and Q-Q diagnostic plots (AM-PM-03)
#'
#' Computes group-wise linear-model residuals across all finite observations
#' (or accepts precomputed `residuals` and `fitted` vectors) and returns a
#' list of two `ggplot2` diagnostics: `$residuals_vs_fitted` and `$qq_plot`.
#'
#' @param expr_mat Optional numeric matrix (features x samples).
#' @param groups Optional vector of group labels matching `ncol(expr_mat)`.
#' @param residuals Optional numeric vector of precomputed residuals.
#' @param fitted Optional numeric vector of precomputed fitted values.
#' @param max_points Maximum points sampled for responsive plotting.
#' @return List with `residuals_vs_fitted`, `qq_plot`, and `summary`.
ts_plot_proteo_residuals_qq <- function(expr_mat = NULL,
                                        groups = NULL,
                                        residuals = NULL,
                                        fitted = NULL,
                                        max_points = 5000L) {
  if (is.null(residuals) || is.null(fitted)) {
    if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || ncol(expr_mat) < 3L) {
      stop(.proteo_qc_stop("Provide either ('residuals', 'fitted') or numeric 'expr_mat'."))
    }
    if (is.null(groups) || length(groups) != ncol(expr_mat)) {
      stop(.proteo_qc_stop("'groups' must have length equal to ncol(expr_mat)."))
    }
    grp_f <- as.factor(groups)
    fit_mat <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = ncol(expr_mat))
    for (lv in levels(grp_f)) {
      idx <- which(grp_f == lv)
      mu <- rowMeans(expr_mat[, idx, drop = FALSE], na.rm = TRUE)
      fit_mat[, idx] <- mu
    }
    fitted <- as.numeric(fit_mat)
    residuals <- as.numeric(expr_mat - fit_mat)
  }

  ok <- is.finite(residuals) & is.finite(fitted)
  res_v <- residuals[ok]
  fit_v <- fitted[ok]
  if (length(res_v) < 5L) {
    stop(.proteo_qc_stop("At least 5 finite residual/fitted pairs are required."))
  }

  if (length(res_v) > as.integer(max_points)) {
    set.seed(42L)
    idx <- sample.int(length(res_v), as.integer(max_points))
    res_p <- res_v[idx]
    fit_p <- fit_v[idx]
  } else {
    res_p <- res_v
    fit_p <- fit_v
  }

  df <- data.frame(fitted = fit_p, residual = res_p)
  p_rf <- ggplot2::ggplot(df, ggplot2::aes(x = .data$fitted, y = .data$residual)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#B2182B") +
    ggplot2::geom_point(alpha = 0.35, size = 1.2, color = "#1F2937") +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = "Residuals vs Fitted (Homoscedasticity QC)",
      x = "Fitted Intensity",
      y = "Residual"
    )

  p_qq <- ggplot2::ggplot(df, ggplot2::aes(sample = .data$residual)) +
    ggplot2::stat_qq(alpha = 0.4, size = 1.2, color = "#2166AC") +
    ggplot2::stat_qq_line(color = "#B2182B", linewidth = 0.8) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = "Normal Q-Q Plot of Residuals",
      x = "Theoretical Quantiles",
      y = "Sample Residual Quantiles"
    )

  list(
    residuals_vs_fitted = p_rf,
    qq_plot = p_qq,
    summary = list(
      n_total = length(res_v),
      mean_residual = mean(res_v),
      sd_residual = stats::sd(res_v),
      median_abs_residual = stats::median(abs(res_v))
    )
  )
}

#' DEP2-style detection-limit MNAR vs MAR plot (AM-PM-04)
#'
#' Compares the mean observed intensity distribution (density & empirical CDF)
#' of proteins *with* missing values vs proteins *without* missing values.
#' A left-shifted missingness curve confirms MNAR / detection-limit dropout.
#'
#' @param expr_mat Numeric matrix (features x samples) with `NA`s for missing.
#' @param title Optional plot title.
#' @return List with `density_plot`, `ecdf_plot`, and `summary`.
ts_plot_proteo_detect <- function(expr_mat, title = NULL) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 4L || ncol(expr_mat) < 2L) {
    stop(.proteo_qc_stop("expr_mat must be a numeric matrix with >= 4 features and >= 2 samples."))
  }
  has_na <- rowSums(is.na(expr_mat)) > 0L
  row_mu <- rowMeans(expr_mat, na.rm = TRUE)
  ok <- is.finite(row_mu)
  df <- data.frame(
    mean_intensity = row_mu[ok],
    status = ifelse(has_na[ok], "Has Missing Values", "No Missing Values"),
    stringsAsFactors = FALSE
  )
  if (length(unique(df$status)) < 2L) {
    df$status <- factor(df$status)
  }

  pal <- c("Has Missing Values" = "#D95F02", "No Missing Values" = "#1B9E77")
  p_dens <- ggplot2::ggplot(df, ggplot2::aes(x = .data$mean_intensity, color = .data$status, fill = .data$status)) +
    ggplot2::geom_density(alpha = 0.25, linewidth = 0.9) +
    ggplot2::scale_color_manual(values = pal, name = NULL) +
    ggplot2::scale_fill_manual(values = pal, name = NULL) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Detection-Limit Diagnostic (Density)",
      subtitle = "Left-shifted missing curve indicates MNAR / LOD dropout",
      x = "Mean Log Intensity",
      y = "Density"
    )

  p_ecdf <- ggplot2::ggplot(df, ggplot2::aes(x = .data$mean_intensity, color = .data$status)) +
    ggplot2::stat_ecdf(linewidth = 0.9) +
    ggplot2::scale_color_manual(values = pal, name = NULL) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = "Detection-Limit Diagnostic (Cumulative)",
      x = "Mean Log Intensity",
      y = "Cumulative Fraction"
    )

  mu_na <- mean(df$mean_intensity[df$status == "Has Missing Values"], na.rm = TRUE)
  mu_ok <- mean(df$mean_intensity[df$status == "No Missing Values"], na.rm = TRUE)
  list(
    density_plot = p_dens,
    ecdf_plot = p_ecdf,
    summary = list(
      n_with_missing = sum(df$status == "Has Missing Values"),
      n_complete = sum(df$status == "No Missing Values"),
      mean_with_missing = mu_na,
      mean_complete = mu_ok,
      intensity_shift = mu_ok - mu_na
    )
  )
}

#' Significant feature frequency overlap across contrasts (AM-PM-05)
#'
#' @param sig_mat Logical or 0/1 matrix (features x contrasts).
#' @param title Optional plot title.
#' @return List with `plot` (ggplot2) and `counts` (summary data.frame).
ts_plot_proteo_sig_overlap <- function(sig_mat, title = NULL) {
  if (!is.matrix(sig_mat) || nrow(sig_mat) < 1L || ncol(sig_mat) < 1L) {
    stop(.proteo_qc_stop("sig_mat must be a non-empty logical or numeric matrix (features x contrasts)."))
  }
  mat_bin <- ifelse(is.na(sig_mat), 0L, as.integer(sig_mat != 0))
  n_sig_per_feat <- rowSums(mat_bin)
  n_sig_pos <- n_sig_per_feat[n_sig_per_feat > 0L]
  if (length(n_sig_pos) == 0L) {
    empty_df <- data.frame(n_contrasts = integer(0), n_features = integer(0))
    p <- ggplot2::ggplot() + .proteo_qc_theme("minimal", 11) +
      ggplot2::labs(title = title %||% "Significant Contrast Frequency — no hits")
    return(list(plot = p, counts = empty_df))
  }
  tab <- as.data.frame(table(n_contrasts = n_sig_pos), stringsAsFactors = FALSE)
  names(tab) <- c("n_contrasts", "n_features")
  tab$n_contrasts <- as.integer(tab$n_contrasts)
  tab$n_features <- as.integer(tab$n_features)

  p <- ggplot2::ggplot(tab, ggplot2::aes(x = factor(.data$n_contrasts), y = .data$n_features)) +
    ggplot2::geom_col(fill = "#2C7BB6", width = 0.65) +
    ggplot2::geom_text(ggplot2::aes(label = .data$n_features), vjust = -0.35, size = 3.5) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Significant Protein Frequency Across Contrasts",
      subtitle = sprintf("%d significant features across %d contrasts", length(n_sig_pos), ncol(sig_mat)),
      x = "Number of Significant Contrasts",
      y = "Number of Features"
    )

  list(plot = p, counts = tab)
}

#' Compute per-sample/cell median CV QC vs blanks (AM-PM-08, scp/QFeatures)
#'
#' @param expr_mat Numeric matrix (features x samples) on linear or log2 scale.
#' @param sample_type Optional character vector matching `ncol(expr_mat)`
#'   (e.g. `"Sample"`, `"Blank"`, `"QC"`).
#' @param is_log Logical; if `TRUE`, converts via `2^x` before computing CV.
#' @param feature_groups Optional vector grouping features (e.g. protein IDs
#'   for peptide-level CV within each protein). If `NULL`, computes sample-wide
#'   relative MAD / CV.
#' @param cv_threshold Guardrail threshold (default `0.30`).
#' @return A `data.frame(sample_id, sample_type, median_cv, pass_qc)`.
ts_proteo_median_cv <- function(expr_mat,
                                sample_type = NULL,
                                is_log = TRUE,
                                feature_groups = NULL,
                                cv_threshold = 0.30) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 3L || ncol(expr_mat) < 2L) {
    stop(.proteo_qc_stop("expr_mat must be a numeric matrix with >= 3 features and >= 2 samples."))
  }
  sids <- colnames(expr_mat) %||% paste0("S", seq_len(ncol(expr_mat)))
  stype <- if (!is.null(sample_type) && length(sample_type) == ncol(expr_mat)) {
    as.character(sample_type)
  } else {
    rep("Sample", ncol(expr_mat))
  }
  lin <- if (isTRUE(is_log)) 2^expr_mat else expr_mat

  med_cv <- numeric(ncol(lin))
  if (!is.null(feature_groups) && length(feature_groups) == nrow(lin)) {
    fg <- as.character(feature_groups)
    grp_list <- split(seq_len(nrow(lin)), fg)
    grp_list <- grp_list[vapply(grp_list, length, integer(1)) >= 2L]
    for (j in seq_len(ncol(lin))) {
      cvs <- vapply(grp_list, function(idx) {
        v <- lin[idx, j]
        v <- v[is.finite(v) & v > 0]
        if (length(v) < 2L) return(NA_real_)
        stats::sd(v) / mean(v)
      }, numeric(1))
      med_cv[j] <- stats::median(cvs[is.finite(cvs)], na.rm = TRUE)
    }
  } else {
    for (j in seq_len(ncol(lin))) {
      v <- lin[, j]
      v <- v[is.finite(v) & v > 0]
      med_cv[j] <- if (length(v) >= 2L) stats::mad(v) / stats::median(v) else NA_real_
    }
  }

  data.frame(
    sample_id = sids,
    sample_type = stype,
    median_cv = med_cv,
    pass_qc = is.finite(med_cv) & med_cv <= cv_threshold,
    stringsAsFactors = FALSE
  )
}

#' Plot per-sample/cell median CV QC with guardrail threshold (AM-PM-08)
#'
#' @param cv_df Output of [ts_proteo_median_cv()].
#' @param cv_threshold Horizontal QC guardrail line (default `0.30`).
#' @param log_scale Logical; use log10 y-axis for wide CV ranges.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_median_cv <- function(cv_df,
                                     cv_threshold = 0.30,
                                     log_scale = TRUE,
                                     title = NULL) {
  if (!is.data.frame(cv_df) || nrow(cv_df) == 0L || !("median_cv" %in% colnames(cv_df))) {
    stop(.proteo_qc_stop("cv_df must be a valid output of ts_proteo_median_cv()."))
  }
  df <- cv_df[is.finite(cv_df$median_cv) & cv_df$median_cv > 0, , drop = FALSE]
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$sample_type, y = .data$median_cv, color = .data$sample_type)) +
    ggplot2::geom_hline(yintercept = cv_threshold, linetype = "dashed", color = "#B2182B", linewidth = 0.8) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.15, width = 0.55) +
    ggplot2::geom_jitter(width = 0.15, size = 2.4, alpha = 0.85) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Per-Sample / Cell Median CV QC",
      subtitle = sprintf("Guardrail threshold = %.2f | %d/%d pass QC",
                         cv_threshold, sum(df$median_cv <= cv_threshold, na.rm = TRUE), nrow(df)),
      x = "Sample Type",
      y = if (isTRUE(log_scale)) "Median CV (log10 scale)" else "Median CV",
      color = NULL
    )
  if (isTRUE(log_scale)) {
    p <- p + ggplot2::scale_y_log10()
  }
  p
}
