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
#   - A-PM-09  (FragPipe-Analyst): Feature-wise %CV distribution w/ median line
#   - A-PM-11  (FragPipe-Analyst): Split unimputed vs imputed matrix export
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

.proteo_with_seed <- function(seed, expr) {
  seed_int <- as.integer(seed)[1L]
  if (!is.finite(seed_int)) seed_int <- 42L
  if (requireNamespace("withr", quietly = TRUE)) {
    return(withr::with_seed(seed_int, expr))
  }
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (has_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed_int)
  force(expr)
}

.proteo_confine_dir <- function(out_dir, allowed_roots = NULL) {
  if (!is.character(out_dir) || length(out_dir) != 1L || !nzchar(trimws(out_dir))) {
    stop(.proteo_qc_stop("out_dir must be a non-empty character path."))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", out_dir)) {
    stop(.proteo_qc_stop("out_dir must not contain '..' path traversal segments."))
  }
  out_norm <- sub("/+$", "", normalizePath(out_dir, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || length(allowed_roots) == 0L) {
      stop(.proteo_qc_stop("allowed_roots must be a non-empty character vector when supplied."))
    }
    roots_norm <- vapply(allowed_roots, function(r) {
      sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE))
    }, character(1))
    is_win <- identical(.Platform$OS.type, "windows")
    cmp_out <- if (is_win) tolower(out_norm) else out_norm
    cmp_roots <- if (is_win) tolower(roots_norm) else roots_norm
    ok <- any(vapply(cmp_roots, function(r) {
      nzchar(r) && (identical(cmp_out, r) || startsWith(cmp_out, paste0(r, "/")))
    }, logical(1)))
    if (!isTRUE(ok)) {
      stop(.proteo_qc_stop("out_dir escapes allowed_roots confinement."))
    }
  }
  out_norm
}

#' Compute feature-wise %CV distribution per group (A-PM-09 / FragPipe-Analyst)
#'
#' Computes feature-wise coefficient of variation (`sd / mean`) on the linear
#' intensity scale within each experimental group, plus per-group median %CV
#' and proportion of features at or below `cv_cutoff` (default `0.20` = 20%).
#' Groups with fewer than `min_replicates` samples are honestly reported with
#' `status = "insufficient_replicates"` rather than fabricating zero CVs.
#'
#' @param expr_mat Numeric matrix (features x samples).
#' @param groups Optional character/factor vector of length `ncol(expr_mat)`.
#'   If `NULL`, all samples are evaluated in a single `"All"` group.
#' @param is_log Logical; if `TRUE` (default), transforms via `2^expr_mat`
#'   before computing linear CVs.
#' @param cv_cutoff Guardrail CV threshold as a fraction (default `0.20` = 20%).
#' @param min_replicates Minimum finite positive replicates per feature/group
#'   required to compute CV (default `2L`).
#' @return A list with `cv_long`, `group_summary`, `cv_cutoff`, `is_log`,
#'   `min_replicates`, `n_features_total`, and `n_features_tested`.
ts_proteo_cv_distribution <- function(expr_mat,
                                      groups = NULL,
                                      is_log = TRUE,
                                      cv_cutoff = 0.20,
                                      min_replicates = 2L) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 2L || ncol(expr_mat) < 2L) {
    stop(.proteo_qc_stop("expr_mat must be a numeric matrix with >= 2 features and >= 2 samples."))
  }
  cv_cutoff <- as.numeric(cv_cutoff)[1L]
  if (!is.finite(cv_cutoff) || cv_cutoff <= 0) {
    stop(.proteo_qc_stop("cv_cutoff must be a positive finite number."))
  }
  min_replicates <- as.integer(min_replicates)[1L]
  if (is.na(min_replicates) || min_replicates < 2L) {
    stop(.proteo_qc_stop("min_replicates must be an integer >= 2."))
  }

  if (is.null(groups)) {
    grp_chr <- rep("All", ncol(expr_mat))
  } else {
    if (length(groups) != ncol(expr_mat)) {
      stop(.proteo_qc_stop("'groups' must have length equal to ncol(expr_mat)."))
    }
    grp_chr <- trimws(as.character(groups))
    if (any(is.na(grp_chr) | !nzchar(grp_chr))) {
      stop(.proteo_qc_stop("'groups' must not contain NA or empty labels."))
    }
  }

  fids <- rownames(expr_mat) %||% paste0("F", seq_len(nrow(expr_mat)))
  lin <- if (isTRUE(is_log)) 2^expr_mat else expr_mat
  grps <- unique(grp_chr)

  long_list <- vector("list", length(grps))
  sum_list <- vector("list", length(grps))

  for (gi in seq_along(grps)) {
    g <- grps[gi]
    idx <- which(grp_chr == g)
    n_samp <- length(idx)
    if (n_samp < min_replicates) {
      sum_list[[gi]] <- data.frame(
        group = g,
        n_samples = as.integer(n_samp),
        n_features_tested = 0L,
        n_features_skipped = as.integer(nrow(lin)),
        median_cv = NA_real_,
        median_cv_pct = NA_real_,
        mean_cv = NA_real_,
        pct_below_cutoff = NA_real_,
        status = "insufficient_replicates",
        stringsAsFactors = FALSE
      )
      next
    }

    sub_m <- lin[, idx, drop = FALSE]
    n_feat <- nrow(sub_m)
    cvs <- rep(NA_real_, n_feat)
    n_obs <- integer(n_feat)

    for (i in seq_len(n_feat)) {
      v <- sub_m[i, ]
      v <- v[is.finite(v) & v > 0]
      n_obs[i] <- length(v)
      if (length(v) >= min_replicates) {
        mu <- mean(v)
        if (is.finite(mu) && mu > 0) {
          cvs[i] <- stats::sd(v) / mu
        }
      }
    }

    ok <- is.finite(cvs) & cvs >= 0
    n_ok <- sum(ok)
    if (n_ok > 0L) {
      cv_ok <- cvs[ok]
      long_list[[gi]] <- data.frame(
        feature = fids[ok],
        group = rep(g, n_ok),
        n_obs = n_obs[ok],
        cv = cv_ok,
        cv_pct = 100 * cv_ok,
        below_cutoff = cv_ok <= cv_cutoff,
        stringsAsFactors = FALSE
      )
      med_cv <- stats::median(cv_ok)
      sum_list[[gi]] <- data.frame(
        group = g,
        n_samples = as.integer(n_samp),
        n_features_tested = as.integer(n_ok),
        n_features_skipped = as.integer(n_feat - n_ok),
        median_cv = med_cv,
        median_cv_pct = 100 * med_cv,
        mean_cv = mean(cv_ok),
        pct_below_cutoff = round(100 * mean(cv_ok <= cv_cutoff), 2),
        status = "ok",
        stringsAsFactors = FALSE
      )
    } else {
      sum_list[[gi]] <- data.frame(
        group = g,
        n_samples = as.integer(n_samp),
        n_features_tested = 0L,
        n_features_skipped = as.integer(n_feat),
        median_cv = NA_real_,
        median_cv_pct = NA_real_,
        mean_cv = NA_real_,
        pct_below_cutoff = NA_real_,
        status = "no_valid_features",
        stringsAsFactors = FALSE
      )
    }
  }

  non_empty <- Filter(Negate(is.null), long_list)
  if (length(non_empty) == 0L) {
    stop(.proteo_qc_stop("No valid feature-wise CVs could be computed (check replicate counts and positive finite values)."))
  }
  cv_long <- do.call(rbind, non_empty)
  rownames(cv_long) <- NULL
  group_summary <- do.call(rbind, sum_list)
  rownames(group_summary) <- NULL

  list(
    cv_long = cv_long,
    group_summary = group_summary,
    cv_cutoff = cv_cutoff,
    is_log = isTRUE(is_log),
    min_replicates = min_replicates,
    n_features_total = as.integer(nrow(expr_mat)),
    n_features_tested = as.integer(length(unique(cv_long$feature)))
  )
}

#' Plot feature-wise %CV distribution with per-group vertical median lines (A-PM-09)
#'
#' @param cv_dist Output of [ts_proteo_cv_distribution()].
#' @param max_cv_pct Upper x-axis display cap in percent (default `150`).
#' @param show_histogram Logical; if `TRUE`, plots overlaid histograms instead of densities.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_cv_distribution <- function(cv_dist,
                                           max_cv_pct = 150,
                                           show_histogram = FALSE,
                                           title = NULL) {
  if (!is.list(cv_dist) || !is.data.frame(cv_dist$cv_long) ||
      !is.data.frame(cv_dist$group_summary) || nrow(cv_dist$cv_long) == 0L) {
    stop(.proteo_qc_stop("cv_dist must be a valid output of ts_proteo_cv_distribution()."))
  }
  max_cv_pct <- as.numeric(max_cv_pct)[1L]
  if (!is.finite(max_cv_pct) || max_cv_pct <= 0) max_cv_pct <- 150

  df <- cv_dist$cv_long
  df$group <- factor(df$group, levels = unique(cv_dist$group_summary$group))
  n_clipped <- sum(df$cv_pct > max_cv_pct, na.rm = TRUE)
  df_plot <- df[df$cv_pct <= max_cv_pct, , drop = FALSE]
  if (nrow(df_plot) == 0L) {
    df_plot <- df
    n_clipped <- 0L
  }

  sum_df <- cv_dist$group_summary
  sum_ok <- sum_df[sum_df$status == "ok" & is.finite(sum_df$median_cv_pct), , drop = FALSE]
  sum_ok$group <- factor(sum_ok$group, levels = levels(df$group))
  cut_pct <- 100 * (cv_dist$cv_cutoff %||% 0.20)

  sub_parts <- vapply(seq_len(nrow(sum_df)), function(i) {
    r <- sum_df[i, ]
    if (identical(r$status, "ok")) {
      sprintf("%s: med %.1f%% (%.0f%% <= %.0f%%)", r$group, r$median_cv_pct, r$pct_below_cutoff, cut_pct)
    } else {
      sprintf("%s: skipped (%s, n=%d)", r$group, r$status, r$n_samples)
    }
  }, character(1))
  cap_txt <- if (n_clipped > 0L) {
    sprintf("%d feature-group CVs > %.0f%% omitted from x-axis display (included in medians).", n_clipped, max_cv_pct)
  } else {
    sprintf("Dashed colored lines = group median %%CV | dotted line = %.0f%% guardrail.", cut_pct)
  }

  p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = .data$cv_pct, fill = .data$group, color = .data$group))
  if (isTRUE(show_histogram)) {
    p <- p + ggplot2::geom_histogram(bins = 35L, alpha = 0.28, position = "identity", linewidth = 0.4)
  } else {
    p <- p + ggplot2::geom_density(alpha = 0.22, linewidth = 0.9)
  }
  p <- p +
    ggplot2::geom_vline(xintercept = cut_pct, linetype = "dotted", color = "#374151", linewidth = 0.8) +
    ggplot2::geom_vline(
      data = sum_ok,
      ggplot2::aes(xintercept = .data$median_cv_pct, color = .data$group),
      linetype = "dashed",
      linewidth = 0.85,
      show.legend = FALSE
    ) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Feature-Wise %CV Distribution by Group",
      subtitle = paste(sub_parts, collapse = " | "),
      caption = cap_txt,
      x = "Coefficient of Variation (%CV, linear scale)",
      y = if (isTRUE(show_histogram)) "Feature Count" else "Density",
      fill = "Group",
      color = "Group"
    )
  p
}

#' Export paired unimputed vs imputed proteomics matrices + manifest (A-PM-11)
#'
#' Produces a reproducible split export separating the raw NA-preserving matrix
#' from the imputed matrix, alongside a binary `0/1` imputation mask and a
#' provenance manifest (`n_features`, `n_samples`, `n_imputed`, `pct_imputed`,
#' per-sample missingness, and SHA-256 checksums when written to disk).
#'
#' @param raw_mat Numeric matrix (features x samples) containing observed values
#'   and optional `NA`s.
#' @param imputed_mat Optional finite numeric matrix with identical dimensions
#'   and dimnames to `raw_mat`. When `NULL`, imputed values are deterministically
#'   computed using `method`.
#' @param out_dir Optional output directory path. If supplied, writes
#'   `matrix_unimputed.<ext>`, `matrix_imputed.<ext>`, `imputation_mask.<ext>`,
#'   and `imputation_manifest.json`.
#' @param format Output tabular format (`"csv"` or `"tsv"`).
#' @param method Imputation fallback when `imputed_mat` is `NULL`:
#'   `"perseus_mnar"` (Perseus left-shifted normal), `"min_half"`, or `"median"`.
#' @param width Downshifted SD multiplier for `"perseus_mnar"` (default `0.3`).
#' @param downshift Downshift in SD units for `"perseus_mnar"` (default `1.8`).
#' @param seed Deterministic integer seed for `"perseus_mnar"` (default `42L`).
#' @param allowed_roots Optional character vector of permitted parent directories
#'   when `out_dir` is supplied (strict path-confinement guard).
#' @return A list with `unimputed`, `imputed`, `mask`, `manifest`, and `files`.
ts_proteo_split_imputation_export <- function(raw_mat,
                                              imputed_mat = NULL,
                                              out_dir = NULL,
                                              format = c("csv", "tsv"),
                                              method = c("perseus_mnar", "min_half", "median"),
                                              width = 0.3,
                                              downshift = 1.8,
                                              seed = 42L,
                                              allowed_roots = NULL) {
  format <- match.arg(format)
  method <- match.arg(method)

  if (!is.matrix(raw_mat) || !is.numeric(raw_mat) || nrow(raw_mat) < 1L || ncol(raw_mat) < 1L) {
    stop(.proteo_qc_stop("raw_mat must be a non-empty numeric matrix."))
  }
  fids <- rownames(raw_mat) %||% paste0("F", seq_len(nrow(raw_mat)))
  sids <- colnames(raw_mat) %||% paste0("S", seq_len(ncol(raw_mat)))
  was_na <- is.na(raw_mat) | !is.finite(raw_mat)

  unimp_m <- raw_mat
  unimp_m[was_na] <- NA_real_
  rownames(unimp_m) <- fids
  colnames(unimp_m) <- sids

  user_supplied <- !is.null(imputed_mat)
  if (user_supplied) {
    if (!is.matrix(imputed_mat) || !is.numeric(imputed_mat)) {
      stop(.proteo_qc_stop("imputed_mat must be a numeric matrix when supplied."))
    }
    if (!identical(dim(imputed_mat), dim(raw_mat))) {
      stop(.proteo_qc_stop("imputed_mat dimensions must match raw_mat."))
    }
    if (!is.null(rownames(raw_mat)) && !is.null(rownames(imputed_mat)) &&
        !identical(rownames(imputed_mat), rownames(raw_mat))) {
      stop(.proteo_qc_stop("imputed_mat rownames must match raw_mat."))
    }
    if (!is.null(colnames(raw_mat)) && !is.null(colnames(imputed_mat)) &&
        !identical(colnames(imputed_mat), colnames(raw_mat))) {
      stop(.proteo_qc_stop("imputed_mat colnames must match raw_mat."))
    }
    if (any(!is.finite(imputed_mat))) {
      stop(.proteo_qc_stop("imputed_mat must contain only finite numeric values."))
    }
    imp_m <- imputed_mat
    rownames(imp_m) <- fids
    colnames(imp_m) <- sids
    imp_source <- "user_supplied"
    imp_params <- list()
  } else {
    imp_m <- unimp_m
    if (any(was_na)) {
      if (identical(method, "perseus_mnar")) {
        if (!is.finite(width) || width <= 0) {
          stop(.proteo_qc_stop("width must be a positive finite number."))
        }
        if (!is.finite(downshift)) {
          stop(.proteo_qc_stop("downshift must be finite."))
        }
        imp_m <- .proteo_with_seed(seed, {
          m_out <- unimp_m
          for (j in seq_len(ncol(m_out))) {
            miss_j <- was_na[, j]
            if (!any(miss_j)) next
            obs <- m_out[!miss_j, j]
            mu <- if (length(obs) > 0L) mean(obs) else 0
            sdv <- if (length(obs) > 1L) stats::sd(obs) else 1
            if (!is.finite(sdv) || sdv <= 0) sdv <- 1
            m_out[miss_j, j] <- stats::rnorm(sum(miss_j), mean = mu - downshift * sdv, sd = width * sdv)
          }
          m_out
        })
      } else if (identical(method, "min_half")) {
        for (j in seq_len(ncol(imp_m))) {
          miss_j <- was_na[, j]
          if (!any(miss_j)) next
          obs <- imp_m[!miss_j, j]
          fill_v <- if (length(obs) == 0L) {
            0
          } else {
            mn <- min(obs)
            if (mn > 0) 0.5 * mn else mn - 1
          }
          imp_m[miss_j, j] <- fill_v
        }
      } else {
        glob_obs <- imp_m[!was_na]
        glob_med <- if (length(glob_obs) > 0L) stats::median(glob_obs) else 0
        for (i in seq_len(nrow(imp_m))) {
          miss_i <- was_na[i, ]
          if (!any(miss_i)) next
          obs <- imp_m[i, !miss_i]
          imp_m[i, miss_i] <- if (length(obs) > 0L) stats::median(obs) else glob_med
        }
      }
    }
    imp_source <- paste0("computed:", method)
    imp_params <- if (identical(method, "perseus_mnar")) {
      list(method = method, width = width, downshift = downshift, seed = as.integer(seed))
    } else {
      list(method = method)
    }
  }

  mask_m <- matrix(as.integer(was_na), nrow = nrow(raw_mat), ncol = ncol(raw_mat),
                   dimnames = list(fids, sids))
  unimputed_df <- cbind(
    data.frame(feature_id = fids, stringsAsFactors = FALSE),
    as.data.frame(unimp_m, check.names = FALSE, stringsAsFactors = FALSE)
  )
  rownames(unimputed_df) <- NULL
  imputed_df <- cbind(
    data.frame(feature_id = fids, stringsAsFactors = FALSE),
    as.data.frame(imp_m, check.names = FALSE, stringsAsFactors = FALSE)
  )
  rownames(imputed_df) <- NULL
  mask_df <- cbind(
    data.frame(feature_id = fids, stringsAsFactors = FALSE),
    as.data.frame(mask_m, check.names = FALSE, stringsAsFactors = FALSE)
  )
  rownames(mask_df) <- NULL

  n_feat <- as.integer(nrow(raw_mat))
  n_samp <- as.integer(ncol(raw_mat))
  n_imp <- as.integer(sum(was_na))
  pct_imp <- round(100 * n_imp / max(1, as.numeric(n_feat) * as.numeric(n_samp)), 4)

  per_sample <- data.frame(
    sample_id = sids,
    n_observed = as.integer(colSums(!was_na)),
    n_imputed = as.integer(colSums(was_na)),
    pct_imputed = round(100 * colSums(was_na) / max(1L, n_feat), 2),
    stringsAsFactors = FALSE
  )
  rownames(per_sample) <- NULL

  manifest <- list(
    schema = "biomentat-proteo-split-export/v1",
    format = format,
    source = imp_source,
    params = imp_params,
    n_features = n_feat,
    n_samples = n_samp,
    n_imputed = n_imp,
    pct_imputed = pct_imp,
    per_sample = per_sample,
    files = list()
  )

  files_out <- NULL
  if (!is.null(out_dir)) {
    dir_norm <- .proteo_confine_dir(out_dir, allowed_roots = allowed_roots)
    if (!dir.exists(dir_norm)) {
      ok_dir <- dir.create(dir_norm, recursive = TRUE, showWarnings = FALSE)
      if (!isTRUE(ok_dir) && !dir.exists(dir_norm)) {
        stop(.proteo_qc_stop(sprintf("Failed to create output directory: %s", dir_norm)))
      }
    }
    ext <- if (identical(format, "tsv")) "tsv" else "csv"
    write_tbl <- function(df, path) {
      if (identical(format, "tsv")) {
        utils::write.table(df, file = path, sep = "\t", quote = FALSE, na = "NA", row.names = FALSE)
      } else {
        utils::write.csv(df, file = path, na = "NA", row.names = FALSE)
      }
    }
    sha_file <- function(path) {
      if (requireNamespace("digest", quietly = TRUE)) {
        unname(digest::digest(file = path, algo = "sha256", serialize = FALSE))
      } else {
        NA_character_
      }
    }

    p_unimp <- file.path(dir_norm, paste0("matrix_unimputed.", ext))
    p_imp <- file.path(dir_norm, paste0("matrix_imputed.", ext))
    p_mask <- file.path(dir_norm, paste0("imputation_mask.", ext))
    p_man <- file.path(dir_norm, "imputation_manifest.json")

    write_tbl(unimputed_df, p_unimp)
    write_tbl(imputed_df, p_imp)
    write_tbl(mask_df, p_mask)

    manifest$files <- list(
      unimputed = list(filename = basename(p_unimp), sha256 = sha_file(p_unimp), bytes = as.integer(file.info(p_unimp)$size)),
      imputed = list(filename = basename(p_imp), sha256 = sha_file(p_imp), bytes = as.integer(file.info(p_imp)$size)),
      mask = list(filename = basename(p_mask), sha256 = sha_file(p_mask), bytes = as.integer(file.info(p_mask)$size))
    )

    if (requireNamespace("jsonlite", quietly = TRUE)) {
      jsonlite::write_json(manifest, path = p_man, auto_unbox = TRUE, pretty = TRUE)
    } else {
      writeLines(sprintf('{"schema":"%s","n_features":%d,"n_samples":%d,"n_imputed":%d}',
                         manifest$schema, n_feat, n_samp, n_imp), p_man)
    }

    files_out <- list(
      unimputed = p_unimp,
      imputed = p_imp,
      mask = p_mask,
      manifest = p_man
    )
  }

  list(
    unimputed = unimputed_df,
    imputed = imputed_df,
    mask = mask_df,
    manifest = manifest,
    files = files_out
  )
}
