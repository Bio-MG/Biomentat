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
#   - A-PM-02  (Curtain/CurtainPTM): Quantitative Rank Plot w/ search groups
#   - A-PM-03  (Curtain/CurtainPTM): Sample Profile trend plot across replicates
#   - A-PM-10  (FragPipe-Analyst): Feature count coverage bars + TMT plex PCA
#   - A-PM-06  (Curtain/CurtainPTM): Shareable volcano session JSON + named themes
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

# =============================================================================
# A-PM-02 (Curtain / CurtainPTM): Quantitative Rank Plot w/ Search Groups
# =============================================================================

.proteo_parse_search_groups <- function(search_groups) {
  if (is.null(search_groups) || length(search_groups) == 0L) return(list())
  if (is.list(search_groups)) {
    nms <- names(search_groups)
    if (is.null(nms)) nms <- paste0("Group_", seq_along(search_groups))
    out <- list()
    for (i in seq_along(search_groups)) {
      g <- trimws(as.character(nms[i])[1L])
      if (!nzchar(g)) g <- sprintf("Group_%d", i)
      vals <- unique(trimws(as.character(unlist(search_groups[[i]]))))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (length(vals) > 0L) out[[g]] <- vals
    }
    return(out)
  }
  if (is.character(search_groups)) {
    if (length(search_groups) == 1L) {
      raw <- trimws(search_groups[1L])
      if (is.na(raw) || !nzchar(raw)) return(list())
      parts <- trimws(unlist(strsplit(raw, ";", fixed = TRUE)))
      parts <- parts[nzchar(parts)]
      out <- list()
      for (idx in seq_along(parts)) {
        pt <- parts[idx]
        if (grepl(":", pt, fixed = TRUE)) {
          kv <- strsplit(pt, ":", fixed = TRUE)[[1L]]
          g <- trimws(kv[1L])
          rhs <- paste(kv[-1L], collapse = ":")
          if (!nzchar(g)) g <- sprintf("Group_%d", idx)
        } else {
          g <- if (length(parts) == 1L) "Highlighted" else sprintf("Group_%d", idx)
          rhs <- pt
        }
        vals <- unique(trimws(unlist(strsplit(rhs, "[,\\s]+"))))
        vals <- vals[nzchar(vals)]
        if (length(vals) > 0L) out[[g]] <- unique(c(out[[g]], vals))
      }
      return(out)
    }
    vals <- unique(trimws(search_groups))
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (length(vals) > 0L) return(list(Highlighted = vals))
  }
  list()
}

#' Compute feature abundance rank table with named search groups (A-PM-02)
#'
#' Ranks quantified proteomics/PTM features by summary intensity (`mean` or
#' `median`) across all or selected samples, optionally applying `log10`, and
#' tags features belonging to named Curtain-style search groups.
#'
#' @param expr_mat Numeric matrix (features x samples).
#' @param stat Summary statistic across samples: `"mean"` (default) or `"median"`.
#' @param samples Optional character sample names or integer column indices.
#' @param search_groups Optional named list of feature vectors, character vector,
#'   or delimited query string (`"Kinases: MAPK1, AKT1; Markers: TP53"`).
#' @param log_transform Logical; if `TRUE`, applies `log10()` to positive values.
#' @param descending Logical; if `TRUE` (default), rank 1 is highest abundance.
#' @return Named list with `table`, `group_summary`, `stat`, `log_transform`,
#'   `n_features`, `n_highlighted`, `n_all_na_dropped`.
ts_proteo_rank_data <- function(expr_mat,
                                stat = c("mean", "median"),
                                samples = NULL,
                                search_groups = NULL,
                                log_transform = FALSE,
                                descending = TRUE) {
  stat <- match.arg(stat)
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 1L || ncol(expr_mat) < 1L) {
    stop(.proteo_qc_stop("expr_mat must be a non-empty numeric matrix."))
  }
  fids <- rownames(expr_mat) %||% paste0("F", seq_len(nrow(expr_mat)))
  sids <- colnames(expr_mat) %||% paste0("S", seq_len(ncol(expr_mat)))
  m <- expr_mat
  rownames(m) <- fids
  colnames(m) <- sids

  if (!is.null(samples)) {
    if (is.character(samples)) {
      keep_s <- intersect(samples, colnames(m))
    } else if (is.numeric(samples)) {
      idx_s <- as.integer(samples)
      keep_s <- idx_s[is.finite(idx_s) & idx_s >= 1L & idx_s <= ncol(m)]
    } else {
      keep_s <- character(0)
    }
    if (length(keep_s) == 0L) {
      stop(.proteo_qc_stop("No requested 'samples' matched columns of expr_mat."))
    }
    m <- m[, keep_s, drop = FALSE]
  }

  n_samp <- ncol(m)
  n_obs <- integer(nrow(m))
  agg_val <- rep(NA_real_, nrow(m))
  for (i in seq_len(nrow(m))) {
    v <- m[i, ]
    v <- v[is.finite(v)]
    n_obs[i] <- length(v)
    if (length(v) > 0L) {
      agg_val[i] <- if (identical(stat, "median")) stats::median(v) else mean(v)
    }
  }

  fin <- is.finite(agg_val)
  n_all_na_dropped <- as.integer(sum(!fin))
  if (!any(fin)) {
    stop(.proteo_qc_stop("expr_mat contains no finite feature intensities to rank."))
  }

  df <- data.frame(
    feature      = fids[fin],
    raw_value    = agg_val[fin],
    n_observed   = n_obs[fin],
    pct_observed = round(100 * n_obs[fin] / max(1L, n_samp), 2),
    stringsAsFactors = FALSE
  )

  if (isTRUE(log_transform)) {
    pos <- df$raw_value > 0
    if (!any(pos)) {
      stop(.proteo_qc_stop("log_transform = TRUE requires at least one positive feature intensity."))
    }
    df <- df[pos, , drop = FALSE]
    df$value <- log10(df$raw_value)
  } else {
    df$value <- df$raw_value
  }

  ord <- if (isTRUE(descending)) order(-df$value, df$feature) else order(df$value, df$feature)
  df <- df[ord, , drop = FALSE]
  df$rank <- seq_len(nrow(df))
  df$rank_pct <- round(100 * df$rank / max(1L, nrow(df)), 2)

  sg <- .proteo_parse_search_groups(search_groups)
  df$search_group <- rep("Background", nrow(df))
  df$all_groups <- rep("", nrow(df))
  feat_upper <- toupper(df$feature)
  if (length(sg) > 0L) {
    for (g_nm in names(sg)) {
      q <- sg[[g_nm]]
      hit <- (df$feature %in% q) | (feat_upper %in% toupper(q))
      if (any(hit)) {
        df$search_group[hit & df$search_group == "Background"] <- g_nm
        df$all_groups[hit] <- ifelse(
          nzchar(df$all_groups[hit]),
          paste(df$all_groups[hit], g_nm, sep = ";"),
          g_nm
        )
      }
    }
  }
  rownames(df) <- NULL

  grp_names <- unique(c(names(sg), setdiff(unique(df$search_group), "Background")))
  grp_sum <- if (length(grp_names) > 0L) {
    rows <- lapply(grp_names, function(g_nm) {
      sub_g <- df[df$search_group == g_nm, , drop = FALSE]
      data.frame(
        search_group = g_nm,
        n_matched    = as.integer(nrow(sub_g)),
        median_rank  = if (nrow(sub_g) > 0L) stats::median(sub_g$rank) else NA_real_,
        median_value = if (nrow(sub_g) > 0L) stats::median(sub_g$value) else NA_real_,
        stringsAsFactors = FALSE
      )
    })
    out_g <- do.call(rbind, rows)
    rownames(out_g) <- NULL
    out_g
  } else {
    data.frame(
      search_group = character(0), n_matched = integer(0),
      median_rank = numeric(0), median_value = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  list(
    table            = df,
    group_summary    = grp_sum,
    stat             = stat,
    log_transform    = isTRUE(log_transform),
    n_features       = as.integer(nrow(df)),
    n_highlighted    = as.integer(sum(df$search_group != "Background")),
    n_all_na_dropped = n_all_na_dropped
  )
}

#' Plot Quantitative Abundance Rank curve with search-group highlights (A-PM-02)
#'
#' @param rank_res Output of [ts_proteo_rank_data()].
#' @param label_top_n Maximum highlighted (or top-ranked) features to label.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_rank <- function(rank_res, label_top_n = 10L, title = NULL) {
  if (!is.list(rank_res) || !is.data.frame(rank_res$table) || nrow(rank_res$table) == 0L ||
      !all(c("rank", "value", "search_group", "feature") %in% names(rank_res$table))) {
    stop(.proteo_qc_stop("rank_res must be a valid output of ts_proteo_rank_data()."))
  }
  df <- rank_res$table
  df_bg <- df[df$search_group == "Background", , drop = FALSE]
  df_hi <- df[df$search_group != "Background", , drop = FALSE]

  p <- ggplot2::ggplot()
  if (nrow(df_bg) > 0L) {
    p <- p + ggplot2::geom_point(
      data = df_bg,
      ggplot2::aes(x = .data$rank, y = .data$value),
      color = "#94A3B8", size = 1.4, alpha = 0.48
    )
  }
  if (nrow(df_hi) > 0L) {
    p <- p + ggplot2::geom_point(
      data = df_hi,
      ggplot2::aes(x = .data$rank, y = .data$value, color = .data$search_group),
      size = 2.7, alpha = 0.92
    )
  }

  max_lbl <- max(0L, as.integer(label_top_n)[1L])
  lbl_df <- if (nrow(df_hi) > 0L && max_lbl > 0L) {
    utils::head(df_hi, max_lbl)
  } else if (max_lbl > 0L) {
    utils::head(df, min(5L, max_lbl))
  } else {
    df[0, , drop = FALSE]
  }
  if (nrow(lbl_df) > 0L) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = lbl_df,
        ggplot2::aes(x = .data$rank, y = .data$value, label = .data$feature),
        size = 3.0, max.overlaps = 15, box.padding = 0.35, seed = 42,
        inherit.aes = FALSE
      )
    } else {
      p <- p + ggplot2::geom_text(
        data = lbl_df,
        ggplot2::aes(x = .data$rank, y = .data$value, label = .data$feature),
        size = 2.9, vjust = -0.8, check_overlap = TRUE, inherit.aes = FALSE
      )
    }
  }

  y_lbl <- if (isTRUE(rank_res$log_transform)) {
    sprintf("log10(%s intensity)", rank_res$stat)
  } else {
    sprintf("Intensity (%s)", rank_res$stat)
  }
  n_grp_hi <- length(unique(df_hi$search_group))
  sub_txt <- sprintf(
    "%d ranked features (%s) | %d highlighted (%d group%s)%s",
    rank_res$n_features, rank_res$stat, rank_res$n_highlighted, n_grp_hi,
    if (n_grp_hi == 1L) "" else "s",
    if (isTRUE(rank_res$n_all_na_dropped > 0L)) sprintf(" | %d all-NA dropped", rank_res$n_all_na_dropped) else ""
  )

  p +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "Quantitative Abundance Rank Plot",
      subtitle = sub_txt,
      x = "Abundance Rank",
      y = y_lbl,
      color = "Search Group"
    )
}

# =============================================================================
# A-PM-03 (Curtain / CurtainPTM): Sample Profile Trend Plot across Replicates
# =============================================================================

#' Build replicate-ordered sample profile trend data for selected features (A-PM-03)
#'
#' Extracts raw or feature-wise z-scored intensity profiles across samples
#' ordered by experimental group and replicate. Missing (`NA`) values are
#' preserved honestly so trend lines break rather than fabricating zeros.
#'
#' @param expr_mat Numeric matrix (features x samples).
#' @param features Optional character vector or comma/semicolon-separated string
#'   of feature IDs. When `NULL` or empty, selects up to 4 highest-variance rows.
#' @param groups Optional vector of group labels matching `ncol(expr_mat)`.
#' @param z_score Logical; if `TRUE`, standardizes each feature across finite values.
#' @param max_features Upper cap on plotted features (default `12L`).
#' @return Named list with `long_df`, `group_summary`, `group_bands`,
#'   `sample_order`, `features_used`, `missing_features`, `zero_var_features`,
#'   and `z_score`.
ts_proteo_sample_profile_data <- function(expr_mat,
                                          features = NULL,
                                          groups = NULL,
                                          z_score = FALSE,
                                          max_features = 12L) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 1L || ncol(expr_mat) < 1L) {
    stop(.proteo_qc_stop("expr_mat must be a non-empty numeric matrix."))
  }
  fids <- rownames(expr_mat) %||% paste0("F", seq_len(nrow(expr_mat)))
  sids <- colnames(expr_mat) %||% paste0("S", seq_len(ncol(expr_mat)))
  m <- expr_mat
  rownames(m) <- fids
  colnames(m) <- sids
  m[!is.finite(m)] <- NA_real_

  if (is.null(groups)) {
    grp_chr <- rep("All", ncol(m))
  } else {
    if (length(groups) != ncol(m)) {
      stop(.proteo_qc_stop("'groups' must have length equal to ncol(expr_mat)."))
    }
    grp_chr <- trimws(as.character(groups))
    grp_chr[is.na(grp_chr) | !nzchar(grp_chr)] <- "Unassigned"
  }

  cap_f <- max(1L, as.integer(max_features)[1L])
  req_feats <- character(0)
  if (!is.null(features) && length(features) > 0L) {
    if (is.character(features) && length(features) == 1L) {
      req_feats <- unique(trimws(unlist(strsplit(features, "[,;\\n]+"))))
    } else {
      req_feats <- unique(trimws(as.character(features)))
    }
    req_feats <- req_feats[!is.na(req_feats) & nzchar(req_feats)]
  }

  missing_feats <- character(0)
  if (length(req_feats) > 0L) {
    upper_map <- stats::setNames(fids, toupper(fids))
    matched <- character(0)
    for (rf in req_feats) {
      if (rf %in% fids) {
        matched <- c(matched, rf)
      } else if (toupper(rf) %in% names(upper_map)) {
        matched <- c(matched, unname(upper_map[[toupper(rf)]]))
      } else {
        missing_feats <- c(missing_feats, rf)
      }
    }
    matched <- utils::head(unique(matched), cap_f)
    if (length(matched) == 0L) {
      stop(.proteo_qc_stop("None of the requested 'features' were found in rownames(expr_mat)."))
    }
    sel_feats <- matched
  } else {
    row_vars <- apply(m, 1L, function(r) {
      v <- r[is.finite(r)]
      if (length(v) >= 2L) stats::var(v) else if (length(v) == 1L) 0 else -1
    })
    valid_rows <- which(row_vars >= 0)
    if (length(valid_rows) == 0L) {
      stop(.proteo_qc_stop("expr_mat contains no finite values to plot sample profiles."))
    }
    ord_v <- valid_rows[order(-row_vars[valid_rows], valid_rows)]
    sel_feats <- fids[utils::head(ord_v, min(4L, cap_f))]
  }

  # Order samples by group while preserving replicate order within each group
  grp_lvls <- unique(grp_chr)
  ord_s <- unlist(lapply(grp_lvls, function(g) which(grp_chr == g)), use.names = FALSE)
  s_ord <- sids[ord_s]
  g_ord <- grp_chr[ord_s]
  sub_m <- m[sel_feats, ord_s, drop = FALSE]

  zero_var_feats <- character(0)
  plot_m <- sub_m
  if (isTRUE(z_score)) {
    for (i in seq_len(nrow(plot_m))) {
      v <- plot_m[i, ]
      fin <- is.finite(v)
      if (sum(fin) >= 2L) {
        sdv <- stats::sd(v[fin])
        if (is.finite(sdv) && sdv > 0) {
          plot_m[i, fin] <- (v[fin] - mean(v[fin])) / sdv
        } else {
          plot_m[i, fin] <- 0
          zero_var_feats <- c(zero_var_feats, rownames(plot_m)[i])
        }
      } else if (sum(fin) == 1L) {
        plot_m[i, fin] <- 0
        zero_var_feats <- c(zero_var_feats, rownames(plot_m)[i])
      }
    }
  }

  long_rows <- lapply(seq_len(nrow(plot_m)), function(i) {
    fn <- rownames(plot_m)[i]
    vals <- as.numeric(plot_m[i, ])
    data.frame(
      feature    = rep(fn, length(s_ord)),
      sample     = factor(s_ord, levels = s_ord),
      x_pos      = seq_along(s_ord),
      group      = factor(g_ord, levels = grp_lvls),
      value      = vals,
      is_missing = !is.finite(vals),
      stringsAsFactors = FALSE
    )
  })
  long_df <- do.call(rbind, long_rows)
  rownames(long_df) <- NULL

  sum_rows <- lapply(sel_feats, function(fn) {
    sub_f <- long_df[long_df$feature == fn, , drop = FALSE]
    do.call(rbind, lapply(grp_lvls, function(g) {
      vg <- sub_f$value[as.character(sub_f$group) == g]
      obs <- vg[is.finite(vg)]
      data.frame(
        feature   = fn,
        group     = g,
        n_obs     = as.integer(length(obs)),
        n_missing = as.integer(sum(!is.finite(vg))),
        mean      = if (length(obs) >= 1L) mean(obs) else NA_real_,
        sd        = if (length(obs) >= 2L) stats::sd(obs) else NA_real_,
        stringsAsFactors = FALSE
      )
    }))
  })
  group_summary <- do.call(rbind, sum_rows)
  rownames(group_summary) <- NULL

  band_rows <- lapply(seq_along(grp_lvls), function(gi) {
    idx <- which(g_ord == grp_lvls[gi])
    data.frame(
      group     = grp_lvls[gi],
      xmin      = min(idx) - 0.45,
      xmax      = max(idx) + 0.45,
      xmid      = mean(range(idx)),
      band_fill = if (gi %% 2L == 1L) "#F1F5F9" else "#FFFFFF",
      stringsAsFactors = FALSE
    )
  })
  group_bands <- do.call(rbind, band_rows)
  rownames(group_bands) <- NULL

  list(
    long_df           = long_df,
    group_summary     = group_summary,
    group_bands       = group_bands,
    sample_order      = s_ord,
    features_used     = sel_feats,
    missing_features  = missing_feats,
    zero_var_features = zero_var_feats,
    z_score           = isTRUE(z_score)
  )
}

#' Plot replicate-ordered sample profile trends across groups (A-PM-03)
#'
#' @param profile_res Output of [ts_proteo_sample_profile_data()].
#' @param show_group_shading Logical; shade alternating group bands (default `TRUE`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_sample_profile <- function(profile_res,
                                          show_group_shading = TRUE,
                                          title = NULL) {
  if (!is.list(profile_res) || !is.data.frame(profile_res$long_df) ||
      nrow(profile_res$long_df) == 0L) {
    stop(.proteo_qc_stop("profile_res must be a valid output of ts_proteo_sample_profile_data()."))
  }
  df <- profile_res$long_df
  bands <- profile_res$group_bands
  n_miss <- sum(df$is_missing)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x_pos, y = .data$value, color = .data$feature, group = .data$feature))
  if (isTRUE(show_group_shading) && is.data.frame(bands) && nrow(bands) >= 2L) {
    odd_b <- bands[bands$band_fill != "#FFFFFF", , drop = FALSE]
    if (nrow(odd_b) > 0L) {
      p <- p + ggplot2::geom_rect(
        data = odd_b,
        ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = -Inf, ymax = Inf),
        fill = "#E2E8F0", alpha = 0.35, inherit.aes = FALSE
      )
    }
    sep_x <- bands$xmax[-nrow(bands)] + 0.05
    if (length(sep_x) > 0L) {
      p <- p + ggplot2::geom_vline(xintercept = sep_x, linetype = "dotted", color = "#94A3B8", linewidth = 0.5)
    }
  }

  p <- p +
    ggplot2::geom_line(linewidth = 0.85, alpha = 0.88, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.4, alpha = 0.92, na.rm = TRUE) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(profile_res$sample_order),
      labels = profile_res$sample_order
    ) +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = if (length(profile_res$sample_order) > 6L) 35 else 0,
                                          hjust = if (length(profile_res$sample_order) > 6L) 1 else 0.5)
    )

  sub_parts <- c(
    sprintf("%d feature%s x %d sample%s",
            length(profile_res$features_used), if (length(profile_res$features_used) == 1L) "" else "s",
            length(profile_res$sample_order), if (length(profile_res$sample_order) == 1L) "" else "s"),
    if (isTRUE(profile_res$z_score)) "Z-scored" else "Raw/normalized"
  )
  if (n_miss > 0L) sub_parts <- c(sub_parts, sprintf("%d NA omitted", n_miss))
  if (length(profile_res$zero_var_features) > 0L) {
    sub_parts <- c(sub_parts, sprintf("%d zero-var set to 0", length(profile_res$zero_var_features)))
  }

  p + ggplot2::labs(
    title    = title %||% "Sample Profile Trend Across Replicates",
    subtitle = paste(sub_parts, collapse = " | "),
    x        = "Samples (grouped by condition)",
    y        = if (isTRUE(profile_res$z_score)) "Intensity (Z-score)" else "Intensity",
    color    = "Feature"
  )
}

# =============================================================================
# A-PM-10 (FragPipe-Analyst): Feature Count Coverage Bars + TMT Plex PCA
# =============================================================================

#' Compute per-sample quantified feature coverage statistics (A-PM-10)
#'
#' @param expr_mat Numeric matrix (features x samples).
#' @param groups Optional character/factor vector of group labels matching `ncol(expr_mat)`.
#' @param min_intensity Optional finite lower cutoff for counting a feature as quantified.
#' @return Named list with `per_sample` data.frame and `summary` list.
ts_proteo_feature_coverage <- function(expr_mat, groups = NULL, min_intensity = NULL) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 1L || ncol(expr_mat) < 1L) {
    stop(.proteo_qc_stop("expr_mat must be a non-empty numeric matrix."))
  }
  sids <- colnames(expr_mat) %||% paste0("S", seq_len(ncol(expr_mat)))
  if (is.null(groups)) {
    grp_chr <- rep("Sample", ncol(expr_mat))
  } else {
    if (length(groups) != ncol(expr_mat)) {
      stop(.proteo_qc_stop("'groups' must have length equal to ncol(expr_mat)."))
    }
    grp_chr <- trimws(as.character(groups))
    grp_chr[is.na(grp_chr) | !nzchar(grp_chr)] <- "Unassigned"
  }

  quant_mask <- is.finite(expr_mat)
  if (!is.null(min_intensity)) {
    mi <- suppressWarnings(as.numeric(min_intensity)[1L])
    if (!is.finite(mi)) stop(.proteo_qc_stop("'min_intensity' must be a finite number when supplied."))
    quant_mask <- quant_mask & (expr_mat >= mi)
  }

  n_tot <- as.integer(nrow(expr_mat))
  n_q <- as.integer(colSums(quant_mask))
  n_m <- as.integer(n_tot - n_q)
  pct <- round(100 * n_q / max(1L, n_tot), 2)

  per_sample <- data.frame(
    sample_id    = sids,
    group        = grp_chr,
    n_quantified = n_q,
    n_missing    = n_m,
    n_total      = rep(n_tot, ncol(expr_mat)),
    pct_coverage = pct,
    stringsAsFactors = FALSE
  )
  rownames(per_sample) <- NULL

  list(
    per_sample = per_sample,
    summary = list(
      n_samples           = as.integer(ncol(expr_mat)),
      n_total_features    = n_tot,
      median_quantified   = stats::median(n_q),
      min_quantified      = min(n_q),
      max_quantified      = max(n_q),
      n_complete_features = as.integer(sum(rowSums(quant_mask) == ncol(expr_mat))),
      n_all_na_samples    = as.integer(sum(n_q == 0L))
    )
  )
}

#' Plot per-sample quantified feature count coverage bars (A-PM-10)
#'
#' @param cov_res Output of [ts_proteo_feature_coverage()].
#' @param show_missing_stack Logical; if `TRUE`, stacks Missing above Quantified.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_feature_coverage <- function(cov_res,
                                            show_missing_stack = FALSE,
                                            title = NULL) {
  if (!is.list(cov_res) || !is.data.frame(cov_res$per_sample) || nrow(cov_res$per_sample) == 0L) {
    stop(.proteo_qc_stop("cov_res must be a valid output of ts_proteo_feature_coverage()."))
  }
  df <- cov_res$per_sample
  df$sample_id <- factor(df$sample_id, levels = df$sample_id)
  sm <- cov_res$summary
  med_q <- sm$median_quantified
  rot_x <- nrow(df) > 6L

  if (isTRUE(show_missing_stack)) {
    stk <- rbind(
      data.frame(sample_id = df$sample_id, status = "Quantified", count = df$n_quantified, stringsAsFactors = FALSE),
      data.frame(sample_id = df$sample_id, status = "Missing", count = df$n_missing, stringsAsFactors = FALSE)
    )
    stk$status <- factor(stk$status, levels = c("Missing", "Quantified"))
    p <- ggplot2::ggplot(stk, ggplot2::aes(x = .data$sample_id, y = .data$count, fill = .data$status)) +
      ggplot2::geom_col(width = 0.72) +
      ggplot2::scale_fill_manual(values = c("Quantified" = "#0D6EFD", "Missing" = "#CBD5E1")) +
      ggplot2::geom_hline(yintercept = med_q, linetype = "dashed", color = "#1E293B", linewidth = 0.7)
  } else {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$sample_id, y = .data$n_quantified, fill = .data$group)) +
      ggplot2::geom_col(width = 0.72, alpha = 0.88) +
      ggplot2::geom_hline(yintercept = med_q, linetype = "dashed", color = "#B2182B", linewidth = 0.75) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n_quantified), vjust = -0.35, size = 3.0)
  }

  p +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = if (rot_x) 35 else 0, hjust = if (rot_x) 1 else 0.5)
    ) +
    ggplot2::labs(
      title = title %||% "Quantified Feature Coverage per Sample",
      subtitle = sprintf("Median: %.0f / %d (%.1f%%) | Complete across all samples: %d",
                         med_q, sm$n_total_features,
                         100 * med_q / max(1L, sm$n_total_features),
                         sm$n_complete_features),
      x = "Sample",
      y = "Feature Count",
      fill = if (isTRUE(show_missing_stack)) "Status" else "Group"
    )
}

#' Compute TMT plex / batch-aware PCA on proteomics intensities (A-PM-10)
#'
#' Drops all-NA rows/columns, handles missing entries via `"feature_median"`
#' (default, FragPipe-Analyst safe) or `"complete_only"`, removes zero-variance
#' features, runs `stats::prcomp()`, and annotates scores with plex/batch and
#' experimental condition metadata.
#'
#' @param expr_mat Numeric matrix (features x samples, `>= 2` features, `>= 3` samples).
#' @param sample_meta Optional sample metadata `data.frame` aligned by rownames
#'   or a `sample`/`sample_id` column.
#' @param plex_col Optional column name in `sample_meta` for TMT plex / batch color.
#' @param condition_col Optional column name in `sample_meta` for condition shape.
#' @param impute Missing value strategy: `"feature_median"` or `"complete_only"`.
#' @param scale_features Logical; scale features to unit variance (default `TRUE`).
#' @param max_pcs Maximum principal components to return (default `5L`).
#' @return Named list with `scores`, `var_explained`, `plex_col`, `condition_col`,
#'   `n_features_used`, `n_zero_var_dropped`, `n_imputed`, `pct_imputed`, `impute_mode`.
ts_proteo_plex_pca <- function(expr_mat,
                               sample_meta = NULL,
                               plex_col = NULL,
                               condition_col = NULL,
                               impute = c("feature_median", "complete_only"),
                               scale_features = TRUE,
                               max_pcs = 5L) {
  impute <- match.arg(impute)
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 2L || ncol(expr_mat) < 3L) {
    stop(.proteo_qc_stop("expr_mat must be a numeric matrix with >= 2 features and >= 3 samples for TMT plex PCA."))
  }
  sids <- colnames(expr_mat) %||% paste0("S", seq_len(ncol(expr_mat)))
  m <- expr_mat
  colnames(m) <- sids
  m[!is.finite(m)] <- NA_real_

  # Drop completely empty samples and rows
  keep_s <- colSums(is.finite(m)) > 0L
  if (sum(keep_s) < 3L) {
    stop(.proteo_qc_stop("At least 3 samples with finite intensities are required for TMT plex PCA."))
  }
  m <- m[, keep_s, drop = FALSE]
  m <- m[rowSums(is.finite(m)) > 0L, , drop = FALSE]
  if (nrow(m) < 2L) {
    stop(.proteo_qc_stop("At least 2 non-empty features are required for TMT plex PCA."))
  }

  n_imp <- 0L
  if (identical(impute, "complete_only")) {
    m <- m[rowSums(is.na(m)) == 0L, , drop = FALSE]
    if (nrow(m) < 2L) {
      stop(.proteo_qc_stop("Fewer than 2 complete (non-NA) features remain for complete_only PCA."))
    }
  } else {
    was_na <- is.na(m)
    n_imp <- as.integer(sum(was_na))
    if (n_imp > 0L) {
      glob_med <- stats::median(m[!was_na])
      if (!is.finite(glob_med)) glob_med <- 0
      for (i in seq_len(nrow(m))) {
        if (!any(was_na[i, ])) next
        obs <- m[i, !was_na[i, ]]
        m[i, was_na[i, ]] <- if (length(obs) > 0L) stats::median(obs) else glob_med
      }
    }
  }

  row_v <- apply(m, 1L, stats::var)
  keep_var <- is.finite(row_v) & row_v > 0
  n_zv <- as.integer(sum(!keep_var))
  m <- m[keep_var, , drop = FALSE]
  if (nrow(m) < 2L) {
    stop(.proteo_qc_stop("Fewer than 2 variable (non-constant) features remain for TMT plex PCA."))
  }

  pca <- stats::prcomp(t(m), center = TRUE, scale. = isTRUE(scale_features))
  var_tot <- sum(pca$sdev^2)
  var_pct <- if (is.finite(var_tot) && var_tot > 0) round(100 * (pca$sdev^2) / var_tot, 2) else rep(0, length(pca$sdev))
  n_pc <- min(max(2L, as.integer(max_pcs)[1L]), ncol(pca$x))
  var_pct <- var_pct[seq_len(n_pc)]
  names(var_pct) <- paste0("PC", seq_len(n_pc))

  # Align sample_meta if provided
  meta_aligned <- NULL
  if (is.data.frame(sample_meta) && nrow(sample_meta) > 0L) {
    sm <- sample_meta
    if (is.null(rownames(sm)) || !any(rownames(sm) %in% colnames(m))) {
      id_c <- intersect(c("sample", "Sample", "sample_id", "SampleID", "ID"), colnames(sm))[1L]
      if (!is.na(id_c)) rownames(sm) <- as.character(sm[[id_c]])
    }
    if (any(colnames(m) %in% rownames(sm))) {
      meta_aligned <- sm[match(colnames(m), rownames(sm)), , drop = FALSE]
    }
  }

  # Auto-detect plex / condition columns when not explicitly given
  if (is.null(plex_col) && !is.null(meta_aligned)) {
    cand_p <- grep("plex|tmt|batch|channel|set|run|plate|lane", colnames(meta_aligned),
                   ignore.case = TRUE, value = TRUE)
    if (length(cand_p) > 0L) plex_col <- cand_p[1L]
  }
  if (is.null(condition_col) && !is.null(meta_aligned)) {
    cand_c <- intersect(c("condition", "Condition", "group", "Group", "treatment", "Treatment"),
                        colnames(meta_aligned))
    if (length(cand_c) > 0L) condition_col <- cand_c[1L]
  }

  plex_vals <- if (!is.null(meta_aligned) && !is.null(plex_col) && plex_col %in% colnames(meta_aligned)) {
    v <- as.character(meta_aligned[[plex_col]])
    v[is.na(v) | !nzchar(trimws(v))] <- "Unassigned"
    v
  } else if (!is.null(meta_aligned) && !is.null(condition_col) && condition_col %in% colnames(meta_aligned)) {
    v <- as.character(meta_aligned[[condition_col]])
    v[is.na(v) | !nzchar(trimws(v))] <- "Unassigned"
    v
  } else {
    rep("Plex_1", ncol(m))
  }

  cond_vals <- if (!is.null(meta_aligned) && !is.null(condition_col) && condition_col %in% colnames(meta_aligned)) {
    v <- as.character(meta_aligned[[condition_col]])
    v[is.na(v) | !nzchar(trimws(v))] <- "Unassigned"
    v
  } else {
    rep("All", ncol(m))
  }

  scores <- cbind(
    data.frame(
      sample_id = colnames(m),
      plex      = plex_vals,
      condition = cond_vals,
      stringsAsFactors = FALSE
    ),
    as.data.frame(pca$x[, seq_len(n_pc), drop = FALSE], check.names = FALSE)
  )
  rownames(scores) <- NULL

  pct_imp <- round(100 * n_imp / max(1, as.numeric(nrow(m) + n_zv) * as.numeric(ncol(m))), 2)
  list(
    scores             = scores,
    var_explained      = var_pct,
    plex_col           = plex_col,
    condition_col      = condition_col,
    n_features_used    = as.integer(nrow(m)),
    n_zero_var_dropped = n_zv,
    n_imputed          = n_imp,
    pct_imputed        = pct_imp,
    impute_mode        = impute
  )
}

#' Plot TMT plex / batch-colored PCA scatter (A-PM-10)
#'
#' @param pca_res Output of [ts_proteo_plex_pca()].
#' @param pc_x Horizontal PC index (default `1L`).
#' @param pc_y Vertical PC index (default `2L`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_proteo_plex_pca <- function(pca_res, pc_x = 1L, pc_y = 2L, title = NULL) {
  if (!is.list(pca_res) || !is.data.frame(pca_res$scores) || nrow(pca_res$scores) < 3L) {
    stop(.proteo_qc_stop("pca_res must be a valid output of ts_proteo_plex_pca()."))
  }
  px <- paste0("PC", as.integer(pc_x)[1L])
  py <- paste0("PC", as.integer(pc_y)[1L])
  sc <- pca_res$scores
  if (!all(c(px, py) %in% colnames(sc))) {
    stop(.proteo_qc_stop(sprintf("Requested PCs (%s, %s) not available in pca_res$scores.", px, py)))
  }

  vx <- pca_res$var_explained[[px]] %||% 0
  vy <- pca_res$var_explained[[py]] %||% 0
  n_cond <- length(unique(sc$condition))
  use_shape <- n_cond >= 2L && n_cond <= 6L && !identical(sc$plex, sc$condition)

  p <- if (isTRUE(use_shape)) {
    ggplot2::ggplot(sc, ggplot2::aes(x = .data[[px]], y = .data[[py]], color = .data$plex, shape = .data$condition))
  } else {
    ggplot2::ggplot(sc, ggplot2::aes(x = .data[[px]], y = .data[[py]], color = .data$plex))
  }
  p <- p + ggplot2::geom_point(size = 3.2, alpha = 0.9)

  if (nrow(sc) <= 30L) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        ggplot2::aes(label = .data$sample_id),
        size = 2.9, max.overlaps = 15, show.legend = FALSE, seed = 42
      )
    } else {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = .data$sample_id),
        size = 2.8, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE
      )
    }
  }

  p +
    .proteo_qc_theme("minimal", 11) +
    ggplot2::labs(
      title = title %||% "TMT Plex / Batch PCA",
      subtitle = sprintf("%d features | %d zero-var dropped | %d imputed (%.1f%%, %s)",
                         pca_res$n_features_used, pca_res$n_zero_var_dropped,
                         pca_res$n_imputed, pca_res$pct_imputed, pca_res$impute_mode),
      x = sprintf("%s (%.1f%%)", px, vx),
      y = sprintf("%s (%.1f%%)", py, vy),
      color = pca_res$plex_col %||% "Plex / Batch",
      shape = if (isTRUE(use_shape)) (pca_res$condition_col %||% "Condition") else NULL
    )
}

# =============================================================================
# A-PM-06 (Curtain / CurtainPTM): Shareable Volcano Session JSON + Named Themes
# =============================================================================

#' Return named Curtain-style volcano themes (A-PM-06)
#'
#' Provides 5 curated, colorblind-conscious volcano themes specifying Up/Down/NS
#' colors, highlight callout color, background color, `ts_theme()` base style,
#' font size, point size, and alpha transparency.
#'
#' @return Named list of 5 theme definitions (`"curtain_default"`,
#'   `"nature_clean"`, `"dark_slate"`, `"high_contrast_cb"`, `"pastel_minimal"`).
ts_volcano_named_themes <- function() {
  list(
    curtain_default = list(
      id            = "curtain_default",
      label         = "Curtain Default",
      up_col        = "#E11D48",
      down_col      = "#2563EB",
      ns_col        = "#94A3B8",
      highlight_col = "#F59E0B",
      bg_col        = "#FFFFFF",
      plot_theme    = "minimal",
      base_size     = 11,
      point_size    = 1.6,
      alpha         = 0.72
    ),
    nature_clean = list(
      id            = "nature_clean",
      label         = "Nature Clean",
      up_col        = "#DC0000",
      down_col      = "#3C5488",
      ns_col        = "#CBD5E1",
      highlight_col = "#00A087",
      bg_col        = "#FFFFFF",
      plot_theme    = "classic",
      base_size     = 11,
      point_size    = 1.5,
      alpha         = 0.78
    ),
    dark_slate = list(
      id            = "dark_slate",
      label         = "Dark Slate",
      up_col        = "#FB7185",
      down_col      = "#38BDF8",
      ns_col        = "#64748B",
      highlight_col = "#FBBF24",
      bg_col        = "#0F172A",
      plot_theme    = "minimal",
      base_size     = 11,
      point_size    = 1.7,
      alpha         = 0.80
    ),
    high_contrast_cb = list(
      id            = "high_contrast_cb",
      label         = "High Contrast Colorblind",
      up_col        = "#D55E00",
      down_col      = "#0072B2",
      ns_col        = "#9CA3AF",
      highlight_col = "#CC79A7",
      bg_col        = "#FFFFFF",
      plot_theme    = "bw",
      base_size     = 12,
      point_size    = 1.8,
      alpha         = 0.82
    ),
    pastel_minimal = list(
      id            = "pastel_minimal",
      label         = "Pastel Minimal",
      up_col        = "#F43F5E",
      down_col      = "#6366F1",
      ns_col        = "#D1D5DB",
      highlight_col = "#10B981",
      bg_col        = "#FAFAFA",
      plot_theme    = "light",
      base_size     = 11,
      point_size    = 1.5,
      alpha         = 0.70
    )
  )
}

#' Retrieve a named Curtain-style volcano theme with safe fallback (A-PM-06)
#'
#' Accepts either a theme identifier string or a partial/custom theme list
#' (merging valid hex colors and bounded typography/point overrides onto the
#' matching named base theme).
#'
#' @param theme_id Theme identifier (one of `names(ts_volcano_named_themes())`)
#'   or a named theme list. Unknown, `NULL`, or `NA` values degrade gracefully
#'   to `"curtain_default"`.
#' @return A single named list containing the complete volcano theme specification.
ts_volcano_theme_get <- function(theme_id = "curtain_default") {
  themes <- ts_volcano_named_themes()
  raw_list <- if (is.list(theme_id)) theme_id else NULL
  id_cand <- if (!is.null(raw_list)) raw_list$id else theme_id
  key <- if (!is.null(id_cand) && is.character(id_cand) &&
             length(id_cand) >= 1L && !is.na(id_cand[1L])) {
    tolower(trimws(as.character(id_cand)[1L]))
  } else {
    "curtain_default"
  }
  if (!(key %in% names(themes))) {
    key <- "curtain_default"
  }
  th <- themes[[key]]
  if (!is.null(raw_list)) {
    for (ck in c("up_col", "down_col", "ns_col", "highlight_col", "bg_col")) {
      cv <- raw_list[[ck]]
      if (is.character(cv) && length(cv) == 1L && !is.na(cv) && grepl("^#[0-9A-Fa-f]{6}$", trimws(cv))) {
        th[[ck]] <- toupper(trimws(cv))
      }
    }
    if (is.character(raw_list$plot_theme) && length(raw_list$plot_theme) == 1L &&
        raw_list$plot_theme %in% c("minimal", "classic", "bw", "light", "void")) {
      th$plot_theme <- raw_list$plot_theme
    }
    bs <- suppressWarnings(as.numeric(raw_list$base_size)[1L])
    if (length(bs) == 1L && is.finite(bs)) th$base_size <- max(6, min(30, bs))
    ps <- suppressWarnings(as.numeric(raw_list$point_size)[1L])
    if (length(ps) == 1L && is.finite(ps)) th$point_size <- max(0.3, min(10, ps))
    al <- suppressWarnings(as.numeric(raw_list$alpha)[1L])
    if (length(al) == 1L && is.finite(al)) th$alpha <- max(0.05, min(1.0, al))
  }
  th
}

.volcano_confine_file <- function(file, allowed_roots = NULL) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(trimws(file))) {
    stop(errorCondition(paste0("Le chemin du fichier de session Volcano JSON doit être une chaîne non vide."),
                        class = "volcano_session_error"))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", file)) {
    stop(errorCondition(paste0("Le chemin du fichier de session Volcano JSON ne doit pas contenir de segments '..'."),
                        class = "volcano_session_error"))
  }
  p_abs <- sub("/+$", "", normalizePath(file, winslash = "/", mustWork = FALSE))
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || length(allowed_roots) == 0L ||
        anyNA(allowed_roots) || any(!nzchar(trimws(allowed_roots)))) {
      stop(errorCondition(paste0("allowed_roots doit être un vecteur non vide de répertoires autorisés."),
                          class = "volcano_session_error"))
    }
    roots_norm <- vapply(allowed_roots, function(r) {
      sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE))
    }, character(1))
    is_win <- identical(.Platform$OS.type, "windows")
    cmp_p <- if (is_win) tolower(p_abs) else p_abs
    cmp_r <- if (is_win) tolower(roots_norm) else roots_norm
    in_root <- any(vapply(cmp_r, function(r) {
      nzchar(r) && (identical(cmp_p, r) || startsWith(cmp_p, paste0(r, "/")))
    }, logical(1)))
    if (!isTRUE(in_root)) {
      stop(errorCondition(paste0("Le chemin du fichier JSON Volcano sort des répertoires autorisés (allowed_roots)."),
                          class = "volcano_session_error"))
    }
  }
  p_abs
}

#' Serialize a shareable Curtain-style Volcano session to a versioned list (A-PM-06)
#'
#' Captures contrast selection, clamped significance thresholds (`lfc` in `[0, 20]`,
#' `padj` in `[1e-12, 1]`), named theme settings, highlighted genes, search
#' groups, selected drill-down gene, and summary counts under schema
#' `"biomentat-curtain-volcano/v1"`.
#'
#' @param contrast_name Character scalar naming the active DE contrast.
#' @param lfc_thresh Numeric `|log2FC|` threshold (clamped to `[0, 20]`).
#' @param padj_thresh Numeric adjusted p-value threshold (clamped to `[1e-12, 1]`).
#' @param theme_id Character theme identifier (or theme list from [ts_volcano_theme_get()]).
#' @param highlight_genes Character vector (or delimited string) of highlighted gene IDs.
#' @param search_groups Optional named list or delimited string of Curtain search groups.
#' @param selected_gene Optional scalar gene symbol for drill-down focus.
#' @param plot_title Optional custom volcano plot title.
#' @param interactive Logical; whether interactive Plotly/WebGL mode was active.
#' @param de_df Optional DE results `data.frame` to compute `summary_counts`.
#' @return Versioned list (`schema = "biomentat-curtain-volcano/v1"`).
ts_volcano_session_serialize <- function(contrast_name = "",
                                         lfc_thresh = 1,
                                         padj_thresh = 0.05,
                                         theme_id = "curtain_default",
                                         highlight_genes = character(0),
                                         search_groups = list(),
                                         selected_gene = "",
                                         plot_title = "",
                                         interactive = FALSE,
                                         de_df = NULL) {
  c_name <- if (!is.null(contrast_name) && length(contrast_name) >= 1L && !is.na(contrast_name[1L])) {
    trimws(as.character(contrast_name)[1L])
  } else ""

  lfc_num <- suppressWarnings(as.numeric(lfc_thresh)[1L])
  lfc_val <- if (length(lfc_num) == 1L && is.finite(lfc_num)) max(0, min(20, lfc_num)) else 1.0

  padj_num <- suppressWarnings(as.numeric(padj_thresh)[1L])
  padj_val <- if (length(padj_num) == 1L && is.finite(padj_num)) max(1e-12, min(1.0, padj_num)) else 0.05

  th_obj <- ts_volcano_theme_get(theme_id)

  hi_genes <- character(0)
  if (!is.null(highlight_genes) && length(highlight_genes) > 0L) {
    if (is.character(highlight_genes) && length(highlight_genes) == 1L &&
        grepl("[,;\\n\\r]", highlight_genes[1L])) {
      hi_genes <- unlist(strsplit(highlight_genes[1L], "[,;\\n\\r]+"))
    } else {
      hi_genes <- as.character(unlist(highlight_genes))
    }
    hi_genes <- unique(trimws(hi_genes))
    hi_genes <- utils::head(hi_genes[!is.na(hi_genes) & nzchar(hi_genes)], 2000L)
  }

  sg_list <- .proteo_parse_search_groups(search_groups)

  sel_g <- if (!is.null(selected_gene) && length(selected_gene) >= 1L && !is.na(selected_gene[1L])) {
    trimws(as.character(selected_gene)[1L])
  } else ""

  p_title <- if (!is.null(plot_title) && length(plot_title) >= 1L && !is.na(plot_title[1L])) {
    trimws(as.character(plot_title)[1L])
  } else ""

  sum_counts <- list(
    n_total       = 0L,
    n_up          = 0L,
    n_down        = 0L,
    n_ns          = 0L,
    n_highlighted = as.integer(length(hi_genes))
  )
  if (is.data.frame(de_df) && nrow(de_df) > 0L) {
    l_col <- intersect(c("log2FoldChange", "log2FC", "logFC", "avg_log2FC"), colnames(de_df))[1L]
    p_col <- intersect(c("padj", "adj.P.Val", "FDR", "p_val_adj", "pvalue"), colnames(de_df))[1L]
    g_col <- intersect(c("gene", "Gene", "gene_symbol", "SYMBOL", "feature", "protein"), colnames(de_df))[1L]
    if (!is.na(l_col) && !is.na(p_col)) {
      lv <- suppressWarnings(as.numeric(de_df[[l_col]]))
      pv <- suppressWarnings(as.numeric(de_df[[p_col]]))
      ok <- is.finite(lv) & is.finite(pv)
      n_tot <- as.integer(sum(ok))
      n_up <- as.integer(sum(ok & pv <= padj_val & lv >= lfc_val))
      n_dn <- as.integer(sum(ok & pv <= padj_val & lv <= -lfc_val))
      n_ns <- as.integer(max(0L, n_tot - n_up - n_dn))
      n_hi <- if (!is.na(g_col)) {
        g_vals <- trimws(as.character(de_df[[g_col]]))
        as.integer(length(intersect(hi_genes, g_vals[!is.na(g_vals) & nzchar(g_vals)])))
      } else {
        as.integer(length(hi_genes))
      }
      sum_counts <- list(
        n_total       = n_tot,
        n_up          = n_up,
        n_down        = n_dn,
        n_ns          = n_ns,
        n_highlighted = n_hi
      )
    }
  }

  list(
    schema        = "biomentat-curtain-volcano/v1",
    saved_utc     = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    contrast_name = c_name,
    thresholds    = list(lfc = lfc_val, padj = padj_val),
    theme         = th_obj,
    highlights    = list(
      genes         = hi_genes,
      search_groups = sg_list,
      selected_gene = sel_g
    ),
    plot_title     = p_title,
    interactive    = isTRUE(interactive),
    summary_counts = sum_counts
  )
}

#' Save a Curtain Volcano session object to a confined JSON file (A-PM-06)
#'
#' Rejects `..` path traversal segments and paths escaping `allowed_roots`,
#' validates schema `"biomentat-curtain-volcano/v1"`, and returns file metadata.
#'
#' @param session_obj List returned by [ts_volcano_session_serialize()].
#' @param file Destination `.json` file path.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Invisible list with `path`, `bytes`, and `sha256`.
ts_volcano_session_save_json <- function(session_obj, file, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(errorCondition(paste0("Le package 'jsonlite' est requis pour enregistrer une session Volcano JSON."),
                        class = "volcano_session_error"))
  }
  if (!is.list(session_obj) || !identical(session_obj$schema, "biomentat-curtain-volcano/v1") ||
      !is.list(session_obj$thresholds) || !is.list(session_obj$theme) ||
      !is.list(session_obj$highlights)) {
    stop(errorCondition(paste0("L'objet session_obj doit être une session valide au schéma 'biomentat-curtain-volcano/v1'."),
                        class = "volcano_session_error"))
  }
  p_abs <- .volcano_confine_file(file, allowed_roots = allowed_roots)

  parent_dir <- dirname(p_abs)
  if (!dir.exists(parent_dir)) {
    ok_dir <- dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(ok_dir) && !dir.exists(parent_dir)) {
      stop(errorCondition(paste0("Impossible de créer le répertoire parent pour la session Volcano : ", parent_dir),
                          class = "volcano_session_error"))
    }
  }
  jsonlite::write_json(session_obj, path = p_abs, auto_unbox = TRUE, pretty = TRUE, null = "null")
  sha <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = p_abs, algo = "sha256", serialize = FALSE))
  } else {
    NA_character_
  }
  invisible(list(
    path   = p_abs,
    bytes  = as.integer(file.info(p_abs)$size),
    sha256 = sha
  ))
}

#' Load, confine, validate, and clamp a Curtain Volcano JSON session (A-PM-06)
#'
#' Enforces `..` traversal rejection, `allowed_roots` confinement, file size
#' limits (`1..max_bytes`), schema `"biomentat-curtain-volcano/v1"`, and numeric
#' clamping (`lfc` in `[0, 20]`, `padj` in `[1e-12, 1]`).
#'
#' @param file Path to a `.json` session file.
#' @param max_bytes Maximum permitted file size in bytes (default `1048576L`).
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return Validated and normalized `"biomentat-curtain-volcano/v1"` list.
ts_volcano_session_load_json <- function(file, max_bytes = 1048576L, allowed_roots = NULL) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(errorCondition(paste0("Le package 'jsonlite' est requis pour charger une session Volcano JSON."),
                        class = "volcano_session_error"))
  }
  max_b <- suppressWarnings(as.numeric(max_bytes)[1L])
  if (!is.finite(max_b) || max_b <= 0) {
    stop(errorCondition(paste0("max_bytes doit être un entier positif."),
                        class = "volcano_session_error"))
  }
  p_abs <- .volcano_confine_file(file, allowed_roots = allowed_roots)
  if (!file.exists(p_abs) || dir.exists(p_abs)) {
    stop(errorCondition(paste0("Fichier de session Volcano JSON introuvable : ", p_abs),
                        class = "volcano_session_error"))
  }
  fsize <- as.numeric(file.info(p_abs)$size)
  if (!is.finite(fsize) || fsize <= 0 || fsize > max_b) {
    stop(errorCondition(paste0("La taille du fichier JSON Volcano (", as.character(fsize),
                               " octets) dépasse les bornes autorisées (1..", as.integer(max_b), ")."),
                        class = "volcano_session_error"))
  }

  raw <- tryCatch(jsonlite::fromJSON(p_abs, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.list(raw) || !identical(raw$schema, "biomentat-curtain-volcano/v1") || !is.list(raw$thresholds)) {
    stop(errorCondition(paste0("Schéma JSON Volcano invalide ou non supporté (attendu : 'biomentat-curtain-volcano/v1')."),
                        class = "volcano_session_error"))
  }

  lfc_raw <- suppressWarnings(as.numeric(raw$thresholds$lfc)[1L])
  lfc_clamped <- if (length(lfc_raw) == 1L && is.finite(lfc_raw)) max(0, min(20, lfc_raw)) else 1.0

  padj_raw <- suppressWarnings(as.numeric(raw$thresholds$padj)[1L])
  padj_clamped <- if (length(padj_raw) == 1L && is.finite(padj_raw)) max(1e-12, min(1.0, padj_raw)) else 0.05

  th_norm <- ts_volcano_theme_get(if (is.list(raw$theme)) raw$theme else "curtain_default")

  raw_hi <- if (is.list(raw$highlights)) raw$highlights else list()
  hi_genes <- if (!is.null(raw_hi$genes) && length(raw_hi$genes) > 0L) {
    v <- unique(trimws(as.character(unlist(raw_hi$genes))))
    utils::head(v[!is.na(v) & nzchar(v)], 2000L)
  } else {
    character(0)
  }

  sg_norm <- list()
  if (is.list(raw_hi$search_groups) && length(raw_hi$search_groups) > 0L) {
    sg_names <- names(raw_hi$search_groups)
    for (idx in seq_along(raw_hi$search_groups)) {
      g_nm <- if (!is.null(sg_names) && nzchar(trimws(sg_names[idx]))) trimws(sg_names[idx]) else paste0("Group_", idx)
      vals <- unique(trimws(as.character(unlist(raw_hi$search_groups[[idx]]))))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (length(vals) > 0L) sg_norm[[g_nm]] <- vals
    }
  }

  sel_g <- if (!is.null(raw_hi$selected_gene) && length(raw_hi$selected_gene) >= 1L &&
               !is.na(raw_hi$selected_gene[1L])) {
    trimws(as.character(raw_hi$selected_gene)[1L])
  } else ""

  c_name <- if (!is.null(raw$contrast_name) && length(raw$contrast_name) >= 1L &&
                !is.na(raw$contrast_name[1L])) {
    trimws(as.character(raw$contrast_name)[1L])
  } else ""

  p_title <- if (!is.null(raw$plot_title) && length(raw$plot_title) >= 1L &&
                 !is.na(raw$plot_title[1L])) {
    trimws(as.character(raw$plot_title)[1L])
  } else ""

  saved_u <- if (!is.null(raw$saved_utc) && length(raw$saved_utc) >= 1L &&
                 !is.na(raw$saved_utc[1L])) {
    trimws(as.character(raw$saved_utc)[1L])
  } else ""

  raw_sc <- if (is.list(raw$summary_counts)) raw$summary_counts else list()
  sum_counts <- list(
    n_total       = as.integer(suppressWarnings(as.numeric(raw_sc$n_total)[1L]) %||% 0L),
    n_up          = as.integer(suppressWarnings(as.numeric(raw_sc$n_up)[1L]) %||% 0L),
    n_down        = as.integer(suppressWarnings(as.numeric(raw_sc$n_down)[1L]) %||% 0L),
    n_ns          = as.integer(suppressWarnings(as.numeric(raw_sc$n_ns)[1L]) %||% 0L),
    n_highlighted = as.integer(suppressWarnings(as.numeric(raw_sc$n_highlighted)[1L]) %||% length(hi_genes))
  )

  list(
    schema        = "biomentat-curtain-volcano/v1",
    saved_utc     = saved_u,
    contrast_name = c_name,
    thresholds    = list(lfc = lfc_clamped, padj = padj_clamped),
    theme         = th_norm,
    highlights    = list(
      genes         = hi_genes,
      search_groups = sg_norm,
      selected_gene = sel_g
    ),
    plot_title     = p_title,
    interactive    = isTRUE(raw$interactive),
    summary_counts = sum_counts
  )
}

#' Compute an honest apply/skip plan for a Curtain Volcano session (A-PM-06)
#'
#' Evaluates a validated `"biomentat-curtain-volcano/v1"` session against the
#' currently loaded genes and contrasts, reporting exactly which fields can be
#' applied and which genes/contrasts were skipped because they are absent.
#'
#' @param session_obj List from [ts_volcano_session_serialize()] or [ts_volcano_session_load_json()].
#' @param available_genes Character vector of gene IDs present in the active dataset.
#' @param available_contrasts Character vector of contrast names present in the active dataset.
#' @return Named list with `applied`, `skipped`, `values`,
#'   `highlight_genes_matched`, and `highlight_genes_missing`.
ts_volcano_session_apply <- function(session_obj,
                                     available_genes = character(0),
                                     available_contrasts = character(0)) {
  if (!is.list(session_obj) || !identical(session_obj$schema, "biomentat-curtain-volcano/v1") ||
      !is.list(session_obj$thresholds)) {
    stop(errorCondition(paste0("L'objet session_obj doit être une session valide au schéma 'biomentat-curtain-volcano/v1'."),
                        class = "volcano_session_error"))
  }

  avail_g <- if (!is.null(available_genes) && length(available_genes) > 0L) {
    v <- unique(trimws(as.character(available_genes)))
    v[!is.na(v) & nzchar(v)]
  } else character(0)

  avail_c <- if (!is.null(available_contrasts) && length(available_contrasts) > 0L) {
    v <- unique(trimws(as.character(available_contrasts)))
    v[!is.na(v) & nzchar(v)]
  } else character(0)

  lfc_raw <- suppressWarnings(as.numeric(session_obj$thresholds$lfc)[1L])
  lfc_val <- if (length(lfc_raw) == 1L && is.finite(lfc_raw)) max(0, min(20, lfc_raw)) else 1.0

  padj_raw <- suppressWarnings(as.numeric(session_obj$thresholds$padj)[1L])
  padj_val <- if (length(padj_raw) == 1L && is.finite(padj_raw)) max(1e-12, min(1.0, padj_raw)) else 0.05

  th_norm <- ts_volcano_theme_get(if (is.list(session_obj$theme)) session_obj$theme else "curtain_default")

  applied <- c("lfc_thresh", "padj_thresh", "theme_id", "theme", "interactive")
  skipped <- character(0)
  vals <- list(
    lfc_thresh  = lfc_val,
    padj_thresh = padj_val,
    theme_id    = th_norm$id,
    theme       = th_norm,
    interactive = isTRUE(session_obj$interactive)
  )

  p_title <- if (!is.null(session_obj$plot_title) && length(session_obj$plot_title) >= 1L &&
                 !is.na(session_obj$plot_title[1L])) {
    trimws(as.character(session_obj$plot_title)[1L])
  } else ""
  if (nzchar(p_title)) {
    vals$plot_title <- p_title
    applied <- c(applied, "plot_title")
  }

  c_name <- if (!is.null(session_obj$contrast_name) && length(session_obj$contrast_name) >= 1L &&
                !is.na(session_obj$contrast_name[1L])) {
    trimws(as.character(session_obj$contrast_name)[1L])
  } else ""
  if (nzchar(c_name)) {
    if (c_name %in% avail_c) {
      vals$contrast_name <- c_name
      applied <- c(applied, "contrast_name")
    } else {
      skipped <- c(skipped, paste0("contrast_name (", c_name, " absent)"))
    }
  }

  hi <- if (is.list(session_obj$highlights)) session_obj$highlights else list()
  req_genes <- if (!is.null(hi$genes) && length(hi$genes) > 0L) {
    v <- unique(trimws(as.character(unlist(hi$genes))))
    v[!is.na(v) & nzchar(v)]
  } else character(0)

  matched <- intersect(req_genes, avail_g)
  missing <- setdiff(req_genes, avail_g)
  if (length(req_genes) > 0L) {
    if (length(matched) > 0L) {
      vals$highlight_genes <- matched
      applied <- c(applied, "highlight_genes")
    }
    if (length(missing) > 0L) {
      skipped <- c(skipped, paste0("highlight_genes (", length(missing), " absent(s) : ",
                                   paste(utils::head(missing, 5L), collapse = ", "), ")"))
    }
  } else {
    vals$highlight_genes <- character(0)
  }

  sel_g <- if (!is.null(hi$selected_gene) && length(hi$selected_gene) >= 1L &&
               !is.na(hi$selected_gene[1L])) {
    trimws(as.character(hi$selected_gene)[1L])
  } else ""
  if (nzchar(sel_g)) {
    if (sel_g %in% avail_g) {
      vals$selected_gene <- sel_g
      applied <- c(applied, "selected_gene")
    } else {
      skipped <- c(skipped, paste0("selected_gene (", sel_g, " absent)"))
    }
  }

  if (is.list(hi$search_groups) && length(hi$search_groups) > 0L) {
    matched_sg <- list()
    skipped_sg <- character(0)
    sg_nms <- names(hi$search_groups)
    for (idx in seq_along(hi$search_groups)) {
      g_nm <- if (!is.null(sg_nms) && nzchar(trimws(sg_nms[idx]))) trimws(sg_nms[idx]) else paste0("Group_", idx)
      g_req <- unique(trimws(as.character(unlist(hi$search_groups[[idx]]))))
      g_req <- g_req[!is.na(g_req) & nzchar(g_req)]
      g_hit <- intersect(g_req, avail_g)
      if (length(g_hit) > 0L) {
        matched_sg[[g_nm]] <- g_hit
      }
      g_miss <- setdiff(g_req, avail_g)
      if (length(g_miss) > 0L) {
        skipped_sg <- c(skipped_sg, paste0(g_nm, " (", length(g_miss), " absent(s))"))
      }
    }
    if (length(matched_sg) > 0L) {
      vals$search_groups <- matched_sg
      applied <- c(applied, "search_groups")
    }
    if (length(skipped_sg) > 0L) {
      skipped <- c(skipped, paste0("search_groups: ", paste(skipped_sg, collapse = "; ")))
    }
  }

  list(
    applied                 = applied,
    skipped                 = skipped,
    values                  = vals,
    highlight_genes_matched = matched,
    highlight_genes_missing = missing
  )
}

# =============================================================================
# AM-PM-11 (TidyMass2) : Self-logging mass_dataset audit provenance object
# Pure R, zero new dependencies, immutable copy-on-modify provenance chain.
# =============================================================================

.ts_md_hash_matrix <- function(mat) {
  if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(mat, algo = "sha256"))
  } else {
    NA_character_
  }
}

.ts_md_validate <- function(obj) {
  if (!inherits(obj, "ts_mass_dataset") || !is.list(obj) ||
      !is.matrix(obj$expr_mat) || !is.numeric(obj$expr_mat) ||
      !is.data.frame(obj$sample_meta) || !is.data.frame(obj$feature_meta) ||
      !is.list(obj$process_info)) {
    stop(.proteo_qc_stop("obj must be a valid ts_mass_dataset object."))
  }
  invisible(obj)
}

.ts_md_make_entry <- function(step_id, step, mat, params = list(), summary = "") {
  list(
    step_id = as.integer(step_id),
    step = as.character(step)[1L],
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    nrow = as.integer(nrow(mat)),
    ncol = as.integer(ncol(mat)),
    n_na = as.integer(sum(is.na(mat))),
    matrix_sha256 = .ts_md_hash_matrix(mat),
    params = if (is.list(params)) params else list(),
    summary = if (is.null(summary) || length(summary) == 0L || is.na(summary[1L])) {
      ""
    } else {
      as.character(summary[1L])
    }
  )
}

#' Create a self-logging `ts_mass_dataset` provenance container (AM-PM-11)
#'
#' Clean-room TidyMass2-inspired S3 object coupling an expression matrix with
#' aligned sample/feature metadata and an immutable timestamped `process_info`
#' audit log.
#'
#' @param expr_mat Non-empty numeric matrix (features x samples).
#' @param sample_meta Optional `data.frame` with `nrow == ncol(expr_mat)`.
#' @param feature_meta Optional `data.frame` with `nrow == nrow(expr_mat)`.
#' @param name Non-empty dataset label (default `"dataset"`).
#' @return S3 object of class `c("ts_mass_dataset", "list")`.
ts_mass_dataset_new <- function(expr_mat,
                                sample_meta = NULL,
                                feature_meta = NULL,
                                name = "dataset") {
  mat <- as.matrix(expr_mat)
  if (!is.numeric(mat) || nrow(mat) < 1L || ncol(mat) < 1L) {
    stop(.proteo_qc_stop("expr_mat must be a non-empty numeric matrix."))
  }
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(trimws(name))) {
    stop(.proteo_qc_stop("name must be a non-empty character string."))
  }
  if (is.null(rownames(mat))) rownames(mat) <- paste0("F", seq_len(nrow(mat)))
  if (is.null(colnames(mat))) colnames(mat) <- paste0("S", seq_len(ncol(mat)))

  if (is.null(sample_meta)) {
    s_meta <- data.frame(
      sample_id = colnames(mat),
      row.names = colnames(mat),
      stringsAsFactors = FALSE
    )
  } else {
    if (!is.data.frame(sample_meta) || nrow(sample_meta) != ncol(mat)) {
      stop(.proteo_qc_stop("sample_meta must be a data.frame with nrow == ncol(expr_mat)."))
    }
    s_meta <- as.data.frame(sample_meta, stringsAsFactors = FALSE)
  }

  if (is.null(feature_meta)) {
    f_meta <- data.frame(
      feature_id = rownames(mat),
      row.names = rownames(mat),
      stringsAsFactors = FALSE
    )
  } else {
    if (!is.data.frame(feature_meta) || nrow(feature_meta) != nrow(mat)) {
      stop(.proteo_qc_stop("feature_meta must be a data.frame with nrow == nrow(expr_mat)."))
    }
    f_meta <- as.data.frame(feature_meta, stringsAsFactors = FALSE)
  }

  entry0 <- .ts_md_make_entry(
    step_id = 1L,
    step = "init",
    mat = mat,
    params = list(name = trimws(name)),
    summary = sprintf("Created dataset '%s' (%d x %d)", trimws(name), nrow(mat), ncol(mat))
  )

  structure(
    list(
      name = trimws(name),
      expr_mat = mat,
      sample_meta = s_meta,
      feature_meta = f_meta,
      process_info = list(entry0)
    ),
    class = c("ts_mass_dataset", "list")
  )
}

#' Append a timestamped provenance entry to a `ts_mass_dataset` (AM-PM-11)
#'
#' Returns an immutable copy with an appended `process_info` record capturing
#' current dimensions, missing-value count, and optional SHA-256 hash.
#'
#' @param obj A `ts_mass_dataset` object.
#' @param step Non-empty step label.
#' @param params Optional list of parameters used in this step.
#' @param summary Optional human-readable summary string.
#' @return Updated `ts_mass_dataset` copy.
ts_mass_dataset_log <- function(obj, step, params = list(), summary = "") {
  .ts_md_validate(obj)
  if (!is.character(step) || length(step) != 1L || is.na(step) || !nzchar(trimws(step))) {
    stop(.proteo_qc_stop("step must be a non-empty character string."))
  }
  if (is.null(params)) params <- list()
  if (!is.list(params)) {
    stop(.proteo_qc_stop("params must be a list or NULL."))
  }
  next_id <- length(obj$process_info) + 1L
  entry <- .ts_md_make_entry(
    step_id = next_id,
    step = trimws(step),
    mat = obj$expr_mat,
    params = params,
    summary = summary
  )
  obj$process_info[[next_id]] <- entry
  obj
}

#' Filter features in a `ts_mass_dataset` with automatic provenance logging (AM-PM-11)
#'
#' @param obj A `ts_mass_dataset` object.
#' @param keep Logical vector of length `nrow(expr_mat)`, numeric row indices,
#'   or character vector of feature names in `rownames(expr_mat)`.
#' @param step_name Provenance step label (default `"filter_features"`).
#' @param summary Optional custom summary string.
#' @return Updated `ts_mass_dataset` copy.
ts_mass_dataset_filter_features <- function(obj,
                                            keep,
                                            step_name = "filter_features",
                                            summary = NULL) {
  .ts_md_validate(obj)
  n_before <- nrow(obj$expr_mat)
  rnames <- rownames(obj$expr_mat)

  if (is.logical(keep)) {
    if (length(keep) != n_before) {
      stop(.proteo_qc_stop("Logical 'keep' must have length equal to nrow(expr_mat)."))
    }
    idx <- which(!is.na(keep) & keep)
  } else if (is.numeric(keep)) {
    idx <- as.integer(keep)
    if (any(is.na(idx) | idx < 1L | idx > n_before)) {
      stop(.proteo_qc_stop("Numeric 'keep' indices are out of bounds."))
    }
  } else if (is.character(keep)) {
    idx <- match(keep, rnames)
    idx <- idx[!is.na(idx)]
  } else {
    stop(.proteo_qc_stop("'keep' must be logical, numeric indices, or character feature names."))
  }

  out <- obj
  out$expr_mat <- obj$expr_mat[idx, , drop = FALSE]
  out$feature_meta <- obj$feature_meta[idx, , drop = FALSE]
  n_after <- nrow(out$expr_mat)
  sum_txt <- summary %||% sprintf("Filtered features: %d -> %d (%d removed)",
                                  n_before, n_after, n_before - n_after)
  ts_mass_dataset_log(
    out,
    step = step_name,
    params = list(n_before = n_before, n_after = n_after, n_removed = n_before - n_after),
    summary = sum_txt
  )
}

#' Transform expression matrix of a `ts_mass_dataset` with provenance logging (AM-PM-11)
#'
#' @param obj A `ts_mass_dataset` object.
#' @param fn Function taking a numeric matrix and returning a numeric matrix
#'   of identical dimensions.
#' @param step_name Non-empty provenance step label (default `"transform"`).
#' @param params Optional list of transformation parameters to log.
#' @return Updated `ts_mass_dataset` copy.
ts_mass_dataset_transform <- function(obj,
                                      fn,
                                      step_name = "transform",
                                      params = list()) {
  .ts_md_validate(obj)
  if (!is.function(fn)) {
    stop(.proteo_qc_stop("fn must be a function."))
  }
  if (!is.character(step_name) || length(step_name) != 1L || is.na(step_name) || !nzchar(trimws(step_name))) {
    stop(.proteo_qc_stop("step_name must be a non-empty character string."))
  }
  new_mat <- fn(obj$expr_mat)
  if (!is.matrix(new_mat) || !is.numeric(new_mat) || !identical(dim(new_mat), dim(obj$expr_mat))) {
    stop(.proteo_qc_stop("fn(expr_mat) must return a numeric matrix with unchanged dimensions."))
  }
  if (is.null(rownames(new_mat))) rownames(new_mat) <- rownames(obj$expr_mat)
  if (is.null(colnames(new_mat))) colnames(new_mat) <- colnames(obj$expr_mat)

  out <- obj
  out$expr_mat <- new_mat
  ts_mass_dataset_log(
    out,
    step = trimws(step_name),
    params = if (is.list(params)) params else list(),
    summary = sprintf("Applied transform '%s' (%d x %d)", trimws(step_name), nrow(new_mat), ncol(new_mat))
  )
}

#' Extract the full provenance audit log as a tidy `data.frame` (AM-PM-11)
#'
#' @param obj A `ts_mass_dataset` object.
#' @return `data.frame` with one row per logged step.
ts_mass_dataset_audit_df <- function(obj) {
  .ts_md_validate(obj)
  fmt_params <- function(p) {
    if (!is.list(p) || length(p) == 0L) return("")
    nms <- names(p) %||% paste0("arg", seq_along(p))
    paste(vapply(seq_along(p), function(i) {
      val <- p[[i]]
      vstr <- if (length(val) == 1L) as.character(val) else paste(as.character(val), collapse = ",")
      paste0(nms[i], "=", vstr)
    }, character(1)), collapse = "; ")
  }
  rows <- lapply(obj$process_info, function(e) {
    data.frame(
      step_id = as.integer(e$step_id),
      step = as.character(e$step),
      timestamp_utc = as.character(e$timestamp_utc),
      nrow = as.integer(e$nrow),
      ncol = as.integer(e$ncol),
      n_na = as.integer(e$n_na),
      matrix_sha256 = as.character(e$matrix_sha256 %||% NA_character_),
      params_text = fmt_params(e$params),
      summary = as.character(e$summary %||% ""),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
