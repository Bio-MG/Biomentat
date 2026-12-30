# =============================================================================
# bulk_de_diagnostics.R — LIT-Wave-1A Core Bulk DE Statistical Validity
# (100% ZERO-DEP pure-R engines reusing base R / stats / ggplot2 / plotly)
#
# Implements:
#   LIT-01  ts_plot_rle_qc()                 — RLE Normalization & Batch QC
#   LIT-02  ts_plot_de_pvalue_calibration()  — P-val Hist (pi0), QQ (lambda_GC),
#                                              Empirical Null Z-density
#   LIT-03  ts_plot_de_dispersion_comet()    — Mean-Variance/Dispersion &
#                                              LFC Shrinkage Comet Plot
#   LIT-04  ts_plot_sample_leverage()        — Mahalanobis PCA Ellipsoids,
#                                              Cook's / Leverage & Collinearity/VIF
# =============================================================================

.ts_diag_safe_log2 <- function(mat) {
  m <- as.matrix(mat)
  storage.mode(m) <- "double"
  if (length(m) == 0L) return(m)
  mx <- suppressWarnings(max(m, na.rm = TRUE))
  if (is.finite(mx) && mx > 30) {
    m[m < 0] <- 0
    m <- log2(m + 1)
  }
  m
}

.ts_diag_empty_plot <- function(msg) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = msg,
                      size = 4, colour = "#64748b") +
    ggplot2::theme_void() +
    ggplot2::labs(title = NULL)
}

# ── LIT-01: RLE Normalization & Batch QC Plot ─────────────────────────────────
#' Relative Log Expression (RLE) QC boxplot with outlier flagging.
#'
#' @param expr_mat Numeric matrix (genes x samples). Auto-log2 transformed if max > 30.
#' @param meta Optional data.frame indexed by sample names (or matching colnames).
#' @param group_col Optional column name in `meta` to color boxes.
#' @param title Plot title.
#' @param max_genes Maximum genes sampled for fast plotting (deterministic seed).
#' @param seed Random seed for gene subsampling.
#' @return list(plot, stats, outliers, summary)
ts_plot_rle_qc <- function(expr_mat, meta = NULL, group_col = NULL,
                           title = "RLE — Relative Log Expression QC",
                           max_genes = 2000L, seed = 1L) {
  if (is.null(expr_mat) || !is.matrix(expr_mat) && !is.data.frame(expr_mat)) {
    return(list(plot = .ts_diag_empty_plot("Expression matrix unavailable"),
                stats = data.frame(), outliers = character(0),
                summary = "No expression matrix."))
  }
  m <- .ts_diag_safe_log2(expr_mat)
  if (nrow(m) < 5L || ncol(m) < 2L) {
    return(list(plot = .ts_diag_empty_plot("Need >= 5 genes and >= 2 samples for RLE"),
                stats = data.frame(), outliers = character(0),
                summary = "Insufficient dimensions."))
  }
  sample_names <- colnames(m)
  if (is.null(sample_names)) {
    sample_names <- paste0("S", seq_len(ncol(m)))
    colnames(m) <- sample_names
  }

  # Remove constant/all-NA rows
  row_ok <- apply(m, 1, function(x) sum(is.finite(x)) >= 2L)
  m <- m[row_ok, , drop = FALSE]
  if (nrow(m) < 5L) {
    return(list(plot = .ts_diag_empty_plot("Not enough finite rows for RLE"),
                stats = data.frame(), outliers = character(0),
                summary = "Too few finite genes."))
  }
  if (nrow(m) > max_genes) {
    set.seed(as.integer(seed))
    keep <- sort(sample.int(nrow(m), as.integer(max_genes)))
    m <- m[keep, , drop = FALSE]
  }

  row_med <- apply(m, 1, stats::median, na.rm = TRUE)
  rle_mat <- sweep(m, 1, row_med, "-")

  meds <- apply(rle_mat, 2, stats::median, na.rm = TRUE)
  q25  <- apply(rle_mat, 2, stats::quantile, probs = 0.25, na.rm = TRUE, names = FALSE)
  q75  <- apply(rle_mat, 2, stats::quantile, probs = 0.75, na.rm = TRUE, names = FALSE)
  iqrs <- q75 - q25
  med_iqr <- stats::median(iqrs, na.rm = TRUE)
  if (!is.finite(med_iqr) || med_iqr <= 0) med_iqr <- 1

  is_outlier <- (abs(meds) > 0.25) | (iqrs > 1.5 * med_iqr)
  stats_df <- data.frame(
    sample = sample_names,
    median_rle = round(meds, 4),
    q25 = round(q25, 4),
    q75 = round(q75, 4),
    iqr = round(iqrs, 4),
    outlier = is_outlier,
    stringsAsFactors = FALSE
  )

  # Optional grouping
  grp <- rep("All", length(sample_names))
  if (!is.null(meta) && is.data.frame(meta) &&
      !is.null(group_col) && nzchar(group_col) && group_col %in% colnames(meta)) {
    idx <- match(sample_names, rownames(meta))
    if (all(is.na(idx)) && nrow(meta) == length(sample_names)) {
      idx <- seq_len(nrow(meta))
    }
    valid <- !is.na(idx)
    grp[valid] <- as.character(meta[[group_col]][idx[valid]])
    grp[is.na(grp) | !nzchar(grp)] <- "NA"
  }
  stats_df$group <- grp

  # Long frame for boxplot (quantiles summary via geom_boxplot stat="identity"
  # to keep rendering instant even with 100+ samples)
  w_low  <- apply(rle_mat, 2, stats::quantile, probs = 0.05, na.rm = TRUE, names = FALSE)
  w_high <- apply(rle_mat, 2, stats::quantile, probs = 0.95, na.rm = TRUE, names = FALSE)
  stats_df$ymin <- round(w_low, 4)
  stats_df$ymax <- round(w_high, 4)
  stats_df$sample <- factor(stats_df$sample, levels = sample_names)

  p <- ggplot2::ggplot(
    stats_df,
    ggplot2::aes(x = .data$sample, ymin = .data$ymin, lower = .data$q25,
                 middle = .data$median_rle, upper = .data$q75, ymax = .data$ymax,
                 fill = .data$group)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", colour = "#0f172a", linewidth = 0.45) +
    ggplot2::geom_hline(yintercept = c(-0.25, 0.25), linetype = "dashed",
                        colour = "#dc2626", linewidth = 0.35, alpha = 0.7) +
    ggplot2::geom_boxplot(stat = "identity", alpha = 0.78, outlier.shape = NA,
                          colour = "#334155", linewidth = 0.35) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = if (ncol(m) > 30) 7 else 9),
      legend.position = if (length(unique(grp)) > 1L) "top" else "none"
    ) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("%d genes · %d samples · %d flagged outlier(s) (|med|>0.25 or IQR>1.5x)",
                         nrow(m), ncol(m), sum(is_outlier)),
      x = NULL, y = "RLE (log2 expression - gene median)", fill = group_col
    )

  if (any(is_outlier)) {
    p <- p + ggplot2::geom_point(
      data = stats_df[stats_df$outlier, , drop = FALSE],
      ggplot2::aes(x = .data$sample, y = .data$median_rle),
      inherit.aes = FALSE, colour = "#dc2626", shape = 17, size = 2.6
    )
  }

  outliers <- sample_names[is_outlier]
  summary_txt <- sprintf("RLE QC: %d/%d samples flagged (%s).",
                         length(outliers), length(sample_names),
                         if (length(outliers)) paste(utils::head(outliers, 6), collapse = ", ") else "none")
  list(plot = p, stats = stats_df, outliers = outliers, summary = summary_txt)
}

# ── LIT-02: DE P-Value Calibration Triptych ───────────────────────────────────
#' DE p-value calibration diagnostics: histogram (pi0), -log10(p) QQ (lambda_GC),
#' and z-score empirical null overlay.
#'
#' @param de_df data.frame of DE results.
#' @param p_col Column name containing raw (unadjusted) p-values.
#' @param stat_col Optional column name containing test statistic (Wald z / t).
#' @param title Prefix title for diagnostic plots.
#' @return list(hist_plot, qq_plot, z_plot, pi0, lambda_gc, shape, summary)
ts_plot_de_pvalue_calibration <- function(de_df, p_col = "pvalue", stat_col = "stat",
                                          title = "DE P-value Calibration") {
  if (is.null(de_df) || !is.data.frame(de_df) || nrow(de_df) < 10L || !(p_col %in% colnames(de_df))) {
    ep <- .ts_diag_empty_plot("Need DE table with >= 10 finite p-values")
    return(list(hist_plot = ep, qq_plot = ep, z_plot = ep,
                pi0 = NA_real_, lambda_gc = NA_real_, shape = "unavailable",
                summary = "Insufficient DE results."))
  }
  pv <- suppressWarnings(as.numeric(de_df[[p_col]]))
  pv <- pv[is.finite(pv) & pv >= 0 & pv <= 1]
  n <- length(pv)
  if (n < 10L) {
    ep <- .ts_diag_empty_plot("Need >= 10 finite p-values")
    return(list(hist_plot = ep, qq_plot = ep, z_plot = ep,
                pi0 = NA_real_, lambda_gc = NA_real_, shape = "unavailable",
                summary = "Too few finite p-values."))
  }

  # Storey-style pi0 estimate at lambda = 0.5 (zero-dep, bounded in [0, 1])
  pi0 <- min(1, max(0, sum(pv > 0.5) / (0.5 * n)))

  # Genomic inflation factor lambda_GC
  pv_clip <- pmax(pv, .Machine$double.xmin)
  chisq_obs <- stats::qchisq(1 - pv_clip, df = 1)
  lambda_gc <- stats::median(chisq_obs, na.rm = TRUE) / stats::qchisq(0.5, df = 1)
  if (!is.finite(lambda_gc)) lambda_gc <- NA_real_

  # Shape classification from 20-bin histogram
  h <- graphics::hist(pv, breaks = seq(0, 1, by = 0.05), plot = FALSE)
  b1 <- h$counts[1]
  b_last <- h$counts[length(h$counts)]
  b_mid <- stats::median(h$counts[5:16])
  shape <- if (is.finite(lambda_gc) && lambda_gc > 1.25 && b_last > 1.25 * max(1, b_mid)) {
    "anti-conservative (inflated)"
  } else if (b_mid > 1.35 * max(1, b1) && b_mid > 1.35 * max(1, b_last)) {
    "conservative (hill-shaped)"
  } else if (b1 > 1.5 * max(1, b_mid) && b_last <= 1.2 * max(1, b_mid)) {
    "enriched / well-calibrated"
  } else {
    "approximately uniform"
  }

  hist_df <- data.frame(mid = h$mids, density = h$density, count = h$counts)
  hist_plot <- ggplot2::ggplot(hist_df, ggplot2::aes(x = .data$mid, y = .data$density)) +
    ggplot2::geom_col(width = 0.046, fill = "#0f766e", alpha = 0.82, colour = "#ffffff") +
    ggplot2::geom_hline(yintercept = pi0, linetype = "dashed", colour = "#d97706", linewidth = 0.7) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dotted", colour = "#64748b", linewidth = 0.5) +
    ggplot2::annotate("text", x = 0.78, y = max(hist_df$density) * 0.94,
                      label = sprintf("pi0 = %.2f\n%s", pi0, shape),
                      size = 3.2, colour = "#1e293b", fontface = "bold") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::labs(title = paste0(title, " — Histogram"),
                  subtitle = sprintf("n = %d tests · dashed orange = pi0", n),
                  x = "Raw p-value", y = "Density")

  # -log10(p) QQ plot with 95% beta confidence ribbon
  ord_p <- sort(pv_clip)
  n_qq <- length(ord_p)
  if (n_qq > 4000L) {
    idx <- unique(round(seq(1, n_qq, length.out = 4000L)))
  } else {
    idx <- seq_len(n_qq)
  }
  exp_p <- idx / (n_qq + 1)
  qq_df <- data.frame(
    exp = -log10(exp_p),
    obs = -log10(ord_p[idx]),
    lo  = -log10(stats::qbeta(0.975, idx, n_qq + 1 - idx)),
    hi  = -log10(stats::qbeta(0.025, idx, n_qq + 1 - idx))
  )
  qq_plot <- ggplot2::ggplot(qq_df, ggplot2::aes(x = .data$exp, y = .data$obs)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                         fill = "#94a3b8", alpha = 0.25) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#dc2626") +
    ggplot2::geom_point(size = 0.9, alpha = 0.7, colour = "#0f766e") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::labs(title = paste0(title, " — QQ Plot"),
                  subtitle = sprintf("lambda_GC = %.3f (ideal ~ 1.0)", lambda_gc),
                  x = "Expected -log10(p)", y = "Observed -log10(p)")

  # Z-score empirical null overlay
  z <- NULL
  if (!is.null(stat_col) && stat_col %in% colnames(de_df)) {
    zc <- suppressWarnings(as.numeric(de_df[[stat_col]]))
    if (sum(is.finite(zc)) >= 50L) z <- zc[is.finite(zc)]
  }
  if (is.null(z)) {
    # Fallback signed z from p-value and log2FoldChange if available
    sgn <- if ("log2FoldChange" %in% colnames(de_df)) {
      ifelse(suppressWarnings(as.numeric(de_df$log2FoldChange)) >= 0, 1, -1)
    } else rep(1, nrow(de_df))
    p_all <- suppressWarnings(as.numeric(de_df[[p_col]]))
    ok <- is.finite(p_all) & is.finite(sgn) & p_all > 0 & p_all < 1
    if (sum(ok) >= 50L) z <- sgn[ok] * stats::qnorm(1 - p_all[ok] / 2)
  }

  if (is.null(z) || length(z) < 50L) {
    z_plot <- .ts_diag_empty_plot("Need >= 50 finite test statistics for z-density")
  } else {
    z_clip <- z[abs(z) <= 8]
    emp_mu <- stats::median(z_clip, na.rm = TRUE)
    emp_sd <- stats::mad(z_clip, na.rm = TRUE)
    if (!is.finite(emp_sd) || emp_sd <= 0) emp_sd <- 1
    xs <- seq(min(z_clip), max(z_clip), length.out = 250L)
    curv <- data.frame(
      x = xs,
      theoretical = stats::dnorm(xs, 0, 1),
      empirical   = stats::dnorm(xs, emp_mu, emp_sd)
    )
    z_plot <- ggplot2::ggplot(data.frame(z = z_clip), ggplot2::aes(x = .data$z)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                              bins = 45, fill = "#cbd5e1", colour = "#ffffff") +
      ggplot2::geom_line(data = curv, ggplot2::aes(x = .data$x, y = .data$theoretical,
                                                    colour = "N(0,1) theoretical"),
                         linewidth = 0.75, linetype = "dashed") +
      ggplot2::geom_line(data = curv, ggplot2::aes(x = .data$x, y = .data$empirical,
                                                    colour = "Empirical null"),
                         linewidth = 0.85) +
      ggplot2::scale_colour_manual(values = c("N(0,1) theoretical" = "#64748b",
                                              "Empirical null" = "#d97706")) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = "top") +
      ggplot2::labs(title = paste0(title, " — Test Statistic Null"),
                    subtitle = sprintf("Empirical median = %.2f · MAD-SD = %.2f", emp_mu, emp_sd),
                    x = "Test statistic (z)", y = "Density", colour = NULL)
  }

  summary_txt <- sprintf("Calibration: n=%d, pi0=%.2f, lambda_GC=%.3f (%s).",
                         n, pi0, lambda_gc, shape)
  list(hist_plot = hist_plot, qq_plot = qq_plot, z_plot = z_plot,
       pi0 = round(pi0, 4), lambda_gc = round(lambda_gc, 4),
       shape = shape, summary = summary_txt)
}

# ── LIT-03: Mean-Variance / Dispersion & LFC Shrinkage Comet Plot ─────────────
#' Dispersion/mean-variance diagnostic and raw-to-shrunk LFC comet plot.
#'
#' @param de_df data.frame of DE results.
#' @param dds Optional DESeqDataSet object (used for gene-wise/fitted/final dispersions).
#' @param base_mean_col Mean expression column in `de_df`.
#' @param lfc_col Main (possibly shrunk) log2FC column in `de_df`.
#' @param lfc_raw_col Optional unshrunk log2FC column in `de_df`.
#' @param title Title prefix.
#' @return list(disp_plot, comet_plot, summary)
ts_plot_de_dispersion_comet <- function(de_df, dds = NULL,
                                        base_mean_col = "baseMean",
                                        lfc_col = "log2FoldChange",
                                        lfc_raw_col = NULL,
                                        title = "Dispersion & LFC Shrinkage") {
  disp_plot <- NULL
  has_dds_disp <- FALSE

  if (!is.null(dds) && methods::is(dds, "DESeqDataSet") &&
      requireNamespace("DESeq2", quietly = TRUE) &&
      requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    rd <- tryCatch(as.data.frame(SummarizedExperiment::rowData(dds)), error = function(e) NULL)
    if (!is.null(rd) && all(c("baseMean", "dispGeneEst", "dispFit", "dispersion") %in% colnames(rd))) {
      ok <- is.finite(rd$baseMean) & rd$baseMean > 0 &
        is.finite(rd$dispGeneEst) & rd$dispGeneEst > 0 &
        is.finite(rd$dispersion) & rd$dispersion > 0
      if (sum(ok) >= 10L) {
        ddf <- rd[ok, c("baseMean", "dispGeneEst", "dispFit", "dispersion"), drop = FALSE]
        if (nrow(ddf) > 5000L) {
          set.seed(1L)
          ddf <- ddf[sample.int(nrow(ddf), 5000L), , drop = FALSE]
        }
        disp_plot <- ggplot2::ggplot(ddf, ggplot2::aes(x = .data$baseMean)) +
          ggplot2::geom_point(ggplot2::aes(y = .data$dispGeneEst),
                              colour = "#94a3b8", size = 0.6, alpha = 0.45) +
          ggplot2::geom_point(ggplot2::aes(y = .data$dispersion),
                              colour = "#0f766e", size = 0.65, alpha = 0.55) +
          ggplot2::geom_line(ggplot2::aes(y = .data$dispFit),
                             colour = "#dc2626", linewidth = 0.8) +
          ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(title = paste0(title, " — DESeq2 Dispersion Trend"),
                        subtitle = "Grey: gene-wise · Teal: shrunk final · Red: fitted trend",
                        x = "Mean of normalized counts (log10)", y = "Dispersion (log10)")
        has_dds_disp <- TRUE
      }
    }
  }

  # Fallback mean-variance / SE proxy plot from DE table
  if (is.null(disp_plot)) {
    if (!is.null(de_df) && is.data.frame(de_df) &&
        all(c(base_mean_col, "lfcSE") %in% colnames(de_df))) {
      bm <- suppressWarnings(as.numeric(de_df[[base_mean_col]]))
      se <- suppressWarnings(as.numeric(de_df$lfcSE))
      ok <- is.finite(bm) & bm > 0 & is.finite(se) & se > 0
      if (sum(ok) >= 10L) {
        pf <- data.frame(bm = bm[ok], se = se[ok])
        if (nrow(pf) > 5000L) {
          set.seed(1L)
          pf <- pf[sample.int(nrow(pf), 5000L), , drop = FALSE]
        }
        disp_plot <- ggplot2::ggplot(pf, ggplot2::aes(x = .data$bm, y = .data$se)) +
          ggplot2::geom_point(colour = "#0f766e", alpha = 0.45, size = 0.7) +
          ggplot2::geom_smooth(method = "loess", se = FALSE, colour = "#dc2626", linewidth = 0.8) +
          ggplot2::scale_x_log10() +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(title = paste0(title, " — Mean vs LFC Std. Error"),
                        subtitle = "Engine-independent shrinkage/noise diagnostic",
                        x = "baseMean (log10)", y = "lfcSE")
      }
    }
  }
  if (is.null(disp_plot)) {
    disp_plot <- .ts_diag_empty_plot("Need DESeqDataSet or DE table with baseMean & lfcSE")
  }

  # Comet plot: raw vs shrunk LFC arrows (or MA scatter fallback)
  comet_plot <- NULL
  has_comet <- FALSE
  if (!is.null(de_df) && is.data.frame(de_df) && all(c(base_mean_col, lfc_col) %in% colnames(de_df))) {
    if (is.null(lfc_raw_col)) {
      cand <- intersect(c("log2FoldChange_raw", "lfc_raw", "unshrunk_lfc", "logFC_raw"), colnames(de_df))
      if (length(cand) > 0L) lfc_raw_col <- cand[1]
    }
    bm <- suppressWarnings(as.numeric(de_df[[base_mean_col]]))
    lfc <- suppressWarnings(as.numeric(de_df[[lfc_col]]))
    if (!is.null(lfc_raw_col) && lfc_raw_col %in% colnames(de_df)) {
      lfc_r <- suppressWarnings(as.numeric(de_df[[lfc_raw_col]]))
      ok <- is.finite(bm) & bm > 0 & is.finite(lfc) & is.finite(lfc_r)
      if (sum(ok) >= 10L) {
        cf <- data.frame(bm = bm[ok], raw = lfc_r[ok], shrunk = lfc[ok],
                         delta = abs(lfc_r[ok] - lfc[ok]))
        cf <- cf[order(-cf$delta), , drop = FALSE]
        cf <- utils::head(cf, 600L)
        comet_plot <- ggplot2::ggplot(cf, ggplot2::aes(x = .data$bm)) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#64748b") +
          ggplot2::geom_segment(
            ggplot2::aes(xend = .data$bm, y = .data$raw, yend = .data$shrunk, colour = .data$delta),
            alpha = 0.55, linewidth = 0.45
          ) +
          ggplot2::geom_point(ggplot2::aes(y = .data$shrunk), colour = "#0f766e", size = 0.9, alpha = 0.8) +
          ggplot2::scale_x_log10() +
          ggplot2::scale_colour_viridis_c(option = "plasma", end = 0.88) +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(title = paste0(title, " — LFC Shrinkage Comet"),
                        subtitle = "Arrows: unshrunk → shrunk (top 600 largest shifts)",
                        x = "baseMean (log10)", y = "log2FoldChange", colour = "|ΔLFC|")
        has_comet <- TRUE
      }
    }
    if (is.null(comet_plot)) {
      ok <- is.finite(bm) & bm > 0 & is.finite(lfc)
      if (sum(ok) >= 10L) {
        mf <- data.frame(bm = bm[ok], lfc = lfc[ok])
        if (nrow(mf) > 4000L) {
          set.seed(1L)
          mf <- mf[sample.int(nrow(mf), 4000L), , drop = FALSE]
        }
        comet_plot <- ggplot2::ggplot(mf, ggplot2::aes(x = .data$bm, y = .data$lfc)) +
          ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#64748b") +
          ggplot2::geom_point(colour = "#0f766e", alpha = 0.45, size = 0.7) +
          ggplot2::scale_x_log10() +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(title = paste0(title, " — Mean vs LFC"),
                        subtitle = "Run with LFC shrinkage enabled to display raw→shrunk comet arrows",
                        x = "baseMean (log10)", y = "log2FoldChange")
      }
    }
  }
  if (is.null(comet_plot)) {
    comet_plot <- .ts_diag_empty_plot("Need DE table with baseMean & log2FoldChange")
  }

  summary_txt <- sprintf("Dispersion source: %s · Comet arrows: %s.",
                         if (has_dds_disp) "DESeqDataSet" else "lfcSE fallback",
                         if (has_comet) "raw vs shrunk" else "no raw LFC column")
  list(disp_plot = disp_plot, comet_plot = comet_plot, summary = summary_txt)
}

# ── LIT-04: Sample Leverage & Covariate Collinearity Suite ────────────────────
#' PCA 95% Mahalanobis ellipsoids, leverage/Cook's plot, and covariate collinearity/VIF.
#'
#' @param expr_mat Numeric matrix (genes x samples).
#' @param meta Optional sample metadata data.frame.
#' @param group_col Optional grouping column for ellipse coloring.
#' @param covariates Optional character vector of covariate column names in `meta`.
#' @param cooks_mat Optional matrix of Cook's distances (genes x samples) from DESeq2.
#' @param title Title prefix.
#' @return list(mahalanobis_plot, cooks_plot, collinearity_plot, outliers, vif, summary)
ts_plot_sample_leverage <- function(expr_mat, meta = NULL, group_col = NULL,
                                    covariates = NULL, cooks_mat = NULL,
                                    title = "Sample Leverage & Collinearity") {
  empty_res <- function(msg) {
    ep <- .ts_diag_empty_plot(msg)
    list(mahalanobis_plot = ep, cooks_plot = ep, collinearity_plot = ep,
         outliers = character(0), vif = numeric(0), summary = msg)
  }
  if (is.null(expr_mat) || (!is.matrix(expr_mat) && !is.data.frame(expr_mat))) {
    return(empty_res("Expression matrix unavailable"))
  }
  m <- .ts_diag_safe_log2(expr_mat)
  if (nrow(m) < 5L || ncol(m) < 3L) {
    return(empty_res("Need >= 5 genes and >= 3 samples for leverage diagnostics"))
  }
  snames <- colnames(m)
  if (is.null(snames)) {
    snames <- paste0("S", seq_len(ncol(m)))
    colnames(m) <- snames
  }
  rv <- apply(m, 1, stats::var, na.rm = TRUE)
  ok_r <- is.finite(rv) & rv > 0
  m <- m[ok_r, , drop = FALSE]
  if (nrow(m) < 5L) return(empty_res("No variable genes for PCA"))
  if (nrow(m) > 2000L) {
    ord <- order(apply(m, 1, stats::var, na.rm = TRUE), decreasing = TRUE)[1:2000L]
    m <- m[ord, , drop = FALSE]
  }
  # Impute any rare NA with row mean for prcomp
  if (anyNA(m)) {
    rm <- rowMeans(m, na.rm = TRUE)
    idx_na <- which(is.na(m), arr.ind = TRUE)
    m[idx_na] <- rm[idx_na[, 1]]
  }

  pca <- stats::prcomp(t(m), center = TRUE, scale. = FALSE)
  scores <- pca$x[, 1:2, drop = FALSE]
  var_exp <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
  cov2 <- stats::cov(scores)
  # Regularize if nearly singular
  if (det(cov2) <= 1e-12) cov2 <- cov2 + diag(1e-6, 2)
  md2 <- stats::mahalanobis(scores, center = colMeans(scores), cov = cov2)
  thresh95 <- stats::qchisq(0.95, df = 2)
  is_out <- md2 > thresh95

  grp <- rep("All", length(snames))
  if (!is.null(meta) && is.data.frame(meta) &&
      !is.null(group_col) && nzchar(group_col) && group_col %in% colnames(meta)) {
    idx <- match(snames, rownames(meta))
    if (all(is.na(idx)) && nrow(meta) == length(snames)) idx <- seq_len(nrow(meta))
    valid <- !is.na(idx)
    grp[valid] <- as.character(meta[[group_col]][idx[valid]])
    grp[is.na(grp) | !nzchar(grp)] <- "NA"
  }

  pdf <- data.frame(
    sample = snames,
    PC1 = scores[, 1],
    PC2 = scores[, 2],
    md2 = round(md2, 3),
    outlier = is_out,
    group = grp,
    stringsAsFactors = FALSE
  )

  mahalanobis_plot <- ggplot2::ggplot(pdf, ggplot2::aes(x = .data$PC1, y = .data$PC2, colour = .data$group)) +
    ggplot2::stat_ellipse(type = "norm", level = 0.95, linetype = "dashed",
                          colour = "#64748b", inherit.aes = FALSE,
                          mapping = ggplot2::aes(x = .data$PC1, y = .data$PC2)) +
    ggplot2::geom_point(size = 2.6, alpha = 0.85) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = if (length(unique(grp)) > 1L) "top" else "none") +
    ggplot2::labs(
      title = paste0(title, " — PCA 95% Mahalanobis"),
      subtitle = sprintf("%d outlier(s) outside chi2(2, 0.95) ellipse", sum(is_out)),
      x = sprintf("PC1 (%.1f%%)", var_exp[1]),
      y = sprintf("PC2 (%.1f%%)", var_exp[2]),
      colour = group_col
    )
  if (any(is_out)) {
    mahalanobis_plot <- mahalanobis_plot +
      ggplot2::geom_point(data = pdf[pdf$outlier, , drop = FALSE],
                          ggplot2::aes(x = .data$PC1, y = .data$PC2),
                          inherit.aes = FALSE, shape = 1, size = 4.6,
                          stroke = 1.0, colour = "#dc2626")
  }

  # Cook's distance / leverage lollipop
  if (!is.null(cooks_mat) && is.matrix(cooks_mat) && ncol(cooks_mat) == length(snames)) {
    lev <- apply(cooks_mat, 2, stats::median, na.rm = TRUE)
    ylab_lev <- "Median Cook's distance"
    ttl_lev <- paste0(title, " — Cook's Distance")
  } else {
    lev <- md2
    ylab_lev <- "Mahalanobis D² (PC1–PC2)"
    ttl_lev <- paste0(title, " — Sample Leverage (D²)")
  }
  ldf <- data.frame(sample = factor(snames, levels = snames[order(lev)]),
                    leverage = lev, outlier = is_out)
  cooks_plot <- ggplot2::ggplot(ldf, ggplot2::aes(x = .data$sample, y = .data$leverage,
                                                  colour = .data$outlier)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$sample, y = 0, yend = .data$leverage),
                          linewidth = 0.6) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_colour_manual(values = c("FALSE" = "#0f766e", "TRUE" = "#dc2626")) +
    ggplot2::coord_flip() +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = ttl_lev, x = NULL, y = ylab_lev)

  # Covariate collinearity matrix & diagonal VIF proxy
  vif_vals <- numeric(0)
  collinearity_plot <- .ts_diag_empty_plot("Select >= 2 covariates in metadata for collinearity/VIF")
  if (!is.null(meta) && is.data.frame(meta)) {
    cols <- if (!is.null(covariates) && length(covariates) >= 2L) {
      intersect(covariates, colnames(meta))
    } else {
      colnames(meta)
    }
    # Keep columns with >= 2 unique non-NA values and not all-unique IDs
    cols <- Filter(function(cn) {
      v <- meta[[cn]]
      uv <- length(unique(stats::na.omit(v)))
      uv >= 2L && (is.numeric(v) || uv < nrow(meta))
    }, cols)
    cols <- utils::head(cols, 10L)
    if (length(cols) >= 2L) {
      k <- length(cols)
      mat_assoc <- matrix(NA_real_, k, k, dimnames = list(cols, cols))
      for (i in seq_len(k)) {
        for (j in seq_len(k)) {
          if (i == j) {
            mat_assoc[i, j] <- 1
          } else if (i > j) {
            a <- meta[[cols[i]]]; b <- meta[[cols[j]]]
            ok <- !is.na(a) & !is.na(b)
            if (sum(ok) >= 4L) {
              if (is.numeric(a) && is.numeric(b)) {
                mat_assoc[i, j] <- abs(suppressWarnings(stats::cor(a[ok], b[ok])))
              } else if (!is.numeric(a) && !is.numeric(b)) {
                tb <- table(a[ok], b[ok])
                chi <- suppressWarnings(tryCatch(stats::chisq.test(tb, correct = FALSE)$statistic, error = function(e) 0))
                denom <- sum(tb) * max(1, min(nrow(tb), ncol(tb)) - 1)
                mat_assoc[i, j] <- min(1, sqrt(as.numeric(chi) / denom))
              } else {
                num <- if (is.numeric(a)) a[ok] else b[ok]
                fac <- as.factor(if (is.numeric(a)) b[ok] else a[ok])
                fit <- tryCatch(summary(stats::lm(num ~ fac))$r.squared, error = function(e) NA_real_)
                mat_assoc[i, j] <- sqrt(max(0, min(1, fit)))
              }
            }
          }
        }
      }
      # Simple R^2 -> VIF proxy on numeric-encoded design
      num_df <- as.data.frame(lapply(cols, function(cn) {
        v <- meta[[cn]]
        if (is.numeric(v)) v else as.numeric(as.factor(v))
      }))
      colnames(num_df) <- cols
      vif_vals <- vapply(cols, function(cn) {
        others <- setdiff(cols, cn)
        f <- stats::as.formula(paste0("`", cn, "` ~ ", paste0("`", others, "`", collapse = " + ")))
        r2 <- tryCatch(summary(stats::lm(f, data = num_df))$r.squared, error = function(e) 0)
        if (!is.finite(r2) || r2 >= 0.999) 99.9 else round(1 / (1 - r2), 2)
      }, numeric(1))

      hm <- expand.grid(var1 = cols, var2 = cols, stringsAsFactors = FALSE)
      hm$val <- as.vector(mat_assoc)
      hm <- hm[!is.na(hm$val), , drop = FALSE]
      hm$label <- ifelse(hm$var1 == hm$var2,
                         sprintf("VIF=%.1f", vif_vals[hm$var1]),
                         sprintf("%.2f", hm$val))
      collinearity_plot <- ggplot2::ggplot(hm, ggplot2::aes(x = .data$var2, y = .data$var1, fill = .data$val)) +
        ggplot2::geom_tile(colour = "#ffffff", linewidth = 0.6) +
        ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.1, colour = "#0f172a") +
        ggplot2::scale_fill_gradient(low = "#f1f5f9", high = "#0f766e", limits = c(0, 1)) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)) +
        ggplot2::labs(title = paste0(title, " — Covariate Collinearity & VIF"),
                      subtitle = "|r| / Cramer's V / sqrt(eta²) · diagonal = VIF",
                      x = NULL, y = NULL, fill = "Assoc.")
    }
  }

  outliers <- snames[is_out]
  summary_txt <- sprintf("Leverage: %d/%d Mahalanobis outliers · %d covariate(s) scored.",
                         length(outliers), length(snames), length(vif_vals))
  list(mahalanobis_plot = mahalanobis_plot, cooks_plot = cooks_plot,
       collinearity_plot = collinearity_plot, outliers = outliers,
       vif = vif_vals, summary = summary_txt)
}
