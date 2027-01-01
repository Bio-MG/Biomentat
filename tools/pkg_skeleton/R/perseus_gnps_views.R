# =============================================================================
# tools/pkg_skeleton/R/perseus_gnps_views.R
# Wave 1 ZERO-DEP S-Tier Harvest: Perseus & GNPS2 Views (PM-02, PM-03, PM-04, PM-14)
# Pure R + ggplot2 only (zero Shiny, zero new dependencies).
# Clean-room implementation inspired by Perseus (Tyanova et al.) and GNPS2 docs.
# =============================================================================

# ── Helper: safe numeric extraction ──────────────────────────────────────────
.pg_pick_col <- function(df, candidates, required = TRUE) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) > 0L) return(hit[1L])
  if (required) {
    stop(sprintf("Missing required column (tried: %s).",
                 paste(candidates, collapse = ", ")), call. = FALSE)
  }
  NULL
}

# ── PM-02: Volcano Plot with Live FDR & s0 Hyperbolic Curve (Perseus) ───────
#' Compute SAM/Perseus-style hyperbolic volcano cutoff curve and classification
#'
#' For each feature, evaluates the effective threshold:
#'   -log10(p_thresh(|log2FC|)) = -log10(fdr) + (s0 / pmax(|log2FC| - lfc_asym, 1e-6)) * scale
#' Using the standard smooth hyperbolic approximation where the vertical asymptote
#' lies at |log2FC| = s0 and the horizontal asymptote lies at -log10(fdr).
#'
#' @param de_df Data frame with log2 fold change and p-value columns.
#' @param lfc_col Column name for log2 fold change.
#' @param pval_col Column name for p-value (raw or adjusted).
#' @param label_col Optional column name for feature labels.
#' @param fdr Numeric FDR / p-value threshold in (0, 1). Default 0.05.
#' @param s0 Numeric variance-stabilizing fudge factor (>= 0). Default 0.1.
#' @param n_grid Integer number of grid points per curve wing. Default 200L.
#' @return List with `data`, `curve_pos`, `curve_neg`, `params`, `n_up`, `n_down`, `n_ns`.
ts_perseus_volcano_curve <- function(de_df,
                                     lfc_col = "log2FoldChange",
                                     pval_col = "pvalue",
                                     label_col = NULL,
                                     fdr = 0.05,
                                     s0 = 0.1,
                                     n_grid = 200L) {
  if (!is.data.frame(de_df) || nrow(de_df) == 0L) {
    stop("de_df must be a non-empty data.frame.", call. = FALSE)
  }
  if (!is.numeric(fdr) || length(fdr) != 1L || !is.finite(fdr) || fdr <= 0 || fdr >= 1) {
    stop("fdr must be a single numeric value strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(s0) || length(s0) != 1L || !is.finite(s0) || s0 < 0) {
    stop("s0 must be a single non-negative numeric value.", call. = FALSE)
  }

  lc <- .pg_pick_col(de_df, unique(c(lfc_col, "log2FoldChange", "log2FC", "logFC")))
  pc <- .pg_pick_col(de_df, unique(c(pval_col, "pvalue", "P.Value", "PValue", "padj", "FDR", "adj.P.Val")))

  lfc <- suppressWarnings(as.numeric(de_df[[lc]]))
  pval <- suppressWarnings(as.numeric(de_df[[pc]]))
  ok <- is.finite(lfc) & is.finite(pval) & pval >= 0 & pval <= 1
  if (!any(ok)) {
    stop("No valid finite (log2FC, p-value) rows found.", call. = FALSE)
  }

  lbl <- if (!is.null(label_col) && label_col %in% colnames(de_df)) {
    as.character(de_df[[label_col]][ok])
  } else if (!is.null(rownames(de_df))) {
    rownames(de_df)[ok]
  } else {
    paste0("F", which(ok))
  }

  lfc_v <- lfc[ok]
  p_clamped <- pmax(pval[ok], 1e-300)
  neglogp <- -log10(p_clamped)
  base_y <- -log10(fdr)

  # Perseus-style hyperbolic threshold:
  # When |x| <= s0 -> infinite threshold (not significant).
  # When |x| > s0  -> y_thresh(x) = base_y + s0 / (|x| - s0)
  # Wait: scale so s0=0 collapses cleanly to a flat horizontal line y = base_y.
  y_thresh <- if (s0 == 0) {
    rep(base_y, length(lfc_v))
  } else {
    ifelse(abs(lfc_v) > s0, base_y + (s0 / pmax(abs(lfc_v) - s0, 1e-6)), Inf)
  }

  sig_dir <- ifelse(neglogp >= y_thresh & lfc_v > 0, "Up",
                    ifelse(neglogp >= y_thresh & lfc_v < 0, "Down", "NS"))

  out_df <- data.frame(
    feature = lbl,
    lfc = lfc_v,
    pval = pval[ok],
    neg_log10_p = neglogp,
    y_thresh = y_thresh,
    direction = factor(sig_dir, levels = c("Up", "Down", "NS")),
    stringsAsFactors = FALSE
  )

  max_x <- max(abs(lfc_v), s0 + 1.0, na.rm = TRUE) * 1.05
  max_y <- max(neglogp, base_y + 1.0, na.rm = TRUE) * 1.1

  n_g <- max(20L, as.integer(n_grid))
  if (s0 == 0) {
    curve_pos <- data.frame(x = seq(0, max_x, length.out = n_g), y = base_y)
    curve_neg <- data.frame(x = seq(-max_x, 0, length.out = n_g), y = base_y)
  } else {
    x_min <- s0 + (s0 / max(max_y - base_y, 0.25))
    x_start <- min(x_min, max_x * 0.99)
    xg <- seq(x_start, max_x, length.out = n_g)
    yg <- base_y + (s0 / pmax(xg - s0, 1e-6))
    yg <- pmin(yg, max_y)
    curve_pos <- data.frame(x = xg, y = yg)
    curve_neg <- data.frame(x = -rev(xg), y = rev(yg))
  }

  list(
    data = out_df,
    curve_pos = curve_pos,
    curve_neg = curve_neg,
    params = list(fdr = fdr, s0 = s0, base_y = base_y, lfc_col = lc, pval_col = pc),
    n_up = sum(sig_dir == "Up"),
    n_down = sum(sig_dir == "Down"),
    n_ns = sum(sig_dir == "NS")
  )
}

#' Plot Perseus-style volcano with hyperbolic FDR + s0 cutoff curves
ts_plot_perseus_volcano <- function(de_df,
                                    lfc_col = "log2FoldChange",
                                    pval_col = "pvalue",
                                    label_col = NULL,
                                    fdr = 0.05,
                                    s0 = 0.1,
                                    label_top = 10L,
                                    title = NULL) {
  res <- ts_perseus_volcano_curve(
    de_df = de_df,
    lfc_col = lfc_col,
    pval_col = pval_col,
    label_col = label_col,
    fdr = fdr,
    s0 = s0
  )
  df <- res$data
  pal <- c("Up" = "#D62728", "Down" = "#1F77B4", "NS" = "#9AA0A6")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$lfc, y = .data$neg_log10_p, color = .data$direction)) +
    ggplot2::geom_point(alpha = 0.72, size = 1.6) +
    ggplot2::geom_line(data = res$curve_pos, ggplot2::aes(x = .data$x, y = .data$y),
                       inherit.aes = FALSE, linetype = "dashed", linewidth = 0.7, color = "#222222") +
    ggplot2::geom_line(data = res$curve_neg, ggplot2::aes(x = .data$x, y = .data$y),
                       inherit.aes = FALSE, linetype = "dashed", linewidth = 0.7, color = "#222222") +
    ggplot2::scale_color_manual(values = pal, drop = FALSE) +
    ggplot2::labs(
      title = title %||% "Perseus Volcano (FDR + s0 Hyperbolic Curve)",
      subtitle = sprintf("FDR = %.3g | s0 = %.2f | Up: %d | Down: %d | NS: %d",
                         fdr, s0, res$n_up, res$n_down, res$n_ns),
      x = "log2 Fold Change",
      y = sprintf("-log10(%s)", res$params$pval_col),
      color = "Status"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "top")

  n_lbl <- as.integer(label_top)
  if (n_lbl > 0L) {
    sig_df <- df[df$direction != "NS", , drop = FALSE]
    if (nrow(sig_df) > 0L) {
      ord <- order(sig_df$neg_log10_p * abs(sig_df$lfc), decreasing = TRUE)
      top_df <- sig_df[head(ord, n_lbl), , drop = FALSE]
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(
          data = top_df,
          ggplot2::aes(x = .data$lfc, y = .data$neg_log10_p, label = .data$feature),
          inherit.aes = FALSE,
          size = 3.0,
          max.overlaps = 15
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = top_df,
          ggplot2::aes(x = .data$lfc, y = .data$neg_log10_p, label = .data$feature),
          inherit.aes = FALSE,
          size = 2.8,
          vjust = -0.6,
          check_overlap = TRUE
        )
      }
    }
  }
  p
}

# ── PM-03: Left-Shifted Imputation Normal-Distribution Histogram (Perseus) ──
#' Perseus-style left-shifted normal imputation for MNAR missing values
#'
#' For each sample column, draws replacement values from:
#'   N(mean_obs - downshift * sd_obs, (width * sd_obs)^2)
ts_perseus_impute_downshift <- function(expr_mat,
                                        width = 0.3,
                                        downshift = 1.8,
                                        seed = 42L) {
  mat <- as.matrix(expr_mat)
  if (!is.numeric(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
    stop("expr_mat must be a non-empty numeric matrix.", call. = FALSE)
  }
  if (!is.finite(width) || width <= 0) stop("width must be > 0.", call. = FALSE)
  if (!is.finite(downshift)) stop("downshift must be finite.", call. = FALSE)

  set.seed(as.integer(seed))
  was_na <- is.na(mat) | !is.finite(mat)
  imp_mat <- mat
  stats_list <- vector("list", ncol(mat))
  snames <- colnames(mat) %||% paste0("S", seq_len(ncol(mat)))

  for (j in seq_len(ncol(mat))) {
    col_vals <- mat[, j]
    obs <- col_vals[!was_na[, j]]
    mu <- if (length(obs) > 0L) mean(obs) else 0
    sdv <- if (length(obs) > 1L) stats::sd(obs) else 1
    if (!is.finite(sdv) || sdv <= 0) sdv <- 1
    imp_mu <- mu - downshift * sdv
    imp_sd <- width * sdv
    n_miss <- sum(was_na[, j])
    if (n_miss > 0L) {
      imp_mat[was_na[, j], j] <- stats::rnorm(n_miss, mean = imp_mu, sd = imp_sd)
    }
    stats_list[[j]] <- data.frame(
      sample = snames[j],
      n_obs = length(obs),
      n_imputed = n_miss,
      obs_mean = mu,
      obs_sd = sdv,
      imp_mean = imp_mu,
      imp_sd = imp_sd,
      stringsAsFactors = FALSE
    )
  }

  list(
    imputed_mat = imp_mat,
    was_na = was_na,
    stats = do.call(rbind, stats_list),
    params = list(width = width, downshift = downshift, seed = as.integer(seed))
  )
}

#' Plot observed vs left-shifted imputed histogram overlay (Perseus PM-03)
ts_plot_perseus_impute_overlay <- function(expr_mat,
                                           imputed_res = NULL,
                                           width = 0.3,
                                           downshift = 1.8,
                                           sample_col = NULL,
                                           bins = 40L,
                                           title = NULL) {
  if (is.null(imputed_res)) {
    imputed_res <- ts_perseus_impute_downshift(expr_mat, width = width, downshift = downshift)
  }
  mat <- imputed_res$imputed_mat
  was_na <- imputed_res$was_na
  snames <- colnames(mat) %||% paste0("S", seq_len(ncol(mat)))

  if (!is.null(sample_col) && sample_col %in% snames) {
    idx <- match(sample_col, snames)
    vals <- mat[, idx]
    flags <- was_na[, idx]
    sub_lbl <- sprintf("Sample: %s | width = %.2f | downshift = %.2f",
                       sample_col, imputed_res$params$width, imputed_res$params$downshift)
  } else {
    vals <- as.numeric(mat)
    flags <- as.logical(was_na)
    sub_lbl <- sprintf("All samples (n = %d) | width = %.2f | downshift = %.2f",
                       ncol(mat), imputed_res$params$width, imputed_res$params$downshift)
  }

  df <- data.frame(
    intensity = vals,
    source = factor(ifelse(flags, "Imputed (MNAR tail)", "Observed"),
                    levels = c("Observed", "Imputed (MNAR tail)")),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$intensity), , drop = FALSE]
  n_imp <- sum(df$source == "Imputed (MNAR tail)")
  n_obs <- sum(df$source == "Observed")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$intensity, fill = .data$source)) +
    ggplot2::geom_histogram(bins = as.integer(bins), position = "identity", alpha = 0.65, color = "white", linewidth = 0.2) +
    ggplot2::scale_fill_manual(values = c("Observed" = "#4C78A8", "Imputed (MNAR tail)" = "#E45756"), drop = FALSE) +
    ggplot2::labs(
      title = title %||% "Perseus Imputation Overlay (Observed vs Left-Shifted Tail)",
      subtitle = sprintf("%s | Observed: %d | Imputed: %d", sub_lbl, n_obs, n_imp),
      x = "Intensity (log scale)",
      y = "Count",
      fill = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "top")
}

# ── PM-04: Mirror (Butterfly) Plot with Cosine Similarity Readout (GNPS2) ───
#' Align query vs reference feature profiles and compute cosine similarity
ts_gnps_mirror_cosine <- function(query_df,
                                  ref_df,
                                  key_col = "mz",
                                  int_col = "intensity",
                                  tol = 0.02) {
  if (!is.data.frame(query_df) || !is.data.frame(ref_df)) {
    stop("query_df and ref_df must be data.frames.", call. = FALSE)
  }
  qk <- .pg_pick_col(query_df, unique(c(key_col, "mz", "feature", "id")))
  qi <- .pg_pick_col(query_df, unique(c(int_col, "intensity", "value", "score", "log2FoldChange")))
  rk <- .pg_pick_col(ref_df, unique(c(key_col, "mz", "feature", "id")))
  ri <- .pg_pick_col(ref_df, unique(c(int_col, "intensity", "value", "score", "log2FoldChange")))

  q_key <- query_df[[qk]]
  r_key <- ref_df[[rk]]
  q_val <- suppressWarnings(as.numeric(query_df[[qi]]))
  r_val <- suppressWarnings(as.numeric(ref_df[[ri]]))
  q_ok <- is.finite(q_val) & !is.na(q_key)
  r_ok <- is.finite(r_val) & !is.na(r_key)
  q_key <- q_key[q_ok]; q_val <- q_val[q_ok]
  r_key <- r_key[r_ok]; r_val <- r_val[r_ok]

  if (length(q_val) == 0L || length(r_val) == 0L) {
    stop("query_df and ref_df must contain finite numeric intensities.", call. = FALSE)
  }

  # Normalize to max abs = 1 for fair mirrored display
  q_norm <- q_val / max(abs(q_val), 1e-12)
  r_norm <- r_val / max(abs(r_val), 1e-12)

  is_num_key <- is.numeric(q_key) && is.numeric(r_key)
  if (is_num_key) {
    used_r <- logical(length(r_key))
    rows <- list()
    for (i in seq_along(q_key)) {
      diffs <- abs(r_key - q_key[i])
      diffs[used_r] <- Inf
      j <- which.min(diffs)
      if (length(j) == 1L && is.finite(diffs[j]) && diffs[j] <= tol) {
        used_r[j] <- TRUE
        rows[[length(rows) + 1L]] <- data.frame(
          key = q_key[i], query_int = q_norm[i], ref_int = r_norm[j],
          matched = TRUE, stringsAsFactors = FALSE
        )
      } else {
        rows[[length(rows) + 1L]] <- data.frame(
          key = q_key[i], query_int = q_norm[i], ref_int = 0,
          matched = FALSE, stringsAsFactors = FALSE
        )
      }
    }
    unmatched_r <- which(!used_r)
    for (j in unmatched_r) {
      rows[[length(rows) + 1L]] <- data.frame(
        key = r_key[j], query_int = 0, ref_int = r_norm[j],
        matched = FALSE, stringsAsFactors = FALSE
      )
    }
    aligned <- do.call(rbind, rows)
    aligned <- aligned[order(aligned$key), , drop = FALSE]
  } else {
    all_keys <- union(as.character(q_key), as.character(r_key))
    qm <- match(all_keys, as.character(q_key))
    rm <- match(all_keys, as.character(r_key))
    qv <- ifelse(is.na(qm), 0, q_norm[qm])
    rv <- ifelse(is.na(rm), 0, r_norm[rm])
    aligned <- data.frame(
      key = all_keys,
      query_int = qv,
      ref_int = rv,
      matched = !is.na(qm) & !is.na(rm),
      stringsAsFactors = FALSE
    )
  }

  denom <- sqrt(sum(aligned$query_int^2)) * sqrt(sum(aligned$ref_int^2))
  cosine <- if (denom > 0) sum(aligned$query_int * aligned$ref_int) / denom else 0

  list(
    aligned = aligned,
    cosine = as.numeric(cosine),
    n_matched = sum(aligned$matched),
    n_query = length(q_val),
    n_ref = length(r_val),
    is_numeric_key = is_num_key,
    key_col = qk
  )
}

#' Plot GNPS2-style mirror (butterfly) chart with cosine similarity readout
ts_plot_gnps_mirror <- function(mirror_res,
                                title = NULL,
                                query_label = "Query",
                                ref_label = "Reference") {
  df <- mirror_res$aligned
  if (!is.data.frame(df) || nrow(df) == 0L) {
    stop("mirror_res$aligned must be a non-empty data.frame.", call. = FALSE)
  }

  df_long <- rbind(
    data.frame(key = df$key, y = abs(df$query_int), matched = df$matched,
               side = query_label, stringsAsFactors = FALSE),
    data.frame(key = df$key, y = -abs(df$ref_int), matched = df$matched,
               side = ref_label, stringsAsFactors = FALSE)
  )
  df_long$status <- ifelse(df_long$matched, "Matched",
                           ifelse(df_long$side == query_label,
                                  paste0(query_label, " only"),
                                  paste0(ref_label, " only")))

  p <- ggplot2::ggplot(df_long, ggplot2::aes(x = .data$key, y = .data$y, color = .data$status)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$key, y = 0, yend = .data$y), linewidth = 0.8) +
    ggplot2::geom_hline(yintercept = 0, color = "#222222", linewidth = 0.5) +
    ggplot2::scale_color_manual(
      values = stats::setNames(
        c("#2CA02C", "#1F77B4", "#D62728"),
        c("Matched", paste0(query_label, " only"), paste0(ref_label, " only"))
      ),
      drop = FALSE
    ) +
    ggplot2::scale_y_continuous(labels = function(x) sprintf("%.1f", abs(x))) +
    ggplot2::labs(
      title = title %||% "Mirror (Butterfly) Plot",
      subtitle = sprintf("Cosine similarity = %.3f | Matched: %d | %s: %d | %s: %d",
                         mirror_res$cosine, mirror_res$n_matched,
                         query_label, mirror_res$n_query,
                         ref_label, mirror_res$n_ref),
      x = mirror_res$key_col %||% "Feature / m/z",
      y = "Normalized intensity",
      color = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "top")

  if (!isTRUE(mirror_res$is_numeric_key)) {
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
  p
}

# ── PM-14: Multi-Scatter Sample Reproducibility Matrix (Perseus) ────────────
#' Compute pairwise sample correlation matrix and outlier flags
ts_perseus_multiscatter_stats <- function(expr_mat,
                                          method = c("pearson", "spearman"),
                                          z_outlier = 2.0) {
  method <- match.arg(method)
  mat <- as.matrix(expr_mat)
  if (!is.numeric(mat) || nrow(mat) < 3L || ncol(mat) < 2L) {
    stop("expr_mat must be a numeric matrix with at least 3 rows and 2 columns.", call. = FALSE)
  }
  cor_mat <- stats::cor(mat, use = "pairwise.complete.obs", method = method)
  diag(cor_mat) <- NA_real_
  mean_r <- rowMeans(cor_mat, na.rm = TRUE)
  mu <- mean(mean_r, na.rm = TRUE)
  sdv <- stats::sd(mean_r, na.rm = TRUE)
  z <- if (is.finite(sdv) && sdv > 0) (mean_r - mu) / sdv else rep(0, length(mean_r))
  diag(cor_mat) <- 1.0

  summary_df <- data.frame(
    sample = colnames(mat) %||% paste0("S", seq_len(ncol(mat))),
    mean_r = as.numeric(mean_r),
    z_score = as.numeric(z),
    is_outlier = is.finite(z) & (z < -abs(z_outlier)),
    stringsAsFactors = FALSE
  )

  list(cor_mat = cor_mat, summary = summary_df, method = method)
}

#' Plot Perseus-style multi-scatter sample reproducibility matrix
ts_plot_perseus_multiscatter <- function(expr_mat,
                                         method = c("pearson", "spearman"),
                                         max_samples = 8L,
                                         z_outlier = 2.0,
                                         title = NULL) {
  method <- match.arg(method)
  mat <- as.matrix(expr_mat)
  if (ncol(mat) > max_samples) {
    mat <- mat[, seq_len(as.integer(max_samples)), drop = FALSE]
  }
  snames <- colnames(mat) %||% paste0("S", seq_len(ncol(mat)))
  colnames(mat) <- snames
  stats_res <- ts_perseus_multiscatter_stats(mat, method = method, z_outlier = z_outlier)
  cor_mat <- stats_res$cor_mat
  outliers <- stats_res$summary$sample[stats_res$summary$is_outlier]

  df_cor <- expand.grid(row = snames, col = snames, stringsAsFactors = FALSE)
  df_cor$r <- as.numeric(cor_mat[cbind(df_cor$row, df_cor$col)])
  df_cor$row <- factor(df_cor$row, levels = rev(snames))
  df_cor$col <- factor(df_cor$col, levels = snames)
  df_cor$label <- sprintf("%.2f", df_cor$r)
  df_cor$is_diag <- as.character(df_cor$row) == as.character(df_cor$col)
  df_cor$is_outlier <- (as.character(df_cor$row) %in% outliers) |
    (as.character(df_cor$col) %in% outliers)

  sub_txt <- sprintf("Method: %s | Samples: %d | Outliers: %d",
                     method, ncol(mat), length(outliers))
  if (length(outliers) > 0L) {
    sub_txt <- paste0(sub_txt, " (", paste(outliers, collapse = ", "), ")")
  }

  ggplot2::ggplot(df_cor, ggplot2::aes(x = .data$col, y = .data$row, fill = .data$r)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::geom_tile(
      data = df_cor[df_cor$is_outlier & !df_cor$is_diag, , drop = FALSE],
      fill = NA, color = "#D62728", linewidth = 0.9
    ) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.2, color = "#111111") +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#1A9850",
      midpoint = 0.5, limits = c(-1, 1), name = "r"
    ) +
    ggplot2::labs(
      title = title %||% "Sample Reproducibility Matrix (Perseus Multi-Scatter)",
      subtitle = sub_txt,
      x = NULL, y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )
}

# ── A-PM-14: Pattern Hunter Profile-Correlation Barplot (MetaboAnalyst 6.0) ──
#' Preset named profile templates for MetaboAnalyst-style Pattern Hunter
#'
#' @return Named list of preset profile templates (`linear_up`, `linear_down`,
#'   `peak_mid`, `valley_mid`, `late_surge`, `early_drop`).
ts_pattern_hunter_templates <- function() {
  list(
    linear_up = list(
      id = "linear_up",
      label = "Linear Up (1 -> K)",
      weights = c(1, 2, 3, 4, 5)
    ),
    linear_down = list(
      id = "linear_down",
      label = "Linear Down (K -> 1)",
      weights = c(5, 4, 3, 2, 1)
    ),
    peak_mid = list(
      id = "peak_mid",
      label = "Mid-Point Peak",
      weights = c(1, 3, 5, 3, 1)
    ),
    valley_mid = list(
      id = "valley_mid",
      label = "Mid-Point Valley",
      weights = c(5, 3, 1, 3, 5)
    ),
    late_surge = list(
      id = "late_surge",
      label = "Late Surge",
      weights = c(1, 1, 1.5, 3, 5)
    ),
    early_drop = list(
      id = "early_drop",
      label = "Early Drop",
      weights = c(5, 3, 1.5, 1, 1)
    )
  )
}

#' Compute MetaboAnalyst 6.0 Pattern Hunter feature correlations
#'
#' Correlates all features in `expr_mat` against either an ordered/custom
#' pattern template (`mode = "template"`) or a chosen reference feature
#' (`mode = "feature"`), returning Pearson, Spearman, or Kendall statistics
#' with Benjamini-Hochberg FDR adjustment.
#'
#' @param expr_mat Numeric matrix (features x samples) with `nrow >= 2L` and `ncol >= 3L`.
#' @param groups Optional sample group vector of length `ncol(expr_mat)`.
#' @param mode `"template"` or `"feature"`.
#' @param target_feature Feature name in `rownames(expr_mat)` when `mode = "feature"`.
#' @param pattern_vec Optional numeric vector (or delimited numeric string) of
#'   length `nlevels(groups)` or `ncol(expr_mat)` when `mode = "template"`.
#' @param preset Preset template name from `ts_pattern_hunter_templates()`.
#' @param method `"pearson"`, `"spearman"`, or `"kendall"`.
#' @param top_n Positive integer count of top features for `$top_table`.
#' @return List with `table`, `top_table`, `mode`, `method`, `preset`,
#'   `pattern_used`, `target_feature`, `n_features_tested`, `n_valid`, `n_samples`.
ts_pattern_hunter_correlate <- function(expr_mat,
                                        groups = NULL,
                                        mode = c("template", "feature"),
                                        target_feature = NULL,
                                        pattern_vec = NULL,
                                        preset = "linear_up",
                                        method = c("pearson", "spearman", "kendall"),
                                        top_n = 25L) {
  if (is.null(expr_mat) || (!is.matrix(expr_mat) && !is.data.frame(expr_mat))) {
    stop(errorCondition(
      paste0("expr_mat doit être une matrice ou un data.frame numérique non vide."),
      class = "pattern_hunter_error"
    ))
  }
  mat <- as.matrix(expr_mat)
  if (!is.numeric(mat) || nrow(mat) < 2L || ncol(mat) < 3L) {
    stop(errorCondition(
      paste0("expr_mat doit être une matrice numérique avec au moins 2 variables et 3 échantillons."),
      class = "pattern_hunter_error"
    ))
  }

  if (!is.character(mode) || length(mode) == 0L || is.na(mode[1L]) ||
      !(mode[1L] %in% c("template", "feature"))) {
    stop(errorCondition(
      paste0("Mode Pattern Hunter invalide : '", as.character(mode)[1L],
             "' (attendu : 'template' ou 'feature')."),
      class = "pattern_hunter_error"
    ))
  }
  mode <- mode[1L]

  if (!is.character(method) || length(method) == 0L || is.na(method[1L]) ||
      !(method[1L] %in% c("pearson", "spearman", "kendall"))) {
    stop(errorCondition(
      paste0("Méthode de corrélation invalide : '", as.character(method)[1L],
             "' (attendu : 'pearson', 'spearman' ou 'kendall')."),
      class = "pattern_hunter_error"
    ))
  }
  method <- method[1L]

  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) || top_n < 1L) {
    stop(errorCondition(
      paste0("top_n doit être un entier positif (>= 1)."),
      class = "pattern_hunter_error"
    ))
  }
  top_n_int <- as.integer(top_n)

  rnames <- rownames(mat)
  if (identical(mode, "feature")) {
    if (is.null(rnames) || !is.character(target_feature) || length(target_feature) != 1L ||
        is.na(target_feature) || !nzchar(target_feature) || !(target_feature %in% rnames)) {
      stop(errorCondition(
        paste0("La variable cible '", paste(as.character(target_feature), collapse = ""),
               "' est introuvable dans rownames(expr_mat)."),
        class = "pattern_hunter_error"
      ))
    }
    target_idx <- match(target_feature, rnames)
    target_vec <- as.numeric(mat[target_idx, ])
    ok_t <- is.finite(target_vec)
    if (sum(ok_t) < 3L || length(unique(target_vec[ok_t])) < 2L) {
      stop(errorCondition(
        paste0("La variable cible '", target_feature,
               "' possède moins de 3 valeurs finies ou une variance nulle."),
        class = "pattern_hunter_error"
      ))
    }
    cand_idx <- setdiff(seq_len(nrow(mat)), target_idx)
    cand_names <- rnames[cand_idx]
    preset_used <- NULL
  } else {
    if (is.null(rnames)) {
      rnames <- paste0("F", seq_len(nrow(mat)))
      rownames(mat) <- rnames
    }
    cand_idx <- seq_len(nrow(mat))
    cand_names <- rnames

    parsed_pat <- NULL
    if (!is.null(pattern_vec)) {
      if (is.numeric(pattern_vec)) {
        parsed_pat <- as.numeric(pattern_vec)
      } else if (is.character(pattern_vec) && length(pattern_vec) == 1L && nzchar(trimws(pattern_vec))) {
        txt_pat <- trimws(pattern_vec)
        toks <- if (grepl("[,;[:space:]]", txt_pat)) {
          strsplit(txt_pat, "\\s*[,;[:space:]]+\\s*")[[1L]]
        } else {
          strsplit(txt_pat, "(?<=[0-9.])-(?=[0-9.])", perl = TRUE)[[1L]]
        }
        toks <- toks[nzchar(toks)]
        parsed_pat <- suppressWarnings(as.numeric(toks))
      } else {
        stop(errorCondition(
          paste0("pattern_vec doit être un vecteur numérique fini."),
          class = "pattern_hunter_error"
        ))
      }
      if (length(parsed_pat) < 2L || any(!is.finite(parsed_pat))) {
        stop(errorCondition(
          paste0("pattern_vec doit contenir au moins 2 valeurs numériques finies."),
          class = "pattern_hunter_error"
        ))
      }
    }

    if (!is.null(groups)) {
      if (length(groups) != ncol(mat)) {
        stop(errorCondition(
          paste0("La longueur de groups (", length(groups),
                 ") doit correspondre à ncol(expr_mat) (", ncol(mat), ")."),
          class = "pattern_hunter_error"
        ))
      }
      grp_f <- if (is.factor(groups)) {
        droplevels(groups)
      } else {
        factor(as.character(groups), levels = unique(as.character(groups[!is.na(groups)])))
      }
      k_grp <- nlevels(grp_f)
      if (k_grp < 2L) {
        stop(errorCondition(
          paste0("groups doit contenir au moins 2 niveaux distincts."),
          class = "pattern_hunter_error"
        ))
      }
      if (!is.null(parsed_pat)) {
        if (length(parsed_pat) == k_grp) {
          target_vec <- parsed_pat[as.integer(grp_f)]
        } else if (length(parsed_pat) == ncol(mat)) {
          target_vec <- parsed_pat
        } else {
          stop(errorCondition(
            paste0("La longueur de pattern_vec (", length(parsed_pat),
                   ") doit correspondre au nombre de groupes (", k_grp,
                   ") ou d'échantillons (", ncol(mat), ")."),
            class = "pattern_hunter_error"
          ))
        }
        preset_used <- NULL
      } else {
        templates <- ts_pattern_hunter_templates()
        if (!is.character(preset) || length(preset) != 1L || is.na(preset) ||
            !(preset %in% names(templates))) {
          stop(errorCondition(
            paste0("Modèle prédéfini inconnu : '", paste(as.character(preset), collapse = ""),
                   "'."),
            class = "pattern_hunter_error"
          ))
        }
        anchor <- templates[[preset]]$weights
        grp_w <- stats::approx(
          x = seq(0, 1, length.out = length(anchor)),
          y = anchor,
          xout = seq(0, 1, length.out = k_grp)
        )$y
        target_vec <- grp_w[as.integer(grp_f)]
        preset_used <- preset
      }
    } else {
      if (!is.null(parsed_pat)) {
        if (length(parsed_pat) != ncol(mat)) {
          stop(errorCondition(
            paste0("Sans groups, la longueur de pattern_vec (", length(parsed_pat),
                   ") doit être égale à ncol(expr_mat) (", ncol(mat), ")."),
            class = "pattern_hunter_error"
          ))
        }
        target_vec <- parsed_pat
        preset_used <- NULL
      } else {
        templates <- ts_pattern_hunter_templates()
        if (!is.character(preset) || length(preset) != 1L || is.na(preset) ||
            !(preset %in% names(templates))) {
          stop(errorCondition(
            paste0("Modèle prédéfini inconnu : '", paste(as.character(preset), collapse = ""),
                   "'."),
            class = "pattern_hunter_error"
          ))
        }
        anchor <- templates[[preset]]$weights
        target_vec <- stats::approx(
          x = seq(0, 1, length.out = length(anchor)),
          y = anchor,
          xout = seq(0, 1, length.out = ncol(mat))
        )$y
        preset_used <- preset
      }
    }

    ok_t <- is.finite(target_vec)
    if (sum(ok_t) < 3L || length(unique(target_vec[ok_t])) < 2L) {
      stop(errorCondition(
        paste0("Le profil cible possède moins de 3 valeurs finies ou une variance nulle."),
        class = "pattern_hunter_error"
      ))
    }
  }

  n_cand <- length(cand_idx)
  cor_vals <- rep(NA_real_, n_cand)
  p_vals <- rep(NA_real_, n_cand)
  n_pairs <- integer(n_cand)

  for (k in seq_len(n_cand)) {
    row_v <- as.numeric(mat[cand_idx[k], ])
    ok <- is.finite(row_v) & is.finite(target_vec)
    n_ok <- sum(ok)
    n_pairs[k] <- n_ok
    if (n_ok < 3L) next
    xv <- row_v[ok]
    yv <- target_vec[ok]
    if (length(unique(xv)) < 2L || length(unique(yv)) < 2L) next
    sdx <- stats::sd(xv)
    sdy <- stats::sd(yv)
    if (!is.finite(sdx) || sdx <= 0 || !is.finite(sdy) || sdy <= 0) next

    ct <- tryCatch(
      suppressWarnings(stats::cor.test(xv, yv, method = method)),
      error = function(e) NULL
    )
    if (!is.null(ct) && is.finite(ct$estimate)) {
      cor_vals[k] <- as.numeric(ct$estimate)
      p_vals[k] <- if (is.finite(ct$p.value)) as.numeric(ct$p.value) else NA_real_
    }
  }

  fdr_vals <- rep(NA_real_, n_cand)
  ok_p <- is.finite(p_vals)
  if (any(ok_p)) {
    fdr_vals[ok_p] <- stats::p.adjust(p_vals[ok_p], method = "BH")
  }

  abs_cor <- abs(cor_vals)
  direction <- ifelse(
    is.na(cor_vals),
    NA_character_,
    ifelse(cor_vals >= 0, "Positive", "Negative")
  )

  out_df <- data.frame(
    feature = cand_names,
    cor = cor_vals,
    abs_cor = abs_cor,
    p_val = p_vals,
    fdr = fdr_vals,
    n_pairs = n_pairs,
    direction = direction,
    stringsAsFactors = FALSE
  )

  ord <- order(-out_df$abs_cor, out_df$fdr, out_df$p_val, -out_df$cor, out_df$feature, na.last = TRUE)
  out_df <- out_df[ord, , drop = FALSE]
  rownames(out_df) <- NULL

  list(
    table = out_df,
    top_table = utils::head(out_df, top_n_int),
    mode = mode,
    method = method,
    preset = preset_used,
    pattern_used = as.numeric(target_vec),
    target_feature = if (identical(mode, "feature")) target_feature else NULL,
    n_features_tested = nrow(out_df),
    n_valid = sum(is.finite(out_df$cor)),
    n_samples = ncol(mat)
  )
}

#' Plot MetaboAnalyst 6.0-style diverging Pattern Hunter correlation barplot
#'
#' @param ph_res Result list from `ts_pattern_hunter_correlate()`.
#' @param top_n Positive integer max number of top features to display.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_pattern_hunter <- function(ph_res,
                                   top_n = 25L,
                                   title = NULL) {
  if (!is.list(ph_res) || !is.data.frame(ph_res$table) ||
      !all(c("feature", "cor", "fdr") %in% colnames(ph_res$table))) {
    stop(errorCondition(
      paste0("ph_res doit être une liste valide issue de ts_pattern_hunter_correlate()."),
      class = "pattern_hunter_error"
    ))
  }
  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) || top_n < 1L) {
    stop(errorCondition(
      paste0("top_n doit être un entier positif (>= 1)."),
      class = "pattern_hunter_error"
    ))
  }
  top_n_int <- as.integer(top_n)

  df <- ph_res$table
  df <- df[is.finite(df$cor), , drop = FALSE]
  if (nrow(df) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text", x = 0, y = 0,
          label = "No valid feature correlations available",
          size = 4, color = "#64748B"
        ) +
        ggplot2::labs(title = title %||% "Pattern Hunter — Profile Correlation") +
        ggplot2::theme_void(base_size = 11)
    )
  }

  ord <- order(-abs(df$cor), df$fdr, df$feature, na.last = TRUE)
  df_top <- utils::head(df[ord, , drop = FALSE], top_n_int)
  df_top$direction <- factor(
    ifelse(df_top$cor >= 0, "Positive", "Negative"),
    levels = c("Positive", "Negative")
  )
  df_top$feature_fac <- factor(df_top$feature, levels = rev(df_top$feature))
  df_top$lbl <- sprintf(
    "r=%.2f (FDR=%.2g)",
    df_top$cor,
    ifelse(is.finite(df_top$fdr), df_top$fdr, 1)
  )
  df_top$hjust_val <- ifelse(df_top$cor >= 0, -0.06, 1.06)

  x_min <- if (any(df_top$cor < 0)) min(-0.15, min(df_top$cor) - 0.50) else -0.05
  x_max <- if (any(df_top$cor >= 0)) max(0.15, max(df_top$cor) + 0.50) else 0.05

  mode_lbl <- ph_res$mode %||% "template"
  method_lbl <- ph_res$method %||% "pearson"
  default_title <- if (identical(mode_lbl, "feature") && !is.null(ph_res$target_feature)) {
    sprintf("Pattern Hunter — Correlated with %s", ph_res$target_feature)
  } else if (!is.null(ph_res$preset)) {
    sprintf("Pattern Hunter — %s", ph_res$preset)
  } else {
    "Pattern Hunter — Profile Correlation"
  }

  ggplot2::ggplot(
    df_top,
    ggplot2::aes(x = .data$cor, y = .data$feature_fac, fill = .data$direction)
  ) +
    ggplot2::geom_col(width = 0.72, alpha = 0.92) +
    ggplot2::geom_vline(xintercept = 0, color = "#334155", linewidth = 0.5) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$lbl, hjust = .data$hjust_val),
      size = 2.9,
      color = "#1E293B"
    ) +
    ggplot2::scale_fill_manual(
      values = c("Positive" = "#E11D48", "Negative" = "#2563EB"),
      drop = FALSE
    ) +
    ggplot2::coord_cartesian(xlim = c(x_min, x_max), clip = "off") +
    ggplot2::labs(
      title = title %||% default_title,
      subtitle = sprintf("Mode: %s | Method: %s | Top %d / %d valid features",
                         mode_lbl, method_lbl, nrow(df_top), nrow(df)),
      x = sprintf("Correlation (%s r)", method_lbl),
      y = NULL,
      fill = "Direction"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.major.y = ggplot2::element_blank()
    )
}
