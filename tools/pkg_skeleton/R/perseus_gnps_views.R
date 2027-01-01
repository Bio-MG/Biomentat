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

# ── Helper: typed error condition for Wave 1 PM additions ────────────────────
.pg_stop <- function(msg, cls = "perseus_gnps_error") {
  errorCondition(msg, class = c(cls, "perseus_gnps_error"))
}

# ── PM-01: Interactive Matrix-Processing Workflow DAG (Perseus) ──────────────
#' Create a new non-destructive matrix-processing workflow DAG (PM-01)
#'
#' Initializes a Perseus-style branching provenance tree rooted at `"root"`.
#'
#' @param name Non-empty workflow label.
#' @param data_summary Optional short description of the starting matrix.
#' @return S3 object of class `c("ts_matrix_dag", "list")`.
ts_matrix_dag_new <- function(name = "matrix_workflow", data_summary = "") {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(trimws(name))) {
    stop(.pg_stop("name must be a non-empty character string.", "matrix_dag_error"))
  }
  sum_txt <- if (is.null(data_summary) || length(data_summary) == 0L || is.na(data_summary[1L])) {
    ""
  } else {
    as.character(data_summary[1L])
  }
  ts_now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  root_node <- list(
    step_id = "root",
    parent_id = NA_character_,
    op = "input",
    params = list(),
    summary = sum_txt,
    depth = 0L,
    branch_id = "root",
    created_utc = ts_now
  )
  structure(
    list(
      name = trimws(name),
      root_id = "root",
      nodes = list(root = root_node),
      edges = data.frame(
        from = character(0),
        to = character(0),
        op = character(0),
        stringsAsFactors = FALSE
      ),
      created_utc = ts_now
    ),
    class = c("ts_matrix_dag", "list")
  )
}

.pg_dag_validate <- function(dag) {
  if (!inherits(dag, "ts_matrix_dag") || !is.list(dag) ||
      !is.list(dag$nodes) || length(dag$nodes) == 0L ||
      !is.data.frame(dag$edges)) {
    stop(.pg_stop("dag must be a valid ts_matrix_dag object.", "matrix_dag_error"))
  }
  invisible(dag)
}

#' Add a branching processing step to a matrix workflow DAG (PM-01)
#'
#' Allows forking multiple child steps from any existing node while rejecting
#' duplicate `step_id` values or missing `parent_id` references.
#'
#' @param dag A `ts_matrix_dag` object from [ts_matrix_dag_new()].
#' @param parent_id Existing node identifier to branch from.
#' @param step_id Unique identifier for the new step.
#' @param op Operation name (e.g. `"log2"`, `"filter"`, `"impute"`, `"normalize"`).
#' @param params Optional named list of operation parameters.
#' @param summary Optional short description of the output matrix.
#' @return Updated `ts_matrix_dag` object (immutable copy).
ts_matrix_dag_add_step <- function(dag,
                                   parent_id,
                                   step_id,
                                   op,
                                   params = list(),
                                   summary = "") {
  .pg_dag_validate(dag)
  if (!is.character(parent_id) || length(parent_id) != 1L ||
      is.na(parent_id) || !nzchar(trimws(parent_id))) {
    stop(.pg_stop("parent_id must be a non-empty character string.", "matrix_dag_error"))
  }
  parent_id <- trimws(parent_id)
  if (!(parent_id %in% names(dag$nodes))) {
    stop(.pg_stop(sprintf("parent_id '%s' does not exist in DAG.", parent_id), "matrix_dag_error"))
  }
  if (!is.character(step_id) || length(step_id) != 1L ||
      is.na(step_id) || !nzchar(trimws(step_id))) {
    stop(.pg_stop("step_id must be a non-empty character string.", "matrix_dag_error"))
  }
  step_id <- trimws(step_id)
  if (step_id %in% names(dag$nodes)) {
    stop(.pg_stop(sprintf("Duplicate step_id '%s' already exists in DAG.", step_id), "matrix_dag_error"))
  }
  if (!is.character(op) || length(op) != 1L || is.na(op) || !nzchar(trimws(op))) {
    stop(.pg_stop("op must be a non-empty character string.", "matrix_dag_error"))
  }
  op <- trimws(op)
  if (is.null(params)) params <- list()
  if (!is.list(params)) {
    stop(.pg_stop("params must be a list or NULL.", "matrix_dag_error"))
  }
  sum_txt <- if (is.null(summary) || length(summary) == 0L || is.na(summary[1L])) {
    ""
  } else {
    as.character(summary[1L])
  }

  parent_node <- dag$nodes[[parent_id]]
  existing_children <- sum(dag$edges$from == parent_id)
  branch_id <- if (identical(parent_id, dag$root_id) || existing_children >= 1L) {
    step_id
  } else {
    parent_node$branch_id
  }

  new_node <- list(
    step_id = step_id,
    parent_id = parent_id,
    op = op,
    params = params,
    summary = sum_txt,
    depth = as.integer(parent_node$depth) + 1L,
    branch_id = branch_id,
    created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  dag$nodes[[step_id]] <- new_node
  dag$edges <- rbind(
    dag$edges,
    data.frame(from = parent_id, to = step_id, op = op, stringsAsFactors = FALSE)
  )
  rownames(dag$edges) <- NULL
  dag
}

#' Return root-to-node lineage path in a matrix workflow DAG (PM-01)
#'
#' @param dag A `ts_matrix_dag` object.
#' @param node_id Target node identifier.
#' @return Character vector of `step_id`s ordered from root to `node_id`.
ts_matrix_dag_lineage <- function(dag, node_id) {
  .pg_dag_validate(dag)
  if (!is.character(node_id) || length(node_id) != 1L ||
      is.na(node_id) || !(node_id %in% names(dag$nodes))) {
    stop(.pg_stop(sprintf("node_id '%s' does not exist in DAG.",
                          paste(as.character(node_id), collapse = "")),
                  "matrix_dag_error"))
  }
  path <- character(0)
  cur <- node_id
  visited <- character(0)
  while (!is.na(cur) && nzchar(cur)) {
    if (cur %in% visited) {
      stop(.pg_stop("Cycle detected in matrix DAG.", "matrix_dag_error"))
    }
    visited <- c(visited, cur)
    path <- c(cur, path)
    cur <- dag$nodes[[cur]]$parent_id
  }
  path
}

#' Return nodes table of a matrix workflow DAG (PM-01)
#'
#' @param dag A `ts_matrix_dag` object.
#' @return A `data.frame` describing all nodes in the DAG.
ts_matrix_dag_nodes <- function(dag) {
  .pg_dag_validate(dag)
  ids <- names(dag$nodes)
  rows <- lapply(ids, function(id) {
    nd <- dag$nodes[[id]]
    data.frame(
      step_id = nd$step_id,
      parent_id = nd$parent_id,
      op = nd$op,
      summary = nd$summary,
      depth = as.integer(nd$depth),
      branch_id = nd$branch_id,
      n_children = as.integer(sum(dag$edges$from == id)),
      n_params = as.integer(length(nd$params)),
      created_utc = nd$created_utc,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Return edges table of a matrix workflow DAG (PM-01)
#'
#' @param dag A `ts_matrix_dag` object.
#' @return A `data.frame` with columns `from`, `to`, `op`.
ts_matrix_dag_edges <- function(dag) {
  .pg_dag_validate(dag)
  out <- dag$edges[, c("from", "to", "op"), drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Plot a Perseus-style branching matrix workflow DAG (PM-01)
#'
#' @param dag A `ts_matrix_dag` object.
#' @param highlight_id Optional node identifier whose root-to-node lineage is highlighted.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_matrix_dag <- function(dag, highlight_id = NULL, title = NULL) {
  .pg_dag_validate(dag)
  nodes_df <- ts_matrix_dag_nodes(dag)
  edges_df <- ts_matrix_dag_edges(dag)

  lineage_ids <- character(0)
  if (!is.null(highlight_id)) {
    lineage_ids <- ts_matrix_dag_lineage(dag, highlight_id)
  }

  # Deterministic post-order tree layout: leaves get sequential integer y,
  # parents center at mean(y of children).
  children_map <- split(edges_df$to, edges_df$from)
  y_pos <- numeric(0)
  next_y <- 1.0
  assign_y <- function(nid) {
    ch <- children_map[[nid]]
    if (is.null(ch) || length(ch) == 0L) {
      y_pos[[nid]] <<- next_y
      next_y <<- next_y + 1.0
      return(y_pos[[nid]])
    }
    cy <- vapply(ch, assign_y, numeric(1))
    y_pos[[nid]] <<- mean(cy)
    y_pos[[nid]]
  }
  assign_y(dag$root_id)

  nodes_df$x <- as.numeric(nodes_df$depth)
  nodes_df$y <- as.numeric(y_pos[nodes_df$step_id])
  nodes_df$label <- ifelse(
    nzchar(nodes_df$op) & nodes_df$step_id != "root",
    sprintf("%s\n(%s)", nodes_df$step_id, nodes_df$op),
    nodes_df$step_id
  )
  nodes_df$in_lineage <- nodes_df$step_id %in% lineage_ids
  nodes_df$is_highlight <- if (!is.null(highlight_id)) {
    nodes_df$step_id == highlight_id
  } else {
    rep(FALSE, nrow(nodes_df))
  }

  if (nrow(edges_df) > 0L) {
    pos_idx_from <- match(edges_df$from, nodes_df$step_id)
    pos_idx_to <- match(edges_df$to, nodes_df$step_id)
    edges_df$x <- nodes_df$x[pos_idx_from]
    edges_df$y <- nodes_df$y[pos_idx_from]
    edges_df$xend <- nodes_df$x[pos_idx_to]
    edges_df$yend <- nodes_df$y[pos_idx_to]
    edges_df$in_lineage <- (edges_df$from %in% lineage_ids) & (edges_df$to %in% lineage_ids)
  }

  p <- ggplot2::ggplot()
  if (nrow(edges_df) > 0L) {
    ed_bg <- edges_df[!edges_df$in_lineage, , drop = FALSE]
    ed_hi <- edges_df[edges_df$in_lineage, , drop = FALSE]
    if (nrow(ed_bg) > 0L) {
      p <- p + ggplot2::geom_segment(
        data = ed_bg,
        ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
        color = "#94A3B8", linewidth = 0.7,
        arrow = ggplot2::arrow(length = ggplot2::unit(0.16, "cm"), type = "closed")
      )
    }
    if (nrow(ed_hi) > 0L) {
      p <- p + ggplot2::geom_segment(
        data = ed_hi,
        ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
        color = "#0F172A", linewidth = 1.35,
        arrow = ggplot2::arrow(length = ggplot2::unit(0.18, "cm"), type = "closed")
      )
    }
  }

  p <- p +
    ggplot2::geom_point(
      data = nodes_df,
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$branch_id),
      shape = 21, size = 6.5, color = ifelse(nodes_df$in_lineage, "#0F172A", "#475569"),
      stroke = ifelse(nodes_df$is_highlight, 1.8, ifelse(nodes_df$in_lineage, 1.2, 0.7))
    ) +
    ggplot2::geom_text(
      data = nodes_df,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      vjust = -1.15, size = 3.0, color = "#0F172A",
      fontface = ifelse(nodes_df$is_highlight, "bold", "plain")
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.22, 0.25))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.25, 0.35))) +
    ggplot2::labs(
      title = title %||% sprintf("Matrix Processing DAG — %s", dag$name),
      subtitle = sprintf("Nodes: %d | Edges: %d%s",
                         nrow(nodes_df), nrow(edges_df),
                         if (!is.null(highlight_id)) sprintf(" | Highlight: %s", highlight_id) else ""),
      x = "Processing Depth",
      y = NULL,
      fill = "Branch"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank()
    )
  p
}

# ── PM-05: Guided Processing Wizard (mzwizard concept) ───────────────────────
#' Recommend deterministic processing parameters for an omics matrix (PM-05)
#'
#' Clean-room `mzwizard`-style rule engine returning transform, normalization,
#' filtering, imputation, and statistical test recommendations with concise
#' rationales tailored to modality, sample count, missingness, QC pool, and design.
#'
#' @param modality Omics modality (`"proteomics"`, `"metabolomics"`, `"lipidomics"`,
#'   `"transcriptomics"`, or common aliases such as `"dia"`, `"dda"`, `"lfq"`, `"tmt"`, `"lcms"`, `"rnaseq"`).
#' @param n_samples Integer total sample count (`>= 2`).
#' @param missing_pct Overall missing-value percentage in `[0, 100]`.
#' @param has_qc_pool Logical; whether pooled QC injections are present.
#' @param design Experimental design (`"two_group"`, `"multi_group"`, `"paired"`,
#'   `"time_series"`, `"continuous"`, or `"single_group"`).
#' @return Named list of recommendations plus `$warnings` and `$steps_summary`.
ts_processing_wizard_params <- function(modality,
                                        n_samples,
                                        missing_pct,
                                        has_qc_pool = FALSE,
                                        design = "two_group") {
  if (!is.character(modality) || length(modality) != 1L || is.na(modality) || !nzchar(trimws(modality))) {
    stop(.pg_stop("modality must be a non-empty character string.", "processing_wizard_error"))
  }
  mod_raw <- tolower(trimws(modality))
  mod_norm <- switch(
    mod_raw,
    proteomics = "proteomics",
    dia = "proteomics",
    dda = "proteomics",
    lfq = "proteomics",
    tmt = "proteomics",
    metabolomics = "metabolomics",
    metab = "metabolomics",
    lcms = "metabolomics",
    gcms = "metabolomics",
    lipidomics = "lipidomics",
    lipid = "lipidomics",
    transcriptomics = "transcriptomics",
    rnaseq = "transcriptomics",
    bulk = "transcriptomics",
    NULL
  )
  if (is.null(mod_norm)) {
    stop(.pg_stop(sprintf("Unsupported modality '%s'.", modality), "processing_wizard_error"))
  }

  if (!is.numeric(n_samples) || length(n_samples) != 1L || !is.finite(n_samples) || n_samples < 2) {
    stop(.pg_stop("n_samples must be a finite numeric value >= 2.", "processing_wizard_error"))
  }
  n_samp <- as.integer(round(n_samples))

  if (!is.numeric(missing_pct) || length(missing_pct) != 1L || !is.finite(missing_pct) ||
      missing_pct < 0 || missing_pct > 100) {
    stop(.pg_stop("missing_pct must be a finite numeric value in [0, 100].", "processing_wizard_error"))
  }
  miss_p <- as.numeric(missing_pct)

  if (!is.logical(has_qc_pool) || length(has_qc_pool) != 1L || is.na(has_qc_pool)) {
    stop(.pg_stop("has_qc_pool must be a single non-NA logical value.", "processing_wizard_error"))
  }
  qc_pool <- isTRUE(has_qc_pool)

  valid_designs <- c("two_group", "multi_group", "paired", "time_series", "continuous", "single_group")
  if (!is.character(design) || length(design) != 1L || is.na(design) ||
      !(tolower(trimws(design)) %in% valid_designs)) {
    stop(.pg_stop(sprintf("design must be one of: %s.", paste(valid_designs, collapse = ", ")),
                  "processing_wizard_error"))
  }
  des_norm <- tolower(trimws(design))

  # 1. Transform
  log_rec <- if (identical(mod_norm, "transcriptomics")) {
    list(apply = TRUE, method = "log2_cpm_or_vst",
         rationale = "Stabilizes count-scale mean-variance dependence prior to linear modeling.")
  } else {
    list(apply = TRUE, method = "log2",
         rationale = "Stabilizes heteroscedastic MS intensities and symmetrizes fold-change distributions.")
  }

  # 2. Normalization
  norm_rec <- if (identical(mod_norm, "transcriptomics")) {
    list(method = "tmm_or_deseq2_size_factor", qc_drift_correction = FALSE,
         rationale = "Accounts for sequencing depth and compositional library-size bias.")
  } else if (qc_pool && mod_norm %in% c("metabolomics", "lipidomics")) {
    list(method = "pqn_plus_qc_lowess", qc_drift_correction = TRUE,
         rationale = "Uses pooled QC injections to remove run-order signal drift, then PQN for sample dilution.")
  } else if (qc_pool && identical(mod_norm, "proteomics") && n_samp >= 12L) {
    list(method = "median_centering_plus_qc_lowess", qc_drift_correction = TRUE,
         rationale = "Combines sample median centering with QC-LOWESS correction for long proteomics queues.")
  } else if (identical(mod_norm, "proteomics")) {
    if (n_samp >= 20L) {
      list(method = "quantile", qc_drift_correction = FALSE,
           rationale = "Larger proteomics cohort (n >= 20) benefits from full distribution alignment.")
    } else {
      list(method = "median_centering", qc_drift_correction = FALSE,
           rationale = "Robust to outliers and preserves variance structure in small/moderate proteomics cohorts.")
    }
  } else {
    if (n_samp >= 6L) {
      list(method = "pqn", qc_drift_correction = FALSE,
           rationale = "Probabilistic Quotient Normalization adjusts sample-specific dilution without QC pools.")
    } else {
      list(method = "tic_median", qc_drift_correction = FALSE,
           rationale = "Simple total-intensity / median scaling avoids unstable quotient estimates at very small n.")
    }
  }

  # 3. Feature Filtering
  min_valid_frac <- if (n_samp <= 6L) {
    0.67
  } else if (miss_p >= 40) {
    0.50
  } else if (miss_p >= 15) {
    0.60
  } else {
    0.70
  }
  filt_rec <- list(
    min_valid_fraction = min_valid_frac,
    max_missing_pct = round(100 * (1 - min_valid_frac), 1),
    remove_zero_var = TRUE,
    rationale = sprintf(
      "Retain features observed in >= %.0f%% of samples (adapted to n=%d and %.1f%% missingness) and drop zero-variance rows.",
      100 * min_valid_frac, n_samp, miss_p
    )
  )

  # 4. Imputation
  imp_rec <- if (miss_p == 0) {
    list(method = "none", params = list(),
         rationale = "Matrix is complete; no imputation required.")
  } else if (miss_p > 50) {
    list(method = "none_or_presence_absence", params = list(),
         rationale = "Extreme missingness (>50%) makes continuous imputation unreliable; consider presence/absence testing.")
  } else if (identical(mod_norm, "proteomics") && miss_p >= 10) {
    list(method = "left_shifted_normal", params = list(width = 0.3, downshift = 1.8),
         rationale = "Proteomics missingness >= 10% is typically MNAR below the detection limit; Perseus-style tail draw fits best.")
  } else if (mod_norm %in% c("metabolomics", "lipidomics") && miss_p >= 15) {
    list(method = "lod_half_min", params = list(factor = 0.5),
         rationale = "Replaces below-LOD dropouts conservatively at half the minimum observed feature intensity.")
  } else if (n_samp >= 10L) {
    k_val <- min(10L, max(3L, as.integer(floor(n_samp / 3L))))
    list(method = "knn", params = list(k = k_val),
         rationale = sprintf("Low/moderate missingness with n >= 10 suits kNN imputation (k=%d) preserving local correlations.", k_val))
  } else {
    list(method = "min_det_or_median", params = list(quantile = 0.01),
         rationale = "Conservative deterministic fallback suited to small sample counts (n < 10).")
  }

  # 5. Statistical test
  stat_rec <- switch(
    des_norm,
    two_group = list(method = "moderated_ttest",
                     rationale = "Empirical Bayes moderation stabilizes variance estimates for two-group contrasts."),
    multi_group = list(method = "limma_anova",
                       rationale = "Global moderated F-test across groups followed by BH-adjusted pairwise contrasts."),
    paired = list(method = "paired_moderated_ttest",
                  rationale = "Blocking by subject removes inter-individual baseline variance."),
    time_series = list(method = "spline_or_trend_lm",
                       rationale = "Models smooth temporal trajectories rather than isolated pairwise timepoints."),
    continuous = list(method = "linear_regression",
                      rationale = "Tests continuous covariate slopes directly without artificial binning."),
    single_group = list(method = "descriptive_only",
                        rationale = "Single-group cohort supports QC, clustering, and ranking without differential testing.")
  )

  # Warnings
  warns <- character(0)
  if (n_samp < 6L) {
    warns <- c(warns, "Small cohort (n < 6): statistical power is limited; interpret nominal p-values cautiously.")
  }
  if (miss_p > 40) {
    warns <- c(warns, sprintf("High missingness (%.1f%%): inspect MNAR vs MAR diagnostic before differential analysis.", miss_p))
  }
  if (!qc_pool && mod_norm %in% c("metabolomics", "lipidomics") && n_samp >= 20L) {
    warns <- c(warns, "No QC pool supplied for a large LC-MS queue (n >= 20): signal drift cannot be directly estimated.")
  }

  steps_summary <- data.frame(
    step = c("transform", "normalization", "filtering", "imputation", "stat_test"),
    recommendation = c(log_rec$method, norm_rec$method,
                       sprintf("min_valid >= %.0f%%", 100 * filt_rec$min_valid_fraction),
                       imp_rec$method, stat_rec$method),
    rationale = c(log_rec$rationale, norm_rec$rationale, filt_rec$rationale,
                  imp_rec$rationale, stat_rec$rationale),
    stringsAsFactors = FALSE
  )

  list(
    modality = mod_norm,
    n_samples = n_samp,
    missing_pct = miss_p,
    has_qc_pool = qc_pool,
    design = des_norm,
    log_transform = log_rec,
    normalization = norm_rec,
    filtering = filt_rec,
    imputation = imp_rec,
    stat_test = stat_rec,
    warnings = warns,
    steps_summary = steps_summary
  )
}

# ── PM-06: Single-Sample Acquisition QC Strip (DIA-NN concept) ───────────────
#' Summarize single-sample acquisition QC metrics with robust z-scores (PM-06)
#'
#' Computes median/MAD robust z-scores across acquisition runs (e.g. DIA-NN
#' `Total.Quantity`, `FWHM`, `Precursors.Identified`) and flags low-injection,
#' drift, and outlier runs.
#'
#' @param qc_df Data frame with one row per acquisition run.
#' @param sample_col Column name containing sample/run identifiers.
#' @param metric_cols Character vector of numeric metric columns. If `NULL`,
#'   auto-detects numeric columns prioritizing DIA-NN QC metrics.
#' @param z_thresh Positive numeric robust z-score cutoff (default `3`).
#' @return List with `long_df`, `sample_summary`, `metric_summary`,
#'   `flagged_samples`, and `params`.
ts_acquisition_qc_summary <- function(qc_df,
                                      sample_col = "sample",
                                      metric_cols = NULL,
                                      z_thresh = 3) {
  if (!is.data.frame(qc_df) || nrow(qc_df) == 0L) {
    stop(.pg_stop("qc_df must be a non-empty data.frame.", "acquisition_qc_error"))
  }
  if (!is.character(sample_col) || length(sample_col) != 1L || !(sample_col %in% colnames(qc_df))) {
    stop(.pg_stop(sprintf("sample_col '%s' not found in qc_df.",
                          paste(as.character(sample_col), collapse = "")),
                  "acquisition_qc_error"))
  }
  if (!is.numeric(z_thresh) || length(z_thresh) != 1L || !is.finite(z_thresh) || z_thresh <= 0) {
    stop(.pg_stop("z_thresh must be a single positive finite number.", "acquisition_qc_error"))
  }

  if (is.null(metric_cols)) {
    num_cols <- setdiff(colnames(qc_df)[vapply(qc_df, is.numeric, logical(1))], sample_col)
    if (length(num_cols) == 0L) {
      stop(.pg_stop("No numeric metric columns found in qc_df.", "acquisition_qc_error"))
    }
    preferred <- c("Total.Quantity", "Precursors.Identified", "Proteins.Identified",
                   "FWHM", "MS1.Signal", "MS2.Signal", "RT.Drift", "Mass.Accuracy")
    pref_hit <- intersect(preferred, num_cols)
    metric_cols <- if (length(pref_hit) > 0L) c(pref_hit, setdiff(num_cols, pref_hit)) else num_cols
  } else {
    if (!is.character(metric_cols) || length(metric_cols) == 0L) {
      stop(.pg_stop("metric_cols must be a non-empty character vector.", "acquisition_qc_error"))
    }
    miss_c <- setdiff(metric_cols, colnames(qc_df))
    if (length(miss_c) > 0L) {
      stop(.pg_stop(sprintf("Missing metric_cols in qc_df: %s.", paste(miss_c, collapse = ", ")),
                    "acquisition_qc_error"))
    }
    non_num <- metric_cols[!vapply(qc_df[, metric_cols, drop = FALSE], is.numeric, logical(1))]
    if (length(non_num) > 0L) {
      stop(.pg_stop(sprintf("metric_cols must be numeric (non-numeric: %s).", paste(non_num, collapse = ", ")),
                    "acquisition_qc_error"))
    }
  }

  snames <- as.character(qc_df[[sample_col]])
  s_order <- seq_len(nrow(qc_df))

  long_list <- vector("list", length(metric_cols))
  msum_list <- vector("list", length(metric_cols))

  for (mi in seq_along(metric_cols)) {
    mc <- metric_cols[mi]
    vals <- as.numeric(qc_df[[mc]])
    ok <- is.finite(vals)
    med <- if (any(ok)) stats::median(vals[ok]) else NA_real_
    mad_v <- if (sum(ok) >= 2L) stats::mad(vals[ok], constant = 1.4826) else 0

    rz <- rep(NA_real_, length(vals))
    if (is.finite(med)) {
      if (is.finite(mad_v) && mad_v > 0) {
        rz[ok] <- (vals[ok] - med) / mad_v
      } else {
        # Constant series -> z=0 for values matching median; Inf-free outlier if any differ
        rz[ok] <- ifelse(vals[ok] == med, 0, sign(vals[ok] - med) * (z_thresh + 1))
      }
    }

    is_out <- is.finite(rz) & (abs(rz) > z_thresh)
    dir_v <- ifelse(!is_out, "ok", ifelse(rz < 0, "low", "high"))
    is_signal <- grepl("quantity|signal|precursor|protein|ident|count", mc, ignore.case = TRUE)
    is_drift <- grepl("fwhm|rt|drift|mass|shift|width", mc, ignore.case = TRUE)
    flag_lbl <- ifelse(
      !is_out, "ok",
      ifelse(is_signal & rz < -z_thresh, "low_injection",
             ifelse(is_drift & rz > z_thresh, "drift", "outlier"))
    )

    long_list[[mi]] <- data.frame(
      sample = snames,
      sample_order = s_order,
      metric = mc,
      value = vals,
      median = med,
      mad = mad_v,
      robust_z = rz,
      is_outlier = is_out,
      direction = dir_v,
      flag_label = flag_lbl,
      stringsAsFactors = FALSE
    )
    msum_list[[mi]] <- data.frame(
      metric = mc,
      median = med,
      mad = mad_v,
      n_valid = as.integer(sum(ok)),
      n_outliers = as.integer(sum(is_out)),
      low_cutoff = if (is.finite(med) && is.finite(mad_v)) med - z_thresh * mad_v else NA_real_,
      high_cutoff = if (is.finite(med) && is.finite(mad_v)) med + z_thresh * mad_v else NA_real_,
      stringsAsFactors = FALSE
    )
  }

  long_df <- do.call(rbind, long_list)
  long_df$metric <- factor(long_df$metric, levels = metric_cols)
  rownames(long_df) <- NULL
  metric_summary <- do.call(rbind, msum_list)
  rownames(metric_summary) <- NULL

  ssum_rows <- lapply(s_order, function(i) {
    sub <- long_df[long_df$sample_order == i, , drop = FALSE]
    fl <- as.character(sub$metric[sub$is_outlier])
    max_z <- if (any(is.finite(sub$robust_z))) max(abs(sub$robust_z), na.rm = TRUE) else NA_real_
    data.frame(
      sample = snames[i],
      sample_order = i,
      n_metrics = as.integer(sum(is.finite(sub$value))),
      n_flagged = as.integer(length(fl)),
      max_abs_z = max_z,
      flagged_metrics = if (length(fl) > 0L) paste(fl, collapse = ", ") else "",
      is_flagged = length(fl) > 0L,
      stringsAsFactors = FALSE
    )
  })
  sample_summary <- do.call(rbind, ssum_rows)
  rownames(sample_summary) <- NULL

  list(
    long_df = long_df,
    sample_summary = sample_summary,
    metric_summary = metric_summary,
    flagged_samples = sample_summary$sample[sample_summary$is_flagged],
    params = list(sample_col = sample_col, metric_cols = metric_cols, z_thresh = z_thresh)
  )
}

#' Plot faceted single-sample acquisition QC strip highlighting outliers (PM-06)
#'
#' @param qc_df Data frame of QC metrics or result list from [ts_acquisition_qc_summary()].
#' @param sample_col Sample column name (used when `qc_df` is a data frame).
#' @param metric_cols Metric column names (used when `qc_df` is a data frame).
#' @param z_thresh Robust z-score threshold (default `3`).
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_acquisition_qc_strip <- function(qc_df,
                                         sample_col = "sample",
                                         metric_cols = NULL,
                                         z_thresh = 3,
                                         title = NULL) {
  qc_res <- if (is.list(qc_df) && !is.data.frame(qc_df) &&
                is.data.frame(qc_df$long_df) && is.data.frame(qc_df$metric_summary)) {
    qc_df
  } else {
    ts_acquisition_qc_summary(qc_df, sample_col = sample_col,
                              metric_cols = metric_cols, z_thresh = z_thresh)
  }

  df <- qc_res$long_df
  df <- df[is.finite(df$value), , drop = FALSE]
  df$flag_label <- factor(
    df$flag_label,
    levels = c("ok", "low_injection", "drift", "outlier")
  )
  ms <- qc_res$metric_summary
  ms$metric <- factor(ms$metric, levels = levels(df$metric))

  pal <- c(
    "ok" = "#475569",
    "low_injection" = "#D97706",
    "drift" = "#7C3AED",
    "outlier" = "#DC2626"
  )
  sample_lvls <- unique(qc_res$sample_summary$sample)
  df$sample_fac <- factor(df$sample, levels = sample_lvls)

  n_fl <- length(qc_res$flagged_samples)
  z_used <- qc_res$params$z_thresh %||% z_thresh

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$sample_fac, y = .data$value)) +
    ggplot2::geom_hline(
      data = ms[is.finite(ms$median), , drop = FALSE],
      ggplot2::aes(yintercept = .data$median),
      linetype = "solid", color = "#94A3B8", linewidth = 0.5
    ) +
    ggplot2::geom_hline(
      data = ms[is.finite(ms$low_cutoff), , drop = FALSE],
      ggplot2::aes(yintercept = .data$low_cutoff),
      linetype = "dashed", color = "#CBD5E1", linewidth = 0.45
    ) +
    ggplot2::geom_hline(
      data = ms[is.finite(ms$high_cutoff), , drop = FALSE],
      ggplot2::aes(yintercept = .data$high_cutoff),
      linetype = "dashed", color = "#CBD5E1", linewidth = 0.45
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(xend = .data$sample_fac, y = .data$median, yend = .data$value, color = .data$flag_label),
      linewidth = 0.65, alpha = 0.75
    ) +
    ggplot2::geom_point(
      ggplot2::aes(color = .data$flag_label, size = .data$is_outlier),
      alpha = 0.92
    ) +
    ggplot2::scale_color_manual(values = pal, drop = FALSE, name = "QC Status") +
    ggplot2::scale_size_manual(values = c("FALSE" = 2.0, "TRUE" = 3.2), guide = "none") +
    ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 1L) +
    ggplot2::labs(
      title = title %||% "Single-Sample Acquisition QC Strip (DIA-NN Style)",
      subtitle = sprintf("Robust z threshold = %.1f | Runs: %d | Flagged: %d%s",
                         z_used, nrow(qc_res$sample_summary), n_fl,
                         if (n_fl > 0L) paste0(" (", paste(utils::head(qc_res$flagged_samples, 5L), collapse = ", "), ")") else ""),
      x = "Acquisition Run",
      y = "Metric Value"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "top",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
  p
}

# ── PM-07: QC-LOWESS Signal Drift Correction (MS-DIAL 5 concept) ────────────
#' Apply QC-LOWESS run-order signal drift correction (PM-07)
#'
#' Fits `stats::lowess()` strictly on pooled QC injections per feature and
#' corrects sample intensities across the injection order using safe flat-clamped
#' boundary interpolation for edge injections. Uses multiplicative correction
#' for strictly non-negative raw intensities and additive correction if negative
#' (log/centered) values are detected.
#'
#' @param mat Numeric matrix (features x samples).
#' @param run_order Finite numeric vector of length `ncol(mat)` giving injection order.
#' @param is_qc Logical vector of length `ncol(mat)` marking pooled QC injections (>= 3).
#' @param span LOWESS smoother span in `(0, 1]` (default `0.75`).
#' @return List with `corrected_mat`, `raw_mat`, `fit_mat`, `run_order`, `is_qc`,
#'   `span`, `mode`, `raw_qc_cv`, `corrected_qc_cv`, `cv_reduction`, and `feature_diagnostics`.
ts_qc_lowess_correct <- function(mat, run_order, is_qc, span = 0.75) {
  m <- as.matrix(mat)
  if (!is.numeric(m) || nrow(m) < 1L || ncol(m) < 4L) {
    stop(.pg_stop("mat must be a numeric matrix with >= 1 feature and >= 4 samples.", "qc_lowess_error"))
  }
  if (!is.numeric(run_order) || length(run_order) != ncol(m) || any(!is.finite(run_order))) {
    stop(.pg_stop("run_order must be a finite numeric vector of length ncol(mat).", "qc_lowess_error"))
  }
  if (length(unique(run_order)) != length(run_order)) {
    stop(.pg_stop("run_order values must be unique.", "qc_lowess_error"))
  }
  if (!is.logical(is_qc) || length(is_qc) != ncol(m) || any(is.na(is_qc))) {
    stop(.pg_stop("is_qc must be a logical vector without NAs of length ncol(mat).", "qc_lowess_error"))
  }
  if (sum(is_qc) < 3L) {
    stop(.pg_stop("At least 3 QC samples (is_qc == TRUE) are required for LOWESS drift correction.",
                  "qc_lowess_error"))
  }
  if (!is.numeric(span) || length(span) != 1L || !is.finite(span) || span <= 0 || span > 1) {
    stop(.pg_stop("span must be a single numeric value in (0, 1].", "qc_lowess_error"))
  }

  fids <- rownames(m) %||% paste0("F", seq_len(nrow(m)))
  rownames(m) <- fids
  if (is.null(colnames(m))) colnames(m) <- paste0("S", seq_len(ncol(m)))

  fin_vals <- m[is.finite(m)]
  mode <- if (length(fin_vals) > 0L && any(fin_vals < 0)) "additive" else "multiplicative"

  corr_mat <- m
  fit_mat <- matrix(NA_real_, nrow = nrow(m), ncol = ncol(m), dimnames = dimnames(m))
  raw_cv <- rep(NA_real_, nrow(m))
  corr_cv <- rep(NA_real_, nrow(m))
  cv_red <- rep(NA_real_, nrow(m))
  cv_red_pct <- rep(NA_real_, nrow(m))
  n_qc_valid <- integer(nrow(m))
  qc_meds <- rep(NA_real_, nrow(m))
  statuses <- rep("ok", nrow(m))

  qc_idx <- which(is_qc)
  calc_cv <- function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2L) return(NA_real_)
    mu <- mean(v)
    if (!is.finite(mu) || abs(mu) <= 1e-12) return(NA_real_)
    stats::sd(v) / abs(mu)
  }

  for (i in seq_len(nrow(m))) {
    row_v <- m[i, ]
    qc_v <- row_v[qc_idx]
    qc_x <- run_order[qc_idx]
    ok_qc <- is.finite(qc_v) & is.finite(qc_x)
    n_qc_valid[i] <- as.integer(sum(ok_qc))

    if (n_qc_valid[i] < 3L) {
      statuses[i] <- "skipped_insufficient_qc"
      raw_cv[i] <- calc_cv(qc_v)
      corr_cv[i] <- raw_cv[i]
      cv_red[i] <- 0
      next
    }

    ord_q <- order(qc_x[ok_qc])
    qx <- qc_x[ok_qc][ord_q]
    qy <- qc_v[ok_qc][ord_q]
    qc_med <- stats::median(qy)
    qc_meds[i] <- qc_med
    raw_cv[i] <- calc_cv(qy)

    if (!is.finite(qc_med) || (identical(mode, "multiplicative") && qc_med <= 0)) {
      statuses[i] <- "skipped_nonpositive_qc_median"
      corr_cv[i] <- raw_cv[i]
      cv_red[i] <- 0
      next
    }

    lo <- stats::lowess(x = qx, y = qy, f = span)
    # Safe flat-clamped interpolation (rule = 2) prevents explosive edge extrapolation
    fit_all <- stats::approx(x = lo$x, y = lo$y, xout = run_order, method = "linear", rule = 2)$y
    fit_mat[i, ] <- fit_all

    ok_all <- is.finite(row_v) & is.finite(fit_all)
    if (identical(mode, "multiplicative")) {
      floor_val <- max(0.1 * qc_med, 1e-12)
      fit_safe <- pmax(fit_all, floor_val)
      corr_mat[i, ok_all] <- row_v[ok_all] * (qc_med / fit_safe[ok_all])
    } else {
      corr_mat[i, ok_all] <- row_v[ok_all] - (fit_all[ok_all] - qc_med)
    }

    corr_cv[i] <- calc_cv(corr_mat[i, qc_idx])
    if (is.finite(raw_cv[i]) && is.finite(corr_cv[i])) {
      cv_red[i] <- raw_cv[i] - corr_cv[i]
      cv_red_pct[i] <- if (raw_cv[i] > 0) 100 * cv_red[i] / raw_cv[i] else NA_real_
    }
  }

  names(raw_cv) <- fids
  names(corr_cv) <- fids
  names(cv_red) <- fids

  feat_diag <- data.frame(
    feature = fids,
    n_qc_valid = n_qc_valid,
    qc_median = qc_meds,
    raw_qc_cv = unname(raw_cv),
    corrected_qc_cv = unname(corr_cv),
    cv_reduction = unname(cv_red),
    cv_reduction_pct = cv_red_pct,
    status = statuses,
    stringsAsFactors = FALSE
  )

  list(
    corrected_mat = corr_mat,
    raw_mat = m,
    fit_mat = fit_mat,
    run_order = as.numeric(run_order),
    is_qc = as.logical(is_qc),
    span = as.numeric(span),
    mode = mode,
    raw_qc_cv = raw_cv,
    corrected_qc_cv = corr_cv,
    cv_reduction = cv_red,
    feature_diagnostics = feat_diag
  )
}

#' Plot before/after QC-LOWESS signal drift diagnostic for a feature (PM-07)
#'
#' @param res Output list from [ts_qc_lowess_correct()].
#' @param feature Optional feature name in `rownames(res$raw_mat)`. If `NULL`,
#'   picks the feature with the largest CV reduction.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_qc_lowess_diagnostic <- function(res, feature = NULL, title = NULL) {
  if (!is.list(res) || !is.matrix(res$raw_mat) || !is.matrix(res$corrected_mat) ||
      !is.matrix(res$fit_mat) || !is.data.frame(res$feature_diagnostics)) {
    stop(.pg_stop("res must be a valid output of ts_qc_lowess_correct().", "qc_lowess_error"))
  }
  fids <- rownames(res$raw_mat)
  if (is.null(feature)) {
    ok_d <- which(res$feature_diagnostics$status == "ok" & is.finite(res$feature_diagnostics$cv_reduction))
    idx <- if (length(ok_d) > 0L) {
      ok_d[which.max(res$feature_diagnostics$cv_reduction[ok_d])]
    } else {
      1L
    }
    feature <- fids[idx]
  } else {
    idx <- match(feature, fids)
    if (is.na(idx)) {
      stop(.pg_stop(sprintf("feature '%s' not found in res.", as.character(feature)[1L]),
                    "qc_lowess_error"))
    }
  }

  diag_row <- res$feature_diagnostics[idx, ]
  sample_grp <- ifelse(res$is_qc, "QC", "Sample")

  df_raw <- data.frame(
    run_order = res$run_order,
    intensity = as.numeric(res$raw_mat[idx, ]),
    fit = as.numeric(res$fit_mat[idx, ]),
    type = sample_grp,
    stage = "Before Correction",
    stringsAsFactors = FALSE
  )
  df_cor <- data.frame(
    run_order = res$run_order,
    intensity = as.numeric(res$corrected_mat[idx, ]),
    fit = rep(diag_row$qc_median, length(res$run_order)),
    type = sample_grp,
    stage = "After Correction",
    stringsAsFactors = FALSE
  )
  df <- rbind(df_raw, df_cor)
  df$stage <- factor(df$stage, levels = c("Before Correction", "After Correction"))
  df$type <- factor(df$type, levels = c("Sample", "QC"))
  df_fit <- df[order(df$stage, df$run_order), , drop = FALSE]

  sub_txt <- sprintf(
    "Mode: %s | span = %.2f | QC CV: %.1f%% -> %.1f%% (delta %.1f%%)",
    res$mode %||% "multiplicative",
    res$span %||% NA_real_,
    100 * (diag_row$raw_qc_cv %||% NA_real_),
    100 * (diag_row$corrected_qc_cv %||% NA_real_),
    100 * (diag_row$cv_reduction %||% NA_real_)
  )

  ggplot2::ggplot(df, ggplot2::aes(x = .data$run_order, y = .data$intensity, color = .data$type)) +
    ggplot2::geom_hline(
      yintercept = diag_row$qc_median,
      linetype = "dashed", color = "#64748B", linewidth = 0.5
    ) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$type), size = 2.4, alpha = 0.88) +
    ggplot2::geom_line(
      data = df_fit[is.finite(df_fit$fit), , drop = FALSE],
      ggplot2::aes(x = .data$run_order, y = .data$fit),
      inherit.aes = FALSE,
      color = "#0F172A", linewidth = 0.85
    ) +
    ggplot2::scale_color_manual(values = c("Sample" = "#3B82F6", "QC" = "#DC2626"), name = NULL) +
    ggplot2::scale_shape_manual(values = c("Sample" = 16, "QC" = 17), name = NULL) +
    ggplot2::facet_wrap(~ stage, ncol = 2L) +
    ggplot2::labs(
      title = title %||% sprintf("QC-LOWESS Drift Correction — %s", feature),
      subtitle = sub_txt,
      x = "Injection Run Order",
      y = "Intensity"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "top")
}
