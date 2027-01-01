# =============================================================================
# tools/pkg_skeleton/R/bulk_pca_glimma.R — Bulk PCA & GlimmaV2 Views (Wave 1)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - AM-BE-04 (GlimmaV2):    Linked MDS + eigenvalue variance scree plot
#   - AM-BE-05 (GlimmaV2):    Multi-contrast switcher bundle (no full redraw)
#   - AM-BE-06 (GlimmaV2):    Linked MA/Volcano -> per-sample expression panel
#   - AM-BE-07 (pcaExplorer): hi_loadings() top pos/neg PC loadings barplot
#   - AM-BE-08 (pcaExplorer): pca2go() live GO/gene-set ORA on PC poles
#   - AM-BE-09 (pcaExplorer): correlatePCs() PC-to-covariate association heatmap
#   - AM-BE-14 (SeSAMe):      SNP sample-swap correlation matrix & heatmap
#
# Zero Shiny symbols. Zero new package dependencies (base R, stats, utils, ggplot2).
# =============================================================================

.bulk_pg_stop <- function(msg) {
  errorCondition(msg, class = "bulk_pca_glimma_error")
}

.bulk_pg_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

.bulk_pg_assert_mat <- function(expr_mat, min_rows = 2L, min_cols = 3L) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat)) {
    stop(.bulk_pg_stop("'expr_mat' must be a numeric matrix (features x samples)."))
  }
  if (nrow(expr_mat) < min_rows || ncol(expr_mat) < min_cols) {
    stop(.bulk_pg_stop(sprintf(
      "'expr_mat' must have at least %d rows and %d columns.", min_rows, min_cols
    )))
  }
  if (is.null(rownames(expr_mat))) {
    rownames(expr_mat) <- paste0("feature_", seq_len(nrow(expr_mat)))
  }
  if (is.null(colnames(expr_mat))) {
    colnames(expr_mat) <- paste0("sample_", seq_len(ncol(expr_mat)))
  }
  expr_mat
}

.bulk_pg_pick_col <- function(df, candidates) {
  nms <- names(df)
  hit <- candidates[candidates %in% nms]
  if (length(hit) > 0L) return(hit[1L])
  nms_lc <- tolower(nms)
  for (c in tolower(candidates)) {
    idx <- match(c, nms_lc)
    if (!is.na(idx)) return(nms[idx])
  }
  NULL
}

.bulk_pg_combine <- function(p1, p2, widths = c(1.2, 1)) {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(p1, p2, widths = widths)
  } else {
    NULL
  }
}

# =============================================================================
# AM-BE-04 — Linked MDS + eigenvalue variance scree plot (GlimmaV2)
# =============================================================================

#' Compute MDS coordinates and eigenvalue variance explained (AM-BE-04)
#'
#' Clean-room GlimmaV2-style multidimensional scaling (top-`top` most variable
#' features, Euclidean sample distances, classical MDS via `stats::cmdscale`).
#'
#' @param expr_mat Numeric matrix (features x samples).
#' @param meta Optional data.frame of sample metadata (rows aligned to
#'   `colnames(expr_mat)` or matching rownames).
#' @param top Integer number of most variable features to retain (default `500L`).
#' @param k Integer number of MDS dimensions to compute (default `min(6L, ncol - 1L)`).
#' @return List with `coords` (data.frame), `eigen` (data.frame with `dim`,
#'   `eigenvalue`, `var_exp`, `cum_var_exp`), `top_used`, and `n_features_total`.
ts_bulk_mds_scree <- function(expr_mat,
                              meta = NULL,
                              top = 500L,
                              k = NULL) {
  expr_mat <- .bulk_pg_assert_mat(expr_mat, min_rows = 2L, min_cols = 3L)
  top <- max(2L, min(as.integer(top)[1L], nrow(expr_mat)))

  rv <- apply(expr_mat, 1L, function(x) stats::var(x, na.rm = TRUE))
  ok_var <- is.finite(rv) & rv > 0
  if (sum(ok_var) < 2L) {
    stop(.bulk_pg_stop("Fewer than 2 features with positive variance for MDS."))
  }
  ord <- order(rv[ok_var], decreasing = TRUE)
  idx <- which(ok_var)[ord[seq_len(min(top, sum(ok_var)))]]
  sub_mat <- expr_mat[idx, , drop = FALSE]

  # Mean-impute any isolated non-finite entries per feature for distance calc.
  if (any(!is.finite(sub_mat))) {
    sub_mat <- t(apply(sub_mat, 1L, function(x) {
      bad <- !is.finite(x)
      if (any(bad)) x[bad] <- mean(x[!bad], na.rm = TRUE)
      x
    }))
  }

  max_k <- ncol(sub_mat) - 1L
  if (is.null(k)) {
    k <- min(6L, max_k)
  } else {
    k <- max(2L, min(as.integer(k)[1L], max_k))
  }

  d <- stats::dist(t(sub_mat), method = "euclidean")
  fit <- stats::cmdscale(d, k = k, eig = TRUE)
  pts <- fit$points
  if (ncol(pts) < k) {
    pad <- matrix(0, nrow = nrow(pts), ncol = k - ncol(pts))
    pts <- cbind(pts, pad)
  }
  dim_names <- paste0("dim_", seq_len(k))
  colnames(pts) <- dim_names

  eig_all <- pmax(as.numeric(fit$eig), 0)
  eig_sum <- sum(eig_all)
  eig_k <- eig_all[seq_len(min(k, length(eig_all)))]
  var_exp <- if (eig_sum > 0) 100 * eig_k / eig_sum else rep(0, length(eig_k))

  coords <- data.frame(
    sample = colnames(sub_mat),
    pts,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  if (!is.null(meta) && is.data.frame(meta)) {
    if (!is.null(rownames(meta)) && all(coords$sample %in% rownames(meta))) {
      m_sub <- meta[coords$sample, , drop = FALSE]
    } else if (nrow(meta) == nrow(coords)) {
      m_sub <- meta
    } else {
      m_sub <- NULL
    }
    if (!is.null(m_sub)) {
      for (cn in setdiff(names(m_sub), names(coords))) {
        coords[[cn]] <- m_sub[[cn]]
      }
    }
  }

  eigen_df <- data.frame(
    dim = seq_along(eig_k),
    label = paste0("Dim ", seq_along(eig_k)),
    eigenvalue = eig_k,
    var_exp = var_exp,
    cum_var_exp = cumsum(var_exp),
    stringsAsFactors = FALSE
  )

  list(
    coords = coords,
    eigen = eigen_df,
    top_used = length(idx),
    n_features_total = nrow(expr_mat)
  )
}

#' Plot linked MDS scatter + eigenvalue variance scree (AM-BE-04)
#'
#' @param mds_res Output of `ts_bulk_mds_scree()`.
#' @param dims Length-2 integer vector of dimensions to plot (default `c(1L, 2L)`).
#' @param color_by Optional column name in `mds_res$coords` for point color.
#' @param label_samples Logical; show sample labels (default `TRUE` if <= 24 samples).
#' @return List with `mds_plot`, `scree_plot`, and `combined` (`patchwork` if available).
ts_plot_bulk_mds_scree <- function(mds_res,
                                   dims = c(1L, 2L),
                                   color_by = NULL,
                                   label_samples = NULL) {
  if (!is.list(mds_res) || !is.data.frame(mds_res$coords) || !is.data.frame(mds_res$eigen)) {
    stop(.bulk_pg_stop("'mds_res' must be the output of ts_bulk_mds_scree()."))
  }
  coords <- mds_res$coords
  eig <- mds_res$eigen
  d1 <- as.integer(dims[1L])
  d2 <- as.integer(dims[2L])
  c1 <- paste0("dim_", d1)
  c2 <- paste0("dim_", d2)
  if (!all(c(c1, c2) %in% names(coords))) {
    stop(.bulk_pg_stop(sprintf("Requested dims (%d, %d) not present in mds_res$coords.", d1, d2)))
  }
  v1 <- if (d1 <= nrow(eig)) eig$var_exp[d1] else NA_real_
  v2 <- if (d2 <= nrow(eig)) eig$var_exp[d2] else NA_real_
  if (is.null(label_samples)) label_samples <- nrow(coords) <= 24L

  if (!is.null(color_by) && color_by %in% names(coords)) {
    p_mds <- ggplot2::ggplot(
      coords,
      ggplot2::aes(x = .data[[c1]], y = .data[[c2]], color = .data[[color_by]])
    )
  } else {
    p_mds <- ggplot2::ggplot(coords, ggplot2::aes(x = .data[[c1]], y = .data[[c2]]))
  }
  p_mds <- p_mds +
    ggplot2::geom_point(size = 3, alpha = 0.88) +
    ggplot2::labs(
      title = sprintf("MDS (top %d variable features)", mds_res$top_used),
      x = if (is.finite(v1)) sprintf("Dim %d (%.1f%% var)", d1, v1) else paste0("Dim ", d1),
      y = if (is.finite(v2)) sprintf("Dim %d (%.1f%% var)", d2, v2) else paste0("Dim ", d2)
    ) +
    .bulk_pg_theme()
  if (isTRUE(label_samples)) {
    p_mds <- p_mds + ggplot2::geom_text(
      ggplot2::aes(label = .data$sample),
      vjust = -0.7, size = 2.8, show.legend = FALSE
    )
  }

  eig$highlight <- eig$dim %in% c(d1, d2)
  eig$label_f <- factor(eig$label, levels = eig$label)
  p_scree <- ggplot2::ggplot(
    eig,
    ggplot2::aes(x = .data$label_f, y = .data$var_exp, fill = .data$highlight)
  ) +
    ggplot2::geom_col(width = 0.68, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = c("FALSE" = "#94A3B8", "TRUE" = "#2563EB")) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.1f%%", .data$var_exp)),
      vjust = -0.4, size = 2.9
    ) +
    ggplot2::labs(
      title = "Variance explained (scree)",
      x = "Dimension",
      y = "% variance"
    ) +
    .bulk_pg_theme()

  list(
    mds_plot = p_mds,
    scree_plot = p_scree,
    combined = .bulk_pg_combine(p_mds, p_scree, widths = c(1.3, 1))
  )
}

# =============================================================================
# AM-BE-05 — Multi-contrast switcher bundle (GlimmaV2)
# =============================================================================

#' Build a normalized multi-contrast DE bundle for instant switching (AM-BE-05)
#'
#' @param contrast_list Named list of DE result data.frames.
#' @param fdr_cutoff Adjusted p-value significance threshold (default `0.05`).
#' @param lfc_cutoff Absolute log2FC significance threshold (default `1.0`).
#' @return List with `contrasts` (named list of standardized data.frames),
#'   `contrast_names`, `summary` (data.frame with up/down/ns counts),
#'   `fdr_cutoff`, and `lfc_cutoff`.
ts_bulk_contrast_bundle <- function(contrast_list,
                                    fdr_cutoff = 0.05,
                                    lfc_cutoff = 1.0) {
  if (!is.list(contrast_list) || length(contrast_list) == 0L) {
    stop(.bulk_pg_stop("'contrast_list' must be a non-empty named list of data.frames."))
  }
  cnms <- names(contrast_list)
  if (is.null(cnms) || any(!nzchar(trimws(cnms)))) {
    stop(.bulk_pg_stop("All entries in 'contrast_list' must be named."))
  }

  std_list <- list()
  sum_rows <- list()
  for (nm in cnms) {
    df <- contrast_list[[nm]]
    if (!is.data.frame(df) || nrow(df) == 0L) {
      stop(.bulk_pg_stop(sprintf("Contrast '%s' must be a non-empty data.frame.", nm)))
    }
    feat_col <- .bulk_pg_pick_col(df, c("feature", "gene", "gene_id", "symbol", "id"))
    lfc_col  <- .bulk_pg_pick_col(df, c("log2FoldChange", "logFC", "lfc", "log2fc"))
    fdr_col  <- .bulk_pg_pick_col(df, c("padj", "adj.P.Val", "fdr", "FDR", "qvalue"))
    ave_col  <- .bulk_pg_pick_col(df, c("baseMean", "AveExpr", "mean_expr", "avg_expr"))
    if (is.null(lfc_col) || is.null(fdr_col)) {
      stop(.bulk_pg_stop(sprintf(
        "Contrast '%s' must contain log2FC and padj/FDR columns.", nm
      )))
    }
    feat <- if (!is.null(feat_col)) as.character(df[[feat_col]]) else rownames(df)
    if (is.null(feat) || length(feat) != nrow(df)) {
      feat <- paste0("feature_", seq_len(nrow(df)))
    }
    lfc <- as.numeric(df[[lfc_col]])
    fdr <- as.numeric(df[[fdr_col]])
    ave <- if (!is.null(ave_col)) as.numeric(df[[ave_col]]) else rep(NA_real_, nrow(df))
    status <- ifelse(
      !is.finite(fdr) | !is.finite(lfc), "NA",
      ifelse(fdr <= fdr_cutoff & lfc >= lfc_cutoff, "Up",
             ifelse(fdr <= fdr_cutoff & lfc <= -lfc_cutoff, "Down", "NS"))
    )
    out <- data.frame(
      feature = feat,
      log2fc = lfc,
      padj = fdr,
      neg_log10_padj = ifelse(is.finite(fdr) & fdr > 0, -log10(pmax(fdr, 1e-300)), NA_real_),
      ave_expr = ave,
      log_ave_expr = ifelse(is.finite(ave) & ave > 0, log10(ave + 1), NA_real_),
      status = factor(status, levels = c("Up", "Down", "NS", "NA")),
      contrast = nm,
      stringsAsFactors = FALSE
    )
    std_list[[nm]] <- out
    sum_rows[[nm]] <- data.frame(
      contrast = nm,
      n_total = nrow(out),
      n_up = sum(status == "Up", na.rm = TRUE),
      n_down = sum(status == "Down", na.rm = TRUE),
      n_sig = sum(status %in% c("Up", "Down"), na.rm = TRUE),
      n_ns = sum(status == "NS", na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }

  list(
    contrasts = std_list,
    contrast_names = cnms,
    summary = do.call(rbind, sum_rows),
    fdr_cutoff = fdr_cutoff,
    lfc_cutoff = lfc_cutoff
  )
}

#' Extract a single standardized contrast table from a bundle (AM-BE-05)
#'
#' @param bundle Output of `ts_bulk_contrast_bundle()`.
#' @param contrast Character name of the contrast to activate.
#' @return Standardized data.frame for the selected contrast.
ts_bulk_switch_contrast <- function(bundle, contrast) {
  if (!is.list(bundle) || !is.list(bundle$contrasts)) {
    stop(.bulk_pg_stop("'bundle' must be the output of ts_bulk_contrast_bundle()."))
  }
  if (!is.character(contrast) || length(contrast) != 1L || !(contrast %in% names(bundle$contrasts))) {
    stop(.bulk_pg_stop(sprintf(
      "Contrast '%s' not found. Available: %s",
      as.character(contrast)[1L],
      paste(names(bundle$contrasts), collapse = ", ")
    )))
  }
  bundle$contrasts[[contrast]]
}

# =============================================================================
# AM-BE-06 — Linked MA/Volcano -> per-sample expression side panel (GlimmaV2)
# =============================================================================

#' Plot per-sample expression profile for a selected feature (AM-BE-06)
#'
#' @param expr_mat Numeric matrix (features x samples).
#' @param feature Character feature/gene identifier present in `rownames(expr_mat)`.
#' @param groups Optional vector of group labels matching `ncol(expr_mat)`.
#' @param title Optional custom plot title.
#' @return A `ggplot` object.
ts_plot_bulk_feature_profile <- function(expr_mat,
                                         feature,
                                         groups = NULL,
                                         title = NULL) {
  expr_mat <- .bulk_pg_assert_mat(expr_mat, min_rows = 1L, min_cols = 2L)
  if (!is.character(feature) || length(feature) != 1L || !(feature %in% rownames(expr_mat))) {
    stop(.bulk_pg_stop(sprintf("Feature '%s' not found in rownames(expr_mat).", as.character(feature)[1L])))
  }
  vals <- as.numeric(expr_mat[feature, ])
  df <- data.frame(
    sample = colnames(expr_mat),
    expression = vals,
    group = if (!is.null(groups) && length(groups) == ncol(expr_mat)) {
      as.factor(groups)
    } else {
      factor(rep("All", ncol(expr_mat)))
    },
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$expression), , drop = FALSE]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$expression, color = .data$group)) +
    ggplot2::geom_boxplot(width = 0.45, alpha = 0.2, outlier.shape = NA, show.legend = FALSE) +
    ggplot2::geom_jitter(width = 0.14, size = 2.6, alpha = 0.9, show.legend = FALSE) +
    ggplot2::labs(
      title = if (!is.null(title)) title else sprintf("Expression: %s", feature),
      x = NULL,
      y = "Expression"
    ) +
    .bulk_pg_theme()
  p
}

#' Build coordinated MA/Volcano + selected-feature expression panel (AM-BE-06)
#'
#' @param bundle Output of `ts_bulk_contrast_bundle()`.
#' @param contrast Contrast name to display.
#' @param expr_mat Numeric matrix (features x samples).
#' @param feature Optional feature to highlight. Defaults to the most significant hit.
#' @param groups Optional group vector matching `ncol(expr_mat)`.
#' @param plot_type Either `"volcano"` (default) or `"ma"`.
#' @return List with `overview_plot`, `profile_plot`, `selected_feature`,
#'   `contrast`, and `combined` (`patchwork` if available).
ts_bulk_linked_de_panel <- function(bundle,
                                    contrast,
                                    expr_mat,
                                    feature = NULL,
                                    groups = NULL,
                                    plot_type = c("volcano", "ma")) {
  plot_type <- match.arg(plot_type)
  de <- ts_bulk_switch_contrast(bundle, contrast)
  expr_mat <- .bulk_pg_assert_mat(expr_mat, min_rows = 1L, min_cols = 2L)

  if (is.null(feature)) {
    in_mat <- de$feature %in% rownames(expr_mat)
    cand <- de[in_mat & is.finite(de$padj), , drop = FALSE]
    if (nrow(cand) == 0L) {
      stop(.bulk_pg_stop("No overlapping features between DE table and expr_mat."))
    }
    feature <- cand$feature[which.min(cand$padj)]
  }
  de$is_selected <- de$feature == feature

  pal <- c("Up" = "#DC2626", "Down" = "#2563EB", "NS" = "#94A3B8", "NA" = "#CBD5E1")
  if (plot_type == "volcano") {
    df_p <- de[is.finite(de$log2fc) & is.finite(de$neg_log10_padj), , drop = FALSE]
    p_ov <- ggplot2::ggplot(
      df_p,
      ggplot2::aes(x = .data$log2fc, y = .data$neg_log10_padj, color = .data$status)
    ) +
      ggplot2::geom_point(alpha = 0.72, size = 1.8) +
      ggplot2::geom_hline(yintercept = -log10(bundle$fdr_cutoff), linetype = "dashed", color = "#64748B") +
      ggplot2::geom_vline(xintercept = c(-bundle$lfc_cutoff, bundle$lfc_cutoff), linetype = "dashed", color = "#64748B") +
      ggplot2::scale_color_manual(values = pal, drop = FALSE) +
      ggplot2::labs(
        title = sprintf("Volcano — %s", contrast),
        x = "log2 Fold Change",
        y = "-log10(padj)",
        color = NULL
      ) +
      .bulk_pg_theme()
    sel <- df_p[df_p$is_selected, , drop = FALSE]
    if (nrow(sel) > 0L) {
      p_ov <- p_ov +
        ggplot2::geom_point(
          data = sel,
          ggplot2::aes(x = .data$log2fc, y = .data$neg_log10_padj),
          shape = 21, size = 4, stroke = 1.2, fill = "#FACC15", color = "#0F172A",
          inherit.aes = FALSE
        )
    }
  } else {
    if (all(!is.finite(de$log_ave_expr))) {
      stop(.bulk_pg_stop("MA plot requires positive baseMean/AveExpr column in contrast table."))
    }
    df_p <- de[is.finite(de$log2fc) & is.finite(de$log_ave_expr), , drop = FALSE]
    p_ov <- ggplot2::ggplot(
      df_p,
      ggplot2::aes(x = .data$log_ave_expr, y = .data$log2fc, color = .data$status)
    ) +
      ggplot2::geom_point(alpha = 0.72, size = 1.8) +
      ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "#475569") +
      ggplot2::geom_hline(yintercept = c(-bundle$lfc_cutoff, bundle$lfc_cutoff), linetype = "dashed", color = "#64748B") +
      ggplot2::scale_color_manual(values = pal, drop = FALSE) +
      ggplot2::labs(
        title = sprintf("MA Plot — %s", contrast),
        x = "log10(Mean expression + 1)",
        y = "log2 Fold Change",
        color = NULL
      ) +
      .bulk_pg_theme()
    sel <- df_p[df_p$is_selected, , drop = FALSE]
    if (nrow(sel) > 0L) {
      p_ov <- p_ov +
        ggplot2::geom_point(
          data = sel,
          ggplot2::aes(x = .data$log_ave_expr, y = .data$log2fc),
          shape = 21, size = 4, stroke = 1.2, fill = "#FACC15", color = "#0F172A",
          inherit.aes = FALSE
        )
    }
  }

  p_prof <- ts_plot_bulk_feature_profile(expr_mat, feature = feature, groups = groups)
  list(
    overview_plot = p_ov,
    profile_plot = p_prof,
    selected_feature = feature,
    contrast = contrast,
    combined = .bulk_pg_combine(p_ov, p_prof, widths = c(1.3, 1))
  )
}

# =============================================================================
# AM-BE-07 — hi_loadings() top pos/neg PC loadings (pcaExplorer)
# =============================================================================

#' Extract top positive and negative PCA loadings for a PC (AM-BE-07)
#'
#' @param pca_obj Object returned by `stats::prcomp()`.
#' @param pc Integer principal component index (default `1L`).
#' @param top_n Integer number of top features per direction (default `10L`).
#' @return Data frame with `feature`, `loading`, `abs_loading`, `direction`, `pc`.
ts_bulk_hi_loadings <- function(pca_obj, pc = 1L, top_n = 10L) {
  if (!inherits(pca_obj, "prcomp") || is.null(pca_obj$rotation)) {
    stop(.bulk_pg_stop("'pca_obj' must be a prcomp object."))
  }
  pc <- as.integer(pc)[1L]
  if (is.na(pc) || pc < 1L || pc > ncol(pca_obj$rotation)) {
    stop(.bulk_pg_stop(sprintf("'pc' must be between 1 and %d.", ncol(pca_obj$rotation))))
  }
  top_n <- max(1L, as.integer(top_n)[1L])
  rot <- pca_obj$rotation[, pc]
  feat <- names(rot)
  if (is.null(feat)) feat <- paste0("feature_", seq_along(rot))

  pos_idx <- order(rot, decreasing = TRUE)
  neg_idx <- order(rot, decreasing = FALSE)
  n_pos <- min(top_n, sum(rot > 0))
  n_neg <- min(top_n, sum(rot < 0))
  keep <- unique(c(
    if (n_pos > 0L) pos_idx[seq_len(n_pos)] else integer(0L),
    if (n_neg > 0L) neg_idx[seq_len(n_neg)] else integer(0L)
  ))
  if (length(keep) == 0L) {
    keep <- order(abs(rot), decreasing = TRUE)[seq_len(min(top_n, length(rot)))]
  }
  df <- data.frame(
    feature = feat[keep],
    loading = as.numeric(rot[keep]),
    abs_loading = abs(as.numeric(rot[keep])),
    direction = ifelse(rot[keep] >= 0, "Positive", "Negative"),
    pc = paste0("PC", pc),
    stringsAsFactors = FALSE
  )
  df[order(df$loading, decreasing = TRUE), , drop = FALSE]
}

#' Plot top positive and negative PC loadings barplot (AM-BE-07)
#'
#' @param pca_obj Object returned by `stats::prcomp()`.
#' @param pc Integer PC index (default `1L`).
#' @param top_n Integer features per direction (default `10L`).
#' @return A `ggplot` object.
ts_plot_bulk_hi_loadings <- function(pca_obj, pc = 1L, top_n = 10L) {
  df <- ts_bulk_hi_loadings(pca_obj, pc = pc, top_n = top_n)
  df$feature_f <- factor(df$feature, levels = df$feature[order(df$loading)])
  var_pct <- NA_real_
  if (!is.null(pca_obj$sdev) && sum(pca_obj$sdev^2) > 0) {
    var_pct <- 100 * (pca_obj$sdev[as.integer(pc)[1L]]^2) / sum(pca_obj$sdev^2)
  }
  ggplot2::ggplot(df, ggplot2::aes(x = .data$loading, y = .data$feature_f, fill = .data$direction)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_vline(xintercept = 0, color = "#334155", linewidth = 0.5) +
    ggplot2::scale_fill_manual(values = c("Positive" = "#DC2626", "Negative" = "#2563EB")) +
    ggplot2::labs(
      title = if (is.finite(var_pct)) {
        sprintf("Top PC%d loadings (%.1f%% variance)", as.integer(pc)[1L], var_pct)
      } else {
        sprintf("Top PC%d loadings", as.integer(pc)[1L])
      },
      x = "Rotation loading",
      y = NULL,
      fill = "Direction"
    ) +
    .bulk_pg_theme()
}

# =============================================================================
# AM-BE-09 — correlatePCs() PC-to-covariate association heatmap (pcaExplorer)
# =============================================================================

#' Correlate principal components with numeric & categorical covariates (AM-BE-09)
#'
#' Numeric covariates are evaluated via `stats::cor.test()` (Pearson/Spearman),
#' reporting `effect = r^2`. Categorical/logical covariates are evaluated via
#' one-way ANOVA (`lm(pc ~ cov)`), reporting `effect = R^2` (eta^2).
#'
#' @param pca_obj Object returned by `stats::prcomp()`.
#' @param meta Data frame of sample covariates (rows aligned to `pca_obj$x`).
#' @param pcs Integer vector of PC indices (default `seq_len(min(6L, ncol(pca_obj$x)))`).
#' @param method Correlation method for numeric covariates (`"pearson"` or `"spearman"`).
#' @return Data frame with `pc`, `covariate`, `type`, `statistic`, `r_sq`,
#'   `p_value`, `fdr`, and `neg_log10_p`.
ts_bulk_correlate_pcs <- function(pca_obj,
                                  meta,
                                  pcs = NULL,
                                  method = c("pearson", "spearman")) {
  if (!inherits(pca_obj, "prcomp") || is.null(pca_obj$x)) {
    stop(.bulk_pg_stop("'pca_obj' must be a prcomp object."))
  }
  if (!is.data.frame(meta) || ncol(meta) == 0L) {
    stop(.bulk_pg_stop("'meta' must be a non-empty data.frame."))
  }
  method <- match.arg(method)
  scores <- pca_obj$x
  if (!is.null(rownames(scores)) && !is.null(rownames(meta)) && all(rownames(scores) %in% rownames(meta))) {
    meta <- meta[rownames(scores), , drop = FALSE]
  } else if (nrow(meta) != nrow(scores)) {
    stop(.bulk_pg_stop("'meta' row count must match nrow(pca_obj$x) or share rownames."))
  }

  if (is.null(pcs)) {
    pcs <- seq_len(min(6L, ncol(scores)))
  } else {
    pcs <- as.integer(pcs)
    pcs <- pcs[!is.na(pcs) & pcs >= 1L & pcs <= ncol(scores)]
    if (length(pcs) == 0L) stop(.bulk_pg_stop("No valid PC indices requested."))
  }

  rows <- list()
  k <- 0L
  for (pc_i in pcs) {
    y <- as.numeric(scores[, pc_i])
    for (cov_nm in names(meta)) {
      v <- meta[[cov_nm]]
      ok <- is.finite(y) & !is.na(v)
      if (sum(ok) < 3L) next
      y_ok <- y[ok]
      v_ok <- v[ok]
      if (is.numeric(v_ok)) {
        if (stats::sd(v_ok) == 0 || stats::sd(y_ok) == 0) next
        ct <- suppressWarnings(stats::cor.test(y_ok, v_ok, method = method))
        r <- unname(as.numeric(ct$estimate))
        pv <- as.numeric(ct$p.value)
        k <- k + 1L
        rows[[k]] <- data.frame(
          pc = paste0("PC", pc_i),
          covariate = cov_nm,
          type = "numeric",
          statistic = r,
          r_sq = r^2,
          p_value = pv,
          stringsAsFactors = FALSE
        )
      } else {
        f_ok <- droplevels(as.factor(v_ok))
        if (nlevels(f_ok) < 2L || nlevels(f_ok) >= length(f_ok)) next
        fit <- stats::lm(y_ok ~ f_ok)
        sm <- summary(fit)
        r2 <- unname(as.numeric(sm$r.squared))
        fstat <- sm$fstatistic
        pv <- if (!is.null(fstat)) {
          stats::pf(fstat[1L], fstat[2L], fstat[3L], lower.tail = FALSE)
        } else {
          NA_real_
        }
        k <- k + 1L
        rows[[k]] <- data.frame(
          pc = paste0("PC", pc_i),
          covariate = cov_nm,
          type = "categorical",
          statistic = if (!is.null(fstat)) unname(as.numeric(fstat[1L])) else NA_real_,
          r_sq = r2,
          p_value = unname(pv),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(rows) == 0L) {
    stop(.bulk_pg_stop("No informative covariates found to correlate with PCs."))
  }
  out <- do.call(rbind, rows)
  out$fdr <- stats::p.adjust(out$p_value, method = "BH")
  out$neg_log10_p <- ifelse(is.finite(out$p_value) & out$p_value > 0, -log10(pmax(out$p_value, 1e-300)), NA_real_)
  out$pc <- factor(out$pc, levels = paste0("PC", pcs))
  out
}

#' Plot PC-to-covariate association heatmap (AM-BE-09)
#'
#' @param cor_df Output of `ts_bulk_correlate_pcs()`.
#' @param metric Either `"neg_log10_p"` (default) or `"r_sq"`.
#' @return A `ggplot` object.
ts_plot_bulk_correlate_pcs <- function(cor_df, metric = c("neg_log10_p", "r_sq")) {
  metric <- match.arg(metric)
  if (!is.data.frame(cor_df) || !all(c("pc", "covariate", "neg_log10_p", "r_sq", "fdr") %in% names(cor_df))) {
    stop(.bulk_pg_stop("'cor_df' must be the output of ts_bulk_correlate_pcs()."))
  }
  cor_df$star <- ifelse(is.finite(cor_df$fdr) & cor_df$fdr < 0.001, "***",
                        ifelse(is.finite(cor_df$fdr) & cor_df$fdr < 0.01, "**",
                               ifelse(is.finite(cor_df$fdr) & cor_df$fdr < 0.05, "*", "")))
  cor_df$label <- sprintf("%.2f%s", cor_df$r_sq, cor_df$star)
  fill_label <- if (metric == "neg_log10_p") "-log10(p)" else "R² / η²"

  ggplot2::ggplot(cor_df, ggplot2::aes(x = .data$pc, y = .data$covariate, fill = .data[[metric]])) +
    ggplot2::geom_tile(color = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.0) +
    ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#1D4ED8", na.value = "#E2E8F0") +
    ggplot2::labs(
      title = "PC-to-covariate associations (R² & FDR stars)",
      x = "Principal Component",
      y = "Covariate",
      fill = fill_label
    ) +
    .bulk_pg_theme()
}

# =============================================================================
# AM-BE-08 — pca2go() live GO/gene-set enrichment on PC poles (pcaExplorer)
# =============================================================================

.bulk_pg_ora_pole <- function(query_genes, bg_genes, gene_sets, min_overlap, direction) {
  empty_df <- data.frame(
    term = character(0),
    overlap = integer(0),
    gene_set_size = integer(0),
    query_size = integer(0),
    bg_size = integer(0),
    fold_enrichment = numeric(0),
    p_value = numeric(0),
    padj = numeric(0),
    genes = character(0),
    direction = character(0),
    stringsAsFactors = FALSE
  )

  q <- unique(intersect(as.character(query_genes), bg_genes))
  N <- length(bg_genes)
  n <- length(q)
  if (n < min_overlap || N < 1L || length(gene_sets) == 0L) {
    return(empty_df)
  }

  rows <- list()
  k_row <- 0L
  for (term_nm in names(gene_sets)) {
    gs <- unique(intersect(as.character(gene_sets[[term_nm]]), bg_genes))
    M <- length(gs)
    if (M < min_overlap) next
    ov <- sort(intersect(q, gs))
    k <- length(ov)
    if (k < min_overlap) next
    pval <- stats::phyper(q = k - 1L, m = M, n = N - M, k = n, lower.tail = FALSE)
    expected <- (n * M) / N
    fe <- if (expected > 0) k / expected else NA_real_
    k_row <- k_row + 1L
    rows[[k_row]] <- data.frame(
      term = term_nm,
      overlap = as.integer(k),
      gene_set_size = as.integer(M),
      query_size = as.integer(n),
      bg_size = as.integer(N),
      fold_enrichment = as.numeric(fe),
      p_value = as.numeric(pval),
      padj = NA_real_,
      genes = paste(ov, collapse = ","),
      direction = direction,
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) return(empty_df)
  out <- do.call(rbind, rows)
  out$padj <- stats::p.adjust(out$p_value, method = "BH")
  out <- out[order(out$padj, out$p_value, -out$overlap, out$term), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Run hypergeometric gene-set ORA on positive and negative PC poles (AM-BE-08)
#'
#' Clean-room `pca2go()`-style enrichment using `stats::phyper()` and BH FDR
#' separately on top positive and top negative loadings of a selected PC.
#'
#' @param pca_loadings Either a `prcomp` object, a numeric loadings matrix
#'   (genes x PCs), or a named numeric vector of loadings for one PC.
#' @param gene_sets Named list of character vectors representing gene sets/GO terms.
#' @param pc Integer PC index (default `1L`).
#' @param top_n Integer number of top genes per pole (default `100L`).
#' @param min_overlap Minimum overlap count to retain a term (default `2L`).
#' @param background Optional character vector defining the ORA universe. Defaults
#'   to all gene names in `pca_loadings`.
#' @return A list of class `"ts_bulk_pca2go"` containing `pc`, `pos_genes`,
#'   `neg_genes`, `pos_enrichment`, `neg_enrichment`, `background_size`,
#'   `top_n`, and `min_overlap`.
ts_bulk_pca2go <- function(pca_loadings,
                           gene_sets,
                           pc = 1L,
                           top_n = 100L,
                           min_overlap = 2L,
                           background = NULL) {
  pc_int <- suppressWarnings(as.integer(pc)[1L])
  if (!is.finite(pc_int) || pc_int < 1L) {
    stop(.bulk_pg_stop("'pc' must be a positive integer."))
  }
  top_n_int <- suppressWarnings(as.integer(top_n)[1L])
  if (!is.finite(top_n_int) || top_n_int < 1L) {
    stop(.bulk_pg_stop("'top_n' must be a positive integer."))
  }
  min_ov_int <- suppressWarnings(as.integer(min_overlap)[1L])
  if (!is.finite(min_ov_int) || min_ov_int < 1L) {
    stop(.bulk_pg_stop("'min_overlap' must be a positive integer."))
  }
  if (!is.list(gene_sets) || length(gene_sets) < 1L || is.null(names(gene_sets)) ||
      any(!nzchar(trimws(names(gene_sets))))) {
    stop(.bulk_pg_stop("'gene_sets' must be a non-empty named list of character vectors."))
  }

  if (inherits(pca_loadings, "prcomp")) {
    rot <- pca_loadings$rotation
    if (is.null(rot) || !is.matrix(rot) || pc_int > ncol(rot)) {
      stop(.bulk_pg_stop(sprintf("'pc' (%d) out of range for prcomp rotation matrix.", pc_int)))
    }
    load_vec <- rot[, pc_int]
    if (is.null(names(load_vec))) names(load_vec) <- rownames(rot)
  } else if (is.matrix(pca_loadings) && is.numeric(pca_loadings)) {
    if (pc_int > ncol(pca_loadings)) {
      stop(.bulk_pg_stop(sprintf("'pc' (%d) out of range for loadings matrix.", pc_int)))
    }
    load_vec <- pca_loadings[, pc_int]
    if (is.null(names(load_vec))) names(load_vec) <- rownames(pca_loadings)
  } else if (is.numeric(pca_loadings) && is.null(dim(pca_loadings))) {
    load_vec <- pca_loadings
  } else {
    stop(.bulk_pg_stop("'pca_loadings' must be a prcomp object, numeric matrix, or named numeric vector."))
  }

  gene_names <- names(load_vec)
  if (is.null(gene_names) || length(gene_names) < 2L || anyNA(gene_names) || any(!nzchar(gene_names))) {
    stop(.bulk_pg_stop("'pca_loadings' must carry non-empty gene names."))
  }

  ok <- is.finite(load_vec)
  load_vec <- load_vec[ok]
  if (length(load_vec) < 2L) {
    stop(.bulk_pg_stop("At least 2 finite loadings are required for pca2go enrichment."))
  }

  # Deduplicate genes deterministically by largest absolute loading.
  if (anyDuplicated(names(load_vec))) {
    ord_abs <- order(-abs(load_vec), names(load_vec))
    load_vec <- load_vec[ord_abs]
    load_vec <- load_vec[!duplicated(names(load_vec))]
  }

  bg_genes <- if (!is.null(background)) {
    unique(as.character(background[!is.na(background) & nzchar(background)]))
  } else {
    unique(names(load_vec))
  }
  if (length(bg_genes) < 2L) {
    stop(.bulk_pg_stop("'background' must contain at least 2 unique gene identifiers."))
  }

  pos_all <- load_vec[load_vec > 0]
  neg_all <- load_vec[load_vec < 0]
  pos_genes <- if (length(pos_all) > 0L) {
    head(names(pos_all)[order(-pos_all, names(pos_all))], top_n_int)
  } else {
    character(0)
  }
  neg_genes <- if (length(neg_all) > 0L) {
    head(names(neg_all)[order(neg_all, names(neg_all))], top_n_int)
  } else {
    character(0)
  }

  pos_enr <- .bulk_pg_ora_pole(pos_genes, bg_genes, gene_sets, min_ov_int, "Positive")
  neg_enr <- .bulk_pg_ora_pole(neg_genes, bg_genes, gene_sets, min_ov_int, "Negative")

  res <- list(
    pc = as.integer(pc_int),
    pos_genes = pos_genes,
    neg_genes = neg_genes,
    pos_enrichment = pos_enr,
    neg_enrichment = neg_enr,
    background_size = as.integer(length(bg_genes)),
    top_n = as.integer(top_n_int),
    min_overlap = as.integer(min_ov_int)
  )
  class(res) <- c("ts_bulk_pca2go", "list")
  res
}

#' Plot diverging horizontal barplot of PC pole gene-set enrichment (AM-BE-08)
#'
#' @param res Output list from [ts_bulk_pca2go()].
#' @param top_terms Maximum number of terms to show per pole (default `10L`).
#' @return A `ggplot` object.
ts_plot_bulk_pca2go <- function(res, top_terms = 10L) {
  if (!is.list(res) || !is.data.frame(res$pos_enrichment) || !is.data.frame(res$neg_enrichment)) {
    stop(.bulk_pg_stop("'res' must be a valid result from ts_bulk_pca2go()."))
  }
  tt <- suppressWarnings(as.integer(top_terms)[1L])
  if (!is.finite(tt) || tt < 1L) {
    stop(.bulk_pg_stop("'top_terms' must be a positive integer."))
  }

  pc_lbl <- if (!is.null(res$pc) && is.finite(res$pc)) paste0("PC", as.integer(res$pc)[1L]) else "PC"
  pos_df <- head(res$pos_enrichment, tt)
  neg_df <- head(res$neg_enrichment, tt)

  if (nrow(pos_df) == 0L && nrow(neg_df) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0, label = "No enriched terms met min_overlap threshold.", size = 4) +
        ggplot2::labs(
          title = sprintf("pca2go Enrichment — %s Poles", pc_lbl),
          x = "Signed -log10(padj)",
          y = NULL
        ) +
        .bulk_pg_theme() +
        ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
    )
  }

  plot_df <- rbind(pos_df, neg_df)
  score <- -log10(pmax(plot_df$padj, 1e-300))
  score[!is.finite(score)] <- 0
  plot_df$signed_score <- ifelse(plot_df$direction == "Positive", score, -score)
  plot_df$term_key <- paste0(plot_df$term, ifelse(plot_df$direction == "Positive", " (+)", " (-)"))
  plot_df <- plot_df[order(plot_df$signed_score, plot_df$term_key), , drop = FALSE]
  plot_df$term_f <- factor(plot_df$term_key, levels = plot_df$term_key)

  ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$signed_score, y = .data$term_f, fill = .data$direction)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_vline(xintercept = 0, color = "#334155", linewidth = 0.5) +
    ggplot2::scale_fill_manual(values = c("Positive" = "#DC2626", "Negative" = "#2563EB")) +
    ggplot2::labs(
      title = sprintf("pca2go Enrichment — %s Positive vs Negative Poles", pc_lbl),
      subtitle = sprintf("Universe: %d genes | Top %d terms/pole",
                         if (!is.null(res$background_size)) res$background_size else 0L, tt),
      x = "Signed -log10(padj)  [Negative ← | → Positive]",
      y = NULL,
      fill = "PC Pole"
    ) +
    .bulk_pg_theme()
}

# =============================================================================
# AM-BE-14 — sesameQC_plotHeatSNPs() SNP sample-swap heatmap (SeSAMe)
# =============================================================================

.bulk_pg_norm_expected_pairs <- function(expected_pairs) {
  if (is.null(expected_pairs)) {
    return(data.frame(sample_a = character(0), sample_b = character(0), stringsAsFactors = FALSE))
  }
  if (is.data.frame(expected_pairs) || is.matrix(expected_pairs)) {
    if (ncol(expected_pairs) < 2L) {
      stop(.bulk_pg_stop("'expected_pairs' must have at least 2 columns."))
    }
    a <- as.character(expected_pairs[, 1L])
    b <- as.character(expected_pairs[, 2L])
  } else if (is.list(expected_pairs)) {
    if (length(expected_pairs) == 0L) {
      return(data.frame(sample_a = character(0), sample_b = character(0), stringsAsFactors = FALSE))
    }
    ok_len <- all(vapply(expected_pairs, function(x) length(x) >= 2L, logical(1L)))
    if (!ok_len) {
      stop(.bulk_pg_stop("Each entry in 'expected_pairs' list must contain 2 sample names."))
    }
    a <- vapply(expected_pairs, function(x) as.character(x)[1L], character(1L))
    b <- vapply(expected_pairs, function(x) as.character(x)[2L], character(1L))
  } else {
    stop(.bulk_pg_stop("'expected_pairs' must be NULL, a 2-column matrix/data.frame, or a list of pairs."))
  }

  keep <- !is.na(a) & !is.na(b) & nzchar(a) & nzchar(b) & (a != b)
  if (!any(keep)) {
    return(data.frame(sample_a = character(0), sample_b = character(0), stringsAsFactors = FALSE))
  }
  a <- a[keep]
  b <- b[keep]
  p1 <- ifelse(a <= b, a, b)
  p2 <- ifelse(a <= b, b, a)
  unique(data.frame(sample_a = p1, sample_b = p2, stringsAsFactors = FALSE))
}

#' Compute pairwise SNP correlation matrix and flag potential sample swaps (AM-BE-14)
#'
#' Computes pairwise Pearson sample correlations (`pairwise.complete.obs`) on
#' SNP beta/genotype profiles. Unexpectedly high correlations (`>= pair_thresh`)
#' between non-expected pairs and unexpectedly low correlations (`< pair_thresh`)
#' between expected donor/replicate pairs are flagged.
#'
#' @param beta_or_snp_mat Numeric matrix (SNPs/probes x samples), >= 2x2.
#' @param pair_thresh Correlation threshold (default `0.85`).
#' @param expected_pairs Optional 2-column data.frame/matrix or list of length-2
#'   character vectors listing expected matching sample pairs (e.g. technical
#'   replicates or matched normal/tumor from the same donor).
#' @return A list of class `"ts_bulk_snp_swap"` containing `cor_mat`,
#'   `flagged_pairs`, `n_flagged`, `pair_thresh`, and `expected_pairs`.
ts_bulk_snp_swap_matrix <- function(beta_or_snp_mat,
                                    pair_thresh = 0.85,
                                    expected_pairs = NULL) {
  mat <- .bulk_pg_assert_mat(beta_or_snp_mat, min_rows = 2L, min_cols = 2L)
  thr <- suppressWarnings(as.numeric(pair_thresh)[1L])
  if (!is.finite(thr) || thr < -1 || thr > 1) {
    stop(.bulk_pg_stop("'pair_thresh' must be a single finite number in [-1, 1]."))
  }

  cor_mat <- suppressWarnings(stats::cor(mat, use = "pairwise.complete.obs", method = "pearson"))
  samples <- colnames(cor_mat)
  dimnames(cor_mat) <- list(samples, samples)

  exp_df <- .bulk_pg_norm_expected_pairs(expected_pairs)
  exp_keys <- if (nrow(exp_df) > 0L) paste(exp_df$sample_a, exp_df$sample_b, sep = "||") else character(0)

  flag_rows <- list()
  k_f <- 0L
  n_s <- length(samples)
  for (i in seq_len(n_s - 1L)) {
    for (j in (i + 1L):n_s) {
      sa <- samples[i]
      sb <- samples[j]
      key <- if (sa <= sb) paste(sa, sb, sep = "||") else paste(sb, sa, sep = "||")
      is_exp <- key %in% exp_keys
      r_val <- as.numeric(cor_mat[i, j])
      if (!is_exp && is.finite(r_val) && r_val >= thr) {
        k_f <- k_f + 1L
        flag_rows[[k_f]] <- data.frame(
          sample_a = sa,
          sample_b = sb,
          cor = r_val,
          expected = FALSE,
          reason = "unexpected_high_cor",
          stringsAsFactors = FALSE
        )
      } else if (is_exp && (!is.finite(r_val) || r_val < thr)) {
        k_f <- k_f + 1L
        flag_rows[[k_f]] <- data.frame(
          sample_a = sa,
          sample_b = sb,
          cor = r_val,
          expected = TRUE,
          reason = "expected_pair_mismatch",
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(flag_rows) > 0L) {
    flagged_pairs <- do.call(rbind, flag_rows)
    flagged_pairs <- flagged_pairs[order(flagged_pairs$reason, -abs(ifelse(is.finite(flagged_pairs$cor), flagged_pairs$cor, 0))), , drop = FALSE]
    rownames(flagged_pairs) <- NULL
  } else {
    flagged_pairs <- data.frame(
      sample_a = character(0),
      sample_b = character(0),
      cor = numeric(0),
      expected = logical(0),
      reason = character(0),
      stringsAsFactors = FALSE
    )
  }

  res <- list(
    cor_mat = cor_mat,
    flagged_pairs = flagged_pairs,
    n_flagged = as.integer(nrow(flagged_pairs)),
    pair_thresh = thr,
    expected_pairs = exp_df
  )
  class(res) <- c("ts_bulk_snp_swap", "list")
  res
}

#' Plot SNP sample-swap correlation heatmap (AM-BE-14)
#'
#' @param res Output list from [ts_bulk_snp_swap_matrix()].
#' @param title Plot title (default `"SNP Sample-Swap QC"`).
#' @return A `ggplot` object.
ts_plot_bulk_snp_heatmap <- function(res, title = "SNP Sample-Swap QC") {
  if (!is.list(res) || !is.matrix(res$cor_mat) || !is.numeric(res$cor_mat) ||
      nrow(res$cor_mat) < 2L || nrow(res$cor_mat) != ncol(res$cor_mat)) {
    stop(.bulk_pg_stop("'res' must be a valid result from ts_bulk_snp_swap_matrix()."))
  }

  cm <- res$cor_mat
  rn <- rownames(cm)
  cn <- colnames(cm)
  if (is.null(rn)) rn <- paste0("S", seq_len(nrow(cm)))
  if (is.null(cn)) cn <- rn

  long_df <- data.frame(
    sample_x = factor(rep(cn, each = nrow(cm)), levels = cn),
    sample_y = factor(rep(rn, times = ncol(cm)), levels = rev(rn)),
    cor = as.numeric(cm),
    is_diag = rep(seq_len(nrow(cm)), times = ncol(cm)) == rep(seq_len(ncol(cm)), each = nrow(cm)),
    stringsAsFactors = FALSE
  )
  long_df$label <- ifelse(is.finite(long_df$cor), sprintf("%.2f", long_df$cor), "NA")

  n_flagged <- if (!is.null(res$n_flagged)) as.integer(res$n_flagged)[1L] else 0L
  thr_val <- if (!is.null(res$pair_thresh)) as.numeric(res$pair_thresh)[1L] else NA_real_
  sub_txt <- if (is.finite(thr_val)) {
    sprintf("%d samples | threshold = %.2f | %d flagged pair(s)", nrow(cm), thr_val, n_flagged)
  } else {
    sprintf("%d samples | %d flagged pair(s)", nrow(cm), n_flagged)
  }

  p <- ggplot2::ggplot(long_df, ggplot2::aes(x = .data$sample_x, y = .data$sample_y, fill = .data$cor)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) +
    ggplot2::scale_fill_gradient2(
      low = "#2563EB",
      mid = "#F8FAFC",
      high = "#DC2626",
      midpoint = 0,
      limits = c(-1, 1),
      na.value = "#CBD5E1"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title,
      subtitle = sub_txt,
      x = "Sample",
      y = "Sample",
      fill = "Pearson r"
    ) +
    .bulk_pg_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (nrow(cm) <= 20L) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 2.9, color = "#0F172A")
  }

  # Highlight flagged off-diagonal pairs with dark outline tiles.
  if (is.data.frame(res$flagged_pairs) && nrow(res$flagged_pairs) > 0L) {
    fp <- res$flagged_pairs
    flag_df <- data.frame(
      sample_x = factor(c(fp$sample_a, fp$sample_b), levels = cn),
      sample_y = factor(c(fp$sample_b, fp$sample_a), levels = rev(rn)),
      stringsAsFactors = FALSE
    )
    flag_df <- flag_df[!is.na(flag_df$sample_x) & !is.na(flag_df$sample_y), , drop = FALSE]
    if (nrow(flag_df) > 0L) {
      p <- p + ggplot2::geom_tile(
        data = flag_df,
        ggplot2::aes(x = .data$sample_x, y = .data$sample_y),
        fill = NA,
        color = "#0F172A",
        linewidth = 1.1,
        inherit.aes = FALSE
      )
    }
  }
  p
}
