# =============================================================================
# lit_wave5_diagnostics.R — LIT-Wave-5 pure-R SC dynamics, DTU, WGCNA,
# metabolomics, lipidomics & multi-omics diagnostics engine (ZERO new deps).
# =============================================================================
# Items implemented:
#   LIT-23 : SC Ambient RNA & Doublet Diagnostic Panel (soup rho, kNN log-OR)
#   LIT-24 : SC Reference Label-Transfer Calibration & Transition Flow
#   LIT-25 : Trajectory GAM Branching Dynamics & Barycentric Fate Simplex
#   LIT-26 : RNA Velocity Mathematical Fidelity (CBDir, Length-vs-Conf, ICVCoh)
#   LIT-27 : DTU Isoform-Switch Quadrant (dIF vs log2FC) & Consequence Lollipop
#   LIT-28 : WGCNA Hub-Gene kME-vs-GS Scatter & Module Preservation (Zsummary)
#   LIT-29 : Metabolomics ChemRICH KS Impact & mQACC Pooled-QC (%RSD / D-ratio)
#   LIT-30 : Lipidomics Active-Reaction Enzymatic Network (BioPAN-style Z-scores)
#   LIT-31 : mRNA vs Protein 9-Zone Translational Buffering (Deming/TLS slope)
#   LIT-32 : Temporal Fuzzy C-Means (alpha-core) & Double-Sigmoid Impulse Fit
#
# Reference: docs/proposals/LITERATURE_STAT_VISUAL_GAP_PROPOSAL_2026-12-26.md
# =============================================================================

# ── Internal safe helpers ────────────────────────────────────────────────────

.lw5_theme <- function(base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    return(ts_theme("minimal", base_size))
  }
  ggplot2::theme_minimal(base_size = base_size)
}

.lw5_empty_plot <- function(msg, title = NULL) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg,
                      size = 4, color = "#64748B", hjust = 0.5, vjust = 0.5) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title) +
    ggplot2::theme_void()
}

.lw5_has_pkg <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

# ── LIT-23 : SC Ambient RNA & Doublet Diagnostic Panel ───────────────────────

ts_compute_ambient_doublet_qc <- function(meta_df, umap_df = NULL,
                                          soup_col = NULL, doublet_col = NULL,
                                          umi_col = NULL, mt_col = NULL,
                                          k = 30L) {
  if (!is.data.frame(meta_df) || nrow(meta_df) == 0L) {
    stop("meta_df must be a non-empty data.frame.")
  }
  n <- nrow(meta_df)
  cols <- colnames(meta_df)

  pick_col <- function(given, candidates) {
    if (!is.null(given) && nzchar(given) && given %in% cols) return(given)
    hit <- intersect(candidates, cols)
    if (length(hit) > 0L) hit[1L] else NULL
  }

  umi_col <- pick_col(umi_col, c("nCount_RNA", "nCount_SCT", "total_counts", "umi"))
  mt_col  <- pick_col(mt_col,  c("percent.mt", "percent_mt", "pct_counts_mt", "mito_pct"))
  soup_col <- pick_col(soup_col, c("decontX_contamination", "ambient_fraction", "soup_rho", "rho"))
  doublet_col <- pick_col(doublet_col, c("scDblFinder.score", "doublet_score", "pANN", "doublet_scores"))

  df <- data.frame(cell_id = rownames(meta_df) %||% seq_len(n), stringsAsFactors = FALSE)
  df$log10_umi <- if (!is.null(umi_col)) log10(pmax(as.numeric(meta_df[[umi_col]]), 1)) else rep(NA_real_, n)
  df$pct_mt <- if (!is.null(mt_col)) as.numeric(meta_df[[mt_col]]) else rep(0, n)
  df$soup_rho <- if (!is.null(soup_col)) as.numeric(meta_df[[soup_col]]) else rep(NA_real_, n)
  df$doublet_score <- if (!is.null(doublet_col)) as.numeric(meta_df[[doublet_col]]) else rep(NA_real_, n)

  # Binary doublet call heuristic if score present
  has_dbl <- sum(is.finite(df$doublet_score)) >= 10L
  dbl_thr <- if (has_dbl) {
    s <- df$doublet_score[is.finite(df$doublet_score)]
    if (max(s) <= 1 && min(s) >= 0) 0.5 else stats::quantile(s, 0.92, names = FALSE)
  } else {
    NA_real_
  }
  df$is_doublet <- if (has_dbl) as.integer(df$doublet_score >= dbl_thr) else NA_integer_

  # kNN doublet enrichment log-OR on UMAP coordinates
  df$umap_1 <- NA_real_
  df$umap_2 <- NA_real_
  df$knn_log_or <- NA_real_
  if (!is.null(umap_df) && is.data.frame(umap_df) && nrow(umap_df) == n && ncol(umap_df) >= 2L) {
    df$umap_1 <- as.numeric(umap_df[[1L]])
    df$umap_2 <- as.numeric(umap_df[[2L]])
    if (has_dbl && .lw5_has_pkg("RANN")) {
      ok_u <- is.finite(df$umap_1) & is.finite(df$umap_2) & !is.na(df$is_doublet)
      if (sum(ok_u) >= 15L) {
        k_eff <- min(as.integer(k), sum(ok_u) - 1L)
        nn <- RANN::nn2(cbind(df$umap_1[ok_u], df$umap_2[ok_u]), k = k_eff + 1L)
        d_vec <- df$is_doublet[ok_u]
        p_global <- max(min(mean(d_vec), 1 - 1e-4), 1e-4)
        idx_mat <- nn$nn.idx[, -1L, drop = FALSE]
        nb_dbl <- rowSums(matrix(d_vec[idx_mat], nrow = nrow(idx_mat), ncol = ncol(idx_mat)))
        p_local <- (nb_dbl + 0.5) / (k_eff + 1)
        df$knn_log_or[ok_u] <- log((p_local / (1 - p_local)) / (p_global / (1 - p_global)))
      }
    }
  }

  list(
    data = df,
    n = n,
    has_soup = sum(is.finite(df$soup_rho)) >= 5L,
    has_doublet = has_dbl,
    has_umap = sum(is.finite(df$umap_1) & is.finite(df$umap_2)) >= 10L,
    doublet_threshold = dbl_thr,
    doublet_rate = if (has_dbl) mean(df$is_doublet, na.rm = TRUE) else NA_real_,
    median_soup = if (sum(is.finite(df$soup_rho)) >= 1L) stats::median(df$soup_rho, na.rm = TRUE) else NA_real_,
    cols_used = list(umi = umi_col, mt = mt_col, soup = soup_col, doublet = doublet_col)
  )
}

ts_plot_ambient_doublet_qc <- function(qc_res, title = NULL) {
  if (is.null(qc_res) || is.null(qc_res$data) || nrow(qc_res$data) == 0L) {
    return(.lw5_empty_plot("No ambient/doublet QC data.", title = title))
  }
  df <- qc_res$data
  panels <- list()

  # Panel 1: Ambient soup vs log10(UMI) (or %MT vs log10(UMI) fallback)
  if (isTRUE(qc_res$has_soup) && sum(is.finite(df$log10_umi)) >= 5L) {
    p1 <- ggplot2::ggplot(df[is.finite(df$soup_rho) & is.finite(df$log10_umi), , drop = FALSE],
                          ggplot2::aes(x = .data$log10_umi, y = .data$soup_rho, color = .data$pct_mt)) +
      ggplot2::geom_point(alpha = 0.65, size = 1.4) +
      ggplot2::scale_color_viridis_c(option = "plasma", name = "%MT") +
      ggplot2::geom_hline(yintercept = 0.2, linetype = "dashed", color = "#DC2626", linewidth = 0.5) +
      ggplot2::labs(title = sprintf("Ambient RNA (med %.2f)", qc_res$median_soup),
                    x = "log10(UMI)", y = "Contamination rho") +
      .lw5_theme(10)
  } else if (sum(is.finite(df$log10_umi)) >= 5L) {
    p1 <- ggplot2::ggplot(df[is.finite(df$log10_umi), , drop = FALSE],
                          ggplot2::aes(x = .data$log10_umi, y = .data$pct_mt)) +
      ggplot2::geom_point(alpha = 0.55, size = 1.3, color = "#0284C7") +
      ggplot2::labs(title = "UMI vs %MT (no ambient col)",
                    x = "log10(UMI)", y = "% Mitochondrial") +
      .lw5_theme(10)
  } else {
    p1 <- .lw5_empty_plot("No UMI / ambient columns.", title = "Ambient RNA")
  }
  panels[[1L]] <- p1

  # Panel 2: Doublet score density + cutoff
  if (isTRUE(qc_res$has_doublet)) {
    dd <- df[is.finite(df$doublet_score), , drop = FALSE]
    p2 <- ggplot2::ggplot(dd, ggplot2::aes(x = .data$doublet_score)) +
      ggplot2::geom_density(fill = "#0D9488", alpha = 0.35, color = "#0F766E") +
      ggplot2::geom_vline(xintercept = qc_res$doublet_threshold,
                          linetype = "dashed", color = "#DC2626", linewidth = 0.7) +
      ggplot2::labs(title = sprintf("Doublet Score (%.1f%% >= %.2f)",
                                    100 * qc_res$doublet_rate, qc_res$doublet_threshold),
                    x = "Doublet score", y = "Density") +
      .lw5_theme(10)
  } else {
    p2 <- .lw5_empty_plot("Select a doublet score column\n(e.g., scDblFinder.score).", title = "Doublet Score")
  }
  panels[[2L]] <- p2

  # Panel 3: kNN doublet enrichment log-OR on UMAP
  if (isTRUE(qc_res$has_umap) && sum(is.finite(df$knn_log_or)) >= 10L) {
    du <- df[is.finite(df$umap_1) & is.finite(df$umap_2) & is.finite(df$knn_log_or), , drop = FALSE]
    p3 <- ggplot2::ggplot(du, ggplot2::aes(x = .data$umap_1, y = .data$umap_2, color = .data$knn_log_or)) +
      ggplot2::geom_point(size = 1.2, alpha = 0.85) +
      ggplot2::scale_color_gradient2(low = "#0284C7", mid = "#E2E8F0", high = "#DC2626",
                                     midpoint = 0, name = "log-OR") +
      ggplot2::labs(title = "kNN Doublet Enrichment", x = "UMAP 1", y = "UMAP 2") +
      .lw5_theme(10)
    panels[[3L]] <- p3
  }

  if (.lw5_has_pkg("patchwork") && length(panels) > 1L) {
    out <- patchwork::wrap_plots(panels, ncol = length(panels))
    if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
    return(out)
  }
  panels[[1L]]
}

# ── LIT-24 : SC Reference Label-Transfer Calibration & Transition Flow ───────

ts_compute_label_transfer_qc <- function(labels, delta_next = NULL,
                                         max_score = NULL, pruned = NULL,
                                         clusters = NULL) {
  n <- length(labels)
  if (n < 3L) stop("At least 3 cells are required for label-transfer QC.")
  labels_chr <- as.character(labels)
  labels_chr[is.na(labels_chr) | !nzchar(labels_chr)] <- "(unassigned)"
  pruned_lgl <- if (!is.null(pruned) && length(pruned) == n) {
    as.logical(pruned) | is.na(pruned)
  } else {
    labels_chr == "(unassigned)"
  }
  df <- data.frame(
    label = labels_chr,
    delta_next = if (!is.null(delta_next) && length(delta_next) == n) as.numeric(delta_next) else NA_real_,
    max_score = if (!is.null(max_score) && length(max_score) == n) as.numeric(max_score) else NA_real_,
    pruned = pruned_lgl,
    cluster = if (!is.null(clusters) && length(clusters) == n) as.character(clusters) else rep("All", n),
    stringsAsFactors = FALSE
  )

  # Cluster x Label transition matrix
  tab <- as.data.frame(table(cluster = df$cluster, label = df$label), stringsAsFactors = FALSE)
  names(tab)[3L] <- "n"
  tab <- tab[tab$n > 0L, , drop = FALSE]
  cl_tot <- tapply(tab$n, tab$cluster, sum)
  tab$prop <- tab$n / as.numeric(cl_tot[tab$cluster])

  pruned_by_cl <- stats::aggregate(pruned ~ cluster, data = df, FUN = function(z) mean(z, na.rm = TRUE))
  names(pruned_by_cl)[2L] <- "pct_pruned"
  pruned_by_cl$pct_pruned <- 100 * pruned_by_cl$pct_pruned

  list(
    data = df,
    transitions = tab,
    pruned_by_cluster = pruned_by_cl,
    n = n,
    pct_pruned_global = 100 * mean(df$pruned, na.rm = TRUE),
    has_delta = sum(is.finite(df$delta_next)) >= 3L,
    has_score = sum(is.finite(df$max_score)) >= 3L
  )
}

ts_plot_label_transfer_qc <- function(lt_res, title = NULL) {
  if (is.null(lt_res) || is.null(lt_res$data) || nrow(lt_res$data) == 0L) {
    return(.lw5_empty_plot("No label-transfer QC data.", title = title))
  }
  df <- lt_res$data
  panels <- list()

  # Panel 1: delta.next vs max_score (or score histogram)
  if (isTRUE(lt_res$has_delta) && isTRUE(lt_res$has_score)) {
    d1 <- df[is.finite(df$delta_next) & is.finite(df$max_score), , drop = FALSE]
    p1 <- ggplot2::ggplot(d1, ggplot2::aes(x = .data$max_score, y = .data$delta_next,
                                           color = .data$pruned)) +
      ggplot2::geom_point(alpha = 0.65, size = 1.4) +
      ggplot2::scale_color_manual(values = c(`FALSE` = "#0D9488", `TRUE` = "#DC2626"),
                                  labels = c("Retained", "Pruned"), name = "Status") +
      ggplot2::labs(title = sprintf("Margin Calibration (%.1f%% pruned)", lt_res$pct_pruned_global),
                    x = "Top-1 Score", y = "delta.next margin") +
      .lw5_theme(10)
  } else if (isTRUE(lt_res$has_score)) {
    d1 <- df[is.finite(df$max_score), , drop = FALSE]
    p1 <- ggplot2::ggplot(d1, ggplot2::aes(x = .data$max_score, fill = .data$pruned)) +
      ggplot2::geom_histogram(bins = 30L, alpha = 0.75, position = "identity") +
      ggplot2::scale_fill_manual(values = c(`FALSE` = "#0D9488", `TRUE` = "#DC2626"),
                                 labels = c("Retained", "Pruned"), name = "Status") +
      ggplot2::labs(title = sprintf("Score Distribution (%.1f%% pruned)", lt_res$pct_pruned_global),
                    x = "Top-1 Score", y = "Cells") +
      .lw5_theme(10)
  } else {
    p1 <- .lw5_empty_plot("No score/margin vector available.", title = "Margin Calibration")
  }
  panels[[1L]] <- p1

  # Panel 2: Cluster -> CellType proportion heatmap
  tr <- lt_res$transitions
  if (nrow(tr) > 0L) {
    p2 <- ggplot2::ggplot(tr, ggplot2::aes(x = .data$label, y = .data$cluster, fill = .data$prop)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.3) +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(.data$prop >= 0.08, sprintf("%.0f%%", 100 * .data$prop), "")),
                         size = 2.6, color = "#0F172A") +
      ggplot2::scale_fill_gradient(low = "#F1F5F9", high = "#0284C7", limits = c(0, 1), name = "Share") +
      ggplot2::labs(title = "Cluster -> Cell Type Flow", x = "Predicted Label", y = "Cluster") +
      .lw5_theme(9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
    panels[[2L]] <- p2
  }

  # Panel 3: % pruned by cluster
  pb <- lt_res$pruned_by_cluster
  if (nrow(pb) > 1L) {
    p3 <- ggplot2::ggplot(pb, ggplot2::aes(x = stats::reorder(.data$cluster, .data$pct_pruned),
                                           y = .data$pct_pruned)) +
      ggplot2::geom_col(fill = "#F59E0B", alpha = 0.85) +
      ggplot2::coord_flip() +
      ggplot2::labs(title = "% Pruned / Unassigned", x = "Cluster", y = "% cells") +
      .lw5_theme(10)
    panels[[3L]] <- p3
  }

  if (.lw5_has_pkg("patchwork") && length(panels) > 1L) {
    out <- patchwork::wrap_plots(panels, ncol = length(panels))
    if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
    return(out)
  }
  panels[[1L]]
}

# ── LIT-25 : Trajectory GAM Branching Dynamics & Fate Simplex ────────────────

ts_compute_trajectory_gam <- function(expr_vec, pseudotime,
                                      lineage_weights = NULL,
                                      n_grid = 80L) {
  y <- as.numeric(expr_vec)
  pt <- as.numeric(pseudotime)
  n <- length(y)
  if (length(pt) != n || n < 12L) {
    stop("expr_vec and pseudotime must have equal length >= 12.")
  }
  if (is.null(lineage_weights)) {
    lw <- data.frame(Lineage1 = rep(1, n))
  } else if (is.matrix(lineage_weights)) {
    lw <- as.data.frame(lineage_weights)
  } else {
    lw <- as.data.frame(lineage_weights)
  }
  if (is.null(colnames(lw))) colnames(lw) <- paste0("Lineage", seq_len(ncol(lw)))

  curves <- list()
  pvals <- numeric(ncol(lw))
  names(pvals) <- colnames(lw)
  for (j in seq_len(ncol(lw))) {
    nm <- colnames(lw)[j]
    w <- as.numeric(lw[[j]])
    ok <- is.finite(y) & is.finite(pt) & is.finite(w) & w > 0.05
    if (sum(ok) < 10L) next
    d <- data.frame(y = y[ok], pt = pt[ok], w = w[ok])
    grid_pt <- seq(min(d$pt), max(d$pt), length.out = as.integer(n_grid))
    k_use <- max(4L, min(7L, length(unique(d$pt)) - 1L))
    fit <- tryCatch({
      if (.lw5_has_pkg("mgcv")) {
        mgcv::gam(y ~ s(pt, k = k_use, bs = "cr"), weights = w, data = d)
      } else {
        stats::lm(y ~ stats::poly(pt, degree = min(3L, k_use - 1L)), weights = w, data = d)
      }
    }, error = function(e) {
      stats::lm(y ~ pt, weights = w, data = d)
    })
    pr <- stats::predict(fit, newdata = data.frame(pt = grid_pt), se.fit = TRUE)
    pv <- tryCatch({
      if (inherits(fit, "gam")) {
        summary(fit)$s.table[1L, "p-value"]
      } else {
        stats::anova(fit)[1L, "Pr(>F)"]
      }
    }, error = function(e) NA_real_)
    pvals[j] <- pv
    curves[[nm]] <- data.frame(
      lineage = nm,
      pseudotime = grid_pt,
      fit = as.numeric(pr$fit),
      lwr = as.numeric(pr$fit - 1.96 * pr$se.fit),
      upr = as.numeric(pr$fit + 1.96 * pr$se.fit),
      stringsAsFactors = FALSE
    )
  }
  curve_df <- if (length(curves) > 0L) do.call(rbind, curves) else data.frame()
  rownames(curve_df) <- NULL
  list(
    curves = curve_df,
    pvals = pvals,
    raw = data.frame(pseudotime = pt, expr = y, stringsAsFactors = FALSE)
  )
}

ts_plot_trajectory_gam <- function(gam_res, gene_name = "Gene", title = NULL) {
  if (is.null(gam_res) || is.null(gam_res$curves) || nrow(gam_res$curves) == 0L) {
    return(.lw5_empty_plot("No trajectory GAM curves available.", title = title))
  }
  cv <- gam_res$curves
  rw <- gam_res$raw
  p_txt <- paste(sprintf("%s: p=%.2g", names(gam_res$pvals), gam_res$pvals), collapse = " | ")
  ggplot2::ggplot() +
    ggplot2::geom_point(data = rw[is.finite(rw$pseudotime) & is.finite(rw$expr), , drop = FALSE],
                        ggplot2::aes(x = .data$pseudotime, y = .data$expr),
                        alpha = 0.25, size = 0.9, color = "#64748B") +
    ggplot2::geom_ribbon(data = cv,
                         ggplot2::aes(x = .data$pseudotime, ymin = .data$lwr, ymax = .data$upr,
                                      fill = .data$lineage), alpha = 0.22, color = NA) +
    ggplot2::geom_line(data = cv,
                       ggplot2::aes(x = .data$pseudotime, y = .data$fit, color = .data$lineage),
                       linewidth = 1.0) +
    ggplot2::labs(title = title %||% sprintf("GAM Branch Dynamics — %s", gene_name),
                  subtitle = p_txt,
                  x = "Pseudotime", y = "Expression",
                  color = "Lineage", fill = "Lineage") +
    .lw5_theme(10)
}

ts_plot_fate_simplex <- function(fate_probs, labels = NULL, color_vec = NULL, title = NULL) {
  m <- as.matrix(fate_probs)
  if (nrow(m) < 3L || ncol(m) < 2L) {
    return(.lw5_empty_plot("Need >= 3 cells and >= 2 lineages for fate simplex.", title = title))
  }
  rs <- rowSums(pmax(m, 0), na.rm = TRUE)
  rs[rs <= 0] <- 1
  m <- pmax(m, 0) / rs
  if (is.null(labels) || length(labels) != ncol(m)) {
    labels <- colnames(m) %||% paste0("Fate ", seq_len(ncol(m)))
  }

  if (ncol(m) == 3L) {
    # 2D equilateral triangle projection
    x <- 0.5 * (2 * m[, 2L] + m[, 3L])
    y <- (sqrt(3) / 2) * m[, 3L]
    df <- data.frame(x = x, y = y, stringsAsFactors = FALSE)
    df$grp <- if (!is.null(color_vec) && length(color_vec) == nrow(m)) as.character(color_vec) else "Cell"
    tri <- data.frame(x = c(0, 1, 0.5, 0), y = c(0, 0, sqrt(3) / 2, 0))
    ggplot2::ggplot() +
      ggplot2::geom_path(data = tri, ggplot2::aes(x = .data$x, y = .data$y),
                         color = "#475569", linewidth = 0.7) +
      ggplot2::geom_point(data = df, ggplot2::aes(x = .data$x, y = .data$y, color = .data$grp),
                          alpha = 0.75, size = 1.6) +
      ggplot2::annotate("text", x = -0.02, y = -0.05, label = labels[1L], fontface = "bold", size = 3.5, hjust = 0) +
      ggplot2::annotate("text", x = 1.02, y = -0.05, label = labels[2L], fontface = "bold", size = 3.5, hjust = 1) +
      ggplot2::annotate("text", x = 0.5, y = sqrt(3) / 2 + 0.05, label = labels[3L], fontface = "bold", size = 3.5) +
      ggplot2::coord_equal(xlim = c(-0.1, 1.1), ylim = c(-0.12, 1.02)) +
      ggplot2::labs(title = title %||% "Fate Commitment Simplex (3 lineages)", color = "Group") +
      ggplot2::theme_void() +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 11))
  } else {
    # Multi-fate stacked mean composition by group
    ord <- order(m[, 1L], decreasing = TRUE)
    df <- data.frame(
      cell = rep(seq_len(nrow(m)), times = ncol(m)),
      fate = rep(labels, each = nrow(m)),
      prob = as.numeric(m[ord, , drop = FALSE]),
      stringsAsFactors = FALSE
    )
    ggplot2::ggplot(df, ggplot2::aes(x = .data$cell, y = .data$prob, fill = .data$fate)) +
      ggplot2::geom_area(position = "stack", alpha = 0.9) +
      ggplot2::labs(title = title %||% sprintf("Fate Probabilities (%d lineages)", ncol(m)),
                    x = "Cells (sorted)", y = "Fate probability", fill = "Lineage") +
      .lw5_theme(10)
  }
}

# ── LIT-26 : RNA Velocity Mathematical Fidelity (CBDir, Length-Conf, ICVCoh) ─

ts_compute_velocity_fidelity <- function(coords, vel_coords, clusters,
                                         k = 15L, confidence = NULL) {
  coords <- as.matrix(coords[, 1:2, drop = FALSE])
  vel <- as.matrix(vel_coords[, 1:2, drop = FALSE])
  n <- nrow(coords)
  if (nrow(vel) != n || length(clusters) != n || n < 12L) {
    stop("coords, vel_coords and clusters must have matching length >= 12.")
  }
  cl <- as.character(clusters)
  k_eff <- min(as.integer(k), n - 1L)
  nn <- if (.lw5_has_pkg("RANN")) {
    RANN::nn2(coords, k = k_eff + 1L)$nn.idx[, -1L, drop = FALSE]
  } else {
    dm <- as.matrix(stats::dist(coords))
    t(apply(dm, 1L, function(r) order(r)[2:(k_eff + 1L)]))
  }

  vlen <- sqrt(rowSums(vel^2))
  vlen_safe <- ifelse(vlen > 1e-12, vlen, NA_real_)
  vunit <- vel / vlen_safe

  # In-cluster velocity coherence (ICVCoh): mean cosine similarity to neighbors in same cluster
  icv_coh <- vapply(seq_len(n), function(i) {
    nbs <- nn[i, ]
    same <- nbs[cl[nbs] == cl[i]]
    if (length(same) == 0L || !is.finite(vlen_safe[i])) return(NA_real_)
    dots <- vunit[same, 1L] * vunit[i, 1L] + vunit[same, 2L] * vunit[i, 2L]
    mean(dots[is.finite(dots)])
  }, numeric(1))

  # Cross-Boundary Directionality (CBDir) for transitions A -> B
  cb_list <- list()
  for (i in seq_len(n)) {
    if (!is.finite(vlen_safe[i])) next
    nbs <- nn[i, ]
    diff_nb <- nbs[cl[nbs] != cl[i]]
    if (length(diff_nb) == 0L) next
    for (j in diff_nb) {
      dvec <- coords[j, ] - coords[i, ]
      dlen <- sqrt(sum(dvec^2))
      if (dlen <= 1e-12) next
      cos_val <- sum(vunit[i, ] * (dvec / dlen))
      cb_list[[length(cb_list) + 1L]] <- data.frame(
        from = cl[i], to = cl[j], cbdir = cos_val, stringsAsFactors = FALSE
      )
    }
  }
  cb_df <- if (length(cb_list) > 0L) {
    raw_cb <- do.call(rbind, cb_list)
    agg <- stats::aggregate(cbdir ~ from + to, data = raw_cb, FUN = mean)
    cnt <- stats::aggregate(cbdir ~ from + to, data = raw_cb, FUN = length)
    agg$n_edges <- cnt$cbdir
    agg
  } else {
    data.frame(from = character(0), to = character(0), cbdir = numeric(0), n_edges = integer(0))
  }

  conf <- if (!is.null(confidence) && length(confidence) == n) as.numeric(confidence) else pmax(0, pmin(1, 0.5 + 0.5 * icv_coh))
  cell_df <- data.frame(
    cluster = cl,
    vel_length = vlen,
    confidence = conf,
    icv_coh = icv_coh,
    artifact_flag = is.finite(vlen) & is.finite(conf) &
      vlen > stats::quantile(vlen, 0.75, na.rm = TRUE) &
      conf < stats::quantile(conf, 0.25, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  list(
    cells = cell_df,
    cbdir = cb_df,
    median_icv_coh = stats::median(icv_coh, na.rm = TRUE),
    n_artifacts = sum(cell_df$artifact_flag, na.rm = TRUE)
  )
}

ts_plot_velocity_fidelity <- function(vel_res, title = NULL) {
  if (is.null(vel_res) || is.null(vel_res$cells) || nrow(vel_res$cells) == 0L) {
    return(.lw5_empty_plot("No velocity fidelity data.", title = title))
  }
  cells <- vel_res$cells
  cb <- vel_res$cbdir
  panels <- list()

  # Panel 1: CBDir transition matrix
  if (nrow(cb) > 0L) {
    p1 <- ggplot2::ggplot(cb, ggplot2::aes(x = .data$to, y = .data$from, fill = .data$cbdir)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.4) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$cbdir)), size = 2.8) +
      ggplot2::scale_fill_gradient2(low = "#DC2626", mid = "#F8FAFC", high = "#0D9488",
                                    midpoint = 0, limits = c(-1, 1), name = "CBDir") +
      ggplot2::labs(title = "CBDir Transitions", x = "Target cluster", y = "Source cluster") +
      .lw5_theme(9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  } else {
    p1 <- .lw5_empty_plot("No cross-boundary edges.", title = "CBDir Transitions")
  }
  panels[[1L]] <- p1

  # Panel 2: Length vs Confidence (artifact zone)
  p2 <- ggplot2::ggplot(cells, ggplot2::aes(x = .data$vel_length, y = .data$confidence,
                                            color = .data$artifact_flag)) +
    ggplot2::geom_point(alpha = 0.65, size = 1.4) +
    ggplot2::scale_color_manual(values = c(`FALSE` = "#0284C7", `TRUE` = "#DC2626"),
                                labels = c("Nominal", "High-len / Low-conf"), name = "Zone") +
    ggplot2::labs(title = sprintf("Length vs Confidence (%d flags)", vel_res$n_artifacts),
                  x = "Velocity length", y = "Confidence / Coherence") +
    .lw5_theme(10)
  panels[[2L]] <- p2

  # Panel 3: ICVCoh per cluster
  p3 <- ggplot2::ggplot(cells[is.finite(cells$icv_coh), , drop = FALSE],
                        ggplot2::aes(x = .data$cluster, y = .data$icv_coh, fill = .data$cluster)) +
    ggplot2::geom_boxplot(alpha = 0.75, outlier.size = 0.8, show.legend = FALSE) +
    ggplot2::geom_hline(yintercept = 0.30, linetype = "dashed", color = "#DC2626", linewidth = 0.6) +
    ggplot2::labs(title = sprintf("ICVCoh (med %.2f)", vel_res$median_icv_coh),
                  x = "Cluster", y = "In-cluster coherence") +
    .lw5_theme(10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  panels[[3L]] <- p3

  if (.lw5_has_pkg("patchwork")) {
    out <- patchwork::wrap_plots(panels, ncol = 3L)
    if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
    return(out)
  }
  panels[[2L]]
}

# ── LIT-27 : DTU Isoform-Switch Quadrant & Consequence Lollipop ──────────────

ts_compute_dtu_quadrant <- function(dtu_df, dif_col = "dIF", lfc_col = "gene_log2FC",
                                    gene_col = "gene_id", dif_thr = 0.10, lfc_thr = 0.50) {
  if (!is.data.frame(dtu_df) || !all(c(dif_col, lfc_col) %in% colnames(dtu_df))) {
    stop("dtu_df must contain dif_col and lfc_col.")
  }
  df <- data.frame(
    gene = if (gene_col %in% colnames(dtu_df)) as.character(dtu_df[[gene_col]]) else as.character(seq_len(nrow(dtu_df))),
    dIF = as.numeric(dtu_df[[dif_col]]),
    gene_log2FC = as.numeric(dtu_df[[lfc_col]]),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$dIF) & is.finite(df$gene_log2FC), , drop = FALSE]
  df$class <- ifelse(abs(df$dIF) >= dif_thr & abs(df$gene_log2FC) < lfc_thr, "Pure DTU Switch",
              ifelse(abs(df$dIF) >= dif_thr & abs(df$gene_log2FC) >= lfc_thr, "Coupled DTU + DGE",
              ifelse(abs(df$dIF) < dif_thr & abs(df$gene_log2FC) >= lfc_thr, "DGE only", "Background")))
  list(data = df, dif_thr = dif_thr, lfc_thr = lfc_thr, counts = as.list(table(df$class)))
}

ts_plot_dtu_quadrant <- function(dtu_res, title = NULL) {
  if (is.null(dtu_res) || nrow(dtu_res$data) == 0L) {
    return(.lw5_empty_plot("No DTU data available.", title = title))
  }
  df <- dtu_res$data
  cols <- c("Pure DTU Switch" = "#0D9488", "Coupled DTU + DGE" = "#7C3AED",
            "DGE only" = "#F59E0B", "Background" = "#94A3B8")
  ggplot2::ggplot(df, ggplot2::aes(x = .data$gene_log2FC, y = .data$dIF, color = .data$class)) +
    ggplot2::geom_point(alpha = 0.72, size = 1.8) +
    ggplot2::geom_vline(xintercept = c(-dtu_res$lfc_thr, dtu_res$lfc_thr), linetype = "dashed", color = "#64748B") +
    ggplot2::geom_hline(yintercept = c(-dtu_res$dif_thr, dtu_res$dif_thr), linetype = "dashed", color = "#64748B") +
    ggplot2::scale_color_manual(values = cols, name = "Category") +
    ggplot2::labs(title = title %||% "DTU Isoform-Switch Quadrant (dIF vs Gene log2FC)",
                  x = "Parent gene log2FC", y = "Delta Isoform Fraction (dIF)") +
    .lw5_theme(10)
}

ts_plot_dtu_consequences <- function(conseq_df, title = NULL) {
  if (!is.data.frame(conseq_df) || nrow(conseq_df) == 0L ||
      !all(c("consequence", "prop_gain") %in% colnames(conseq_df))) {
    return(.lw5_empty_plot("No DTU consequence enrichment data.", title = title))
  }
  df <- conseq_df
  df$delta <- as.numeric(df$prop_gain) - 0.5
  ggplot2::ggplot(df, ggplot2::aes(x = stats::reorder(.data$consequence, .data$delta), y = .data$delta)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$consequence, y = 0, yend = .data$delta), color = "#64748B") +
    ggplot2::geom_point(ggplot2::aes(color = .data$delta > 0), size = 3.2, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = c(`TRUE` = "#0D9488", `FALSE` = "#DC2626")) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#475569") +
    ggplot2::coord_flip() +
    ggplot2::labs(title = title %||% "Isoform Switch Consequence Bias",
                  x = NULL, y = "Proportion Gain - 0.50") +
    .lw5_theme(10)
}

# ── LIT-28 : WGCNA Hub-Gene kME-vs-GS & Module Preservation ──────────────────

ts_compute_wgcna_hub_scatter <- function(kme_vec, gs_vec, gene_ids = NULL,
                                         kme_thr = 0.80, gs_thr = 0.20) {
  kme <- as.numeric(kme_vec)
  gs  <- as.numeric(gs_vec)
  if (length(kme) != length(gs) || length(kme) < 5L) {
    stop("kme_vec and gs_vec must have matching length >= 5.")
  }
  gid <- if (!is.null(gene_ids) && length(gene_ids) == length(kme)) as.character(gene_ids) else paste0("G", seq_along(kme))
  ok <- is.finite(kme) & is.finite(gs)
  df <- data.frame(
    gene = gid[ok],
    abs_kME = abs(kme[ok]),
    abs_GS = abs(gs[ok]),
    is_hub = abs(kme[ok]) >= kme_thr & abs(gs[ok]) >= gs_thr,
    stringsAsFactors = FALSE
  )
  ct <- suppressWarnings(stats::cor.test(df$abs_kME, df$abs_GS))
  list(
    data = df,
    cor = unname(ct$estimate),
    pval = ct$p.value,
    kme_thr = kme_thr,
    gs_thr = gs_thr,
    n_hubs = sum(df$is_hub)
  )
}

ts_plot_wgcna_hub_scatter <- function(hub_res, module_name = "Module",
                                      trait_name = "Trait", title = NULL) {
  if (is.null(hub_res) || nrow(hub_res$data) == 0L) {
    return(.lw5_empty_plot("No kME/GS data available.", title = title))
  }
  df <- hub_res$data
  ggplot2::ggplot(df, ggplot2::aes(x = .data$abs_kME, y = .data$abs_GS, color = .data$is_hub)) +
    ggplot2::geom_point(alpha = 0.72, size = 1.8) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                         color = "#0F172A", linewidth = 0.7, inherit.aes = FALSE,
                         mapping = ggplot2::aes(x = .data$abs_kME, y = .data$abs_GS)) +
    ggplot2::geom_vline(xintercept = hub_res$kme_thr, linetype = "dashed", color = "#DC2626") +
    ggplot2::geom_hline(yintercept = hub_res$gs_thr, linetype = "dashed", color = "#DC2626") +
    ggplot2::scale_color_manual(values = c(`FALSE` = "#64748B", `TRUE` = "#0D9488"),
                                labels = c("Member", "Hub gene"), name = NULL) +
    ggplot2::labs(
      title = title %||% sprintf("%s vs %s — %d Hubs", module_name, trait_name, hub_res$n_hubs),
      subtitle = sprintf("r = %.3f, p = %.2g | thresholds: |kME|>=%.2f, |GS|>=%.2f",
                         hub_res$cor, hub_res$pval, hub_res$kme_thr, hub_res$gs_thr),
      x = "Module Membership |kME|", y = "Gene Significance |GS|"
    ) +
    .lw5_theme(10)
}

ts_plot_module_preservation <- function(pres_df, title = NULL) {
  if (!is.data.frame(pres_df) || nrow(pres_df) == 0L ||
      !all(c("module", "module_size", "Zsummary") %in% colnames(pres_df))) {
    return(.lw5_empty_plot("No module preservation data available.", title = title))
  }
  df <- pres_df
  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = .data$module_size, y = .data$Zsummary, label = .data$module)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 2, fill = "#FEE2E2", alpha = 0.45) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 2, ymax = 10, fill = "#FEF3C7", alpha = 0.35) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 10, ymax = Inf, fill = "#DCFCE7", alpha = 0.35) +
    ggplot2::geom_point(size = 3.0, color = "#0284C7") +
    ggplot2::geom_text(vjust = -0.8, size = 2.8) +
    ggplot2::geom_hline(yintercept = c(2, 10), linetype = "dashed", color = "#475569") +
    ggplot2::labs(title = "Preservation Zsummary", x = "Module size (genes)", y = "Zsummary") +
    .lw5_theme(10)

  if ("medianRank" %in% colnames(df)) {
    p2 <- ggplot2::ggplot(df, ggplot2::aes(x = .data$module_size, y = .data$medianRank, label = .data$module)) +
      ggplot2::geom_point(size = 3.0, color = "#7C3AED") +
      ggplot2::geom_text(vjust = -0.8, size = 2.8) +
      ggplot2::scale_y_reverse() +
      ggplot2::labs(title = "Size-Independent medianRank", x = "Module size (genes)", y = "medianRank (lower = better)") +
      .lw5_theme(10)
    if (.lw5_has_pkg("patchwork")) {
      out <- patchwork::wrap_plots(p1, p2, ncol = 2L)
      if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
      return(out)
    }
  }
  p1
}

# ── LIT-29 : Metabolomics ChemRICH & mQACC Pooled-QC Diagnostics ─────────────

ts_compute_chemrich <- function(class_vec, pval_vec, fc_vec) {
  cls <- as.character(class_vec)
  pv <- as.numeric(pval_vec)
  fc <- as.numeric(fc_vec)
  if (length(cls) != length(pv) || length(pv) != length(fc) || length(pv) < 4L) {
    stop("class_vec, pval_vec and fc_vec must have matching length >= 4.")
  }
  ok <- !is.na(cls) & nzchar(cls) & is.finite(pv) & is.finite(fc)
  cls <- cls[ok]; pv <- pmin(pmax(pv[ok], 1e-12), 1); fc <- fc[ok]
  u_cls <- unique(cls)
  rows <- lapply(u_cls, function(k) {
    idx <- which(cls == k)
    if (length(idx) < 2L) return(NULL)
    p_sub <- pv[idx]
    ks <- suppressWarnings(stats::ks.test(p_sub, "punif", alternative = "greater"))
    alt <- idx[p_sub < 0.05]
    ratio_up <- if (length(alt) > 0L) mean(fc[alt] > 0) else mean(fc[idx] > 0)
    data.frame(
      chemical_class = k,
      n_metabolites = length(idx),
      n_altered = length(alt),
      ks_pval = unname(ks$p.value),
      neg_log10_p = -log10(max(unname(ks$p.value), 1e-12)),
      altered_ratio_up = ratio_up,
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(df) || nrow(df) == 0L) {
    return(data.frame())
  }
  df$fdr <- stats::p.adjust(df$ks_pval, method = "BH")
  df[order(df$ks_pval), , drop = FALSE]
}

ts_plot_chemrich <- function(cr_df, title = NULL) {
  if (!is.data.frame(cr_df) || nrow(cr_df) == 0L) {
    return(.lw5_empty_plot("No ChemRICH class enrichment results.", title = title))
  }
  ggplot2::ggplot(cr_df, ggplot2::aes(x = .data$altered_ratio_up, y = .data$neg_log10_p,
                                      size = .data$n_metabolites, color = .data$altered_ratio_up,
                                      label = .data$chemical_class)) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::geom_text(vjust = -1.0, size = 2.8, show.legend = FALSE) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#DC2626") +
    ggplot2::scale_color_gradient2(low = "#0284C7", mid = "#94A3B8", high = "#DC2626",
                                   midpoint = 0.5, limits = c(0, 1), name = "Up share") +
    ggplot2::labs(title = title %||% "ChemRICH Chemical-Class Impact (KS Test)",
                  x = "Fraction increased (Up / Total)", y = "-log10(KS p-value)",
                  size = "Set size") +
    .lw5_theme(10)
}

ts_compute_mqacc_qc <- function(qc_mat, sample_mat = NULL, run_order = NULL) {
  qm <- as.matrix(qc_mat)
  if (nrow(qm) < 2L || ncol(qm) < 3L) {
    stop("qc_mat must be features x >=3 pooled QC injections.")
  }
  mu_q <- rowMeans(qm, na.rm = TRUE)
  sd_q <- apply(qm, 1L, stats::sd, na.rm = TRUE)
  rsd <- 100 * sd_q / pmax(abs(mu_q), 1e-12)
  d_ratio <- if (!is.null(sample_mat) && nrow(sample_mat) == nrow(qm)) {
    sd_s <- apply(as.matrix(sample_mat), 1L, stats::sd, na.rm = TRUE)
    sd_q / pmax(sd_s, 1e-12)
  } else {
    rep(NA_real_, nrow(qm))
  }
  drift_df <- data.frame(
    injection = if (!is.null(run_order) && length(run_order) == ncol(qm)) as.numeric(run_order) else seq_len(ncol(qm)),
    median_signal = apply(qm, 2L, stats::median, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  list(
    features = data.frame(feature = rownames(qm) %||% seq_len(nrow(qm)),
                          rsd_pct = rsd, d_ratio = d_ratio, stringsAsFactors = FALSE),
    drift = drift_df,
    pct_below_20 = 100 * mean(rsd <= 20, na.rm = TRUE),
    pct_below_30 = 100 * mean(rsd <= 30, na.rm = TRUE),
    median_d_ratio = if (any(is.finite(d_ratio))) stats::median(d_ratio, na.rm = TRUE) else NA_real_
  )
}

ts_plot_mqacc_qc <- function(mq_res, title = NULL) {
  if (is.null(mq_res) || nrow(mq_res$features) == 0L) {
    return(.lw5_empty_plot("No mQACC pooled-QC data.", title = title))
  }
  ft <- mq_res$features[is.finite(mq_res$features$rsd_pct), , drop = FALSE]
  p1 <- ggplot2::ggplot(ft, ggplot2::aes(x = .data$rsd_pct)) +
    ggplot2::stat_ecdf(color = "#0284C7", linewidth = 0.95) +
    ggplot2::geom_vline(xintercept = c(15, 20, 30), linetype = "dashed",
                        color = c("#16A34A", "#F59E0B", "#DC2626"), linewidth = 0.6) +
    ggplot2::coord_cartesian(xlim = c(0, min(100, max(35, stats::quantile(ft$rsd_pct, 0.98, na.rm = TRUE))))) +
    ggplot2::labs(title = sprintf("Pooled-QC %%RSD ECDF (%.1f%% <= 20%%)", mq_res$pct_below_20),
                  x = "QC %RSD", y = "Cumulative fraction") +
    .lw5_theme(10)

  dr <- mq_res$drift
  p2 <- ggplot2::ggplot(dr, ggplot2::aes(x = .data$injection, y = .data$median_signal)) +
    ggplot2::geom_point(size = 2.5, color = "#0D9488") +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE, color = "#0F172A", linewidth = 0.7) +
    ggplot2::labs(title = "Injection-Order Signal Drift", x = "Run order", y = "Median QC signal") +
    .lw5_theme(10)

  if (.lw5_has_pkg("patchwork")) {
    out <- patchwork::wrap_plots(p1, p2, ncol = 2L)
    if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
    return(out)
  }
  p1
}

# ── LIT-30 : Lipidomics Active-Reaction Network (BioPAN-style Z-scores) ──────

ts_compute_biopan_reactions <- function(lipid_mat, group_vec,
                                        ref_group = NULL, case_group = NULL) {
  lm_mat <- as.matrix(lipid_mat)
  g <- as.character(group_vec)
  u_g <- unique(g[!is.na(g)])
  if (length(u_g) < 2L || ncol(lm_mat) != length(g)) {
    stop("Need at least 2 groups matching columns of lipid_mat.")
  }
  if (is.null(ref_group) || !(ref_group %in% u_g)) ref_group <- u_g[1L]
  if (is.null(case_group) || !(case_group %in% u_g) || case_group == ref_group) {
    case_group <- setdiff(u_g, ref_group)[1L]
  }
  # Aggregate species to lipid classes (prefix before first space/paren/digit)
  rn <- rownames(lm_mat) %||% character(0)
  cls <- sub("[^A-Za-z].*$", "", rn)
  valid <- nzchar(cls)
  if (sum(valid) < 2L) stop("No valid lipid class names found in rownames.")
  cls_sums <- rowsum(pmax(lm_mat[valid, , drop = FALSE], 0), group = cls[valid], reorder = FALSE)

  rxns <- data.frame(
    from = c("DAG", "DAG", "PE", "PC", "PI", "PS", "Cer", "DAG", "PC"),
    to   = c("PC",  "PE",  "PC", "LPC", "LPI", "PE", "SM", "TAG", "PS"),
    gene = c("CEPT1", "CEPT1", "PEMT", "PLA2G2A", "PLA2G4A", "PISD", "SGMS1/2", "DGAT1/2", "PTDSS1"),
    stringsAsFactors = FALSE
  )
  idx_r <- which(g == ref_group)
  idx_c <- which(g == case_group)
  rows <- lapply(seq_len(nrow(rxns)), function(i) {
    f <- rxns$from[i]; t <- rxns$to[i]
    if (!all(c(f, t) %in% rownames(cls_sums))) return(NULL)
    ratio <- log2((cls_sums[t, ] + 1e-6) / (cls_sums[f, ] + 1e-6))
    x_r <- ratio[idx_r]; x_c <- ratio[idx_c]
    se <- sqrt(stats::var(x_c, na.rm = TRUE) / length(x_c) + stats::var(x_r, na.rm = TRUE) / length(x_r))
    z <- if (is.finite(se) && se > 0) (mean(x_c, na.rm = TRUE) - mean(x_r, na.rm = TRUE)) / se else 0
    data.frame(from = f, to = t, gene = rxns$gene[i], z_score = z,
               status = ifelse(z > 1.645, "Activated", ifelse(z < -1.645, "Suppressed", "Neutral")),
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(res)) res <- data.frame(from = character(0), to = character(0),
                                      gene = character(0), z_score = numeric(0), status = character(0))
  list(reactions = res, ref_group = ref_group, case_group = case_group, classes = rownames(cls_sums))
}

ts_plot_biopan_network <- function(bp_res, title = NULL) {
  if (is.null(bp_res) || nrow(bp_res$reactions) == 0L) {
    return(.lw5_empty_plot("No matched lipid conversion pairs (e.g., PC, PE, DAG, LPC, Cer, SM).", title = title))
  }
  rx <- bp_res$reactions
  rx$label <- paste0(rx$from, " -> ", rx$to, " (", rx$gene, ")")
  ggplot2::ggplot(rx, ggplot2::aes(x = stats::reorder(.data$label, .data$z_score),
                                   y = .data$z_score, fill = .data$status)) +
    ggplot2::geom_col(alpha = 0.88) +
    ggplot2::geom_hline(yintercept = c(-1.645, 1.645), linetype = "dashed", color = "#475569") +
    ggplot2::scale_fill_manual(values = c(Activated = "#0D9488", Suppressed = "#DC2626", Neutral = "#94A3B8")) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = title %||% sprintf("BioPAN Lipid Reaction Z-scores (%s vs %s)",
                                             bp_res$case_group, bp_res$ref_group),
                  x = "Enzymatic conversion", y = "Flux Z-score", fill = "Status") +
    .lw5_theme(10)
}

# ── LIT-31 : mRNA vs Protein 9-Zone Translational Buffering (Deming/TLS) ─────

ts_compute_mrna_protein_9zone <- function(df, mrna_col = "mrna_log2FC",
                                          prot_col = "prot_log2FC",
                                          gene_col = "gene", thr = 0.50) {
  if (!is.data.frame(df) || !all(c(mrna_col, prot_col) %in% colnames(df))) {
    stop("df must contain mrna_col and prot_col.")
  }
  x <- as.numeric(df[[mrna_col]])
  y <- as.numeric(df[[prot_col]])
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 5L) stop("At least 5 matched features are required.")
  g <- if (gene_col %in% colnames(df)) as.character(df[[gene_col]])[ok] else as.character(seq_along(x))

  xm <- ifelse(x > thr, "m+", ifelse(x < -thr, "m-", "m0"))
  pm <- ifelse(y > thr, "p+", ifelse(y < -thr, "p-", "p0"))
  zone <- paste0(xm, "/", pm)

  # Orthogonal / Deming (TLS) regression slope via PCA
  pc <- stats::prcomp(cbind(x, y), center = TRUE, scale. = FALSE)
  v1 <- pc$rotation[, 1L]
  tls_slope <- if (abs(v1[1L]) > 1e-12) v1[2L] / v1[1L] else NA_real_
  tls_int <- mean(y) - tls_slope * mean(x)

  list(
    data = data.frame(gene = g, mrna_log2FC = x, prot_log2FC = y, zone = zone, stringsAsFactors = FALSE),
    counts = as.data.frame(table(zone = zone), stringsAsFactors = FALSE),
    cor = stats::cor(x, y),
    tls_slope = tls_slope,
    tls_intercept = tls_int,
    thr = thr
  )
}

ts_plot_mrna_protein_9zone <- function(res, title = NULL) {
  if (is.null(res) || nrow(res$data) == 0L) {
    return(.lw5_empty_plot("No matched mRNA/Protein fold-change data.", title = title))
  }
  df <- res$data
  ggplot2::ggplot(df, ggplot2::aes(x = .data$mrna_log2FC, y = .data$prot_log2FC, color = .data$zone)) +
    ggplot2::geom_point(alpha = 0.7, size = 1.6) +
    ggplot2::geom_vline(xintercept = c(-res$thr, res$thr), linetype = "dashed", color = "#64748B") +
    ggplot2::geom_hline(yintercept = c(-res$thr, res$thr), linetype = "dashed", color = "#64748B") +
    {
      if (is.finite(res$tls_slope)) {
        ggplot2::geom_abline(slope = res$tls_slope, intercept = res$tls_intercept,
                             color = "#0F172A", linewidth = 0.85)
      }
    } +
    ggplot2::labs(
      title = title %||% "mRNA vs Protein — 9-Zone Buffering",
      subtitle = sprintf("Pearson r = %.3f | Deming/TLS slope = %.2f | threshold = +/-%.2f",
                         res$cor, res$tls_slope, res$thr),
      x = "mRNA log2FC", y = "Protein log2FC", color = "Zone"
    ) +
    .lw5_theme(10)
}

# ── LIT-32 : Temporal Fuzzy C-Means & Double-Sigmoid Impulse Fit ─────────────

ts_compute_fuzzy_temporal <- function(expr_mat, k = 4L, m = 1.8, alpha = 0.50, seed = 42L) {
  em <- as.matrix(expr_mat)
  if (nrow(em) < k + 2L || ncol(em) < 3L) {
    stop("expr_mat must have >= k+2 features and >= 3 timepoints.")
  }
  # Z-score per feature
  z <- t(scale(t(em)))
  z[!is.finite(z)] <- 0
  set.seed(seed)
  if (.lw5_has_pkg("e1071")) {
    cm <- e1071::cmeans(z, centers = as.integer(k), m = m, method = "cmeans")
    mem <- cm$membership
    cl <- cm$cluster
    centers <- cm$centers
  } else {
    km <- stats::kmeans(z, centers = as.integer(k), nstart = 10L)
    cl <- km$cluster
    centers <- km$centers
    mem <- matrix(0, nrow = nrow(z), ncol = as.integer(k))
    mem[cbind(seq_len(nrow(z)), cl)] <- 1
  }
  max_mem <- apply(mem, 1L, max)
  sil_mean <- NA_real_
  if (.lw5_has_pkg("cluster") && length(unique(cl)) >= 2L) {
    si <- cluster::silhouette(cl, stats::dist(z))
    sil_mean <- mean(si[, "sil_width"])
  }
  list(
    z_mat = z,
    cluster = cl,
    membership = mem,
    max_membership = max_mem,
    is_core = max_mem >= alpha,
    centers = centers,
    alpha = alpha,
    silhouette_mean = sil_mean,
    timepoints = colnames(em) %||% paste0("T", seq_len(ncol(em)))
  )
}

ts_plot_fuzzy_temporal <- function(fz_res, title = NULL) {
  if (is.null(fz_res) || is.null(fz_res$z_mat)) {
    return(.lw5_empty_plot("No fuzzy temporal clustering data.", title = title))
  }
  z <- fz_res$z_mat
  tp <- seq_len(ncol(z))
  idx_core <- which(fz_res$is_core)
  if (length(idx_core) == 0L) idx_core <- seq_len(nrow(z))
  rows <- lapply(idx_core, function(i) {
    data.frame(gene = i, t = tp, expr = z[i, ],
               cluster = paste0("C", fz_res$cluster[i]),
               mem = fz_res$max_membership[i], stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)
  ctr <- do.call(rbind, lapply(seq_len(nrow(fz_res$centers)), function(k) {
    data.frame(t = tp, expr = fz_res$centers[k, ], cluster = paste0("C", k), stringsAsFactors = FALSE)
  }))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$t, y = .data$expr, group = .data$gene, alpha = .data$mem)) +
    ggplot2::geom_line(color = "#0284C7", linewidth = 0.5) +
    ggplot2::geom_line(data = ctr, ggplot2::aes(x = .data$t, y = .data$expr, group = .data$cluster),
                       inherit.aes = FALSE, color = "#0F172A", linewidth = 1.1) +
    ggplot2::facet_wrap(~cluster) +
    ggplot2::scale_x_continuous(breaks = tp, labels = fz_res$timepoints) +
    ggplot2::scale_alpha_continuous(range = c(0.18, 0.8), name = "Membership") +
    ggplot2::labs(title = title %||% sprintf("Fuzzy C-Means Temporal Profiles (alpha>=%.2f, sil=%.2f)",
                                             fz_res$alpha, fz_res$silhouette_mean %||% NA_real_),
                  x = "Timepoint", y = "Z-score") +
    .lw5_theme(10)
}

ts_compute_impulse_fit <- function(time_vec, expr_vec) {
  t_v <- as.numeric(time_vec)
  y_v <- as.numeric(expr_vec)
  ok <- is.finite(t_v) & is.finite(y_v)
  t_v <- t_v[ok]; y_v <- y_v[ok]
  if (length(t_v) < 5L) stop("Need >= 5 finite timepoint observations.")

  impulse_fn <- function(par, tt) {
    b <- par[1L]; h0 <- par[2L]; h1 <- par[3L]; h2 <- par[4L]; t1 <- par[5L]; t2 <- par[6L]
    s1 <- h0 + (h1 - h0) / (1 + exp(-b * (tt - t1)))
    s2 <- h2 + (h1 - h2) / (1 + exp( b * (tt - t2)))
    (s1 * s2) / max(abs(h1), 1e-6)
  }
  t_rng <- range(t_v)
  p0 <- c(b = 1, h0 = y_v[1L], h1 = max(y_v), h2 = y_v[length(y_v)],
          t1 = t_rng[1L] + 0.3 * diff(t_rng),
          t2 = t_rng[1L] + 0.7 * diff(t_rng))
  opt <- tryCatch(
    stats::nlminb(p0, function(p) sum((y_v - impulse_fn(p, t_v))^2),
                  lower = c(0.05, min(y_v) - 5, min(y_v) - 5, min(y_v) - 5, t_rng[1L], t_rng[1L]),
                  upper = c(10,   max(y_v) + 5, max(y_v) + 5, max(y_v) + 5, t_rng[2L], t_rng[2L])),
    error = function(e) list(par = p0, objective = sum((y_v - mean(y_v))^2))
  )
  grid_t <- seq(t_rng[1L], t_rng[2L], length.out = 80L)
  pred_g <- impulse_fn(opt$par, grid_t)
  pred_t <- impulse_fn(opt$par, t_v)
  sse_tot <- sum((y_v - mean(y_v))^2)
  r2 <- if (sse_tot > 0) 1 - sum((y_v - pred_t)^2) / sse_tot else 0
  list(
    raw = data.frame(time = t_v, expr = y_v, stringsAsFactors = FALSE),
    curve = data.frame(time = grid_t, fit = pred_g, stringsAsFactors = FALSE),
    params = opt$par,
    t1 = unname(opt$par[5L]),
    t2 = unname(opt$par[6L]),
    r2 = r2
  )
}

ts_plot_impulse_fit <- function(imp_res, gene_name = "Gene", title = NULL) {
  if (is.null(imp_res) || nrow(imp_res$curve) == 0L) {
    return(.lw5_empty_plot("No impulse fit available.", title = title))
  }
  ggplot2::ggplot() +
    ggplot2::geom_point(data = imp_res$raw, ggplot2::aes(x = .data$time, y = .data$expr),
                        size = 2.6, color = "#0284C7") +
    ggplot2::geom_line(data = imp_res$curve, ggplot2::aes(x = .data$time, y = .data$fit),
                       linewidth = 1.0, color = "#0F172A") +
    ggplot2::geom_vline(xintercept = c(imp_res$t1, imp_res$t2),
                        linetype = "dashed", color = c("#0D9488", "#DC2626"), linewidth = 0.6) +
    ggplot2::labs(title = title %||% sprintf("Impulse Kinetics — %s (R2=%.2f)", gene_name, imp_res$r2),
                  subtitle = sprintf("Onset t1=%.2f | Offset t2=%.2f", imp_res$t1, imp_res$t2),
                  x = "Time", y = "Expression") +
    .lw5_theme(10)
}
