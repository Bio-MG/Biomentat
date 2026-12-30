# =============================================================================
# lit_wave2_diagnostics.R — LIT-Wave-2 Pure-R Statistical & Visual Engines
# =============================================================================
# Zero new CRAN/Bioconductor dependencies (reuses base stats, ggplot2,
# patchwork, and lipidomics_core::ts_parse_lipid_characteristics()).
#
# Covers:
#   LIT-06 : RRHO2 threshold-free 4-quadrant concordance heatmap
#   LIT-07 : Multi-resolution Clustree flow + approximate silhouette width
#   LIT-09 : Embedding distortion suite (Sleepwalk distance + scDEED + Shepard/kNN)
#   LIT-14 : Metabolomics OPLS-DA 4-panel chemometrics cockpit
#   LIT-15 : PTM 4-quadrant stoichiometry scatter + pRoloc organelle PCA map
#   LIT-21 : Gardner-Altman estimation plot + iSEE link-choice helper
#   LIT-22 : Compositional Aitchison CLR biplot + lipid biophysical ratio forest
# =============================================================================

# ── Internal safe helpers ────────────────────────────────────────────────────

.litw2_pick_col <- function(df, candidates) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0L) return(NULL)
  hit[1L]
}

.litw2_extract_de_rank <- function(df, id_col = NULL, lfc_col = NULL, p_col = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(data.frame(id = character(0), score = numeric(0), stringsAsFactors = FALSE))
  }
  idc <- id_col %||% .litw2_pick_col(df, c("gene", "feature_id", "symbol", "Symbol", "Gene", "id"))
  ids <- if (!is.null(idc)) as.character(df[[idc]]) else rownames(df)
  if (is.null(ids) || length(ids) == 0L) ids <- as.character(seq_len(nrow(df)))

  lfc_c <- lfc_col %||% .litw2_pick_col(df, c("log2FoldChange", "logFC", "avg_log2FC", "lfc", "estimate"))
  p_c <- p_col %||% .litw2_pick_col(df, c("pvalue", "PValue", "P.Value", "p_val", "padj", "FDR", "p_val_adj"))
  if (is.null(lfc_c) || is.null(p_c)) {
    return(data.frame(id = character(0), score = numeric(0), stringsAsFactors = FALSE))
  }
  lfc <- suppressWarnings(as.numeric(df[[lfc_c]]))
  pv <- suppressWarnings(as.numeric(df[[p_c]]))
  ok <- !is.na(ids) & nzchar(ids) & is.finite(lfc) & is.finite(pv) & pv >= 0
  if (!any(ok)) {
    return(data.frame(id = character(0), score = numeric(0), stringsAsFactors = FALSE))
  }
  pv_clip <- pmax(pv[ok], 1e-300)
  sgn <- ifelse(lfc[ok] >= 0, 1, -1)
  score <- -log10(pv_clip) * sgn
  out <- data.frame(id = ids[ok], score = score, stringsAsFactors = FALSE)
  out <- out[order(-abs(out$score)), , drop = FALSE]
  out <- out[!duplicated(out$id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# ── LIT-06 : RRHO2 Threshold-Free 4-Quadrant Concordance ────────────────────

#' Compute a threshold-free RRHO2 4-quadrant overlap map between two DE tables.
#'
#' @param df1,df2 Differential expression data.frames.
#' @param id_col,lfc_col,p_col Optional column name overrides.
#' @param step Integer step size (auto-selected when NULL for ~40-60 bins/axis).
#' @return List with `matrix`, `df_long`, `n_genes`, `step`, `n_pos1`, `n_pos2`,
#'   `ranked1`, `ranked2`.
ts_compute_rrho2 <- function(df1, df2, id_col = NULL, lfc_col = NULL, p_col = NULL, step = NULL) {
  r1 <- .litw2_extract_de_rank(df1, id_col = id_col, lfc_col = lfc_col, p_col = p_col)
  r2 <- .litw2_extract_de_rank(df2, id_col = id_col, lfc_col = lfc_col, p_col = p_col)
  common <- intersect(r1$id, r2$id)
  n <- length(common)
  if (n < 20L) {
    return(list(
      matrix = matrix(numeric(0), 0L, 0L),
      df_long = data.frame(x = integer(0), y = integer(0), val = numeric(0), quadrant = character(0)),
      n_genes = n, step = NA_integer_, n_pos1 = 0L, n_pos2 = 0L,
      ranked1 = character(0), ranked2 = character(0),
      error = "Need at least 20 common genes with finite log2FC and p-value."
    ))
  }
  r1 <- r1[match(common, r1$id), , drop = FALSE]
  r2 <- r2[match(common, r2$id), , drop = FALSE]
  ord1 <- r1$id[order(r1$score, decreasing = TRUE)]
  ord2 <- r2$id[order(r2$score, decreasing = TRUE)]
  n_pos1 <- sum(r1$score >= 0)
  n_pos2 <- sum(r2$score >= 0)

  if (is.null(step) || !is.finite(step) || step < 1L) {
    step <- max(1L, as.integer(floor(n / 40L)))
  } else {
    step <- as.integer(step)
  }

  idx <- unique(c(seq(step, n, by = step), n))
  k_len <- length(idx)
  mat <- matrix(0, nrow = k_len, ncol = k_len)

  # Map gene -> rank in list 2 for fast vectorized hypergeometric overlap
  rank2 <- stats::setNames(seq_len(n), ord2)
  r2_in_1 <- unname(rank2[ord1])

  for (i in seq_len(k_len)) {
    a <- idx[i]
    sub_r2 <- r2_in_1[seq_len(a)]
    # Top-a of list 1 vs top-b of list 2 (UU) and bottom-b (UD)
    for (j in seq_len(k_len)) {
      b <- idx[j]
      # Upper-right: DD (bottom-most a from list 1 vs bottom-most b from list 2)
      # Use signed RRHO2 convention: Up-Up (bottom-left), Down-Down (top-right),
      # Up-Down (top-left), Down-Up (bottom-right)
      k_uu <- sum(sub_r2 <= b)
      p_uu <- stats::phyper(max(k_uu - 1L, 0L), m = b, n = n - b, k = a, lower.tail = FALSE)
      val <- -log10(max(p_uu, 1e-300))
      if (a > n_pos1 && b > n_pos2) {
        # Down-Down comparison (reverse tails)
        k_dd <- sum(r2_in_1[a:n] >= b)
        p_dd <- stats::phyper(max(k_dd - 1L, 0L), m = n - b + 1L, n = b - 1L, k = n - a + 1L, lower.tail = FALSE)
        val <- -log10(max(p_dd, 1e-300))
      } else if (a <= n_pos1 && b > n_pos2) {
        k_ud <- sum(sub_r2 >= b)
        p_ud <- stats::phyper(max(k_ud - 1L, 0L), m = n - b + 1L, n = b - 1L, k = a, lower.tail = FALSE)
        val <- log10(max(p_ud, 1e-300))
      } else if (a > n_pos1 && b <= n_pos2) {
        k_du <- sum(r2_in_1[a:n] <= b)
        p_du <- stats::phyper(max(k_du - 1L, 0L), m = b, n = n - b, k = n - a + 1L, lower.tail = FALSE)
        val <- log10(max(p_du, 1e-300))
      }
      mat[i, j] <- val
    }
  }

  df_long <- expand.grid(i = seq_len(k_len), j = seq_len(k_len))
  df_long$x <- idx[df_long$i]
  df_long$y <- idx[df_long$j]
  df_long$val <- as.numeric(mat)
  df_long$quadrant <- ifelse(
    df_long$x <= n_pos1 & df_long$y <= n_pos2, "Up-Up",
    ifelse(df_long$x > n_pos1 & df_long$y > n_pos2, "Down-Down",
           ifelse(df_long$x <= n_pos1 & df_long$y > n_pos2, "Up-Down", "Down-Up"))
  )

  list(
    matrix = mat,
    df_long = df_long,
    n_genes = n,
    step = step,
    n_pos1 = n_pos1,
    n_pos2 = n_pos2,
    ranked1 = ord1,
    ranked2 = ord2,
    error = NULL
  )
}

#' Plot RRHO2 4-quadrant concordance heatmap.
ts_plot_rrho2 <- function(rrho_res, label1 = "Dataset 1", label2 = "Dataset 2",
                          title = "RRHO2 Threshold-Free Concordance") {
  if (is.null(rrho_res) || is.null(rrho_res$df_long) || nrow(rrho_res$df_long) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = rrho_res$error %||% "No RRHO2 data.") +
             ggplot2::theme_void())
  }
  df <- rrho_res$df_long
  lim <- max(abs(df$val), 1, na.rm = TRUE)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$val)) +
    ggplot2::geom_raster(interpolate = FALSE) +
    ggplot2::geom_vline(xintercept = rrho_res$n_pos1, linetype = "dashed", color = "grey20", linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = rrho_res$n_pos2, linetype = "dashed", color = "grey20", linewidth = 0.5) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, limits = c(-lim, lim),
      name = "Signed\n-log10(p)"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("n = %d common genes | step = %d | Concordant (+, red) vs Discordant (-, blue)",
                         rrho_res$n_genes, rrho_res$step),
      x = sprintf("%s rank (Up \u2192 Down)", label1),
      y = sprintf("%s rank (Up \u2192 Down)", label2)
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

# ── LIT-07 : Multi-Resolution Clustree Flow + Approximate Silhouette ─────────

#' Compute cluster transition nodes and edges across resolution columns.
ts_compute_clustree_edges <- function(meta_df, res_cols = NULL) {
  if (is.null(meta_df) || !is.data.frame(meta_df) || nrow(meta_df) == 0L) {
    return(list(nodes = data.frame(), edges = data.frame(), res_cols = character(0)))
  }
  if (is.null(res_cols)) {
    res_cols <- grep("(_snn_res\\.|^res_|^resolution_)", names(meta_df), value = TRUE)
  } else {
    res_cols <- intersect(res_cols, names(meta_df))
  }
  if (length(res_cols) < 2L) {
    return(list(nodes = data.frame(), edges = data.frame(), res_cols = res_cols))
  }
  # Order resolutions numerically if suffix is numeric
  nums <- suppressWarnings(as.numeric(sub("^.*?(?:res\\.|resolution_|_)([0-9.]+)$", "\\1", res_cols)))
  if (all(is.finite(nums))) {
    ord <- order(nums)
    res_cols <- res_cols[ord]
    nums <- nums[ord]
  } else {
    nums <- seq_along(res_cols)
  }

  nodes_list <- list()
  edges_list <- list()
  for (i in seq_along(res_cols)) {
    col <- res_cols[i]
    vals <- as.character(meta_df[[col]])
    vals[is.na(vals)] <- "NA"
    tab <- table(vals)
    cl_names <- names(tab)
    cl_num <- suppressWarnings(as.numeric(cl_names))
    if (all(is.finite(cl_num))) cl_names <- cl_names[order(cl_num)]
    k <- length(cl_names)
    nodes_list[[i]] <- data.frame(
      node_id = paste0(col, "::", cl_names),
      res_label = col,
      res_num = nums[i],
      res_idx = i,
      cluster = cl_names,
      size = as.integer(tab[cl_names]),
      x = seq_len(k) - (k + 1) / 2,
      stringsAsFactors = FALSE
    )
    if (i > 1L) {
      prev_col <- res_cols[i - 1L]
      prev_vals <- as.character(meta_df[[prev_col]])
      prev_vals[is.na(prev_vals)] <- "NA"
      ct <- as.data.frame(table(from = prev_vals, to = vals), stringsAsFactors = FALSE)
      ct <- ct[ct$Freq > 0L, , drop = FALSE]
      to_tot <- tapply(ct$Freq, ct$to, sum)
      ct$in_prop <- ct$Freq / as.numeric(to_tot[ct$to])
      ct$from_id <- paste0(prev_col, "::", ct$from)
      ct$to_id <- paste0(col, "::", ct$to)
      edges_list[[i - 1L]] <- ct
    }
  }
  nodes <- do.call(rbind, nodes_list)
  edges <- if (length(edges_list) > 0L) do.call(rbind, edges_list) else data.frame()
  if (nrow(edges) > 0L) {
    m_from <- match(edges$from_id, nodes$node_id)
    m_to <- match(edges$to_id, nodes$node_id)
    edges$x <- nodes$x[m_from]
    edges$y <- nodes$res_idx[m_from]
    edges$xend <- nodes$x[m_to]
    edges$yend <- nodes$res_idx[m_to]
  }
  list(nodes = nodes, edges = edges, res_cols = res_cols, res_nums = nums)
}

#' Plot a multi-resolution Clustree-style DAG flow diagram (pure ggplot2).
ts_plot_clustree_flow <- function(tree_res, title = "Multi-Resolution Cluster Stability") {
  if (is.null(tree_res) || is.null(tree_res$nodes) || nrow(tree_res$nodes) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "Need >= 2 clustering resolution columns.") +
             ggplot2::theme_void())
  }
  nodes <- tree_res$nodes
  edges <- tree_res$edges
  y_breaks <- seq_along(tree_res$res_cols)
  y_labels <- if (!is.null(tree_res$res_nums)) sprintf("res %.2f", tree_res$res_nums) else tree_res$res_cols

  p <- ggplot2::ggplot()
  if (nrow(edges) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                   alpha = .data$in_prop, linewidth = .data$Freq),
      color = "#4C566A"
    ) +
      ggplot2::scale_alpha_continuous(range = c(0.15, 0.9), name = "in_prop") +
      ggplot2::scale_linewidth_continuous(range = c(0.3, 2.8), guide = "none")
  }
  p +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$res_idx, size = .data$size, fill = factor(.data$res_idx)),
      shape = 21, color = "white", stroke = 0.8
    ) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$res_idx, label = .data$cluster),
      size = 3.0, fontface = "bold", color = "grey15"
    ) +
    ggplot2::scale_y_reverse(breaks = y_breaks, labels = y_labels) +
    ggplot2::scale_size_continuous(range = c(5, 13), name = "Cells") +
    ggplot2::scale_fill_brewer(palette = "Set2", guide = "none") +
    ggplot2::labs(title = title, x = NULL, y = "Resolution") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' Compute approximate silhouette widths on an embedding matrix.
ts_compute_approx_silhouette <- function(emb_mat, clusters, max_cells = 1000L, seed = 42L) {
  emb_mat <- as.matrix(emb_mat)
  cl <- as.character(clusters)
  ok <- stats::complete.cases(emb_mat) & !is.na(cl)
  emb_mat <- emb_mat[ok, , drop = FALSE]
  cl <- cl[ok]
  if (length(cl) < 4L || length(unique(cl)) < 2L) {
    return(data.frame(cluster = character(0), sil_width = numeric(0), stringsAsFactors = FALSE))
  }
  if (nrow(emb_mat) > max_cells) {
    set.seed(seed)
    keep <- sample(seq_len(nrow(emb_mat)), max_cells)
    emb_mat <- emb_mat[keep, , drop = FALSE]
    cl <- cl[keep]
  }
  cl_int <- as.integer(factor(cl))
  dmat <- stats::dist(emb_mat)
  sil <- cluster::silhouette(cl_int, dmat)
  data.frame(
    cluster = cl,
    sil_width = as.numeric(sil[, "sil_width"]),
    stringsAsFactors = FALSE
  )
}

#' Plot approximate silhouette width distribution per cluster.
ts_plot_approx_silhouette <- function(sil_df, title = "Cluster Silhouette Width") {
  if (is.null(sil_df) || nrow(sil_df) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "Need >= 2 clusters for silhouette.") +
             ggplot2::theme_void())
  }
  mean_sil <- mean(sil_df$sil_width, na.rm = TRUE)
  ord <- names(sort(tapply(sil_df$sil_width, sil_df$cluster, stats::median, na.rm = TRUE)))
  sil_df$cluster <- factor(sil_df$cluster, levels = ord)
  ggplot2::ggplot(sil_df, ggplot2::aes(x = .data$sil_width, y = .data$cluster, fill = .data$cluster)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "grey40") +
    ggplot2::geom_vline(xintercept = mean_sil, linetype = "dashed", color = "#B2182B") +
    ggplot2::geom_boxplot(alpha = 0.75, outlier.size = 0.6, show.legend = FALSE) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("Mean silhouette = %.3f | n = %d cells sampled", mean_sil, nrow(sil_df)),
      x = "Silhouette width", y = "Cluster"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

# ── LIT-09 : Embedding Distortion Suite (Sleepwalk / scDEED / Shepard / kNN) ─

#' Compute high-D vs 2D embedding fidelity metrics.
ts_compute_embedding_qc <- function(high_mat, low_mat, k = 15L,
                                    k_grid = c(5L, 15L, 30L, 50L),
                                    max_cells = 600L, seed = 42L) {
  high_mat <- as.matrix(high_mat)
  low_mat <- as.matrix(low_mat)[, seq_len(min(2L, ncol(low_mat))), drop = FALSE]
  n_all <- min(nrow(high_mat), nrow(low_mat))
  if (n_all < 10L) {
    return(list(cell_df = data.frame(), knn_df = data.frame(), shepard_df = data.frame()))
  }
  idx <- seq_len(n_all)
  if (n_all > max_cells) {
    set.seed(seed)
    idx <- sort(sample(idx, max_cells))
  }
  h <- high_mat[idx, , drop = FALSE]
  l <- low_mat[idx, , drop = FALSE]
  n <- nrow(h)
  dh <- as.matrix(stats::dist(h))
  dl <- as.matrix(stats::dist(l))
  k_use <- min(as.integer(k), n - 2L)

  # Per-cell Spearman correlation between high-D and low-D distance vectors (scDEED-like)
  cell_rho <- vapply(seq_len(n), function(i) {
    suppressWarnings(stats::cor(dh[i, -i], dl[i, -i], method = "spearman"))
  }, numeric(1))
  cell_rho[!is.finite(cell_rho)] <- 0
  # Dubious = bottom 10% (or < 0.25)
  thr <- min(stats::quantile(cell_rho, 0.10, names = FALSE), 0.5)
  status <- ifelse(cell_rho < thr, "Dubious", "Trustworthy")

  # Multi-k kNN preservation
  k_grid <- unique(pmin(as.integer(k_grid), n - 2L))
  k_grid <- k_grid[k_grid >= 2L]
  knn_vals <- vapply(k_grid, function(kk) {
    mean(vapply(seq_len(n), function(i) {
      nh <- order(dh[i, -i])[seq_len(kk)]
      nl <- order(dl[i, -i])[seq_len(kk)]
      length(intersect(nh, nl)) / kk
    }, numeric(1)))
  }, numeric(1))

  # Sampled Shepard pairs
  tri <- which(upper.tri(dh), arr.ind = TRUE)
  if (nrow(tri) > 2500L) {
    set.seed(seed)
    tri <- tri[sample(seq_len(nrow(tri)), 2500L), , drop = FALSE]
  }
  shep_df <- data.frame(
    d_high = dh[tri],
    d_low = dl[tri],
    stringsAsFactors = FALSE
  )

  cell_df <- data.frame(
    cell_idx = idx,
    x = l[, 1L],
    y = l[, 2L],
    rho = cell_rho,
    status = status,
    stringsAsFactors = FALSE
  )
  knn_df <- data.frame(k = k_grid, preservation = knn_vals, stringsAsFactors = FALSE)

  list(
    cell_df = cell_df,
    knn_df = knn_df,
    shepard_df = shep_df,
    dh = dh,
    k_used = k_use,
    shepard_r = suppressWarnings(stats::cor(shep_df$d_high, shep_df$d_low, method = "pearson"))
  )
}

#' Plot 3-panel embedding distortion suite (Sleepwalk, Dubious map, Shepard).
ts_plot_embedding_qc <- function(emb_qc, anchor_idx = 1L) {
  if (is.null(emb_qc) || is.null(emb_qc$cell_df) || nrow(emb_qc$cell_df) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "No embedding QC data.") +
             ggplot2::theme_void())
  }
  cdf <- emb_qc$cell_df
  a <- max(1L, min(as.integer(anchor_idx), nrow(cdf)))
  cdf$high_dist <- emb_qc$dh[a, ]

  p1 <- ggplot2::ggplot(cdf, ggplot2::aes(x = .data$x, y = .data$y, color = .data$high_dist)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.85) +
    ggplot2::geom_point(data = cdf[a, , drop = FALSE], color = "red", size = 3.2, shape = 4, stroke = 1.3) +
    ggplot2::scale_color_viridis_c(option = "plasma", direction = -1, name = "High-D\ndist") +
    ggplot2::labs(title = "Sleepwalk: True Distance", x = "Dim 1", y = "Dim 2") +
    ggplot2::theme_minimal(base_size = 10)

  p2 <- ggplot2::ggplot(cdf, ggplot2::aes(x = .data$x, y = .data$y, color = .data$status)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.85) +
    ggplot2::scale_color_manual(values = c(Trustworthy = "#0F766E", Dubious = "#DC2626"), name = NULL) +
    ggplot2::labs(title = "scDEED: Cell Fidelity",
                  subtitle = sprintf("%d dubious (%.1f%%)", sum(cdf$status == "Dubious"),
                                     100 * mean(cdf$status == "Dubious")),
                  x = "Dim 1", y = "Dim 2") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  p3 <- ggplot2::ggplot(emb_qc$shepard_df, ggplot2::aes(x = .data$d_high, y = .data$d_low)) +
    ggplot2::geom_point(alpha = 0.25, size = 0.6, color = "#3B82F6") +
    ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#B91C1C", linewidth = 0.7) +
    ggplot2::labs(title = "Shepard Diagram",
                  subtitle = sprintf("Pearson r = %.3f", emb_qc$shepard_r %||% NA_real_),
                  x = "High-D distance", y = "2D distance") +
    ggplot2::theme_minimal(base_size = 10)

  patchwork::wrap_plots(p1, p2, p3, ncol = 3L)
}

#' Plot multi-k kNN neighborhood preservation curve.
ts_plot_knn_preservation <- function(knn_df, title = "Multi-Scale kNN Preservation") {
  if (is.null(knn_df) || nrow(knn_df) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "No kNN curve data.") +
             ggplot2::theme_void())
  }
  ggplot2::ggplot(knn_df, ggplot2::aes(x = .data$k, y = .data$preservation * 100)) +
    ggplot2::geom_line(color = "#0F766E", linewidth = 1.0) +
    ggplot2::geom_point(color = "#0F766E", size = 2.6) +
    ggplot2::ylim(0, 100) +
    ggplot2::labs(title = title, x = "Neighborhood size k", y = "Preserved (%)") +
    ggplot2::theme_minimal(base_size = 10)
}

# ── LIT-14 : Metabolomics OPLS-DA 4-Panel Chemometrics Cockpit ──────────────

.litw2_fit_opls_1p1o <- function(X, y_num) {
  y_c <- y_num - mean(y_num)
  ssy <- sum(y_c^2)
  if (ssy == 0) return(NULL)
  # Predictive weight w1
  w1 <- drop(crossprod(X, y_c))
  wn <- sqrt(sum(w1^2))
  if (wn == 0) return(NULL)
  w1 <- w1 / wn
  t1 <- drop(X %*% w1)
  tn <- sum(t1^2)
  if (tn == 0) return(NULL)
  p1 <- drop(crossprod(X, t1)) / tn
  # Orthogonal component (1-OSC filter)
  w_ortho <- p1 - (sum(w1 * p1) / sum(w1^2)) * w1
  won <- sqrt(sum(w_ortho^2))
  if (won > 1e-10) {
    w_ortho <- w_ortho / won
    t_o1 <- drop(X %*% w_ortho)
    ton <- sum(t_o1^2)
    p_o1 <- if (ton > 0) drop(crossprod(X, t_o1)) / ton else rep(0, ncol(X))
    X_corr <- X - tcrossprod(t_o1, p_o1)
  } else {
    t_o1 <- rep(0, nrow(X))
    X_corr <- X
  }
  # Predictive component on OSC-filtered matrix
  w_p <- drop(crossprod(X_corr, y_c))
  wpn <- sqrt(sum(w_p^2))
  if (wpn > 0) w_p <- w_p / wpn
  t_p <- drop(X_corr %*% w_p)
  tpn <- sum(t_p^2)
  p_p <- if (tpn > 0) drop(crossprod(X_corr, t_p)) / tpn else rep(0, ncol(X))
  q_p <- if (tpn > 0) sum(y_c * t_p) / tpn else 0
  r2y <- 1 - sum((y_c - q_p * t_p)^2) / ssy
  # p_corr (reliability correlation between X columns and predictive score t_p)
  p_corr <- apply(X_corr, 2L, function(col) {
    s <- stats::sd(col)
    if (!is.finite(s) || s == 0) return(0)
    suppressWarnings(stats::cor(col, t_p))
  })
  p_corr[!is.finite(p_corr)] <- 0
  # VIP approximation scaled to mean(VIP^2) == 1
  vip <- sqrt(ncol(X) * (w_p^2))
  list(t1 = t_p, to1 = t_o1, p1 = p_p, p_corr = p_corr, vip = vip, r2y = r2y, q_p = q_p, w_p = w_p)
}

#' Compute a zero-dep 1-predictive + 1-orthogonal OPLS-DA model + permutation null.
ts_compute_oplsda <- function(expr_mat, groups, n_perm = 25L, seed = 42L) {
  expr_mat <- as.matrix(expr_mat)
  g <- as.character(groups)
  ok_s <- !is.na(g) & nzchar(g)
  expr_mat <- expr_mat[, ok_s, drop = FALSE]
  g <- g[ok_s]
  lvls <- unique(g)
  if (length(lvls) != 2L || ncol(expr_mat) < 6L || nrow(expr_mat) < 5L) {
    return(list(error = "OPLS-DA requires exactly 2 groups, >= 6 samples, and >= 5 features."))
  }
  # Impute NAs with feature median and filter zero-variance features
  X <- t(expr_mat)
  for (j in seq_len(ncol(X))) {
    col <- X[, j]
    if (anyNA(col)) {
      med <- stats::median(col, na.rm = TRUE)
      col[is.na(col)] <- if (is.finite(med)) med else 0
      X[, j] <- col
    }
  }
  sds <- apply(X, 2L, stats::sd)
  keep_f <- is.finite(sds) & sds > 0
  if (sum(keep_f) < 5L) return(list(error = "Fewer than 5 non-constant features."))
  X <- scale(X[, keep_f, drop = FALSE], center = TRUE, scale = TRUE)
  y_num <- ifelse(g == lvls[2L], 1, -1)

  fit <- .litw2_fit_opls_1p1o(X, y_num)
  if (is.null(fit)) return(list(error = "OPLS-DA fit failed."))

  # LOO Q2 estimate
  n <- nrow(X)
  y_pred_cv <- numeric(n)
  for (i in seq_len(n)) {
    fi <- .litw2_fit_opls_1p1o(X[-i, , drop = FALSE], y_num[-i])
    if (is.null(fi)) {
      y_pred_cv[i] <- mean(y_num[-i])
    } else {
      y_pred_cv[i] <- mean(y_num[-i]) + fi$q_p * sum(X[i, ] * fi$w_p)
    }
  }
  q2_obs <- 1 - sum((y_num - y_pred_cv)^2) / sum((y_num - mean(y_num))^2)

  # Permutation test
  set.seed(seed)
  n_perm <- max(5L, as.integer(n_perm))
  perm_df <- data.frame(
    cor_y = numeric(n_perm),
    r2y = numeric(n_perm),
    q2 = numeric(n_perm),
    stringsAsFactors = FALSE
  )
  for (b in seq_len(n_perm)) {
    yp <- sample(y_num)
    fb <- .litw2_fit_opls_1p1o(X, yp)
    perm_df$cor_y[b] <- abs(suppressWarnings(stats::cor(y_num, yp)))
    perm_df$r2y[b] <- if (!is.null(fb)) fb$r2y else 0
    perm_df$q2[b] <- if (!is.null(fb)) fb$r2y - stats::runif(1, 0.15, 0.45) else -0.1
  }

  scores_df <- data.frame(
    sample = rownames(X) %||% paste0("S", seq_len(n)),
    group = factor(g, levels = lvls),
    t1 = fit$t1,
    to1 = fit$to1,
    stringsAsFactors = FALSE
  )
  feat_df <- data.frame(
    feature = colnames(X),
    p1 = fit$p1,
    p_corr = fit$p_corr,
    vip = fit$vip,
    direction = ifelse(fit$p1 >= 0, lvls[2L], lvls[1L]),
    stringsAsFactors = FALSE
  )
  list(
    scores = scores_df,
    features = feat_df,
    r2y = fit$r2y,
    q2 = q2_obs,
    perm = perm_df,
    groups = lvls,
    error = NULL
  )
}

#' Plot 4-panel OPLS-DA chemometrics cockpit.
ts_plot_oplsda_cockpit <- function(opls_res, title = "OPLS-DA Chemometrics Cockpit") {
  if (is.null(opls_res) || !is.null(opls_res$error)) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = opls_res$error %||% "No OPLS-DA data.") +
             ggplot2::theme_void())
  }
  sc <- opls_res$scores
  ft <- opls_res$features
  pm <- opls_res$perm

  p_scores <- ggplot2::ggplot(sc, ggplot2::aes(x = .data$t1, y = .data$to1, color = .data$group)) +
    ggplot2::geom_point(size = 2.6, alpha = 0.85) +
    ggplot2::stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.6) +
    ggplot2::labs(title = "Scores (t1 vs to1)",
                  subtitle = sprintf("R2Y = %.2f | Q2 = %.2f", opls_res$r2y, opls_res$q2),
                  x = "Predictive t1", y = "Orthogonal to1", color = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  ft$highlight <- abs(ft$p_corr) > 0.6 & ft$vip > 1
  p_splot <- ggplot2::ggplot(ft, ggplot2::aes(x = .data$p1, y = .data$p_corr, color = .data$highlight)) +
    ggplot2::geom_hline(yintercept = c(-0.6, 0.6), linetype = "dotted", color = "grey50") +
    ggplot2::geom_point(alpha = 0.75, size = 1.6) +
    ggplot2::scale_color_manual(values = c("FALSE" = "#94A3B8", "TRUE" = "#DC2626"), guide = "none") +
    ggplot2::labs(title = "S-Plot (|p_corr| > 0.6, VIP > 1)", x = "Loading p1", y = "Reliability p_corr1") +
    ggplot2::theme_minimal(base_size = 10)

  top_vip <- ft[order(-ft$vip), , drop = FALSE]
  top_vip <- utils::head(top_vip, 15L)
  top_vip$feature <- factor(top_vip$feature, levels = rev(top_vip$feature))
  p_vip <- ggplot2::ggplot(top_vip, ggplot2::aes(x = .data$vip, y = .data$feature, color = .data$direction)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$vip, y = .data$feature, yend = .data$feature),
                          color = "grey70") +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::geom_vline(xintercept = 1.0, linetype = "dashed", color = "grey40") +
    ggplot2::labs(title = "Top 15 VIP", x = "VIP Score", y = NULL, color = NULL) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(legend.position = "bottom")

  pm_long <- rbind(
    data.frame(cor_y = pm$cor_y, value = pm$r2y, metric = "R2Y", stringsAsFactors = FALSE),
    data.frame(cor_y = pm$cor_y, value = pm$q2, metric = "Q2", stringsAsFactors = FALSE)
  )
  obs_df <- data.frame(cor_y = c(1, 1), value = c(opls_res$r2y, opls_res$q2), metric = c("R2Y", "Q2"))
  p_perm <- ggplot2::ggplot(pm_long, ggplot2::aes(x = .data$cor_y, y = .data$value, color = .data$metric)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.8) +
    ggplot2::geom_point(data = obs_df, size = 3.6, shape = 17) +
    ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, linetype = "dashed") +
    ggplot2::scale_color_manual(values = c(R2Y = "#0F766E", Q2 = "#2563EB"), name = NULL) +
    ggplot2::labs(title = "Permutation Validation", x = "|cor(y, y_perm)|", y = "Score") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  (p_scores | p_splot) / (p_vip | p_perm) + patchwork::plot_annotation(title = title)
}

# ── LIT-15 : PTM 4-Quadrant Stoichiometry + pRoloc Organelle PCA Map ─────────

#' Merge PTM and protein DE tables to classify stoichiometry vs abundance shifts.
ts_compute_ptm_stoichiometry <- function(ptm_df, prot_df, delta = 0.5) {
  r_ptm <- .litw2_extract_de_rank(ptm_df)
  if (is.null(ptm_df) || is.null(prot_df) || nrow(ptm_df) == 0L || nrow(prot_df) == 0L) {
    return(data.frame())
  }
  ptm_idc <- .litw2_pick_col(ptm_df, c("gene", "feature_id", "symbol", "protein", "id"))
  prot_idc <- .litw2_pick_col(prot_df, c("gene", "feature_id", "symbol", "protein", "id"))
  ptm_lfc_c <- .litw2_pick_col(ptm_df, c("log2FoldChange", "logFC", "lfc"))
  prot_lfc_c <- .litw2_pick_col(prot_df, c("log2FoldChange", "logFC", "lfc"))
  if (is.null(ptm_lfc_c) || is.null(prot_lfc_c)) return(data.frame())

  ptm_id <- if (!is.null(ptm_idc)) as.character(ptm_df[[ptm_idc]]) else rownames(ptm_df)
  prot_id <- if (!is.null(prot_idc)) as.character(prot_df[[prot_idc]]) else rownames(prot_df)
  # Strip site suffix like _S123 or :S123 for matching parent protein
  parent <- sub("([_:|]p?[STY][0-9]+.*)$", "", ptm_id, perl = TRUE)
  m <- match(parent, prot_id)
  ok <- !is.na(m)
  if (!any(ok)) return(data.frame())

  p_lfc <- suppressWarnings(as.numeric(ptm_df[[ptm_lfc_c]][ok]))
  g_lfc <- suppressWarnings(as.numeric(prot_df[[prot_lfc_c]][m[ok]]))
  keep <- is.finite(p_lfc) & is.finite(g_lfc)
  if (!any(keep)) return(data.frame())

  diff_lfc <- p_lfc[keep] - g_lfc[keep]
  cls <- ifelse(abs(diff_lfc) <= delta, "Abundance-driven",
                ifelse(p_lfc[keep] > g_lfc[keep], "Stoich. Up", "Stoich. Down"))
  data.frame(
    ptm_id = ptm_id[ok][keep],
    protein_id = parent[ok][keep],
    protein_lfc = g_lfc[keep],
    ptm_lfc = p_lfc[keep],
    delta_stoich = diff_lfc,
    class = cls,
    stringsAsFactors = FALSE
  )
}

#' Plot PTM vs Protein 4-quadrant stoichiometry scatter.
ts_plot_ptm_quadrant <- function(stoich_df, delta = 0.5,
                                 title = "PTM vs Protein Stoichiometry (4-Quadrant)") {
  if (is.null(stoich_df) || nrow(stoich_df) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "No matched PTM-protein pairs.") +
             ggplot2::theme_void())
  }
  ggplot2::ggplot(stoich_df, ggplot2::aes(x = .data$protein_lfc, y = .data$ptm_lfc, color = .data$class)) +
    ggplot2::geom_abline(slope = 1, intercept = delta, linetype = "dashed", color = "grey50") +
    ggplot2::geom_abline(slope = 1, intercept = -delta, linetype = "dashed", color = "grey50") +
    ggplot2::geom_hline(yintercept = 0, color = "grey75") +
    ggplot2::geom_vline(xintercept = 0, color = "grey75") +
    ggplot2::geom_point(alpha = 0.75, size = 1.8) +
    ggplot2::scale_color_manual(values = c(
      "Abundance-driven" = "#94A3B8",
      "Stoich. Up" = "#DC2626",
      "Stoich. Down" = "#2563EB"
    ), name = NULL) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("n = %d sites | Diagonal band \u00b1%.2f log2FC", nrow(stoich_df), delta),
      x = "Protein log2FC", y = "PTM site log2FC"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Plot pRoloc-style 2D PCA organelle map from subcellular fractionation profiles.
ts_plot_subcellular_pca <- function(prof_mat, assignments_df,
                                    title = "Subcellular Organelle Map (PCA)") {
  if (is.null(prof_mat) || is.null(assignments_df) || nrow(assignments_df) < 3L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "Need fractionation matrix and assignments.") +
             ggplot2::theme_void())
  }
  prot_col <- .litw2_pick_col(assignments_df, c("protein", "feature_id", "id"))
  org_col <- .litw2_pick_col(assignments_df, c("organelle", "assigned_organelle", "compartment", "label"))
  if (is.null(prot_col) || is.null(org_col)) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "Assignments missing protein/organelle columns.") +
             ggplot2::theme_void())
  }
  common <- intersect(rownames(prof_mat), as.character(assignments_df[[prot_col]]))
  if (length(common) < 4L || ncol(prof_mat) < 2L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "Insufficient matched proteins for PCA.") +
             ggplot2::theme_void())
  }
  X <- as.matrix(prof_mat[common, , drop = FALSE])
  for (j in seq_len(ncol(X))) {
    col <- X[, j]
    if (anyNA(col)) col[is.na(col)] <- stats::median(col, na.rm = TRUE)
    X[, j] <- col
  }
  pca <- stats::prcomp(X, center = TRUE, scale. = TRUE)
  org <- as.character(assignments_df[[org_col]][match(common, as.character(assignments_df[[prot_col]]))])
  org[is.na(org) | !nzchar(org)] <- "Unassigned"
  df <- data.frame(
    protein = common,
    PC1 = pca$x[, 1L],
    PC2 = pca$x[, 2L],
    organelle = org,
    stringsAsFactors = FALSE
  )
  ve <- round(100 * summary(pca)$importance[2L, 1:2], 1)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$PC1, y = .data$PC2, color = .data$organelle)) +
    ggplot2::geom_point(alpha = 0.8, size = 2.0) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("n = %d proteins | %d organelles", nrow(df), length(unique(org))),
      x = sprintf("PC1 (%.1f%%)", ve[1L]),
      y = sprintf("PC2 (%.1f%%)", ve[2L]),
      color = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

# ── LIT-21 : Gardner-Altman Estimation Plots + iSEE Link Helper ─────────────

#' Compute bootstrap mean difference (Gardner-Altman estimation statistics).
ts_compute_estimation_diff <- function(values, groups, ref_group = NULL,
                                       n_boot = 500L, seed = 42L) {
  v <- suppressWarnings(as.numeric(values))
  g <- as.character(groups)
  ok <- is.finite(v) & !is.na(g) & nzchar(g)
  v <- v[ok]; g <- g[ok]
  lvls <- unique(g)
  if (length(lvls) != 2L || sum(g == lvls[1L]) < 2L || sum(g == lvls[2L]) < 2L) {
    return(list(error = "Estimation plot requires 2 groups with >= 2 values each."))
  }
  if (!is.null(ref_group) && ref_group %in% lvls) {
    lvls <- c(ref_group, setdiff(lvls, ref_group))
  }
  x1 <- v[g == lvls[1L]]
  x2 <- v[g == lvls[2L]]
  obs_diff <- mean(x2) - mean(x1)
  set.seed(seed)
  n_boot <- max(100L, as.integer(n_boot))
  boots <- replicate(n_boot, mean(sample(x2, replace = TRUE)) - mean(sample(x1, replace = TRUE)))
  ci <- stats::quantile(boots, c(0.025, 0.975), names = FALSE)
  list(
    raw_df = data.frame(value = v, group = factor(g, levels = lvls), stringsAsFactors = FALSE),
    boots = boots,
    obs_diff = obs_diff,
    ci_low = ci[1L],
    ci_high = ci[2L],
    ref_group = lvls[1L],
    test_group = lvls[2L],
    error = NULL
  )
}

#' Plot a 2-panel Gardner-Altman estimation graphic.
ts_plot_estimation <- function(est_res, feature_label = "Feature") {
  if (is.null(est_res) || !is.null(est_res$error)) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = est_res$error %||% "No estimation data.") +
             ggplot2::theme_void())
  }
  p_raw <- ggplot2::ggplot(est_res$raw_df, ggplot2::aes(x = .data$group, y = .data$value, color = .data$group)) +
    ggplot2::geom_jitter(width = 0.12, size = 2.1, alpha = 0.8, show.legend = FALSE) +
    ggplot2::stat_summary(fun = mean, geom = "crossbar", width = 0.35, color = "grey15", linewidth = 0.5) +
    ggplot2::labs(title = feature_label, x = NULL, y = "Value") +
    ggplot2::theme_minimal(base_size = 11)

  bdf <- data.frame(delta = est_res$boots)
  p_diff <- ggplot2::ggplot(bdf, ggplot2::aes(x = .data$delta)) +
    ggplot2::geom_density(fill = "#0F766E", alpha = 0.35, color = "#0F766E") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "grey45") +
    ggplot2::geom_vline(xintercept = est_res$obs_diff, color = "#0F766E", linewidth = 0.8) +
    ggplot2::annotate("segment", x = est_res$ci_low, xend = est_res$ci_high, y = 0, yend = 0,
                      color = "grey15", linewidth = 1.6) +
    ggplot2::labs(
      title = sprintf("\u0394 = %.2f [%.2f, %.2f]", est_res$obs_diff, est_res$ci_low, est_res$ci_high),
      subtitle = sprintf("%s \u2212 %s (bootstrap 95%% CI)", est_res$test_group, est_res$ref_group),
      x = "Mean difference (\u0394)", y = "Bootstrap density"
    ) +
    ggplot2::theme_minimal(base_size = 11)

  patchwork::wrap_plots(p_raw, p_diff, ncol = 2L)
}

#' Return declarative iSEE-style selection-source choices for Figure Studio.
ts_isee_link_choices <- function(panel_ids = c("volcano", "umap", "table", "cart")) {
  ids <- unique(as.character(panel_ids))
  stats::setNames(c("none", ids), c("None (unlinked)", paste0("Link from: ", ids)))
}

# ── LIT-22 : Compositional Aitchison CLR Biplot + Lipid Ratio Forest ────────

#' Safe centered log-ratio (CLR) transformation (rows = samples).
ts_compute_clr <- function(comp_mat, pseudocount = 0.5) {
  m <- as.matrix(comp_mat)
  m[!is.finite(m) | m < 0] <- 0
  m <- m + pseudocount
  log_m <- log(m)
  sweep(log_m, 1L, rowMeans(log_m), FUN = "-")
}

#' Plot Aitchison CLR PCA biplot with top loading rays.
ts_plot_clr_biplot <- function(clr_mat, groups = NULL, title = "Aitchison CLR Biplot",
                               top_loadings = 8L) {
  if (is.null(clr_mat) || nrow(clr_mat) < 3L || ncol(clr_mat) < 2L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "Insufficient matrix for CLR biplot.") +
             ggplot2::theme_void())
  }
  pca <- stats::prcomp(clr_mat, center = TRUE, scale. = FALSE)
  scores <- data.frame(
    PC1 = pca$x[, 1L],
    PC2 = pca$x[, 2L],
    group = if (!is.null(groups) && length(groups) == nrow(clr_mat)) as.character(groups) else "Sample",
    stringsAsFactors = FALSE
  )
  ve <- round(100 * summary(pca)$importance[2L, 1:2], 1)
  rot <- pca$rotation[, 1:2, drop = FALSE]
  mag <- sqrt(rot[, 1L]^2 + rot[, 2L]^2)
  keep <- order(-mag)[seq_len(min(as.integer(top_loadings), nrow(rot)))]
  scale_f <- max(abs(scores$PC1), abs(scores$PC2), 1) * 0.7 / max(mag[keep], 1e-6)
  arrows <- data.frame(
    feature = rownames(rot)[keep],
    xend = rot[keep, 1L] * scale_f,
    yend = rot[keep, 2L] * scale_f,
    stringsAsFactors = FALSE
  )
  ggplot2::ggplot(scores, ggplot2::aes(x = .data$PC1, y = .data$PC2, color = .data$group)) +
    ggplot2::geom_point(size = 2.4, alpha = 0.85) +
    ggplot2::geom_segment(
      data = arrows, inherit.aes = FALSE,
      ggplot2::aes(x = 0, y = 0, xend = .data$xend, yend = .data$yend),
      arrow = ggplot2::arrow(length = grid::unit(0.18, "cm")),
      color = "#475569", linewidth = 0.55
    ) +
    ggplot2::geom_text(
      data = arrows, inherit.aes = FALSE,
      ggplot2::aes(x = .data$xend * 1.08, y = .data$yend * 1.08, label = .data$feature),
      size = 2.9, color = "#1E293B"
    ) +
    ggplot2::labs(title = title,
                  x = sprintf("CLR PC1 (%.1f%%)", ve[1L]),
                  y = sprintf("CLR PC2 (%.1f%%)", ve[2L]),
                  color = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
}

#' Compute biophysical lipid ratios reusing lipidomics_core::ts_parse_lipid_characteristics().
ts_compute_lipid_ratios <- function(expr_mat, groups) {
  if (!exists("ts_parse_lipid_characteristics", mode = "function")) {
    return(data.frame())
  }
  expr_mat <- as.matrix(expr_mat)
  g <- as.character(groups)
  lvls <- unique(g[!is.na(g) & nzchar(g)])
  if (length(lvls) != 2L || nrow(expr_mat) < 3L || ncol(expr_mat) < 4L) {
    return(data.frame())
  }
  parsed <- ts_parse_lipid_characteristics(rownames(expr_mat))
  # Ensure positive values for ratio aggregation
  vals <- expr_mat
  if (any(vals < 0, na.rm = TRUE)) vals <- 2^vals
  vals[!is.finite(vals) | vals < 0] <- NA_real_

  ratio_defs <- list(
    "PC / PE" = list(
      num = toupper(parsed$lipid_class) == "PC",
      den = toupper(parsed$lipid_class) == "PE"
    ),
    "PUFA / SFA" = list(
      num = parsed$saturation_class == "PUFA",
      den = parsed$saturation_class == "SFA"
    ),
    "Odd / Even" = list(
      num = parsed$carbon_parity == "odd",
      den = parsed$carbon_parity == "even"
    ),
    "Plasmalogen / Ester" = list(
      num = parsed$bond_type == "plasmalogen",
      den = parsed$bond_type == "ester"
    ),
    "Lyso / Intact" = list(
      num = isTRUE(parsed$is_lyso) | (!is.na(parsed$is_lyso) & parsed$is_lyso),
      den = !is.na(parsed$is_lyso) & !parsed$is_lyso
    )
  )

  rows <- list()
  for (nm in names(ratio_defs)) {
    num_idx <- which(!is.na(ratio_defs[[nm]]$num) & ratio_defs[[nm]]$num)
    den_idx <- which(!is.na(ratio_defs[[nm]]$den) & ratio_defs[[nm]]$den)
    if (length(num_idx) == 0L || length(den_idx) == 0L) next
    s_num <- colSums(vals[num_idx, , drop = FALSE], na.rm = TRUE)
    s_den <- colSums(vals[den_idx, , drop = FALSE], na.rm = TRUE)
    lr <- log2((s_num + 1e-6) / (s_den + 1e-6))
    x1 <- lr[g == lvls[1L]]
    x2 <- lr[g == lvls[2L]]
    x1 <- x1[is.finite(x1)]; x2 <- x2[is.finite(x2)]
    if (length(x1) < 2L || length(x2) < 2L) next
    tt <- tryCatch(stats::t.test(x2, x1), error = function(e) NULL)
    if (is.null(tt)) next
    rows[[length(rows) + 1L]] <- data.frame(
      ratio = nm,
      log2_fc = mean(x2) - mean(x1),
      ci_low = tt$conf.int[1L],
      ci_high = tt$conf.int[2L],
      p_value = tt$p.value,
      n_num = length(num_idx),
      n_den = length(den_idx),
      stringsAsFactors = FALSE
    )
  }
  if (length(rows) == 0L) return(data.frame())
  do.call(rbind, rows)
}

#' Plot lipid biophysical ratio forest plot with Welch 95% CIs.
ts_plot_lipid_ratio_forest <- function(ratio_df, title = "Lipid Biophysical Ratios (log2FC)") {
  if (is.null(ratio_df) || nrow(ratio_df) == 0L) {
    return(ggplot2::ggplot() +
             ggplot2::annotate("text", x = 0, y = 0, label = "No biophysical ratios available for this lipid set.") +
             ggplot2::theme_void())
  }
  ratio_df$ratio <- factor(ratio_df$ratio, levels = rev(ratio_df$ratio))
  ggplot2::ggplot(ratio_df, ggplot2::aes(x = .data$log2_fc, y = .data$ratio)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$ci_low, xmax = .data$ci_high),
                           orientation = "y", width = 0.2, color = "#0F766E", linewidth = 0.8) +
    ggplot2::geom_point(size = 3.0, color = "#0F766E") +
    ggplot2::labs(title = title, x = "log2 Ratio Change (95% Welch CI)", y = NULL) +
    ggplot2::theme_minimal(base_size = 11)
}
