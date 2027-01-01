# =============================================================================
# tools/pkg_skeleton/R/sc_stier_wave1b.R — Single-Cell S-Tier Views (Wave 1B)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SC-09 (Mixscape): Perturbation score density (KO vs NP vs NT)
#   - SC-10 (Pertpy DistanceTest): Pairwise energy distance matrix & heatmap
#   - SC-11 (PAGA abstraction): Coarse cluster-connectivity kNN graph
#   - SC-12 (Split View): Side-by-side faceted scatter with ghost context
#   - SC-13 (Subcluster Workspace): PCA/kmeans subclustering & merge-back
#   - SC-16 (Adaptive ColumnDataPlot): Auto scatter / violin-box / tile plot
#   - SC-17 (OncoPrint matrix): Discrete alteration waterfall heatmap
#
# Zero Shiny symbols. Zero new package dependencies
# (base R, stats, utils, ggplot2).
# =============================================================================

.sc_w1b_stop <- function(msg) {
  errorCondition(msg, class = "sc_stier_wave1b_error")
}

.sc_w1b_theme <- function(base_style = "minimal", base_size = 11) {
  if (exists("ts_theme", mode = "function")) {
    ts_theme(base_style, base_size)
  } else {
    ggplot2::theme_minimal(base_size = base_size)
  }
}

# =============================================================================
# SC-09 — Mixscape Perturbation Scores & Density
# =============================================================================

#' Compute clean-room Mixscape-style perturbation scores (SC-09)
#'
#' Projects each cell onto the mean difference axis between perturbed and
#' control cells, then estimates a Gaussian posterior probability separating
#' affected (`"KO"`) from non-perturbed/escaping (`"NP"`) perturbed cells.
#'
#' @param expr_mat Numeric matrix (genes x cells) with at least 1 row and 2 columns.
#' @param is_perturbed Logical vector (`TRUE` = perturbed, `FALSE` = control)
#'   or character/factor label vector of length `ncol(expr_mat)`.
#' @param control_label Character string identifying control cells when
#'   `is_perturbed` is character/factor (default `"NT"`).
#' @return A list of class `"ts_sc_mixscape"` containing `scores` (data.frame),
#'   `summary` (data.frame), `control_label`, and `threshold`.
ts_sc_mixscape_scores <- function(expr_mat, is_perturbed, control_label = "NT") {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 1L || ncol(expr_mat) < 2L) {
    stop(.sc_w1b_stop("'expr_mat' must be a numeric matrix with at least 1 row and 2 columns."))
  }
  if (!is.character(control_label) || length(control_label) != 1L || is.na(control_label) || !nzchar(control_label)) {
    stop(.sc_w1b_stop("'control_label' must be a single non-empty character string."))
  }
  n_cells <- ncol(expr_mat)
  if (length(is_perturbed) != n_cells) {
    stop(.sc_w1b_stop("length(is_perturbed) must equal ncol(expr_mat)."))
  }

  if (is.logical(is_perturbed)) {
    if (anyNA(is_perturbed)) {
      stop(.sc_w1b_stop("'is_perturbed' must not contain NA values."))
    }
    pert_flag <- is_perturbed
    group_lbl <- ifelse(pert_flag, "Perturbed", control_label)
  } else {
    grp_chr <- as.character(is_perturbed)
    if (anyNA(grp_chr)) {
      stop(.sc_w1b_stop("'is_perturbed' must not contain NA values."))
    }
    group_lbl <- grp_chr
    pert_flag <- grp_chr != control_label
  }

  if (!any(!pert_flag) || !any(pert_flag)) {
    stop(.sc_w1b_stop("'is_perturbed' must contain both control and perturbed cells."))
  }

  mat <- expr_mat
  mat[!is.finite(mat)] <- 0
  cell_ids <- colnames(mat)
  if (is.null(cell_ids)) {
    cell_ids <- paste0("Cell", seq_len(n_cells))
  }

  ctrl_idx <- which(!pert_flag)
  pert_idx <- which(pert_flag)

  mu_ctrl <- rowMeans(mat[, ctrl_idx, drop = FALSE])
  mu_pert <- rowMeans(mat[, pert_idx, drop = FALSE])
  delta <- mu_pert - mu_ctrl
  denom <- sum(delta * delta)

  if (is.finite(denom) && denom > 1e-12) {
    centered <- mat - mu_ctrl
    raw_score <- as.numeric(crossprod(delta, centered)) / denom
  } else {
    raw_score <- rep(0, n_cells)
  }

  ctrl_scores <- raw_score[ctrl_idx]
  pert_scores <- raw_score[pert_idx]
  mu_c <- mean(ctrl_scores)
  mu_p <- mean(pert_scores)
  sd_c <- if (length(ctrl_scores) >= 2L) stats::sd(ctrl_scores) else 0
  sd_p <- if (length(pert_scores) >= 2L) stats::sd(pert_scores) else 0
  sd_shared <- max(sd_c, 1e-6)
  sd_pert <- max(sd_p, sd_shared)

  if (abs(mu_p - mu_c) > 1e-9) {
    d_c <- stats::dnorm(raw_score, mean = mu_c, sd = sd_shared)
    d_p <- stats::dnorm(raw_score, mean = mu_p, sd = sd_pert)
    denom_d <- d_c + d_p
    post_ko <- ifelse(denom_d > 0, d_p / denom_d, ifelse(abs(raw_score - mu_p) < abs(raw_score - mu_c), 1, 0))
    threshold <- (mu_c + mu_p) / 2
  } else {
    post_ko <- rep(0, n_cells)
    threshold <- mu_c
  }
  post_ko[ctrl_idx] <- 0

  cls <- rep(control_label, n_cells)
  cls[pert_idx] <- ifelse(post_ko[pert_idx] > 0.5, "KO", "NP")
  cls_lvls <- unique(c(control_label, "NP", "KO"))

  scores_df <- data.frame(
    cell_id = cell_ids,
    group = group_lbl,
    is_perturbed = pert_flag,
    score = as.numeric(raw_score),
    posterior_ko = as.numeric(post_ko),
    classification = factor(cls, levels = cls_lvls),
    stringsAsFactors = FALSE
  )

  summary_rows <- lapply(cls_lvls, function(lv) {
    sub_s <- scores_df$score[scores_df$classification == lv]
    data.frame(
      classification = lv,
      n = as.integer(length(sub_s)),
      mean_score = if (length(sub_s) > 0L) mean(sub_s) else NA_real_,
      sd_score = if (length(sub_s) >= 2L) stats::sd(sub_s) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL

  res <- list(
    scores = scores_df,
    summary = summary_df,
    control_label = control_label,
    threshold = as.numeric(threshold)
  )
  class(res) <- c("ts_sc_mixscape", "list")
  res
}

#' Plot Mixscape perturbation score density (SC-09)
#'
#' Visualizes the distribution of perturbation scores across control,
#' non-perturbed (`"NP"`), and affected (`"KO"`) cells.
#'
#' @param mix_res Output list from [ts_sc_mixscape_scores()].
#' @return A `ggplot` object.
ts_plot_sc_mixscape_density <- function(mix_res) {
  if (!is.list(mix_res) || !is.data.frame(mix_res$scores) ||
      !all(c("score", "classification") %in% names(mix_res$scores)) ||
      nrow(mix_res$scores) < 2L) {
    stop(.sc_w1b_stop("'mix_res' must be a valid result from ts_sc_mixscape_scores()."))
  }

  df <- mix_res$scores
  ctrl_lbl <- if (!is.null(mix_res$control_label) && nzchar(mix_res$control_label)) {
    as.character(mix_res$control_label)[1L]
  } else {
    "NT"
  }

  # ggplot2 geom_density requires >= 2 rows per group to avoid dropped-group warnings.
  grp_tab <- table(df$classification)
  valid_grps <- names(grp_tab[grp_tab >= 2L])
  if (length(valid_grps) < 1L) {
    stop(.sc_w1b_stop("At least one classification group must have >= 2 cells to plot density."))
  }
  df_plot <- df[as.character(df$classification) %in% valid_grps, , drop = FALSE]
  df_plot$classification <- droplevels(as.factor(df_plot$classification))

  pal <- c("#64748B", "#2563EB", "#DC2626")
  names(pal) <- c(ctrl_lbl, "NP", "KO")

  p <- ggplot2::ggplot(
    df_plot,
    ggplot2::aes(x = .data$score, fill = .data$classification, color = .data$classification)
  ) +
    ggplot2::geom_density(alpha = 0.38, linewidth = 0.7) +
    ggplot2::scale_fill_manual(values = pal, drop = TRUE) +
    ggplot2::scale_color_manual(values = pal, drop = TRUE) +
    ggplot2::labs(
      title = "Mixscape Perturbation Score Density",
      subtitle = sprintf("Cells: %d | Control: %s", nrow(df), ctrl_lbl),
      x = "Perturbation score",
      y = "Density",
      fill = "Class",
      color = "Class"
    ) +
    .sc_w1b_theme()

  if (!is.null(mix_res$threshold) && is.finite(mix_res$threshold)) {
    p <- p + ggplot2::geom_vline(
      xintercept = as.numeric(mix_res$threshold)[1L],
      linetype = "dashed",
      color = "#0F172A",
      linewidth = 0.5
    )
  }
  p
}

# =============================================================================
# SC-10 — Pertpy DistanceTest (Pairwise Energy Distance)
# =============================================================================

#' Compute pairwise Euclidean energy distance matrix between groups (SC-10)
#'
#' Pure-R implementation of energy distance:
#' `E(X, Y) = 2 * mean(d(X, Y)) - mean(d(X, X)) - mean(d(Y, Y))`.
#'
#' @param embedding_mat Numeric matrix (cells x dimensions).
#' @param groups Vector of group labels of length `nrow(embedding_mat)`.
#' @return Symmetric numeric matrix (`n_groups x n_groups`) with zero diagonal.
ts_sc_edistance_matrix <- function(embedding_mat, groups) {
  if (!is.matrix(embedding_mat) || !is.numeric(embedding_mat) ||
      nrow(embedding_mat) < 2L || ncol(embedding_mat) < 1L) {
    stop(.sc_w1b_stop("'embedding_mat' must be a numeric matrix with at least 2 rows and 1 column."))
  }
  if (length(groups) != nrow(embedding_mat)) {
    stop(.sc_w1b_stop("length(groups) must equal nrow(embedding_mat)."))
  }

  g_chr <- as.character(groups)
  ok_rows <- !is.na(g_chr) & apply(embedding_mat, 1L, function(r) all(is.finite(r)))
  if (sum(ok_rows) < 2L) {
    stop(.sc_w1b_stop("At least 2 finite, non-NA rows are required to compute energy distances."))
  }

  mat <- embedding_mat[ok_rows, , drop = FALSE]
  grp <- g_chr[ok_rows]
  lvls <- sort(unique(grp))
  if (length(lvls) < 2L) {
    stop(.sc_w1b_stop("'groups' must contain at least 2 distinct non-NA groups."))
  }

  d_all <- as.matrix(stats::dist(mat, method = "euclidean"))
  n_g <- length(lvls)
  ed_mat <- matrix(0, nrow = n_g, ncol = n_g, dimnames = list(lvls, lvls))
  idx_list <- lapply(lvls, function(lv) which(grp == lv))
  within_means <- vapply(idx_list, function(ix) mean(d_all[ix, ix, drop = FALSE]), numeric(1L))

  for (i in seq_len(n_g - 1L)) {
    for (j in (i + 1L):n_g) {
      d_xy <- mean(d_all[idx_list[[i]], idx_list[[j]], drop = FALSE])
      val <- max(0, 2 * d_xy - within_means[i] - within_means[j])
      ed_mat[i, j] <- val
      ed_mat[j, i] <- val
    }
  }
  ed_mat
}

#' Plot pairwise energy distance heatmap (SC-10)
#'
#' @param dist_mat Square numeric matrix returned by [ts_sc_edistance_matrix()].
#' @return A `ggplot` object.
ts_plot_sc_edistance <- function(dist_mat) {
  if (!is.matrix(dist_mat) || !is.numeric(dist_mat) ||
      nrow(dist_mat) < 2L || nrow(dist_mat) != ncol(dist_mat)) {
    stop(.sc_w1b_stop("'dist_mat' must be a square numeric matrix with at least 2 rows/columns."))
  }

  rn <- rownames(dist_mat)
  cn <- colnames(dist_mat)
  if (is.null(rn)) rn <- paste0("G", seq_len(nrow(dist_mat)))
  if (is.null(cn)) cn <- rn

  long_df <- data.frame(
    group_x = factor(rep(cn, each = nrow(dist_mat)), levels = cn),
    group_y = factor(rep(rn, times = ncol(dist_mat)), levels = rev(rn)),
    distance = as.numeric(dist_mat),
    stringsAsFactors = FALSE
  )
  long_df$label <- ifelse(is.finite(long_df$distance), sprintf("%.2f", long_df$distance), "NA")

  ggplot2::ggplot(long_df, ggplot2::aes(x = .data$group_x, y = .data$group_y, fill = .data$distance)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.2, color = "#0F172A") +
    ggplot2::scale_fill_gradient(low = "#EFF6FF", high = "#DC2626", na.value = "#CBD5E1") +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Pairwise Energy Distance Heatmap",
      x = "Group",
      y = "Group",
      fill = "E-distance"
    ) +
    .sc_w1b_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}

# =============================================================================
# SC-11 — PAGA Coarse Cluster-Connectivity Abstraction
# =============================================================================

#' Compute clean-room PAGA-style cluster connectivity graph (SC-11)
#'
#' Builds a k-nearest-neighbor graph in embedding space and aggregates
#' cross-cluster edge weights normalized against random-mixing expectations.
#'
#' @param embedding_mat Numeric matrix (cells x dimensions).
#' @param clusters Vector of cluster labels of length `nrow(embedding_mat)`.
#' @param k Integer number of nearest neighbors per cell (default `10L`).
#' @return A list of class `"ts_sc_paga"` containing `nodes`, `edges`,
#'   `connectivity` (symmetric matrix in `[0, 1]`), and `k`.
ts_sc_paga_graph <- function(embedding_mat, clusters, k = 10L) {
  if (!is.matrix(embedding_mat) || !is.numeric(embedding_mat) ||
      nrow(embedding_mat) < 3L || ncol(embedding_mat) < 1L) {
    stop(.sc_w1b_stop("'embedding_mat' must be a numeric matrix with at least 3 rows and 1 column."))
  }
  if (length(clusters) != nrow(embedding_mat)) {
    stop(.sc_w1b_stop("length(clusters) must equal nrow(embedding_mat)."))
  }
  k_int <- as.integer(k)[1L]
  if (!is.finite(k_int) || k_int < 1L) {
    stop(.sc_w1b_stop("'k' must be a positive integer."))
  }

  cl_chr <- as.character(clusters)
  ok_rows <- !is.na(cl_chr) & apply(embedding_mat, 1L, function(r) all(is.finite(r)))
  if (sum(ok_rows) < 3L) {
    stop(.sc_w1b_stop("At least 3 finite, non-NA rows are required to build a PAGA graph."))
  }

  mat <- embedding_mat[ok_rows, , drop = FALSE]
  cl <- cl_chr[ok_rows]
  lvls <- sort(unique(cl))
  if (length(lvls) < 2L) {
    stop(.sc_w1b_stop("'clusters' must contain at least 2 distinct non-NA clusters."))
  }

  n_cells <- nrow(mat)
  k_eff <- min(k_int, n_cells - 1L)
  d_mat <- as.matrix(stats::dist(mat, method = "euclidean"))
  diag(d_mat) <- Inf

  # Count directed kNN edges between cluster pairs.
  cl_idx <- match(cl, lvls)
  n_cl <- length(lvls)
  dir_counts <- matrix(0, nrow = n_cl, ncol = n_cl, dimnames = list(lvls, lvls))
  for (i in seq_len(n_cells)) {
    nn <- order(d_mat[i, ])[seq_len(k_eff)]
    src <- cl_idx[i]
    dsts <- cl_idx[nn]
    for (d in dsts) {
      dir_counts[src, d] <- dir_counts[src, d] + 1
    }
  }

  sym_counts <- dir_counts + t(dir_counts)
  cl_sizes <- as.numeric(tabulate(cl_idx, nbins = n_cl))
  conn_mat <- matrix(0, nrow = n_cl, ncol = n_cl, dimnames = list(lvls, lvls))
  edges_list <- list()
  edge_i <- 0L

  # Compute 2D centroids from first 2 columns (or col 1 + 0 if 1D).
  x_all <- mat[, 1L]
  y_all <- if (ncol(mat) >= 2L) mat[, 2L] else rep(0, n_cells)
  node_x <- vapply(seq_len(n_cl), function(i) stats::median(x_all[cl_idx == i]), numeric(1L))
  node_y <- vapply(seq_len(n_cl), function(i) stats::median(y_all[cl_idx == i]), numeric(1L))

  nodes_df <- data.frame(
    cluster = lvls,
    x = as.numeric(node_x),
    y = as.numeric(node_y),
    n = as.integer(cl_sizes),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(n_cl - 1L)) {
    for (j in (i + 1L):n_cl) {
      obs <- sym_counts[i, j]
      exp_ij <- (2 * k_eff * cl_sizes[i] * cl_sizes[j]) / max(n_cells - 1, 1)
      w <- if (exp_ij > 0) min(1, obs / exp_ij) else 0
      conn_mat[i, j] <- w
      conn_mat[j, i] <- w
      edge_i <- edge_i + 1L
      edges_list[[edge_i]] <- data.frame(
        from = lvls[i],
        to = lvls[j],
        n_edges = as.integer(obs),
        weight = as.numeric(w),
        x = node_x[i],
        y = node_y[i],
        xend = node_x[j],
        yend = node_y[j],
        stringsAsFactors = FALSE
      )
    }
  }
  edges_df <- do.call(rbind, edges_list)
  rownames(edges_df) <- NULL

  res <- list(
    nodes = nodes_df,
    edges = edges_df,
    connectivity = conn_mat,
    k = as.integer(k_eff)
  )
  class(res) <- c("ts_sc_paga", "list")
  res
}

#' Plot PAGA coarse cluster-connectivity graph (SC-11)
#'
#' @param paga_res Output list from [ts_sc_paga_graph()].
#' @return A `ggplot` object.
ts_plot_sc_paga <- function(paga_res) {
  if (!is.list(paga_res) || !is.data.frame(paga_res$nodes) || !is.data.frame(paga_res$edges) ||
      !all(c("cluster", "x", "y", "n") %in% names(paga_res$nodes)) ||
      !all(c("from", "to", "weight", "x", "y", "xend", "yend") %in% names(paga_res$edges))) {
    stop(.sc_w1b_stop("'paga_res' must be a valid result from ts_sc_paga_graph()."))
  }

  nodes <- paga_res$nodes
  edges_vis <- paga_res$edges[is.finite(paga_res$edges$weight) & paga_res$edges$weight > 0, , drop = FALSE]

  p <- ggplot2::ggplot()
  if (nrow(edges_vis) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = edges_vis,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        xend = .data$xend,
        yend = .data$yend,
        linewidth = .data$weight,
        alpha = .data$weight
      ),
      color = "#475569",
      show.legend = TRUE
    ) +
      ggplot2::scale_linewidth_continuous(range = c(0.4, 3.0), limits = c(0, 1)) +
      ggplot2::scale_alpha_continuous(range = c(0.25, 0.9), limits = c(0, 1), guide = "none")
  }

  k_lbl <- if (!is.null(paga_res$k)) as.integer(paga_res$k)[1L] else NA_integer_
  sub_txt <- if (is.finite(k_lbl)) {
    sprintf("%d clusters | kNN k = %d", nrow(nodes), k_lbl)
  } else {
    sprintf("%d clusters", nrow(nodes))
  }

  p +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, size = .data$n, fill = .data$cluster),
      shape = 21,
      color = "#FFFFFF",
      stroke = 0.8
    ) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$cluster),
      size = 3.2,
      fontface = "bold",
      color = "#0F172A",
      vjust = -1.35
    ) +
    ggplot2::scale_size_continuous(range = c(5, 13)) +
    ggplot2::labs(
      title = "PAGA Cluster Connectivity Graph",
      subtitle = sub_txt,
      x = "Dim 1",
      y = "Dim 2",
      fill = "Cluster",
      size = "Cells",
      linewidth = "Weight"
    ) +
    .sc_w1b_theme()
}

# =============================================================================
# SC-16 — Adaptive ColumnDataPlot (iSEE-style)
# =============================================================================

#' Plot adaptive column-metadata comparison (SC-16)
#'
#' Automatically chooses the plot type from the column types of `x_col` and `y_col`:
#' - numeric / numeric: scatter plot with Pearson correlation subtitle
#' - categorical / numeric: violin + boxplot overlay
#' - categorical / categorical: tile/Hinton proportion plot
#'
#' @param df A `data.frame` containing cell or sample metadata.
#' @param x_col Single column name for the x-axis.
#' @param y_col Single column name for the y-axis.
#' @return A `ggplot` object with attribute `plot_type` set to `"scatter"`,
#'   `"violin_box"`, or `"proportion_tile"`.
ts_plot_sc_adaptive_coldata <- function(df, x_col, y_col) {
  if (!is.data.frame(df) || nrow(df) < 1L) {
    stop(.sc_w1b_stop("'df' must be a non-empty data.frame."))
  }
  if (!is.character(x_col) || length(x_col) != 1L || !x_col %in% names(df)) {
    stop(.sc_w1b_stop("'x_col' must be a single column name present in 'df'."))
  }
  if (!is.character(y_col) || length(y_col) != 1L || !y_col %in% names(df)) {
    stop(.sc_w1b_stop("'y_col' must be a single column name present in 'df'."))
  }

  xv <- df[[x_col]]
  yv <- df[[y_col]]
  x_num <- is.numeric(xv)
  y_num <- is.numeric(yv)

  if (x_num && y_num) {
    ok <- is.finite(xv) & is.finite(yv)
    if (!any(ok)) {
      stop(.sc_w1b_stop("No finite paired numeric values available for scatter plot."))
    }
    pdf <- data.frame(x = as.numeric(xv[ok]), y = as.numeric(yv[ok]), stringsAsFactors = FALSE)
    r_val <- if (nrow(pdf) >= 2L && stats::sd(pdf$x) > 0 && stats::sd(pdf$y) > 0) {
      suppressWarnings(stats::cor(pdf$x, pdf$y, method = "pearson"))
    } else {
      NA_real_
    }
    r_txt <- if (is.finite(r_val)) sprintf("%.3f", r_val) else "NA"
    p <- ggplot2::ggplot(pdf, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_point(alpha = 0.7, size = 1.8, color = "#2563EB") +
      ggplot2::labs(
        title = sprintf("%s vs %s", y_col, x_col),
        subtitle = sprintf("numeric vs numeric (scatter) | Pearson r = %s", r_txt),
        x = x_col,
        y = y_col
      ) +
      .sc_w1b_theme()
    if (nrow(pdf) >= 3L && stats::sd(pdf$x) > 0) {
      p <- p + ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "#DC2626", linewidth = 0.6)
    }
    attr(p, "plot_type") <- "scatter"
    return(p)
  }

  if (x_num != y_num) {
    cat_vals <- as.character(if (x_num) yv else xv)
    num_vals <- as.numeric(if (x_num) xv else yv)
    cat_lbl <- if (x_num) y_col else x_col
    num_lbl <- if (x_num) x_col else y_col
    ok <- !is.na(cat_vals) & is.finite(num_vals)
    if (!any(ok)) {
      stop(.sc_w1b_stop("No valid categorical/numeric pairs available for violin/boxplot."))
    }
    pdf <- data.frame(
      cat = factor(cat_vals[ok], levels = sort(unique(cat_vals[ok]))),
      num = num_vals[ok],
      stringsAsFactors = FALSE
    )
    p <- ggplot2::ggplot(pdf, ggplot2::aes(x = .data$cat, y = .data$num, fill = .data$cat)) +
      ggplot2::geom_violin(alpha = 0.45, trim = FALSE, color = "#334155") +
      ggplot2::geom_boxplot(width = 0.18, outlier.size = 0.8, alpha = 0.85, fill = "#FFFFFF", color = "#0F172A") +
      ggplot2::labs(
        title = sprintf("%s by %s", num_lbl, cat_lbl),
        subtitle = "categorical vs numeric (violin/boxplot)",
        x = cat_lbl,
        y = num_lbl,
        fill = cat_lbl
      ) +
      .sc_w1b_theme() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1), legend.position = "none")
    if (x_num) {
      p <- p + ggplot2::coord_flip()
    }
    attr(p, "plot_type") <- "violin_box"
    return(p)
  }

  # Categorical vs categorical: proportion tile / Hinton-style plot.
  xc <- as.character(xv)
  yc <- as.character(yv)
  ok <- !is.na(xc) & !is.na(yc)
  if (!any(ok)) {
    stop(.sc_w1b_stop("No valid non-NA categorical pairs available for proportion tile plot."))
  }
  tab <- as.data.frame(table(x = xc[ok], y = yc[ok]), stringsAsFactors = FALSE)
  names(tab) <- c("x", "y", "count")
  tab$prop <- tab$count / sum(tab$count)
  tab$label <- sprintf("%d\n(%.1f%%)", tab$count, 100 * tab$prop)

  p <- ggplot2::ggplot(tab, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$prop)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.0, color = "#0F172A") +
    ggplot2::scale_fill_gradient(low = "#F1F5F9", high = "#2563EB") +
    ggplot2::labs(
      title = sprintf("%s vs %s", y_col, x_col),
      subtitle = "categorical vs categorical (proportion tile)",
      x = x_col,
      y = y_col,
      fill = "Proportion"
    ) +
    .sc_w1b_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  attr(p, "plot_type") <- "proportion_tile"
  p
}

# =============================================================================
# SC-17 — OncoPrint Discrete Alteration Matrix
# =============================================================================

#' Plot clean discrete OncoPrint alteration heatmap (SC-17)
#'
#' Displays gene-by-sample discrete alterations (`""`, `"MUT"`, `"AMP"`,
#' `"DEL"`, `"CNV"`) sorted by alteration frequency in waterfall order.
#'
#' @param alt_mat Character matrix (genes x samples) containing only `""`,
#'   `"MUT"`, `"AMP"`, `"DEL"`, `"CNV"` (case-insensitive; `NA` treated as `""`).
#' @param title Plot title (default `"Cohort OncoPrint (SC-17)"`).
#' @return A `ggplot` object.
ts_plot_sc_oncoprint <- function(alt_mat, title = "Cohort OncoPrint") {
  if (!is.matrix(alt_mat) || !is.character(alt_mat) ||
      nrow(alt_mat) < 1L || ncol(alt_mat) < 1L) {
    stop(.sc_w1b_stop("'alt_mat' must be a non-empty character matrix (genes x samples)."))
  }

  allowed <- c("", "MUT", "AMP", "DEL", "CNV")
  norm_mat <- toupper(trimws(alt_mat))
  norm_mat[is.na(norm_mat)] <- ""
  dim(norm_mat) <- dim(alt_mat)

  bad_vals <- setdiff(unique(as.vector(norm_mat)), allowed)
  if (length(bad_vals) > 0L) {
    stop(.sc_w1b_stop(sprintf(
      "Invalid alteration code(s) in 'alt_mat': %s. Allowed: '', 'MUT', 'AMP', 'DEL', 'CNV'.",
      paste(bad_vals, collapse = ", ")
    )))
  }

  genes <- rownames(alt_mat)
  if (is.null(genes)) genes <- paste0("Gene", seq_len(nrow(alt_mat)))
  samples <- colnames(alt_mat)
  if (is.null(samples)) samples <- paste0("S", seq_len(ncol(alt_mat)))

  # Waterfall ordering: genes by alteration count (desc), samples by top-gene hits.
  bin_mat <- norm_mat != ""
  gene_freq <- rowSums(bin_mat)
  g_ord <- order(gene_freq, decreasing = TRUE, seq_along(genes))
  norm_mat <- norm_mat[g_ord, , drop = FALSE]
  genes <- genes[g_ord]
  bin_mat <- bin_mat[g_ord, , drop = FALSE]

  sample_keys <- do.call(
    order,
    c(lapply(seq_len(nrow(bin_mat)), function(i) -as.integer(bin_mat[i, ])), list(seq_len(ncol(bin_mat))))
  )
  norm_mat <- norm_mat[, sample_keys, drop = FALSE]
  samples <- samples[sample_keys]

  n_g <- nrow(norm_mat)
  n_s <- ncol(norm_mat)
  long_df <- data.frame(
    gene = factor(rep(genes, times = n_s), levels = rev(genes)),
    sample = factor(rep(samples, each = n_g), levels = samples),
    alteration = factor(as.vector(norm_mat), levels = allowed),
    stringsAsFactors = FALSE
  )

  pal <- stats::setNames(
    c("#E2E8F0", "#16A34A", "#DC2626", "#2563EB", "#D97706"),
    allowed
  )
  lbls <- stats::setNames(
    c("None", "MUT", "AMP", "DEL", "CNV"),
    allowed
  )

  ggplot2::ggplot(long_df, ggplot2::aes(x = .data$sample, y = .data$gene, fill = .data$alteration)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = pal, labels = lbls, drop = FALSE) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("%d genes x %d samples | %.1f%% altered entries", n_g, n_s, 100 * mean(bin_mat)),
      x = "Sample",
      y = "Gene",
      fill = "Alteration"
    ) +
    .sc_w1b_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )
}

# =============================================================================
# A-AI-03 — OmicVerse CellVote Multi-Annotator Consensus & Confidence
# =============================================================================

#' Compute multi-annotator CellVote consensus and confidence (A-AI-03)
#'
#' Aggregates multiple cell-type annotation columns with optional weights and
#' label alias canonicalization, breaks ties deterministically, computes
#' per-cell margin confidence, per-cluster consensus/entropy, and pairwise
#' inter-annotator Cohen's kappa & exact agreement matrices.
#'
#' @param meta_df A non-empty `data.frame` (e.g. `obj@meta.data`).
#' @param source_cols Character vector of at least `min_sources` column names
#'   in `meta_df`.
#' @param weights Optional numeric vector of non-negative weights (unnamed of
#'   length `length(source_cols)`, or named by `source_cols`). Defaults to equal
#'   weights.
#' @param cluster_col Column name in `meta_df` defining clusters (default
#'   `"seurat_clusters"`). Falls back to `"All"` when `NULL` or when the
#'   default `"seurat_clusters"` column is absent.
#' @param alias_map Optional label canonicalization map: named character vector,
#'   named list, or 2-column `data.frame` (`source -> canonical`).
#' @param min_sources Minimum number of distinct annotation columns required
#'   (default `2L`).
#' @param unknown_tokens Character vector of label tokens treated as
#'   abstentions (default `c("Unknown", "unknown", "NA", "", "unassigned")`).
#' @return A list of class `"ts_sc_cellvote"` containing `cell_table`,
#'   `cluster_summary`, `agreement_matrix`, `exact_match_matrix`,
#'   `pairwise_table`, `source_cols`, `weights`, `global_agreement_pct`, and
#'   `median_confidence`.
ts_sc_cellvote_consensus <- function(meta_df,
                                     source_cols,
                                     weights = NULL,
                                     cluster_col = "seurat_clusters",
                                     alias_map = NULL,
                                     min_sources = 2L,
                                     unknown_tokens = c("Unknown", "unknown", "NA", "", "unassigned")) {
  if (!is.data.frame(meta_df) || nrow(meta_df) < 1L) {
    stop(errorCondition(
      paste0("'meta_df' doit être un data.frame non vide."),
      class = "sc_cellvote_error"
    ))
  }

  min_src <- suppressWarnings(as.integer(min_sources)[1L])
  if (!is.finite(min_src) || min_src < 1L) {
    stop(errorCondition(
      paste0("'min_sources' doit être un entier >= 1."),
      class = "sc_cellvote_error"
    ))
  }

  if (missing(source_cols) || is.null(source_cols) || !is.character(source_cols)) {
    stop(errorCondition(
      paste0("'source_cols' doit être un vecteur de noms de colonnes."),
      class = "sc_cellvote_error"
    ))
  }
  src_clean <- unique(trimws(source_cols[!is.na(source_cols) & nzchar(trimws(source_cols))]))
  if (length(src_clean) < min_src) {
    stop(errorCondition(
      paste0("CellVote requiert au moins ", min_src, " colonnes d'annotation distinctes."),
      class = "sc_cellvote_error"
    ))
  }

  missing_cols <- setdiff(src_clean, colnames(meta_df))
  if (length(missing_cols) > 0L) {
    stop(errorCondition(
      paste0("Colonne(s) d'annotation introuvable(s) dans meta_df : ",
             paste(missing_cols, collapse = ", "), "."),
      class = "sc_cellvote_error"
    ))
  }

  n_src <- length(src_clean)
  if (is.null(weights)) {
    w_raw <- rep(1, n_src)
  } else {
    if (!is.numeric(weights)) {
      stop(errorCondition(
        paste0("'weights' doit être un vecteur numérique."),
        class = "sc_cellvote_error"
      ))
    }
    w_names <- names(weights)
    if (!is.null(w_names) && any(nzchar(w_names))) {
      miss_w <- setdiff(src_clean, w_names)
      if (length(miss_w) > 0L) {
        stop(errorCondition(
          paste0("Poids nommé(s) manquant(s) pour : ", paste(miss_w, collapse = ", "), "."),
          class = "sc_cellvote_error"
        ))
      }
      w_raw <- as.numeric(weights[src_clean])
    } else {
      if (length(weights) != n_src) {
        stop(errorCondition(
          paste0("La longueur de 'weights' (", length(weights),
                 ") doit correspondre aux colonnes (", n_src, ")."),
          class = "sc_cellvote_error"
        ))
      }
      w_raw <- as.numeric(weights)
    }
    if (any(!is.finite(w_raw)) || any(w_raw < 0) || sum(w_raw) <= 0) {
      stop(errorCondition(
        paste0("Les poids doivent être finis, >= 0 et de somme strictement positive."),
        class = "sc_cellvote_error"
      ))
    }
  }
  w_norm <- w_raw / sum(w_raw)
  names(w_norm) <- src_clean

  n_cells <- nrow(meta_df)
  if (is.null(cluster_col) || length(cluster_col) == 0L ||
      is.na(cluster_col[1L]) || !nzchar(trimws(as.character(cluster_col[1L])))) {
    clusters <- rep("All", n_cells)
  } else {
    cl_col <- as.character(cluster_col)[1L]
    if (cl_col %in% colnames(meta_df)) {
      clusters <- trimws(as.character(meta_df[[cl_col]]))
      clusters[is.na(clusters) | !nzchar(clusters)] <- "Unclustered"
    } else if (identical(cl_col, "seurat_clusters")) {
      clusters <- rep("All", n_cells)
    } else {
      stop(errorCondition(
        paste0("Colonne de cluster introuvable : ", cl_col, "."),
        class = "sc_cellvote_error"
      ))
    }
  }

  am_exact <- character(0)
  am_lower <- character(0)
  if (!is.null(alias_map)) {
    if (is.data.frame(alias_map) && ncol(alias_map) >= 2L) {
      am_keys <- trimws(as.character(alias_map[[1L]]))
      am_vals <- trimws(as.character(alias_map[[2L]]))
    } else if (is.list(alias_map) && !is.null(names(alias_map))) {
      am_keys <- trimws(names(alias_map))
      am_vals <- trimws(vapply(alias_map, function(x) {
        if (length(x) == 0L) "" else as.character(x)[1L]
      }, character(1L)))
    } else if (is.character(alias_map) && !is.null(names(alias_map))) {
      am_keys <- trimws(names(alias_map))
      am_vals <- trimws(unname(alias_map))
    } else {
      stop(errorCondition(
        paste0("'alias_map' doit être un vecteur nommé, une liste nommée ou un data.frame à 2 colonnes."),
        class = "sc_cellvote_error"
      ))
    }
    keep_am <- !is.na(am_keys) & nzchar(am_keys) & !is.na(am_vals) & nzchar(am_vals)
    if (any(keep_am)) {
      am_keys <- am_keys[keep_am]
      am_vals <- am_vals[keep_am]
      am_exact <- stats::setNames(am_vals, am_keys)
      low_keys <- tolower(am_keys)
      dedup <- !duplicated(low_keys)
      am_lower <- stats::setNames(am_vals[dedup], low_keys[dedup])
    }
  }

  unk_lower <- unique(c("", tolower(trimws(as.character(unknown_tokens[!is.na(unknown_tokens)])))))

  lbl_mat <- matrix(NA_character_, nrow = n_cells, ncol = n_src, dimnames = list(NULL, src_clean))
  for (s_i in seq_len(n_src)) {
    col_vals <- trimws(as.character(meta_df[[src_clean[s_i]]]))
    is_unk <- is.na(col_vals) | (tolower(col_vals) %in% unk_lower)
    col_vals[is_unk] <- NA_character_

    if (length(am_exact) > 0L && any(!is_unk)) {
      ok_idx <- which(!is_unk)
      v_ok <- col_vals[ok_idx]
      hit_ex <- match(v_ok, names(am_exact))
      mapped <- ifelse(!is.na(hit_ex), unname(am_exact[hit_ex]), v_ok)
      still_unmapped <- is.na(hit_ex)
      if (any(still_unmapped)) {
        hit_lo <- match(tolower(v_ok[still_unmapped]), names(am_lower))
        mapped[still_unmapped] <- ifelse(
          !is.na(hit_lo),
          unname(am_lower[hit_lo]),
          mapped[still_unmapped]
        )
      }
      mapped[tolower(mapped) %in% unk_lower] <- NA_character_
      col_vals[ok_idx] <- mapped
    }
    lbl_mat[, s_i] <- col_vals
  }

  valid_entries <- lbl_mat[!is.na(lbl_mat)]
  global_freq <- if (length(valid_entries) > 0L) table(valid_entries) else integer(0)

  cons_lbl <- character(n_cells)
  conf_vec <- numeric(n_cells)
  n_agree_vec <- integer(n_cells)
  n_valid_vec <- integer(n_cells)
  agree_frac_vec <- numeric(n_cells)

  for (i in seq_len(n_cells)) {
    vals <- lbl_mat[i, ]
    v_idx <- which(!is.na(vals))
    nv <- length(v_idx)
    if (nv == 0L) {
      cons_lbl[i] <- "Unassigned"
      conf_vec[i] <- 0
      n_agree_vec[i] <- 0L
      n_valid_vec[i] <- 0L
      agree_frac_vec[i] <- 0
    } else if (nv == 1L) {
      cons_lbl[i] <- vals[v_idx]
      conf_vec[i] <- if (w_norm[v_idx] > 0) 1 else 0
      n_agree_vec[i] <- 1L
      n_valid_vec[i] <- 1L
      agree_frac_vec[i] <- 1
    } else {
      v_lbls <- vals[v_idx]
      if (length(unique(v_lbls)) == 1L) {
        cons_lbl[i] <- v_lbls[1L]
        conf_vec[i] <- if (sum(w_norm[v_idx]) > 0) 1 else 0
        n_agree_vec[i] <- nv
        n_valid_vec[i] <- nv
        agree_frac_vec[i] <- 1
      } else {
        v_w <- w_norm[v_idx]
        u_lbls <- unique(v_lbls)
        n_u <- length(u_lbls)
        cand_w <- numeric(n_u)
        cand_max_w <- numeric(n_u)
        for (u_i in seq_len(n_u)) {
          m <- v_lbls == u_lbls[u_i]
          cand_w[u_i] <- sum(v_w[m])
          cand_max_w[u_i] <- max(v_w[m])
        }
        cand_gf <- as.numeric(global_freq[u_lbls])
        cand_gf[is.na(cand_gf)] <- 0
        ord <- order(-round(cand_w, 12), -round(cand_max_w, 12), -cand_gf, u_lbls)
        winner <- u_lbls[ord[1L]]
        w_top <- cand_w[ord[1L]]
        w_second <- cand_w[ord[2L]]
        w_tot <- sum(v_w)
        cons_lbl[i] <- winner
        conf_vec[i] <- if (w_tot > 0) max(0, min(1, (w_top - w_second) / w_tot)) else 0
        n_ag <- sum(v_lbls == winner)
        n_agree_vec[i] <- n_ag
        n_valid_vec[i] <- nv
        agree_frac_vec[i] <- n_ag / nv
      }
    }
  }

  cell_ids <- rownames(meta_df)
  if (is.null(cell_ids) || length(cell_ids) != n_cells) {
    cell_ids <- paste0("Cell_", seq_len(n_cells))
  }

  cell_table <- data.frame(
    cell_id = cell_ids,
    cluster = clusters,
    consensus_label = cons_lbl,
    confidence = round(conf_vec, 6),
    n_agreeing = n_agree_vec,
    n_valid_sources = n_valid_vec,
    agreement_frac = round(agree_frac_vec, 6),
    stringsAsFactors = FALSE
  )
  rownames(cell_table) <- NULL

  u_clusters <- unique(clusters)
  num_cl <- suppressWarnings(as.numeric(u_clusters))
  if (all(is.finite(num_cl))) {
    u_clusters <- u_clusters[order(num_cl)]
  } else {
    u_clusters <- sort(u_clusters)
  }

  cl_rows <- lapply(u_clusters, function(cl) {
    idx <- which(clusters == cl)
    sub_lbl <- cons_lbl[idx]
    sub_cnf <- conf_vec[idx]
    tab <- table(sub_lbl)
    u_c <- names(tab)
    cnts <- as.numeric(tab)
    c_means <- vapply(u_c, function(lb) mean(sub_cnf[sub_lbl == lb]), numeric(1L))
    ord_c <- order(-cnts, -round(c_means, 12), u_c)
    probs <- cnts / sum(cnts)
    ent <- -sum(probs[probs > 0] * log2(probs[probs > 0]))
    data.frame(
      cluster = cl,
      consensus_label = u_c[ord_c[1L]],
      n_cells = as.integer(length(idx)),
      consensus_frac = round(cnts[ord_c[1L]] / length(idx), 4),
      mean_confidence = round(mean(sub_cnf), 4),
      entropy = round(ent, 4),
      runner_up = if (length(ord_c) >= 2L) u_c[ord_c[2L]] else NA_character_,
      runner_up_frac = if (length(ord_c) >= 2L) round(cnts[ord_c[2L]] / length(idx), 4) else 0,
      stringsAsFactors = FALSE
    )
  })
  cluster_summary <- do.call(rbind, cl_rows)
  rownames(cluster_summary) <- NULL

  kappa_mat <- matrix(NA_real_, nrow = n_src, ncol = n_src, dimnames = list(src_clean, src_clean))
  exact_mat <- matrix(NA_real_, nrow = n_src, ncol = n_src, dimnames = list(src_clean, src_clean))
  diag(kappa_mat) <- 1.0
  diag(exact_mat) <- 1.0
  pair_rows <- list()

  for (i in seq_len(n_src - 1L)) {
    for (j in (i + 1L):n_src) {
      ok <- !is.na(lbl_mat[, i]) & !is.na(lbl_mat[, j])
      n_ov <- sum(ok)
      if (n_ov > 0L) {
        a <- lbl_mat[ok, i]
        b <- lbl_mat[ok, j]
        p_o <- mean(a == b)
        lvls <- union(unique(a), unique(b))
        pa <- vapply(lvls, function(lv) sum(a == lv) / n_ov, numeric(1L))
        pb <- vapply(lvls, function(lv) sum(b == lv) / n_ov, numeric(1L))
        p_e <- sum(pa * pb)
        kap <- if (abs(1 - p_e) < 1e-12) {
          if (abs(p_o - 1) < 1e-12) 1.0 else 0.0
        } else {
          (p_o - p_e) / (1 - p_e)
        }
        kappa_mat[i, j] <- kap
        kappa_mat[j, i] <- kap
        exact_mat[i, j] <- p_o
        exact_mat[j, i] <- p_o
      } else {
        kap <- NA_real_
        p_o <- NA_real_
      }
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(
        source_a = src_clean[i],
        source_b = src_clean[j],
        n_overlap = as.integer(n_ov),
        cohen_kappa = if (is.finite(kap)) round(kap, 4) else NA_real_,
        exact_match_pct = if (is.finite(p_o)) round(100 * p_o, 2) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  pairwise_table <- do.call(rbind, pair_rows)
  rownames(pairwise_table) <- NULL

  multi_idx <- which(n_valid_vec >= 2L)
  if (length(multi_idx) > 0L) {
    global_agreement_pct <- 100 * mean(agree_frac_vec[multi_idx])
  } else if (any(n_valid_vec >= 1L)) {
    global_agreement_pct <- 100 * mean(agree_frac_vec[n_valid_vec >= 1L])
  } else {
    global_agreement_pct <- 0
  }

  valid_conf_idx <- which(n_valid_vec >= 1L)
  median_conf <- if (length(valid_conf_idx) > 0L) stats::median(conf_vec[valid_conf_idx]) else 0

  res <- list(
    cell_table = cell_table,
    cluster_summary = cluster_summary,
    agreement_matrix = kappa_mat,
    exact_match_matrix = exact_mat,
    pairwise_table = pairwise_table,
    source_cols = src_clean,
    weights = w_norm,
    global_agreement_pct = round(as.numeric(global_agreement_pct), 2),
    median_confidence = round(as.numeric(median_conf), 4)
  )
  class(res) <- c("ts_sc_cellvote", "list")
  res
}

#' Plot per-cluster CellVote consensus confidence (A-AI-03)
#'
#' Visualizes per-cluster cell counts, consensus label, and mean vote margin
#' confidence returned by [ts_sc_cellvote_consensus()].
#'
#' @param vote_res Output list from [ts_sc_cellvote_consensus()].
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_sc_cellvote_confidence <- function(vote_res, title = NULL) {
  req_cols <- c("cluster", "consensus_label", "n_cells", "mean_confidence")
  if (!is.list(vote_res) || !is.data.frame(vote_res$cluster_summary) ||
      nrow(vote_res$cluster_summary) < 1L ||
      !all(req_cols %in% names(vote_res$cluster_summary))) {
    stop(errorCondition(
      paste0("'vote_res' doit être un résultat valide de ts_sc_cellvote_consensus()."),
      class = "sc_cellvote_error"
    ))
  }

  df <- vote_res$cluster_summary
  df$cluster <- factor(df$cluster, levels = df$cluster)
  df$bar_label <- sprintf("%s (%.2f)", df$consensus_label, df$mean_confidence)

  ttl <- if (!is.null(title) && nzchar(trimws(as.character(title)[1L]))) {
    as.character(title)[1L]
  } else {
    "CellVote Per-Cluster Consensus & Confidence"
  }
  sub_txt <- sprintf(
    "%d clusters | Global agreement: %.1f%% | Median conf: %.2f",
    nrow(df),
    if (!is.null(vote_res$global_agreement_pct)) vote_res$global_agreement_pct else 0,
    if (!is.null(vote_res$median_confidence)) vote_res$median_confidence else 0
  )

  ggplot2::ggplot(df, ggplot2::aes(x = .data$cluster, y = .data$n_cells, fill = .data$mean_confidence)) +
    ggplot2::geom_col(color = "#FFFFFF", linewidth = 0.4, width = 0.72) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$bar_label),
      hjust = -0.08,
      size = 3.1,
      color = "#0F172A"
    ) +
    ggplot2::scale_fill_gradient(low = "#F59E0B", high = "#10B981", limits = c(0, 1)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.32))) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = ttl,
      subtitle = sub_txt,
      x = "Cluster",
      y = "Cells",
      fill = "Mean Conf."
    ) +
    .sc_w1b_theme()
}

#' Plot pairwise inter-annotator agreement heatmap (A-AI-03)
#'
#' Displays pairwise Cohen's kappa and exact match percentages across
#' annotation sources from [ts_sc_cellvote_consensus()].
#'
#' @param vote_res Output list from [ts_sc_cellvote_consensus()].
#' @param title Optional plot title.
#' @return A `ggplot` object.
ts_plot_sc_cellvote_agreement <- function(vote_res, title = NULL) {
  if (!is.list(vote_res) || !is.matrix(vote_res$agreement_matrix) ||
      !is.numeric(vote_res$agreement_matrix) ||
      nrow(vote_res$agreement_matrix) < 2L ||
      nrow(vote_res$agreement_matrix) != ncol(vote_res$agreement_matrix)) {
    stop(errorCondition(
      paste0("'vote_res' doit contenir une matrice carrée 'agreement_matrix' (>= 2x2)."),
      class = "sc_cellvote_error"
    ))
  }

  kap_mat <- vote_res$agreement_matrix
  ex_mat <- vote_res$exact_match_matrix
  has_ex <- is.matrix(ex_mat) && identical(dim(ex_mat), dim(kap_mat))

  rn <- rownames(kap_mat)
  cn <- colnames(kap_mat)
  if (is.null(rn)) rn <- paste0("Src", seq_len(nrow(kap_mat)))
  if (is.null(cn)) cn <- rn

  long_df <- data.frame(
    src_x = factor(rep(cn, each = nrow(kap_mat)), levels = cn),
    src_y = factor(rep(rn, times = ncol(kap_mat)), levels = rev(rn)),
    kappa = as.numeric(kap_mat),
    exact = if (has_ex) as.numeric(ex_mat) else rep(NA_real_, length(kap_mat)),
    stringsAsFactors = FALSE
  )
  long_df$label <- ifelse(
    is.finite(long_df$kappa),
    if (has_ex) {
      ifelse(
        is.finite(long_df$exact),
        sprintf("k=%.2f\n(%.0f%%)", long_df$kappa, 100 * long_df$exact),
        sprintf("k=%.2f", long_df$kappa)
      )
    } else {
      sprintf("k=%.2f", long_df$kappa)
    },
    "NA"
  )

  ttl <- if (!is.null(title) && nzchar(trimws(as.character(title)[1L]))) {
    as.character(title)[1L]
  } else {
    "CellVote Inter-Annotator Agreement"
  }

  ggplot2::ggplot(long_df, ggplot2::aes(x = .data$src_x, y = .data$src_y, fill = .data$kappa)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.1, color = "#0F172A") +
    ggplot2::scale_fill_gradient2(
      low = "#DC2626",
      mid = "#FEF3C7",
      high = "#059669",
      midpoint = 0.4,
      limits = c(-1, 1),
      na.value = "#CBD5E1"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = ttl,
      subtitle = sprintf("%d annotation sources (Cohen's kappa & exact match)", nrow(kap_mat)),
      x = "Annotator",
      y = "Annotator",
      fill = "Kappa"
    ) +
    .sc_w1b_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

# =============================================================================
# SC-12 — Side-by-Side Split View by Category (Loupe / BBrowserX)
# =============================================================================

.sc_w1b_pick_xy_cols <- function(df) {
  nms <- names(df)
  nms_lc <- tolower(nms)
  pairs <- list(
    c("x", "y"),
    c("umap_1", "umap_2"),
    c("umap1", "umap2"),
    c("tsne_1", "tsne_2"),
    c("tsne1", "tsne2"),
    c("pc1", "pc2"),
    c("pc_1", "pc_2"),
    c("dim_1", "dim_2"),
    c("dim1", "dim2")
  )
  for (pr in pairs) {
    i1 <- match(pr[1L], nms_lc)
    i2 <- match(pr[2L], nms_lc)
    if (!is.na(i1) && !is.na(i2) && is.numeric(df[[i1]]) && is.numeric(df[[i2]])) {
      return(c(nms[i1], nms[i2]))
    }
  }
  num_cols <- nms[vapply(df, is.numeric, logical(1L))]
  if (length(num_cols) < 2L) {
    stop(.sc_w1b_stop("'coords_df' must contain at least 2 numeric coordinate columns."))
  }
  num_cols[1:2]
}

#' Build shared-axis split-view specification by category (SC-12)
#'
#' Validates 2D coordinates and grouping category, caps/groups rare levels
#' deterministically into `"Other"` when distinct levels exceed `max_facets`,
#' and computes shared `xlim`/`ylim` bounds for synchronized facet zoom/pan.
#'
#' @param coords_df A non-empty `data.frame` with at least 2 numeric coordinate columns.
#' @param category_col Single column name in `coords_df` used to split facets.
#' @param max_facets Maximum number of facets to display (default `8L`).
#' @return A list of class `"ts_sc_split_view"` containing `coords`, `x_col`,
#'   `y_col`, `category_col`, `xlim`, `ylim`, `n_cells`, `n_facets`,
#'   `facet_levels`, `facet_counts`, and `grouped_levels`.
ts_sc_split_view_spec <- function(coords_df, category_col, max_facets = 8) {
  if (!is.data.frame(coords_df) || nrow(coords_df) < 1L) {
    stop(.sc_w1b_stop("'coords_df' must be a non-empty data.frame."))
  }
  if (!is.character(category_col) || length(category_col) != 1L ||
      is.na(category_col) || !(category_col %in% names(coords_df))) {
    stop(.sc_w1b_stop("'category_col' must be a single column name present in 'coords_df'."))
  }
  mf <- suppressWarnings(as.integer(max_facets)[1L])
  if (!is.finite(mf) || mf < 1L) {
    stop(.sc_w1b_stop("'max_facets' must be a positive integer."))
  }

  xy_cols <- .sc_w1b_pick_xy_cols(coords_df)
  x_vals <- as.numeric(coords_df[[xy_cols[1L]]])
  y_vals <- as.numeric(coords_df[[xy_cols[2L]]])
  ok <- is.finite(x_vals) & is.finite(y_vals)
  if (!any(ok)) {
    stop(.sc_w1b_stop("No rows with finite x/y coordinates found in 'coords_df'."))
  }

  df_ok <- coords_df[ok, , drop = FALSE]
  cat_chr <- trimws(as.character(df_ok[[category_col]]))
  cat_chr[is.na(cat_chr) | !nzchar(cat_chr)] <- "Unknown"

  tab <- table(cat_chr)
  lvl_names <- names(tab)
  lvl_counts <- as.integer(tab)
  ord <- order(-lvl_counts, lvl_names)
  sorted_lvls <- lvl_names[ord]

  grouped_levels <- character(0)
  if (length(sorted_lvls) > mf) {
    if (mf == 1L) {
      other_lbl <- "All"
      grouped_levels <- sorted_lvls
      facet_chr <- rep(other_lbl, length(cat_chr))
      facet_lvls <- other_lbl
    } else {
      keep_lvls <- sorted_lvls[seq_len(mf - 1L)]
      grouped_levels <- sorted_lvls[seq.int(mf, length(sorted_lvls))]
      other_lbl <- if ("Other" %in% keep_lvls) "Other (grouped)" else "Other"
      facet_chr <- ifelse(cat_chr %in% keep_lvls, cat_chr, other_lbl)
      facet_lvls <- c(keep_lvls, other_lbl)
    }
  } else {
    facet_chr <- cat_chr
    facet_lvls <- sorted_lvls
  }

  facet_f <- factor(facet_chr, levels = facet_lvls)
  facet_tab <- table(facet_f)
  facet_counts <- data.frame(
    facet = names(facet_tab),
    n = as.integer(facet_tab),
    stringsAsFactors = FALSE
  )

  out_df <- df_ok
  out_df$.ts_x <- as.numeric(x_vals[ok])
  out_df$.ts_y <- as.numeric(y_vals[ok])
  out_df$.ts_facet <- facet_f

  xlim <- range(out_df$.ts_x, finite = TRUE)
  ylim <- range(out_df$.ts_y, finite = TRUE)

  res <- list(
    coords = out_df,
    x_col = xy_cols[1L],
    y_col = xy_cols[2L],
    category_col = category_col,
    xlim = xlim,
    ylim = ylim,
    n_cells = as.integer(nrow(out_df)),
    n_facets = as.integer(length(facet_lvls)),
    facet_levels = facet_lvls,
    facet_counts = facet_counts,
    grouped_levels = grouped_levels
  )
  class(res) <- c("ts_sc_split_view", "list")
  res
}

#' Plot side-by-side split view with ghost context points (SC-12)
#'
#' Facets a 2D embedding by `category_col` with synchronized shared axes and
#' draws all cells as faint gray background ghost points in every facet.
#'
#' @param coords_df A non-empty `data.frame` with at least 2 numeric coordinate columns.
#' @param category_col Single column name in `coords_df` used to split facets.
#' @param color_col Optional column name in `coords_df` used to color foreground points.
#' @param max_facets Maximum number of facets to display (default `8L`).
#' @param point_size Point size for foreground and ghost layers (default `0.8`).
#' @return A `ggplot` object.
ts_plot_sc_split_view <- function(coords_df,
                                  category_col,
                                  color_col = NULL,
                                  max_facets = 8,
                                  point_size = 0.8) {
  spec <- ts_sc_split_view_spec(coords_df, category_col = category_col, max_facets = max_facets)
  pt_sz <- as.numeric(point_size)[1L]
  if (!is.finite(pt_sz) || pt_sz <= 0) {
    stop(.sc_w1b_stop("'point_size' must be a positive finite number."))
  }

  fg <- spec$coords
  # Drop facet column on ghost layer so ggplot2 renders all cells in every facet.
  bg <- data.frame(.ts_x = fg$.ts_x, .ts_y = fg$.ts_y, stringsAsFactors = FALSE)

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data = bg,
      ggplot2::aes(x = .data$.ts_x, y = .data$.ts_y),
      color = "#CBD5E1",
      alpha = 0.45,
      size = pt_sz * 0.85,
      inherit.aes = FALSE
    )

  if (!is.null(color_col)) {
    if (!is.character(color_col) || length(color_col) != 1L || !(color_col %in% names(fg))) {
      stop(.sc_w1b_stop("'color_col' must be NULL or a column name present in 'coords_df'."))
    }
    p <- p + ggplot2::geom_point(
      data = fg,
      ggplot2::aes(x = .data$.ts_x, y = .data$.ts_y, color = .data[[color_col]]),
      size = pt_sz,
      alpha = 0.9
    ) +
      ggplot2::labs(color = color_col)
    if (is.numeric(fg[[color_col]])) {
      p <- p + ggplot2::scale_color_gradient(low = "#DBEAFE", high = "#DC2626", na.value = "#94A3B8")
    }
  } else {
    p <- p + ggplot2::geom_point(
      data = fg,
      ggplot2::aes(x = .data$.ts_x, y = .data$.ts_y, color = .data$.ts_facet),
      size = pt_sz,
      alpha = 0.9,
      show.legend = FALSE
    )
  }

  sub_txt <- if (length(spec$grouped_levels) > 0L) {
    sprintf("%d cells | %d facets (%d rare levels grouped)", spec$n_cells, spec$n_facets, length(spec$grouped_levels))
  } else {
    sprintf("%d cells | %d facets | shared axes", spec$n_cells, spec$n_facets)
  }

  p +
    ggplot2::facet_wrap(~ .ts_facet) +
    ggplot2::coord_cartesian(xlim = spec$xlim, ylim = spec$ylim) +
    ggplot2::labs(
      title = sprintf("Split View by %s", category_col),
      subtitle = sub_txt,
      x = spec$x_col,
      y = spec$y_col
    ) +
    .sc_w1b_theme()
}

# =============================================================================
# SC-13 — Subcluster & Recluster Workspace with Merge-Back Labels
# =============================================================================

#' Prepare a subclustering workspace for selected parent clusters (SC-13)
#'
#' Extracts cell indices/ids for `target_clusters` and optionally subsets
#' `feature_mat` (accepts either features x cells or cells x features layout).
#'
#' @param parent_labels Vector of parent cluster labels (optionally named by cell id).
#' @param target_clusters Vector of parent cluster label(s) to isolate.
#' @param feature_mat Optional numeric matrix or data.frame of features.
#' @return A list of class `"ts_sc_subcluster_workspace"`.
ts_sc_subcluster_prepare <- function(parent_labels, target_clusters, feature_mat = NULL) {
  if (is.null(parent_labels) || length(parent_labels) < 1L) {
    stop(.sc_w1b_stop("'parent_labels' must be a non-empty vector."))
  }
  if (is.null(target_clusters) || length(target_clusters) < 1L) {
    stop(.sc_w1b_stop("'target_clusters' must be a non-empty vector."))
  }

  n_total <- length(parent_labels)
  pl_chr <- as.character(parent_labels)
  targets <- unique(as.character(target_clusters))
  targets <- targets[!is.na(targets)]
  if (length(targets) < 1L) {
    stop(.sc_w1b_stop("'target_clusters' must contain at least one non-NA value."))
  }

  cell_ids <- names(parent_labels)
  if (is.null(cell_ids) || length(cell_ids) != n_total || anyNA(cell_ids) || any(!nzchar(cell_ids))) {
    if (!is.null(feature_mat) && (is.matrix(feature_mat) || is.data.frame(feature_mat))) {
      if (!is.null(colnames(feature_mat)) && ncol(feature_mat) == n_total && !anyDuplicated(colnames(feature_mat))) {
        cell_ids <- colnames(feature_mat)
      } else if (!is.null(rownames(feature_mat)) && nrow(feature_mat) == n_total && !anyDuplicated(rownames(feature_mat))) {
        cell_ids <- rownames(feature_mat)
      } else {
        cell_ids <- paste0("Cell_", seq_len(n_total))
      }
    } else {
      cell_ids <- paste0("Cell_", seq_len(n_total))
    }
  }
  if (anyDuplicated(cell_ids)) {
    stop(.sc_w1b_stop("Cell identifiers derived from 'parent_labels' must be unique."))
  }

  sel_idx <- which(!is.na(pl_chr) & pl_chr %in% targets)
  if (length(sel_idx) < 1L) {
    stop(.sc_w1b_stop(sprintf(
      "No cells found matching target_clusters: %s.",
      paste(targets, collapse = ", ")
    )))
  }
  sel_ids <- cell_ids[sel_idx]

  feat_sub <- NULL
  if (!is.null(feature_mat)) {
    if (is.data.frame(feature_mat)) {
      num_ok <- vapply(feature_mat, is.numeric, logical(1L))
      feature_mat <- as.matrix(feature_mat[, num_ok, drop = FALSE])
    }
    if (!is.matrix(feature_mat) || !is.numeric(feature_mat) || nrow(feature_mat) < 1L || ncol(feature_mat) < 1L) {
      stop(.sc_w1b_stop("'feature_mat' must be a non-empty numeric matrix or data.frame."))
    }
    cn <- colnames(feature_mat)
    rn <- rownames(feature_mat)
    if (!is.null(cn) && all(sel_ids %in% cn)) {
      feat_sub <- t(feature_mat[, sel_ids, drop = FALSE])
    } else if (!is.null(rn) && all(sel_ids %in% rn)) {
      feat_sub <- feature_mat[sel_ids, , drop = FALSE]
    } else if (ncol(feature_mat) == n_total) {
      feat_sub <- t(feature_mat[, sel_idx, drop = FALSE])
      rownames(feat_sub) <- sel_ids
    } else if (nrow(feature_mat) == n_total) {
      feat_sub <- feature_mat[sel_idx, , drop = FALSE]
      rownames(feat_sub) <- sel_ids
    } else {
      stop(.sc_w1b_stop("'feature_mat' dimensions/names do not match 'parent_labels'."))
    }
  }

  named_parent <- stats::setNames(pl_chr, cell_ids)
  res <- list(
    cell_indices = as.integer(sel_idx),
    cell_ids = sel_ids,
    parent_labels = named_parent,
    parent_labels_subset = named_parent[sel_idx],
    target_clusters = targets,
    feature_subset = feat_sub,
    n_total = as.integer(n_total),
    n_selected = as.integer(length(sel_idx))
  )
  class(res) <- c("ts_sc_subcluster_workspace", "list")
  res
}

#' Run deterministic PCA + k-means subclustering on a workspace (SC-13)
#'
#' Pure-R implementation using `stats::prcomp()` and `stats::kmeans()`. Zero
#' Seurat requirement.
#'
#' @param workspace Output list from [ts_sc_subcluster_prepare()].
#' @param k Integer number of subclusters to identify (default `3L`).
#' @param seed Integer random seed for deterministic k-means (default `42L`).
#' @return A list of class `"ts_sc_subcluster_result"`.
ts_sc_subcluster_run <- function(workspace, k = 3L, seed = 42L) {
  if (!is.list(workspace) || is.null(workspace$cell_ids) || length(workspace$cell_ids) < 1L) {
    stop(.sc_w1b_stop("'workspace' must be a valid result from ts_sc_subcluster_prepare()."))
  }
  mat <- workspace$feature_subset
  if (is.null(mat) || !is.matrix(mat) || !is.numeric(mat) || nrow(mat) != length(workspace$cell_ids)) {
    stop(.sc_w1b_stop("'workspace' must include a numeric 'feature_subset' matrix aligned to 'cell_ids'."))
  }
  k_int <- suppressWarnings(as.integer(k)[1L])
  if (!is.finite(k_int) || k_int < 1L) {
    stop(.sc_w1b_stop("'k' must be a positive integer."))
  }
  seed_int <- suppressWarnings(as.integer(seed)[1L])
  if (!is.finite(seed_int)) {
    stop(.sc_w1b_stop("'seed' must be a finite integer."))
  }

  n_sel <- nrow(mat)
  if (k_int > n_sel) {
    stop(.sc_w1b_stop(sprintf("'k' (%d) cannot exceed the number of selected cells (%d).", k_int, n_sel)))
  }

  # Impute non-finite entries per feature column; drop zero-variance columns.
  clean_mat <- mat
  for (j in seq_len(ncol(clean_mat))) {
    col_v <- clean_mat[, j]
    bad <- !is.finite(col_v)
    if (any(bad)) {
      fill_v <- if (any(!bad)) mean(col_v[!bad]) else 0
      col_v[bad] <- fill_v
      clean_mat[, j] <- col_v
    }
  }
  col_var <- apply(clean_mat, 2L, stats::var)
  keep_cols <- is.finite(col_var) & col_var > 0

  if (k_int == 1L) {
    sub_lbl <- stats::setNames(rep("1", n_sel), workspace$cell_ids)
    pca_coords <- if (any(keep_cols)) clean_mat[, keep_cols, drop = FALSE] else clean_mat[, 1L, drop = FALSE]
    res <- list(
      cell_ids = workspace$cell_ids,
      cell_indices = workspace$cell_indices,
      sublabels = sub_lbl,
      pca_coords = pca_coords,
      var_exp = numeric(0),
      k = 1L,
      seed = seed_int,
      cluster_counts = data.frame(subcluster = "1", n = as.integer(n_sel), stringsAsFactors = FALSE),
      tot_withinss = 0
    )
    class(res) <- c("ts_sc_subcluster_result", "list")
    return(res)
  }

  if (!any(keep_cols)) {
    stop(.sc_w1b_stop("All features have zero variance within the selected cluster subset."))
  }
  clean_mat <- clean_mat[, keep_cols, drop = FALSE]

  pca_fit <- stats::prcomp(clean_mat, center = TRUE, scale. = FALSE)
  n_pcs <- min(10L, ncol(pca_fit$x), max(1L, n_sel - 1L))
  pca_coords <- pca_fit$x[, seq_len(n_pcs), drop = FALSE]
  rownames(pca_coords) <- workspace$cell_ids
  sdev_sq <- pca_fit$sdev^2
  var_exp <- if (sum(sdev_sq) > 0) 100 * sdev_sq[seq_len(n_pcs)] / sum(sdev_sq) else rep(0, n_pcs)

  n_unique <- nrow(unique(round(pca_coords, 12)))
  if (n_unique < k_int) {
    stop(.sc_w1b_stop(sprintf(
      "Only %d distinct cell profiles available in subset; cannot run k-means with k = %d.",
      n_unique, k_int
    )))
  }

  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed_int)

  km <- stats::kmeans(pca_coords, centers = k_int, nstart = 10L)
  raw_cl <- as.integer(km$cluster)
  # Canonicalize subcluster numbering by descending PC1 centroid for determinism.
  pc1_means <- vapply(seq_len(k_int), function(ci) mean(pca_coords[raw_cl == ci, 1L]), numeric(1L))
  cl_order <- order(pc1_means, seq_len(k_int))
  remap <- match(raw_cl, cl_order)
  sub_lbl <- stats::setNames(as.character(remap), workspace$cell_ids)

  tab <- table(factor(sub_lbl, levels = as.character(seq_len(k_int))))
  counts_df <- data.frame(
    subcluster = names(tab),
    n = as.integer(tab),
    stringsAsFactors = FALSE
  )

  res <- list(
    cell_ids = workspace$cell_ids,
    cell_indices = workspace$cell_indices,
    sublabels = sub_lbl,
    pca_coords = pca_coords,
    var_exp = as.numeric(var_exp),
    k = as.integer(k_int),
    seed = seed_int,
    cluster_counts = counts_df,
    tot_withinss = as.numeric(km$tot.withinss)
  )
  class(res) <- c("ts_sc_subcluster_result", "list")
  res
}

#' Merge subcluster labels back into parent cluster label vector (SC-13)
#'
#' Validates `cell_ids` for duplicates and unknown identifiers, replaces only
#' the selected cells with formatted subcluster labels, and preserves all
#' non-selected parent cluster labels.
#'
#' @param parent_labels Vector of parent cluster labels (optionally named by cell id).
#' @param cell_ids Character vector of cell IDs corresponding to `sublabels`.
#' @param sublabels Vector of subcluster labels of length `length(cell_ids)`.
#' @param prefix Optional character prefix (e.g. `"Tcell"` -> `"Tcell_1"`). When
#'   `NULL`, each cell uses `<parent_label>_sub<sublabel>`.
#' @return Character vector of length `length(parent_labels)` with merged labels.
ts_sc_subcluster_merge_back <- function(parent_labels, cell_ids, sublabels, prefix = NULL) {
  if (is.null(parent_labels) || length(parent_labels) < 1L) {
    stop(.sc_w1b_stop("'parent_labels' must be a non-empty vector."))
  }
  if (is.null(cell_ids) || is.null(sublabels) || length(cell_ids) < 1L) {
    stop(.sc_w1b_stop("'cell_ids' and 'sublabels' must be non-empty vectors."))
  }
  if (length(cell_ids) != length(sublabels)) {
    stop(.sc_w1b_stop("length(cell_ids) must equal length(sublabels)."))
  }

  cid_chr <- as.character(cell_ids)
  sub_chr <- as.character(sublabels)
  if (anyNA(cid_chr) || any(!nzchar(cid_chr))) {
    stop(.sc_w1b_stop("'cell_ids' must not contain NA or empty strings."))
  }
  if (anyDuplicated(cid_chr)) {
    stop(.sc_w1b_stop("'cell_ids' contains duplicate identifiers."))
  }
  if (anyNA(sub_chr) || any(!nzchar(sub_chr))) {
    stop(.sc_w1b_stop("'sublabels' must not contain NA or empty strings."))
  }

  orig_names <- names(parent_labels)
  master_ids <- if (!is.null(orig_names) && length(orig_names) == length(parent_labels) &&
                    !anyNA(orig_names) && !any(!nzchar(orig_names))) {
    orig_names
  } else {
    paste0("Cell_", seq_len(length(parent_labels)))
  }

  if (anyDuplicated(master_ids)) {
    stop(.sc_w1b_stop("Names of 'parent_labels' must be unique for merge-back."))
  }
  unknown_ids <- setdiff(cid_chr, master_ids)
  if (length(unknown_ids) > 0L) {
    stop(.sc_w1b_stop(sprintf(
      "Unknown cell_id(s) not present in 'parent_labels': %s.",
      paste(utils::head(unknown_ids, 5L), collapse = ", ")
    )))
  }

  merged <- as.character(parent_labels)
  idx <- match(cid_chr, master_ids)
  if (!is.null(prefix) && nzchar(trimws(as.character(prefix)[1L]))) {
    pfx <- trimws(as.character(prefix)[1L])
    merged[idx] <- paste0(pfx, "_", sub_chr)
  } else {
    merged[idx] <- paste0(merged[idx], "_sub", sub_chr)
  }

  if (!is.null(orig_names)) {
    names(merged) <- orig_names
  }
  merged
}
