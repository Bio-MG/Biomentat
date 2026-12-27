# =============================================================================
# tools/pkg_skeleton/R/sc_stier_wave1b.R — Single-Cell S-Tier Views (Wave 1B)
# =============================================================================
# Clean-room pure-R implementations inspired by documented capabilities of:
#   - SC-09 (Mixscape): Perturbation score density (KO vs NP vs NT)
#   - SC-10 (Pertpy DistanceTest): Pairwise energy distance matrix & heatmap
#   - SC-11 (PAGA abstraction): Coarse cluster-connectivity kNN graph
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
      title = "Mixscape Perturbation Score Density (SC-09)",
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
      title = "Pairwise Energy Distance Heatmap (SC-10)",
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
      title = "PAGA Cluster Connectivity Graph (SC-11)",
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
ts_plot_sc_oncoprint <- function(alt_mat, title = "Cohort OncoPrint (SC-17)") {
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
