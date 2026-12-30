# =============================================================================
# R/sc/sc_trajectory.R — Trajectory inference & plotting (extracted from
# helpers_sc.R, Block 7 refactor)
# =============================================================================
# Pure functions: no Shiny reactivity. Called by:
#   - modules/sc/mod_sc_trajectory.R (UI module)
#   - modules/sc/sc_report_template.Rmd (report rendering)
#
# Depends on: RANN, igraph, ggplot2, viridis, scales, slingshot (optional),
#             sc_discrete_scale/expression_continuous_scale from R/palettes.R
# Sourced in app.R AFTER R/palettes.R, BEFORE modules/sc/*.R
# =============================================================================

#' Calculate exploratory graph-based pseudotime
#'
#' Builds a k-nearest-neighbour graph using RANN::nn2(), weights edges by
#' Euclidean distance in the selected computation space, and computes
#' shortest-path pseudotime from a validated root cell.
#'
#' This is an exploratory graph-based ordering. It is NOT Slingshot,
#' Monocle, diffusion pseudotime, or a branching lineage-inference method.
#'
#' @param embeddings Numeric matrix. Rows are cells, columns are dimensions.
#'   Should carry attr(embeddings, "reduction") set to the reduction name
#'   (e.g. "pca") for provenance tracking downstream.
#' @param k Integer. Number of nearest neighbours (default 15).
#' @param root_cells Optional integer vector of root cell indices (1-based).
#'   If NULL, root is selected automatically via double-sweep BFS
#'   (diameter-endpoint approximation).
#' @param root_method Character. "diameter" or "manual". Informational only;
#'   actual behavior is driven by root_cells being NULL or not.
#'
#' @return A list with: pseudotime (named numeric vector, min-max normalized
#'   to [0,1], NA outside root component), graph (igraph object), root_cell,
#'   root_cells, component_membership, in_root_component (logical vector),
#'   root_component_size, n_cells, n_edges, k, root_method,
#'   computation_reduction, weighted, normalization, method.
#' @export
calculate_pseudotime <- function(
    embeddings,
    k = 15,
    root_cells = NULL,
    root_method = c("diameter", "manual")
) {
  root_method <- match.arg(root_method)

  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop(errorCondition("Package 'RANN' is required for graph-based pseudotime.", class = "sc_trajectory_error"))
  }
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop(errorCondition("Package 'igraph' is required for graph-based pseudotime.", class = "sc_trajectory_error"))
  }

  embeddings <- as.matrix(embeddings)

  if (!is.numeric(embeddings) || nrow(embeddings) < 3L || ncol(embeddings) < 1L) {
    stop(errorCondition("embeddings must be a numeric matrix with at least 3 cells.", class = "sc_trajectory_error"))
  }
  if (any(!is.finite(embeddings))) {
    stop(errorCondition("embeddings contain NA, NaN, or infinite values.", class = "sc_trajectory_error"))
  }

  n_cells <- nrow(embeddings)
  k <- as.integer(k)
  if (length(k) != 1L || is.na(k) || k < 1L) {
    stop(errorCondition("'k' must be a positive integer.", class = "sc_trajectory_error"))
  }
  k <- min(k, n_cells - 1L)

  if (!is.null(root_cells)) {
    root_cells <- unique(as.integer(root_cells))
    if (anyNA(root_cells) || any(root_cells < 1L) || any(root_cells > n_cells)) {
      stop(errorCondition(paste0("Invalid root cell index. Valid indices are between 1 and ", n_cells, "."), class = "sc_trajectory_error"))
    }
  }

  # RANN returns the query cell itself as the first neighbour -> drop column 1.
  nn <- RANN::nn2(data = embeddings, query = embeddings, k = k + 1L)
  neighbour_idx  <- nn$nn.idx[, -1L, drop = FALSE]
  neighbour_dist <- nn$nn.dists[, -1L, drop = FALSE]

  from   <- rep(seq_len(n_cells), each = k)
  to     <- as.vector(t(neighbour_idx))
  weight <- as.vector(t(neighbour_dist))

  edge_df <- data.frame(from = from, to = to, weight = weight, stringsAsFactors = FALSE)
  edge_df <- edge_df[edge_df$from != edge_df$to, , drop = FALSE]

  edge_key <- paste(pmin(edge_df$from, edge_df$to), pmax(edge_df$from, edge_df$to), sep = "_")
  edge_df  <- edge_df[!duplicated(edge_key), , drop = FALSE]

  if (nrow(edge_df) < 1L) {
    stop(errorCondition("Unable to construct a valid kNN graph.", class = "sc_trajectory_error"))
  }

  graph <- igraph::graph_from_data_frame(
    d = edge_df,
    directed = FALSE,
    vertices = data.frame(name = as.character(seq_len(n_cells)))
  )
  igraph::E(graph)$weight <- pmax(as.numeric(edge_df$weight), .Machine$double.eps)

  components <- igraph::components(graph)
  automatic_root <- is.null(root_cells)

  if (automatic_root) {
    largest_component <- which.max(components$csize)
    component_cells <- which(components$membership == largest_component)

    # Double-sweep BFS: diameter-endpoint approximation.
    start_cell <- component_cells[[1L]]
    d_start <- igraph::distances(graph, v = start_cell, to = component_cells,
                                  weights = igraph::E(graph)$weight)
    far_cell_1 <- component_cells[[which.max(d_start)]]
    d_far <- igraph::distances(graph, v = far_cell_1, to = component_cells,
                                weights = igraph::E(graph)$weight)
    root_cell <- component_cells[[which.max(d_far)]]
    root_cells <- root_cell
  } else {
    # SCI-25: honor all provided root_cells instead of silently truncating to root_cells[[1L]].
    root_cells <- unique(as.integer(root_cells))
    root_cell <- root_cells[[1L]]
    root_components <- unique(components$membership[root_cells])
    component_cells <- which(components$membership %in% root_components)
  }

  root_components <- unique(components$membership[root_cells])
  same_component <- components$membership %in% root_components

  distances <- igraph::distances(graph, v = root_cells, to = seq_len(n_cells),
                                  weights = igraph::E(graph)$weight)
  pseudotime <- if (is.matrix(distances) && nrow(distances) > 1L) {
    apply(distances, 2L, min)
  } else {
    as.numeric(distances)
  }
  pseudotime[!same_component] <- NA_real_  # undefined outside root component(s)

  finite_pt <- pseudotime[is.finite(pseudotime)]
  if (length(finite_pt) == 0L) {
    stop(errorCondition("No finite pseudotime values were obtained.", class = "sc_trajectory_error"))
  }

  pt_min <- min(finite_pt)
  pt_max <- max(finite_pt)
  if (pt_max > pt_min) {
    pseudotime <- (pseudotime - pt_min) / (pt_max - pt_min)
  } else {
    pseudotime[] <- 0
  }

  names(pseudotime) <- rownames(embeddings) %||% as.character(seq_len(n_cells))

  list(
    pseudotime             = pseudotime,
    graph                  = graph,
    root_cell              = root_cell,
    root_cells             = root_cells,
    component_membership   = components$membership,
    in_root_component      = same_component,
    root_component_size    = sum(same_component),
    n_cells                = n_cells,
    n_edges                = igraph::ecount(graph),
    k                      = k,
    root_method            = if (automatic_root) "diameter" else "manual",
    computation_reduction  = attr(embeddings, "reduction") %||% NA_character_,
    weighted               = TRUE,
    normalization          = "min-max",
    method                 = "Exploratory weighted kNN graph pseudotime"
  )
}

calculate_slingshot_pseudotime <- function(
    embeddings,
    cluster_labels,
    start_cluster = NULL,
    end_clusters = NULL,
    reduction = NA_character_
) {
  if (!requireNamespace("slingshot", quietly = TRUE)) {
    stop(errorCondition("Package 'Slingshot' is required for Slingshot trajectory inference.", class = "sc_trajectory_error"))
  }

  embeddings <- as.matrix(embeddings)

  if (!is.numeric(embeddings) ||
      nrow(embeddings) < 3L ||
      ncol(embeddings) < 2L) {
    stop(errorCondition("embeddings must be a numeric matrix with at least 3 cells and 2 dimensions.", class = "sc_trajectory_error"))
  }

  if (any(!is.finite(embeddings))) {
    stop(errorCondition("embeddings contain NA, NaN, or infinite values.", class = "sc_trajectory_error"))
  }

  cluster_labels <- as.character(cluster_labels)

  if (length(cluster_labels) != nrow(embeddings)) {
    stop(errorCondition("cluster_labels must have one value per cell.", class = "sc_trajectory_error"))
  }

  if (anyNA(cluster_labels) || any(!nzchar(cluster_labels))) {
    stop(errorCondition("cluster_labels contain missing or empty values.", class = "sc_trajectory_error"))
  }

  cluster_labels <- factor(cluster_labels)

  slingshot_args <- list(
    data = embeddings,
    clusterLabels = cluster_labels
  )

  if (!is.null(start_cluster)) {
    slingshot_args$start.clus <- as.character(start_cluster)
  }

  if (!is.null(end_clusters)) {
    slingshot_args$end.clus <- as.character(end_clusters)
  }

  sce <- do.call(
    slingshot::slingshot,
    slingshot_args
  )

  # slingPseudotime() returns a cells x lineages matrix; some versions may
  # return a bare vector when exactly one lineage is present -> coerce safely.
  pt_matrix <- tryCatch(
    slingshot::slingPseudotime(sce),
    error = function(e) stop("Slingshot pseudotime extraction failed: ", e$message, call. = FALSE)
  )
  if (!is.matrix(pt_matrix)) {
    pt_matrix <- matrix(pt_matrix, ncol = 1L)
  } else {
    pt_matrix <- as.matrix(pt_matrix)
  }
  curve_weights <- as.matrix(slingshot::slingCurveWeights(sce))
  lineages <- slingshot::slingLineages(sce)
  curves <- slingshot::slingCurves(sce)

  if (nrow(pt_matrix) != nrow(embeddings)) {
    stop(errorCondition("Slingshot returned an unexpected pseudotime dimension.", class = "sc_trajectory_error"))
  }

  lineage_names <- colnames(pt_matrix)

  if (is.null(lineage_names) || !length(lineage_names)) {
    lineage_names <- paste0("Lineage_", seq_len(ncol(pt_matrix)))
    colnames(pt_matrix) <- lineage_names
  }

  # Use the first Slingshot lineage as the default exported pseudotime.
  # This is a COMPATIBILITY DEFAULT ONLY -- it is not a biologically
  # validated lineage selection. The full multi-lineage matrix is preserved
  # below in `pseudotime_matrix` so every lineage remains available for
  # downstream use and exports.
  pseudotime <- if (ncol(pt_matrix) > 0L) {
    pt_matrix[, 1L]
  } else {
    rep(NA_real_, nrow(embeddings))
  }

  names(pseudotime) <- rownames(embeddings) %||%
    as.character(seq_len(nrow(embeddings)))

  list(
    pseudotime = pseudotime,
    pseudotime_matrix = pt_matrix,
    curve_weights = curve_weights,
    lineages = lineages,
    curves = curves,
    computation_reduction = reduction %||% NA_character_,
    method = "Slingshot lineage pseudotime",
    root_method = if (is.null(start_cluster)) "slingshot_default" else "start_cluster",
    root_cluster = start_cluster %||% NA_character_,
    n_cells = nrow(embeddings)
  )
}

#' Plot cells coloured by exploratory pseudotime
#'
#' @param embeddings Numeric matrix/data.frame of DISPLAY coordinates
#'   (first two columns used). May differ from the computation reduction.
#' @param pseudotime Numeric vector, same length/order as embeddings rows.
#' @param graph Optional igraph object built on the same cell ordering
#'   (for edge overlay only; NULL skips edges).
#' @param root_cell Integer index of the root cell to highlight.
#' @param show_edges Logical. Draw a subsample of graph edges (default FALSE).
#' @param edge_subsample Integer. Max number of edges drawn if show_edges=TRUE.
#'
#' @return A ggplot object.
#' @export
plot_trajectory <- function(
    embeddings,
    pseudotime,
    graph = NULL,
    root_cell = NULL,
    show_edges = FALSE,
    edge_subsample = 5000L,
    palette = "default",
    manual_gradient = NULL,
    tr = NULL
) {
  tr <- tr %||% function(x) x
  embeddings <- as.data.frame(embeddings)
  if (ncol(embeddings) < 2L) {
    stop(errorCondition("At least two display dimensions are required.", class = "sc_trajectory_error"))
  }
  colnames(embeddings)[1:2] <- c("dim1", "dim2")

  plot_data <- data.frame(
    dim1 = embeddings$dim1,
    dim2 = embeddings$dim2,
    pseudotime = as.numeric(pseudotime),
    cell_index = seq_len(nrow(embeddings))
  )

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = dim1, y = dim2, colour = pseudotime)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.75, na.rm = FALSE) +
    expression_continuous_scale(palette, "color", manual_gradient, base_option = "plasma", na.value = "grey80") +
    ggplot2::labs(colour = tr("Pseudotemps\n(sans unite)")) +
    ggplot2::theme_classic() +
    ggplot2::labs(x = colnames(embeddings)[1], y = colnames(embeddings)[2],
                  subtitle = tr("Pseudotemps exploratoire (graphe kNN pondere)"))

  if (isTRUE(show_edges) && !is.null(graph) && igraph::ecount(graph) > 0L) {
    edge_tbl <- igraph::as_data_frame(graph, what = "edges")
    if (nrow(edge_tbl) > edge_subsample) {
      set.seed(1L)
      edge_tbl <- edge_tbl[sample.int(nrow(edge_tbl), edge_subsample), , drop = FALSE]
    }
    edge_tbl$from <- as.integer(edge_tbl$from)
    edge_tbl$to   <- as.integer(edge_tbl$to)

    edge_data <- data.frame(
      x = embeddings$dim1[edge_tbl$from], y = embeddings$dim2[edge_tbl$from],
      xend = embeddings$dim1[edge_tbl$to], yend = embeddings$dim2[edge_tbl$to]
    )

    p <- p + ggplot2::geom_segment(
      data = edge_data,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE, linewidth = 0.15, alpha = 0.15, colour = "grey35"
    )
  }

  if (!is.null(root_cell) && length(root_cell) == 1L &&
      root_cell >= 1L && root_cell <= nrow(plot_data)) {
    p <- p + ggplot2::geom_point(
      data = plot_data[root_cell, , drop = FALSE],
      ggplot2::aes(x = dim1, y = dim2), inherit.aes = FALSE,
      shape = 8, size = 4, stroke = 1.2, colour = "black"
    )
  }

  p
}

plot_slingshot_trajectory <- function(
    embeddings,
    pseudotime,
    curves = NULL,
    palette = "default",
    manual_gradient = NULL,
    tr = NULL
) {
  tr <- tr %||% function(x) x
  embeddings <- as.data.frame(embeddings)

  if (ncol(embeddings) < 2L) {
    stop(errorCondition("At least two display dimensions are required.", class = "sc_trajectory_error"))
  }

  if (length(pseudotime) != nrow(embeddings)) {
    stop(errorCondition("pseudotime must have the same length as embeddings rows.", class = "sc_trajectory_error"))
  }

  colnames(embeddings)[1:2] <- c("dim1", "dim2")

  plot_data <- data.frame(
    dim1 = embeddings$dim1,
    dim2 = embeddings$dim2,
    pseudotime = as.numeric(pseudotime),
    cell_index = seq_len(nrow(embeddings))
  )

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = dim1, y = dim2, colour = pseudotime)
  ) +
    ggplot2::geom_point(
      size = 0.7,
      alpha = 0.75,
      na.rm = FALSE
    ) +
    expression_continuous_scale(palette, "color", manual_gradient, base_option = "plasma", na.value = "grey80") +
    ggplot2::labs(colour = "Pseudotemps Slingshot") +
    ggplot2::theme_classic() +
    ggplot2::labs(
      x = colnames(embeddings)[1],
      y = colnames(embeddings)[2],
      subtitle = "Slingshot — pseudotemps de la première lignée"
    )

  # Guarded curve overlay: draw lineages ONLY if every curve carries a
  # numeric 's' coordinate matrix with at least two columns matching the
  # number of display rows. Any structural surprise -> skip silently
  # rather than fabricate geometry. Curves live in the COMPUTATION space,
  # so an overlay is only meaningful when that equals the DISPLAY space.
  if (!is.null(curves) && is.list(curves) && length(curves) > 0L) {
    ok_overlay <- TRUE
    curve_lines <- list()
    for (i in seq_along(curves)) {
      s_mat <- tryCatch(curves[[i]]$s, error = function(e) NULL)
      if (is.null(s_mat) || !is.numeric(as.matrix(s_mat)) ||
          nrow(as.matrix(s_mat)) < 2L || ncol(as.matrix(s_mat)) < 2L) {
        ok_overlay <- FALSE; break
      }
      s_mat <- as.matrix(s_mat)
      curve_lines[[i]] <- data.frame(
        lineage  = paste0("Lineage_", i),
        dim1 = s_mat[, 1L],
        dim2 = s_mat[, 2L]
      )
    }
    if (ok_overlay && length(curve_lines) > 0L) {
      line_df <- do.call(rbind, curve_lines)
      p <- p + ggplot2::geom_path(
        data = line_df,
        ggplot2::aes(x = dim1, y = dim2, group = lineage),
        inherit.aes = FALSE,
        linewidth = 0.8, colour = "black", alpha = 0.6
      )
    }
  }

  p
}

plot_pseudotime_distribution <- function(seurat_obj, palette = "default", manual_colors = NULL, tr = NULL) {
  tr <- tr %||% function(x) x

  if (!"pseudotime" %in% colnames(seurat_obj@meta.data))

    stop(errorCondition(tr("Pseudotemps non calculé — lancez d'abord 'Calculer Trajectoire'."), class = "sc_trajectory_error"))



  df <- data.frame(

    pseudotime = seurat_obj@meta.data$pseudotime,

    cluster    = as.character(seurat_obj@meta.data$seurat_clusters)

  )

  df <- df[!is.na(df$pseudotime), ]   # cells outside the root component (disconnected graph)

  if (nrow(df) == 0) stop(errorCondition("Distribution non disponible (pseudotemps NA pour toutes les cellules).", class = "sc_trajectory_error"))



  pal_scale <- sc_discrete_scale(palette, manual_colors, "fill")



  p <- ggplot(df, aes(x = pseudotime, fill = cluster)) +

    geom_density(alpha = 0.6)

  p <- if (is.null(pal_scale)) p + scale_fill_viridis_d(option = "turbo") else suppressWarnings(p + pal_scale)

  p +

    labs(title = tr("Distribution du Pseudotemps par Cluster"),

         x = tr("Pseudotemps"), y = tr("Densité"), fill = tr("Cluster")) +

    theme_minimal() +

    theme(plot.title = element_text(face = "bold", size = 13))

}

plot_genes_vs_pseudotime <- function(seurat_obj, genes, smooth_method = "loess",
                                     palette = "default", manual_colors = NULL, tr = NULL) {
  tr <- tr %||% function(x) x

  if (!"pseudotime" %in% colnames(seurat_obj@meta.data))

    stop(errorCondition(tr("Pseudotemps non calculé — lancez d'abord 'Calculer Trajectoire'."), class = "sc_trajectory_error"))



  valid_genes <- intersect(genes, rownames(seurat_obj))

  valid_genes <- head(valid_genes, 8)

  if (length(valid_genes) == 0) stop(errorCondition("Aucun gène valide sélectionné", class = "sc_trajectory_error"))



  expr_df   <- FetchData(seurat_obj, vars = c("pseudotime", valid_genes))

  expr_long <- tidyr::pivot_longer(expr_df, cols = -pseudotime,

                                   names_to = "gene", values_to = "expression")



  pal_scale <- sc_discrete_scale(palette, manual_colors, "color")



  p <- ggplot(expr_long, aes(x = pseudotime, y = expression, color = gene)) +

    geom_point(alpha = 0.3, size = 0.6) +

    geom_smooth(method = smooth_method, se = TRUE, linewidth = 0.9, na.rm = TRUE) +

    facet_wrap(~gene, scales = "free_y", ncol = 2)

  p <- if (is.null(pal_scale)) p + scale_color_viridis_d(option = "turbo") else suppressWarnings(p + pal_scale)

  p + labs(title = tr("Expression génique le long du Pseudotemps"),

         x = tr("Pseudotemps"), y = tr("Expression Normalisée")) +

    theme_minimal() +

    theme(legend.position = "none",

          plot.title = element_text(face = "bold", size = 13),

          strip.text = element_text(face = "bold"))

}

#' Differential expression along pseudotime via Seurat 6.0.1::TrajDETest (v1.5 H-13)
#'
#' @param obj Seurat object containing a numeric pseudotime column and `counts` layer.
#' @param traj_var Name of the numeric metadata column holding pseudotime (default `"pseudotime"`).
#' @param features Optional character vector of genes to test.
#' @param max_genes Maximum number of genes to test when `features` is NULL.
#' @param min_pct Minimum fraction of expressing cells (`min.pct` in `TrajDETest`).
#' @param min_count Minimum count threshold (`min.count` in `TrajDETest`).
#' @param fdr_thresh FDR significance threshold for summary counts.
#' @return A list with `table`, `traj_var`, `n_cells`, `n_tested`, `n_sig`, `fdr_thresh`, `engine`.
sc_run_traj_de_test <- function(obj, traj_var = "pseudotime", features = NULL,
                                max_genes = 300L, min_pct = 0.1, min_count = 10L,
                                fdr_thresh = 0.05) {
  if (is.null(obj) || !inherits(obj, "Seurat")) {
    stop(errorCondition("Objet Seurat invalide pour sc_run_traj_de_test().",
                        class = "sc_trajectory_error"))
  }
  if (!is.character(traj_var) || length(traj_var) != 1L || !nzchar(traj_var) ||
      !traj_var %in% colnames(obj@meta.data)) {
    stop(errorCondition(sprintf("Colonne de pseudotemps introuvable : %s", as.character(traj_var)[1L]),
                        class = "sc_trajectory_error"))
  }
  if (!requireNamespace("glmGamPoi", quietly = TRUE)) {
    stop(errorCondition("Package 'glmGamPoi' requis pour Seurat::TrajDETest().",
                        class = "sc_trajectory_error"))
  }
  if (!"TrajDETest" %in% getNamespaceExports("Seurat")) {
    stop(errorCondition("Seurat::TrajDETest() indisponible dans cette version de Seurat.",
                        class = "sc_trajectory_error"))
  }

  avail_layers <- tryCatch(SeuratObject::Layers(obj), error = function(e) character(0))
  if (!"counts" %in% avail_layers) {
    stop(errorCondition("Couche 'counts' requise dans l'objet Seurat pour TrajDETest().",
                        class = "sc_trajectory_error"))
  }
  if (!"data" %in% avail_layers) {
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  }

  pt <- suppressWarnings(as.numeric(obj@meta.data[[traj_var]]))
  valid_mask <- is.finite(pt)
  valid_cells <- colnames(obj)[valid_mask]
  if (length(valid_cells) < 20L || length(unique(pt[valid_mask])) < 5L) {
    stop(errorCondition("Au moins 20 cellules avec >= 5 valeurs finies de pseudotemps sont requises.",
                        class = "sc_trajectory_error"))
  }

  max_g <- suppressWarnings(as.integer(max_genes %||% 300L))
  if (length(max_g) != 1L || is.na(max_g)) max_g <- 300L
  max_g <- max(10L, min(2000L, max_g))

  feat_sel <- intersect(features %||% character(0), rownames(obj))
  if (!length(feat_sel)) {
    vf <- tryCatch(SeuratObject::VariableFeatures(obj), error = function(e) character(0))
    feat_sel <- utils::head(intersect(vf, rownames(obj)), max_g)
  }
  if (!length(feat_sel)) {
    cnt_mat <- SeuratObject::LayerData(obj, layer = "counts")[, valid_cells, drop = FALSE]
    det_rate <- Matrix::rowSums(cnt_mat > 0)
    ord <- order(det_rate, decreasing = TRUE)
    feat_sel <- utils::head(rownames(cnt_mat)[ord], max_g)
  }
  feat_sel <- utils::head(unique(feat_sel), max_g)
  if (!length(feat_sel)) {
    stop(errorCondition("Aucun gène valide à tester pour TrajDETest().",
                        class = "sc_trajectory_error"))
  }

  cnt_layer <- SeuratObject::LayerData(obj, layer = "counts")
  obj_traj <- obj
  if (inherits(cnt_layer, "IterableMatrix")) {
    sub_cnt <- methods::as(cnt_layer[feat_sel, valid_cells, drop = FALSE], "dgCMatrix")
    meta_sub <- obj@meta.data[valid_cells, , drop = FALSE]
    obj_traj <- SeuratObject::CreateSeuratObject(counts = sub_cnt, meta.data = meta_sub)
  }

  res_df <- Seurat::TrajDETest(
    object = obj_traj,
    layer = "counts",
    traj.var = traj_var,
    samples = valid_cells,
    features = feat_sel,
    min.pct = min_pct,
    min.count = min_count,
    verbose = FALSE
  )

  expected_cols <- c("gene_ID", "beta_Traj", "p_Traj", "adj_pval", "avg_log2FC", "pct.1", "pct.2")
  if (is.null(res_df) || !is.data.frame(res_df) || nrow(res_df) == 0L) {
    res_df <- stats::setNames(
      data.frame(character(0), numeric(0), numeric(0), numeric(0), numeric(0), numeric(0), numeric(0),
                 stringsAsFactors = FALSE),
      expected_cols
    )
  } else {
    res_df <- as.data.frame(res_df, stringsAsFactors = FALSE)
    if (!"gene_ID" %in% colnames(res_df)) {
      res_df$gene_ID <- rownames(res_df)
    }
    res_df <- res_df[, intersect(expected_cols, colnames(res_df)), drop = FALSE]
    if ("p_Traj" %in% colnames(res_df)) {
      res_df <- res_df[order(res_df$p_Traj, na.last = TRUE), , drop = FALSE]
    }
    rownames(res_df) <- NULL
  }

  n_sig <- if ("adj_pval" %in% colnames(res_df)) {
    sum(!is.na(res_df$adj_pval) & res_df$adj_pval < fdr_thresh)
  } else 0L

  list(
    table = res_df,
    traj_var = traj_var,
    n_cells = length(valid_cells),
    n_tested = nrow(res_df),
    n_sig = n_sig,
    fdr_thresh = fdr_thresh,
    engine = "Seurat::TrajDETest (glmGamPoi)"
  )
}

#' Volcano plot for Seurat::TrajDETest() trajectory DE results (v1.5 H-13)
#'
#' @param res Output list from `sc_run_traj_de_test()`.
#' @param top_n Maximum number of top significant genes to label.
#' @return A `ggplot2` object.
sc_plot_traj_de_volcano <- function(res, top_n = 12L) {
  if (!is.list(res) || !is.data.frame(res$table) || nrow(res$table) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = "Aucun résultat TrajDETest disponible", color = "grey45") +
        ts_theme("void")
    )
  }
  df <- res$table
  fdr_cut <- res$fdr_thresh %||% 0.05
  df$neg_log10_p <- -log10(pmax(df$p_Traj, 1e-300))
  df$status <- ifelse(
    !is.na(df$adj_pval) & df$adj_pval < fdr_cut & df$beta_Traj > 0, "Up (FDR)",
    ifelse(!is.na(df$adj_pval) & df$adj_pval < fdr_cut & df$beta_Traj < 0, "Down (FDR)", "NS")
  )
  pal <- c("Up (FDR)" = "#D55E00", "Down (FDR)" = "#0072B2", "NS" = "#94A3B8")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$beta_Traj, y = .data$neg_log10_p, color = .data$status)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.45) +
    ggplot2::geom_point(alpha = 0.78, size = 2.0) +
    ggplot2::scale_color_manual(values = pal, drop = FALSE) +
    ggplot2::labs(
      title = sprintf("Trajectory DE (%s) — %d / %d sig (FDR < %.2g)",
                      res$traj_var %||% "pseudotime", res$n_sig %||% 0L, res$n_tested %||% nrow(df), fdr_cut),
      subtitle = sprintf("%s · %d cells", res$engine %||% "Seurat::TrajDETest", res$n_cells %||% 0L),
      x = "Trajectory coefficient (beta_Traj)",
      y = "-log10(p_Traj)",
      color = "Status"
    ) +
    ts_theme(TS_THEME_DEFAULT, base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  sig_df <- df[df$status != "NS", , drop = FALSE]
  if (nrow(sig_df) > 0L) {
    lbl_df <- utils::head(sig_df[order(sig_df$p_Traj), , drop = FALSE], as.integer(top_n))
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = lbl_df,
        ggplot2::aes(label = .data$gene_ID),
        size = 3.0, max.overlaps = 15, show.legend = FALSE
      )
    } else {
      p <- p + ggplot2::geom_text(
        data = lbl_df,
        ggplot2::aes(label = .data$gene_ID),
        size = 3.0, vjust = -0.5, show.legend = FALSE
      )
    }
  }
  p
}


# ── H-21: Multi-subject GLMM-Spline Trajectory DE (scLANE hook + lme4) ────────

#' Multi-subject trajectory differential expression via GLMM splines (H-21)
#'
#' Tests gene expression dynamics along a pseudotime variable while accounting
#' for repeated measurements across subjects/donors (random intercept per
#' subject) to avoid pseudoreplication. Uses `scLANE::testDynamic()` when
#' installed and `use_sclane = TRUE`; otherwise uses a pure-R natural cubic
#' spline linear mixed-effects model (`lme4::lmer` + `splines::ns`) with a
#' likelihood ratio test (LRT) against a subject-only null model.
#'
#' @param obj A `Seurat` object containing `traj_var` and a subject column in
#'   `obj@meta.data`.
#' @param traj_var Character scalar. Numeric pseudotime column in `meta.data`.
#' @param subject_var Optional character scalar. Subject/donor/sample column in
#'   `meta.data`. If `NULL` or `""`, auto-detects the first matching column in
#'   `c("donor", "subject", "patient", "sample", "orig.ident", "batch")`.
#' @param features Optional character vector of gene names to test.
#' @param max_genes Integer. Maximum number of genes to test (clamped 10..1000).
#' @param n_knots Integer. Degrees of freedom for natural cubic splines (2..5).
#' @param min_pct Numeric in `[0, 1]`. Minimum detection rate across valid cells.
#' @param min_cells_per_subject Integer. Minimum valid cells per subject.
#' @param fdr_thresh Numeric. BH-adjusted p-value threshold for dynamic calls.
#' @param use_sclane Logical. Try `scLANE::testDynamic()` first if installed.
#' @return A list with `table`, `curves`, `traj_var`, `subject_var`, `n_cells`,
#'   `n_subjects`, `subjects`, `n_tested`, `n_sig`, `n_knots`, `fdr_thresh`,
#'   and `engine`.
#' @export
sc_run_traj_glmm_test <- function(obj,
                                  traj_var = "pseudotime",
                                  subject_var = NULL,
                                  features = NULL,
                                  max_genes = 200L,
                                  n_knots = 3L,
                                  min_pct = 0.1,
                                  min_cells_per_subject = 5L,
                                  fdr_thresh = 0.05,
                                  use_sclane = TRUE) {
  if (is.null(obj) || !inherits(obj, "Seurat")) {
    stop(errorCondition("Objet Seurat invalide pour sc_run_traj_glmm_test().",
                        class = "sc_trajectory_error"))
  }
  meta <- obj@meta.data
  if (!is.character(traj_var) || length(traj_var) != 1L || !nzchar(traj_var) ||
      !traj_var %in% colnames(meta)) {
    stop(errorCondition(sprintf("Colonne de pseudotemps introuvable : %s", as.character(traj_var)[1L]),
                        class = "sc_trajectory_error"))
  }

  pt_all <- suppressWarnings(as.numeric(meta[[traj_var]]))
  if (sum(is.finite(pt_all)) < 20L || length(unique(pt_all[is.finite(pt_all)])) < 5L) {
    stop(errorCondition("Au moins 20 cellules avec >= 5 valeurs finies de pseudotemps sont requises.",
                        class = "sc_trajectory_error"))
  }

  min_cps <- max(2L, suppressWarnings(as.integer(min_cells_per_subject %||% 5L)))
  if (is.na(min_cps)) min_cps <- 5L

  # Resolve subject_var (auto-detect if NULL or empty)
  auto_candidates <- c("donor", "subject", "patient", "sample", "orig.ident", "batch")
  if (is.null(subject_var) || !is.character(subject_var) || !nzchar(subject_var[1L])) {
    found_subj <- NULL
    for (cand in auto_candidates) {
      if (cand %in% colnames(meta)) {
        sv <- as.character(meta[[cand]])
        ok <- is.finite(pt_all) & !is.na(sv) & nzchar(sv)
        tab <- table(sv[ok])
        if (sum(tab >= min_cps) >= 2L) {
          found_subj <- cand
          break
        }
      }
    }
    if (is.null(found_subj)) {
      stop(errorCondition(
        "Aucune colonne sujet/donneur valide détectée (>= 2 sujets avec >= min_cells_per_subject cellules).",
        class = "sc_trajectory_error"
      ))
    }
    subject_var <- found_subj
  } else {
    subject_var <- subject_var[1L]
    if (!subject_var %in% colnames(meta)) {
      stop(errorCondition(sprintf("Colonne sujet introuvable : %s", subject_var),
                          class = "sc_trajectory_error"))
    }
  }

  subj_all <- as.character(meta[[subject_var]])
  ok_base <- is.finite(pt_all) & !is.na(subj_all) & nzchar(subj_all)
  subj_counts <- table(subj_all[ok_base])
  keep_subjects <- names(subj_counts)[subj_counts >= min_cps]
  if (length(keep_subjects) < 2L) {
    stop(errorCondition(
      sprintf("La colonne sujet '%s' doit contenir >= 2 sujets avec au moins %d cellules valides.",
              subject_var, min_cps),
      class = "sc_trajectory_error"
    ))
  }

  valid_mask <- ok_base & (subj_all %in% keep_subjects)
  valid_cells <- colnames(obj)[valid_mask]
  if (length(valid_cells) < 20L) {
    stop(errorCondition("Au moins 20 cellules valides sont requises pour le modèle GLMM.",
                        class = "sc_trajectory_error"))
  }

  pt <- pt_all[valid_mask]
  pt_rng <- range(pt, na.rm = TRUE)
  if (!is.finite(pt_rng[1L]) || !is.finite(pt_rng[2L]) || pt_rng[2L] <= pt_rng[1L]) {
    stop(errorCondition("La variable de pseudotemps est constante sur les cellules valides.",
                        class = "sc_trajectory_error"))
  }
  pt_scaled <- (pt - pt_rng[1L]) / (pt_rng[2L] - pt_rng[1L])
  subj <- factor(subj_all[valid_mask])

  avail_layers <- tryCatch(SeuratObject::Layers(obj), error = function(e) character(0))
  if (!"data" %in% avail_layers) {
    if ("counts" %in% avail_layers) {
      obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    } else {
      stop(errorCondition("Couche 'data' ou 'counts' requise dans l'objet Seurat pour le GLMM.",
                          class = "sc_trajectory_error"))
    }
  }

  max_g <- suppressWarnings(as.integer(max_genes %||% 200L))
  if (length(max_g) != 1L || is.na(max_g)) max_g <- 200L
  max_g <- max(10L, min(1000L, max_g))

  df_spline <- suppressWarnings(as.integer(n_knots %||% 3L))
  if (length(df_spline) != 1L || is.na(df_spline)) df_spline <- 3L
  df_spline <- max(2L, min(5L, df_spline))

  data_mat <- SeuratObject::LayerData(obj, layer = "data")[, valid_cells, drop = FALSE]
  det_rate <- Matrix::rowMeans(data_mat > 0)

  feat_sel <- intersect(features %||% character(0), rownames(data_mat))
  if (!length(feat_sel)) {
    vf <- tryCatch(SeuratObject::VariableFeatures(obj), error = function(e) character(0))
    feat_sel <- intersect(vf, rownames(data_mat))
  }
  if (!length(feat_sel)) {
    ord <- order(det_rate, decreasing = TRUE)
    feat_sel <- rownames(data_mat)[ord]
  }
  feat_sel <- unique(feat_sel[det_rate[feat_sel] >= min_pct])
  feat_sel <- utils::head(feat_sel, max_g)
  if (!length(feat_sel)) {
    stop(errorCondition("Aucun gène valide après filtrage min_pct pour sc_run_traj_glmm_test().",
                        class = "sc_trajectory_error"))
  }

  # Optional scLANE hook when package is installed
  if (isTRUE(use_sclane) && requireNamespace("scLANE", quietly = TRUE)) {
    sclane_res <- tryCatch({
      cnt_mat <- if ("counts" %in% avail_layers) {
        SeuratObject::LayerData(obj, layer = "counts")[feat_sel, valid_cells, drop = FALSE]
      } else {
        data_mat[feat_sel, , drop = FALSE]
      }
      td <- scLANE::testDynamic(
        expr.mat = cnt_mat,
        pt = data.frame(PT = pt_scaled, row.names = valid_cells),
        genes = feat_sel,
        is.glmm = TRUE,
        id.vec = as.character(subj),
        verbose = FALSE
      )
      smry <- scLANE::getResultsDE(td)
      if (!is.data.frame(smry) || nrow(smry) == 0L) NULL else smry
    }, error = function(e) NULL)

    if (!is.null(sclane_res) && is.data.frame(sclane_res) && nrow(sclane_res) > 0L) {
      g_col <- intersect(c("Gene", "gene", "gene_ID"), colnames(sclane_res))[1L]
      stat_col <- intersect(c("Test_Stat", "test_stat", "stat_lrt"), colnames(sclane_res))[1L]
      p_col <- intersect(c("P_Val", "p_val", "pvalue"), colnames(sclane_res))[1L]
      padj_col <- intersect(c("P_Val_Adj", "adj_pval", "padj"), colnames(sclane_res))[1L]
      if (!is.na(g_col) && !is.na(p_col)) {
        tbl <- data.frame(
          gene_ID = as.character(sclane_res[[g_col]]),
          stat_lrt = if (!is.na(stat_col)) as.numeric(sclane_res[[stat_col]]) else NA_real_,
          p_val = as.numeric(sclane_res[[p_col]]),
          adj_pval = if (!is.na(padj_col)) as.numeric(sclane_res[[padj_col]]) else stats::p.adjust(as.numeric(sclane_res[[p_col]]), method = "BH"),
          slope_mean = NA_real_,
          slope_max = NA_real_,
          slope_min = NA_real_,
          effect_range = NA_real_,
          peak_pt = NA_real_,
          model_type = "scLANE_glmm",
          stringsAsFactors = FALSE
        )
        tbl$dynamic_class <- ifelse(is.na(tbl$adj_pval) | tbl$adj_pval >= fdr_thresh, "NS", "Dynamic")
        tbl <- tbl[order(tbl$p_val, na.last = TRUE), , drop = FALSE]
        rownames(tbl) <- NULL
        return(list(
          table = tbl,
          curves = data.frame(gene_ID = character(0), pseudotime = numeric(0),
                              fitted = numeric(0), dynamic_class = character(0),
                              stringsAsFactors = FALSE),
          traj_var = traj_var,
          subject_var = subject_var,
          n_cells = length(valid_cells),
          n_subjects = length(keep_subjects),
          subjects = sort(keep_subjects),
          n_tested = nrow(tbl),
          n_sig = sum(!is.na(tbl$adj_pval) & tbl$adj_pval < fdr_thresh),
          n_knots = df_spline,
          fdr_thresh = fdr_thresh,
          engine = "scLANE (GLMM)"
        ))
      }
    }
  }

  # Native pure-R GLMM-Spline engine (lme4::lmer + splines::ns)
  has_lme4 <- requireNamespace("lme4", quietly = TRUE)
  B <- splines::ns(pt_scaled, df = df_spline)
  grid_pt <- seq(0, 1, length.out = 50L)
  B_grid <- stats::predict(B, newx = grid_pt)
  X_grid <- cbind(1, B_grid)

  expr_sub <- as.matrix(data_mat[feat_sel, , drop = FALSE])
  n_feat <- nrow(expr_sub)
  res_rows <- vector("list", n_feat)
  pred_list <- vector("list", n_feat)
  names(pred_list) <- rownames(expr_sub)

  for (i in seq_len(n_feat)) {
    g <- rownames(expr_sub)[i]
    y <- as.numeric(expr_sub[i, ])
    if (all(!is.finite(y)) || isTRUE(stats::sd(y, na.rm = TRUE) == 0)) next

    stat_val <- NA_real_
    p_val <- NA_real_
    pred <- NULL
    m_type <- "lmm_random_subject"

    if (has_lme4) {
      fit_ok <- tryCatch({
        df_fit <- data.frame(y = y, subj = subj)
        m_full <- suppressMessages(suppressWarnings(
          lme4::lmer(y ~ B + (1 | subj), data = df_fit, REML = FALSE)
        ))
        m_null <- suppressMessages(suppressWarnings(
          lme4::lmer(y ~ 1 + (1 | subj), data = df_fit, REML = FALSE)
        ))
        ll_full <- as.numeric(stats::logLik(m_full))
        ll_null <- as.numeric(stats::logLik(m_null))
        stat_val <- max(0, 2 * (ll_full - ll_null))
        p_val <- stats::pchisq(stat_val, df = ncol(B), lower.tail = FALSE)
        beta_fix <- lme4::fixef(m_full)
        pred <- as.numeric(X_grid %*% beta_fix)
        TRUE
      }, error = function(e) FALSE)
      if (!isTRUE(fit_ok)) {
        m_type <- "lm_fixed_subject"
      }
    } else {
      m_type <- "lm_fixed_subject"
    }

    if (identical(m_type, "lm_fixed_subject")) {
      lm_ok <- tryCatch({
        df_fit <- data.frame(y = y, subj = subj)
        m_null <- stats::lm(y ~ subj, data = df_fit)
        m_full <- stats::lm(y ~ B + subj, data = df_fit)
        an <- stats::anova(m_null, m_full)
        stat_val <- as.numeric(an$F[2L])
        p_val <- as.numeric(an$`Pr(>F)`[2L])
        cf <- stats::coef(m_full)
        cf[is.na(cf)] <- 0
        # Average intercept across subject contrasts for population curve
        b_idx <- grep("^B", names(cf))
        s_idx <- grep("^subj", names(cf))
        intercept_pop <- cf[1L] + if (length(s_idx)) mean(c(0, cf[s_idx])) else 0
        pred <- as.numeric(intercept_pop + B_grid %*% cf[b_idx])
        TRUE
      }, error = function(e) FALSE)
      if (!isTRUE(lm_ok)) next
    }

    slopes <- diff(pred) / diff(grid_pt)
    pred_list[[g]] <- pred
    res_rows[[i]] <- data.frame(
      gene_ID = g,
      stat_lrt = stat_val,
      p_val = p_val,
      slope_mean = mean(slopes, na.rm = TRUE),
      slope_max = max(slopes, na.rm = TRUE),
      slope_min = min(slopes, na.rm = TRUE),
      effect_range = max(pred, na.rm = TRUE) - min(pred, na.rm = TRUE),
      peak_pt = grid_pt[which.max(pred)],
      model_type = m_type,
      stringsAsFactors = FALSE
    )
  }

  res_rows <- Filter(Negate(is.null), res_rows)
  if (!length(res_rows)) {
    tbl <- data.frame(
      gene_ID = character(0), stat_lrt = numeric(0), p_val = numeric(0),
      adj_pval = numeric(0), slope_mean = numeric(0), slope_max = numeric(0),
      slope_min = numeric(0), effect_range = numeric(0), peak_pt = numeric(0),
      dynamic_class = character(0), model_type = character(0),
      stringsAsFactors = FALSE
    )
    curves_df <- data.frame(
      gene_ID = character(0), pseudotime = numeric(0),
      fitted = numeric(0), dynamic_class = character(0),
      stringsAsFactors = FALSE
    )
  } else {
    tbl <- do.call(rbind, res_rows)
    tbl$adj_pval <- stats::p.adjust(tbl$p_val, method = "BH")
    is_sig <- !is.na(tbl$adj_pval) & tbl$adj_pval < fdr_thresh
    tbl$dynamic_class <- ifelse(
      !is_sig, "NS",
      ifelse(tbl$slope_mean > 0 & tbl$peak_pt >= 0.7, "Up",
             ifelse(tbl$slope_mean < 0 & tbl$peak_pt <= 0.3, "Down", "Transient"))
    )
    tbl <- tbl[order(tbl$p_val, na.last = TRUE), , drop = FALSE]
    tbl <- tbl[, c("gene_ID", "stat_lrt", "p_val", "adj_pval", "slope_mean",
                   "slope_max", "slope_min", "effect_range", "peak_pt",
                   "dynamic_class", "model_type"), drop = FALSE]
    rownames(tbl) <- NULL

    top_genes <- utils::head(tbl$gene_ID, 20L)
    curves_list <- lapply(top_genes, function(g) {
      pr <- pred_list[[g]]
      if (is.null(pr)) return(NULL)
      dc <- tbl$dynamic_class[match(g, tbl$gene_ID)]
      data.frame(
        gene_ID = g,
        pseudotime = grid_pt,
        fitted = pr,
        dynamic_class = dc,
        stringsAsFactors = FALSE
      )
    })
    curves_list <- Filter(Negate(is.null), curves_list)
    curves_df <- if (length(curves_list)) do.call(rbind, curves_list) else {
      data.frame(gene_ID = character(0), pseudotime = numeric(0),
                 fitted = numeric(0), dynamic_class = character(0),
                 stringsAsFactors = FALSE)
    }
  }

  n_sig <- if (nrow(tbl)) sum(!is.na(tbl$adj_pval) & tbl$adj_pval < fdr_thresh) else 0L
  list(
    table = tbl,
    curves = curves_df,
    traj_var = traj_var,
    subject_var = subject_var,
    n_cells = length(valid_cells),
    n_subjects = length(keep_subjects),
    subjects = sort(keep_subjects),
    n_tested = nrow(tbl),
    n_sig = n_sig,
    n_knots = df_spline,
    fdr_thresh = fdr_thresh,
    engine = if (has_lme4) "Biomentat GLMM-Spline (lme4)" else "Biomentat Spline-LM (fixed subject)"
  )
}

#' Summary scatter plot for multi-subject GLMM trajectory DE (H-21)
#'
#' @param res Output list from `sc_run_traj_glmm_test()`.
#' @param top_n Maximum number of top significant genes to label.
#' @return A `ggplot2` object.
#' @export
sc_plot_traj_glmm_summary <- function(res, top_n = 12L) {
  if (!is.list(res) || !is.data.frame(res$table) || nrow(res$table) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = "Aucun résultat GLMM trajectoire disponible", color = "grey45") +
        ts_theme("void")
    )
  }
  df <- res$table
  df$neg_log10_p <- -log10(pmax(df$p_val, 1e-300))
  pal <- c("Up" = "#D55E00", "Down" = "#0072B2", "Transient" = "#CC79A7",
           "Dynamic" = "#009E73", "NS" = "#94A3B8")
  df$dynamic_class <- factor(df$dynamic_class, levels = names(pal))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$effect_range, y = .data$neg_log10_p,
                                        color = .data$dynamic_class)) +
    ggplot2::geom_point(alpha = 0.8, size = 2.1) +
    ggplot2::scale_color_manual(values = pal, drop = TRUE) +
    ggplot2::labs(
      title = sprintf("GLMM Trajectory DE (%s | %s)",
                      res$traj_var %||% "pseudotime", res$subject_var %||% "subject"),
      subtitle = sprintf("%s · %d/%d sig (FDR < %.2g) · %d subjects",
                         res$engine %||% "GLMM-Spline", res$n_sig %||% 0L,
                         res$n_tested %||% nrow(df), res$fdr_thresh %||% 0.05,
                         res$n_subjects %||% 0L),
      x = "Spline effect range (fitted max - min)",
      y = "-log10(p_val)",
      color = "Dynamics"
    ) +
    ts_theme(TS_THEME_DEFAULT, base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  sig_df <- df[df$dynamic_class != "NS", , drop = FALSE]
  if (nrow(sig_df) > 0L) {
    lbl_df <- utils::head(sig_df[order(sig_df$p_val), , drop = FALSE], as.integer(top_n))
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = lbl_df, ggplot2::aes(label = .data$gene_ID),
        size = 3.0, max.overlaps = 15, show.legend = FALSE
      )
    } else {
      p <- p + ggplot2::geom_text(
        data = lbl_df, ggplot2::aes(label = .data$gene_ID),
        size = 3.0, vjust = -0.5, show.legend = FALSE
      )
    }
  }
  p
}

#' Faceted fitted-curve dynamics plot for top GLMM trajectory genes (H-21)
#'
#' @param res Output list from `sc_run_traj_glmm_test()`.
#' @param genes Optional character vector of genes to display.
#' @param top_n Number of top genes to plot if `genes` is `NULL`.
#' @return A `ggplot2` object.
#' @export
sc_plot_traj_glmm_dynamics <- function(res, genes = NULL, top_n = 6L) {
  if (!is.list(res) || !is.data.frame(res$curves) || nrow(res$curves) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = "Aucune courbe GLMM disponible", color = "grey45") +
        ts_theme("void")
    )
  }
  cdf <- res$curves
  if (!is.null(genes) && length(genes)) {
    keep_g <- intersect(unique(as.character(genes)), unique(cdf$gene_ID))
  } else {
    top_order <- if (is.data.frame(res$table) && nrow(res$table)) {
      intersect(res$table$gene_ID, unique(cdf$gene_ID))
    } else unique(cdf$gene_ID)
    keep_g <- utils::head(top_order, max(1L, as.integer(top_n %||% 6L)))
  }
  cdf <- cdf[cdf$gene_ID %in% keep_g, , drop = FALSE]
  if (nrow(cdf) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = "Aucun gène sélectionné dans les courbes GLMM", color = "grey45") +
        ts_theme("void")
    )
  }
  cdf$gene_ID <- factor(cdf$gene_ID, levels = keep_g)
  pal <- c("Up" = "#D55E00", "Down" = "#0072B2", "Transient" = "#CC79A7",
           "Dynamic" = "#009E73", "NS" = "#94A3B8")

  ggplot2::ggplot(cdf, ggplot2::aes(x = .data$pseudotime, y = .data$fitted,
                                    color = .data$dynamic_class)) +
    ggplot2::geom_line(linewidth = 1.0) +
    ggplot2::scale_color_manual(values = pal, drop = TRUE) +
    ggplot2::facet_wrap(~ gene_ID, scales = "free_y") +
    ggplot2::labs(
      title = "Fitted GLMM-Spline Dynamics",
      subtitle = sprintf("Population curves adjusted for random subject effect (%s)",
                         res$subject_var %||% "subject"),
      x = "Scaled pseudotime [0, 1]",
      y = "Fitted expression",
      color = "Dynamics"
    ) +
    ts_theme(TS_THEME_DEFAULT, base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}
