# =============================================================================
# tools/pkg_skeleton/R/spatial_niche.R — Spatial niche detection ("BuildNicheAssay-lite")
# =============================================================================
# NEW (Phase 5 — "niche" analysis, seurat5_spatial_vignette_2.Rmd parity —
# section "Niche analysis", BuildNicheAssay()). Not previously covered
# anywhere in this app: every existing tab groups spots/cells by their OWN
# expression (BANKSY-lite clustering) or their OWN predicted identity
# (deconvolution/label transfer) -- niches instead group them by the
# COMPOSITION of their spatial NEIGHBORHOOD, revealing regions defined by
# which populations co-occur nearby (e.g. a tumor/stroma interface, a
# germinal-center border) rather than by any single spot's own identity.
#
# Reimplements BuildNicheAssay()'s core idea directly, same spirit as
# mod_spatial_cluster.R's BANKSY-lite reimplementation: rather than
# constructing a full Seurat/FOV object just to call BuildNicheAssay()
# (which expects an actual FOV/segmentation-aware object), this computes the
# same statistic straight from (coords, group_labels) already available in
# this app's lightweight spatial_obj contract (BPCells + coords, never a
# live Seurat/FOV object -- see tools/pkg_skeleton/R/spatial_io.R header):
#   1. k-NN in PHYSICAL (x,y) space (RANN::nn2 -- identical approach to
#      BANKSY-lite's own physical neighbor graph).
#   2. For each spot/cell, the COMPOSITION of its k neighbors' group labels
#      (cluster id, or dominant cell type) -- one-hot encode + the SAME
#      sparse "indicator matrix" multiply trick already used in this project
#      (mod_spatial_cluster.R's own neighbor-averaging step,
#      helpers_sc.R::remap_seurat_ids_to_symbol()'s duplicate collapse)
#      instead of a per-row loop.
#   3. k-means on the composition vectors -> niche assignment. This is
#      exactly BuildNicheAssay()'s own approach ("we then use k-means
#      clustering to group cells that have similar neighborhoods together,
#      into spatial niches" -- seurat5_spatial_vignette_2.Rmd).
#
# No expression matrix is needed at all here (only coords + a small
# categorical vector), so this is cheap even at FULL resolution (not just
# the <=50k-cell RAM sketch) and needs no BPCells/Seurat object shipped into
# the mirai daemon -- `coords` and `group_labels` are both small and travel
# in directly, same pattern as moran_task's `coords` argument.
#
# `group_labels` is deliberately generic: the caller (mod_spatial_niche.R)
# can pass EITHER shared_rv$cluster_labels (BANKSY-lite clusters) OR the
# result of dominant_group_labels(shared_rv$deconv_props) below (argmax
# cell type per spot from RCTD/Label Transfer/STdeconvolve) -- niches over
# "who is spatially next to whom" make sense for either kind of identity.
# =============================================================================

#' Compute spatial niches from a categorical group label (BuildNicheAssay-lite)
#'
#' @param coords data.frame(id, x, y, ...) — full-resolution spatial
#'   coordinates (global_data$spatial_obj$coords).
#' @param group_labels Named character/factor vector (names = ids matching
#'   `coords$id`), e.g. a cluster assignment or a dominant-cell-type call.
#'   Must have >= 2 distinct non-NA levels.
#' @param k_neighbors Integer, spatial k-NN size (Seurat's BuildNicheAssay()
#'   default: neighbors.k = 30).
#' @param n_niches Integer, number of niches / k-means k (Seurat's default:
#'   niches.k = 5).
#' @param log_file Optional path for write_mirai_log() progress lines (NULL
#'   = silent, e.g. for unit testing outside a daemon).
#' @return list(
#'   assignments       = data.frame(id, niche) — niche is "N1".."N<n_niches>".
#'   niche_composition = data.frame(niche, <one column per group level>) —
#'                        mean neighborhood composition per niche, with the
#'                        EXACT group-level names preserved as column names
#'                        (check.names = FALSE) so labels like "L2/3 IT" are
#'                        not mangled -- ready for direct display/labeling.
#' )
#' @param seed Optional integer seed for reproducible k-means clustering
#'   (default `42L`; `NULL` uses current RNG state).
compute_spatial_niches <- function(coords, group_labels, k_neighbors = 30,
                                    n_niches = 5, log_file = NULL, seed = 42L) {
  .log <- function(msg, step, total) {
    if (!is.null(log_file)) write_mirai_log(log_file, msg, step, total)
  }
  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop(errorCondition("Package 'RANN' requis (install.packages('RANN')).", class = "spatial_niche_error"))
  }

  .log("Alignement coordonnees / labels...", 1, 4)
  group_labels <- group_labels[!is.na(group_labels) & nzchar(as.character(group_labels))]
  common_ids <- intersect(coords$id, names(group_labels))
  if (length(common_ids) < 10) {
    stop(errorCondition(paste0("Moins de 10 elements communs entre les coordonnees et le regroupement choisi ", "(cluster ou deconvolution) — recalculez ce regroupement si necessaire."), class = "spatial_niche_error"))
  }

  cd <- coords[match(common_ids, coords$id), c("id", "x", "y")]
  cd <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  grp <- as.character(group_labels[cd$id])
  lv  <- sort(unique(grp))
  if (length(lv) < 2) {
    stop(errorCondition(paste0("Le regroupement choisi n'a qu'une seule categorie — impossible de calculer ", "une composition de voisinage informative."), class = "spatial_niche_error"))
  }

  n <- nrow(cd)
  k_eff <- max(2, min(k_neighbors, n - 1))
  .log(sprintf("Voisinage spatial (k=%d, RANN)...", k_eff), 2, 4)
  coords_mat <- as.matrix(cd[, c("x", "y")])
  nn <- RANN::nn2(coords_mat, k = min(k_eff + 1, n))
  neighbor_idx <- nn$nn.idx[, -1, drop = FALSE]  # drop self (1st column, distance 0)

  .log("Composition des voisinages (one-hot x moyenne)...", 3, 4)
  # One-hot encoded BY HAND (not stats::model.matrix()) to preserve exact
  # group-level names as column names -- model.matrix() would mangle names
  # containing spaces/slashes (e.g. a cell-type label like "L2/3 IT").
  onehot <- vapply(lv, function(l) as.numeric(grp == l), numeric(n))
  colnames(onehot) <- lv

  kk <- ncol(neighbor_idx)
  W <- Matrix::sparseMatrix(
    i = rep(seq_len(n), each = kk), j = as.vector(t(neighbor_idx)),
    x = 1 / kk, dims = c(n, n)
  )
  composition <- as.matrix(W %*% onehot)  # n x length(lv), rows sum to ~1
  dimnames(composition) <- list(cd$id, lv)

  .log(sprintf("Clustering des niches (k-means, k=%d)...", n_niches), 4, 4)
  n_niches_eff <- max(2, min(n_niches, n - 1))
  km <- tryCatch({
    if (!is.null(seed) && is.finite(as.numeric(seed))) {
      withr::with_seed(as.integer(seed), stats::kmeans(composition, centers = n_niches_eff, nstart = 10, iter.max = 100))
    } else {
      stats::kmeans(composition, centers = n_niches_eff, nstart = 10, iter.max = 100)
    }
  },
    error = function(e) {
      stop(errorCondition(paste0("k-means a echoue sur la composition de voisinage (", conditionMessage(e), ") — reduisez le nombre de niches ou augmentez neighbors.k."), class = "spatial_niche_error"))
    }
  )
  niche_vec <- paste0("N", km$cluster)

  # rowsum() preserves matrix column names exactly (no data.frame round-trip
  # mangling) -- same pattern already used in
  # helpers_io.R::remap_gene_ids_to_symbol()'s duplicate-ID collapse.
  niche_sums   <- rowsum(composition, group = niche_vec, reorder = TRUE)
  niche_counts <- as.numeric(table(niche_vec)[rownames(niche_sums)])
  niche_means  <- niche_sums / niche_counts

  list(
    assignments = data.frame(id = cd$id, niche = niche_vec,
                              row.names = NULL, stringsAsFactors = FALSE),
    niche_composition = data.frame(niche = rownames(niche_means), niche_means,
                                    check.names = FALSE, row.names = NULL)
  )
}

#' Derive a dominant-group label per spot/cell from a deconvolution result
#'
#' Simple argmax over the proportion/score columns of a
#' shared_rv$deconv_props-shaped data.frame (id + one column per cell type —
#' see mod_spatial_deconv.R, same contract for RCTD/Label Transfer/
#' STdeconvolve). Used as an alternative `group_labels` input for
#' compute_spatial_niches() when niches based on ASSIGNED CELL TYPE (rather
#' than an unsupervised spatial cluster) are of more direct biological
#' interest, or when no clustering has been run yet.
#'
#' @param deconv_props data.frame(id, <cell type columns>...).
#' @return Named character vector: id -> dominant cell type (column name
#'   with the highest proportion/score for that row).
dominant_group_labels <- function(deconv_props) {
  cols <- setdiff(colnames(deconv_props), "id")
  if (length(cols) == 0) stop(errorCondition("Aucune colonne de type cellulaire dans deconv_props.", class = "spatial_niche_error"))
  mat <- as.matrix(deconv_props[, cols, drop = FALSE])
  idx <- max.col(mat, ties.method = "first")
  stats::setNames(cols[idx], deconv_props$id)
}

#' Compute spatial niches using a Bayesian Potts Markov Random Field (BK-10)
#'
#' Extends neighborhood-composition niche segmentation with a spatial Potts MRF
#' prior (mean-field EM / soft-ICM) over the physical k-NN graph, smoothing
#' isolated noisy assignments in high-resolution spatial data (e.g. Visium HD,
#' MERSCOPE/MERFISH) while preserving sharp domain boundaries.
#'
#' @param coords data.frame(id, x, y, ...) — spatial coordinates.
#' @param group_labels Named character/factor vector matching `coords$id`
#'   (>= 2 distinct non-NA categories).
#' @param k_neighbors Integer k-NN size (default `30`).
#' @param n_niches Integer number of niches K (default `5`).
#' @param beta Non-negative spatial Potts smoothing weight (`>= 0`, default `1.5`).
#'   `0` reduces to non-spatial Multinomial mixture; larger values enforce stronger
#'   spatial coherence.
#' @param max_iter Integer maximum MRF EM iterations (`>= 1`, default `30L`).
#' @param tol Positive convergence tolerance on max responsibility delta (default `1e-3`).
#' @param log_file Optional path for `write_mirai_log()` progress lines.
#' @param seed Optional integer seed for reproducible k-means initialization
#'   (default `42L`; `NULL` uses current RNG state).
#' @return Named list with `assignments`, `niche_composition`, `method = "bayesian_mrf"`,
#'   `beta`, `iterations`, `converged`, `spatial_coherence`, and `posterior_entropy`.
#' @export
compute_spatial_niches_mrf <- function(coords,
                                       group_labels,
                                       k_neighbors = 30,
                                       n_niches = 5,
                                       beta = 1.5,
                                       max_iter = 30L,
                                       tol = 1e-3,
                                       log_file = NULL,
                                       seed = 42L) {
  .log <- function(msg, step, total) {
    if (!is.null(log_file)) write_mirai_log(log_file, msg, step, total)
  }
  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop(errorCondition("Package 'RANN' requis (install.packages('RANN')).", class = "spatial_niche_error"))
  }
  if (!is.numeric(beta) || length(beta) != 1L || !is.finite(beta) || beta < 0) {
    stop(errorCondition("'beta' doit etre un scalaire numerique fini >= 0.", class = "spatial_niche_error"))
  }
  max_iter_i <- suppressWarnings(as.integer(max_iter))
  if (length(max_iter_i) != 1L || is.na(max_iter_i) || max_iter_i < 1L) {
    stop(errorCondition("'max_iter' doit etre un entier >= 1.", class = "spatial_niche_error"))
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop(errorCondition("'tol' doit etre un scalaire numerique fini > 0.", class = "spatial_niche_error"))
  }

  .log("Alignement coordonnees / labels (MRF)...", 1, 4)
  group_labels <- group_labels[!is.na(group_labels) & nzchar(as.character(group_labels))]
  common_ids <- intersect(coords$id, names(group_labels))
  if (length(common_ids) < 10L) {
    stop(errorCondition("Moins de 10 elements communs entre les coordonnees et le regroupement choisi.", class = "spatial_niche_error"))
  }

  cd <- coords[match(common_ids, coords$id), c("id", "x", "y")]
  cd <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  grp <- as.character(group_labels[cd$id])
  lv <- sort(unique(grp))
  if (length(lv) < 2L) {
    stop(errorCondition("Le regroupement choisi n'a qu'une seule categorie — MRF impossible.", class = "spatial_niche_error"))
  }

  n <- nrow(cd)
  k_eff <- max(2L, min(as.integer(k_neighbors), n - 1L))
  .log(sprintf("Graphe k-NN spatial MRF (k=%d, beta=%.2f)...", k_eff, as.numeric(beta)), 2, 4)
  nn <- RANN::nn2(as.matrix(cd[, c("x", "y")]), k = min(k_eff + 1L, n))
  nb_idx <- nn$nn.idx[, -1L, drop = FALSE]

  onehot <- vapply(lv, function(l) as.numeric(grp == l), numeric(n))
  colnames(onehot) <- lv
  kk <- ncol(nb_idx)
  W <- Matrix::sparseMatrix(
    i = rep(seq_len(n), each = kk),
    j = as.vector(t(nb_idx)),
    x = 1 / kk,
    dims = c(n, n)
  )
  composition <- as.matrix(W %*% onehot)
  dimnames(composition) <- list(cd$id, lv)

  n_niches_eff <- max(2L, min(as.integer(n_niches), n - 1L))
  .log(sprintf("Initialisation k-means + Potts MRF (K=%d)...", n_niches_eff), 3, 4)
  km <- tryCatch({
    if (!is.null(seed) && is.finite(as.numeric(seed))) {
      withr::with_seed(as.integer(seed), stats::kmeans(composition, centers = n_niches_eff, nstart = 10L, iter.max = 100L))
    } else {
      stats::kmeans(composition, centers = n_niches_eff, nstart = 10L, iter.max = 100L)
    }
  },
    error = function(e) {
      stop(errorCondition(
        paste0("k-means initial MRF a echoue (", conditionMessage(e), ")."),
        class = "spatial_niche_error"
      ))
    }
  )

  # Mean-field Potts MRF EM over k-NN graph
  Z <- matrix(0, nrow = n, ncol = n_niches_eff)
  Z[cbind(seq_len(n), km$cluster)] <- 1
  n_groups <- ncol(composition)
  alpha <- 1e-3
  converged <- FALSE
  iter_done <- 0L
  beta_num <- as.numeric(beta)

  for (it in seq_len(max_iter_i)) {
    iter_done <- it
    # M-step: smoothed Multinomial emission profile per niche
    nk <- colSums(Z)
    theta <- (t(Z) %*% composition + alpha) / (nk + n_groups * alpha)
    log_theta <- log(pmax(theta, 1e-12))

    # E-step: Multinomial log-likelihood scaled by neighborhood count kk (SCI-32)
    # + spatial Potts neighbor field (prevents 1/k under-weighting of data term).
    log_post <- (kk * composition) %*% t(log_theta)
    if (beta_num > 0) {
      log_post <- log_post + beta_num * as.matrix(W %*% Z)
    }
    row_max <- apply(log_post, 1L, max)
    exp_post <- exp(log_post - row_max)
    Z_new <- exp_post / rowSums(exp_post)

    delta <- max(abs(Z_new - Z))
    Z <- Z_new
    if (is.finite(delta) && delta < tol) {
      converged <- TRUE
      break
    }
  }

  .log("Finalisation des niches MRF et metriques de coherence...", 4, 4)
  cluster_id <- max.col(Z, ties.method = "first")
  niche_vec <- paste0("N", cluster_id)

  niche_sums <- rowsum(composition, group = niche_vec, reorder = TRUE)
  niche_counts <- as.numeric(table(niche_vec)[rownames(niche_sums)])
  niche_means <- niche_sums / niche_counts

  H <- Matrix::sparseMatrix(
    i = seq_len(n),
    j = cluster_id,
    x = 1,
    dims = c(n, n_niches_eff)
  )
  spatial_coherence <- mean(Matrix::rowSums(H * (W %*% H)))
  posterior_entropy <- mean(-rowSums(Z * log(pmax(Z, 1e-12))))

  list(
    assignments = data.frame(
      id = cd$id,
      niche = niche_vec,
      row.names = NULL,
      stringsAsFactors = FALSE
    ),
    niche_composition = data.frame(
      niche = rownames(niche_means),
      niche_means,
      check.names = FALSE,
      row.names = NULL
    ),
    method = "bayesian_mrf",
    beta = beta_num,
    iterations = as.integer(iter_done),
    converged = isTRUE(converged),
    spatial_coherence = as.numeric(spatial_coherence),
    posterior_entropy = as.numeric(posterior_entropy)
  )
}

# =============================================================================
# H-10 : hoodscanR Probabilistic Neighborhood Scanning & Co-Localization
# =============================================================================

#' Compute probabilistic spatial neighborhood metrics & niches via hoodscanR
#'
#' @param coords data.frame(id, x, y, ...) — spatial coordinates.
#' @param group_labels Named character/factor vector (names = ids matching
#'   `coords$id`), >= 10 cells and >= 2 distinct groups.
#' @param k Integer, number of nearest neighbors for `hoodscanR::findNearCells`.
#' @param n_clusters Integer, number of neighborhood clusters for `clustByHood`.
#' @param tau Optional numeric bandwidth parameter for `hoodscanR::scanHoods`.
#' @param log_file Optional path for `write_mirai_log()`.
#' @param seed Optional integer seed for reproducible neighborhood clustering
#'   (default `42L`; `NULL` uses current RNG state).
#' @return List with `assignments`, `prob_matrix`, `colocal_matrix`, `cluster_summary`.
compute_spatial_hoodscan <- function(coords,
                                     group_labels,
                                     k = 30L,
                                     n_clusters = 5L,
                                     tau = NULL,
                                     log_file = NULL,
                                     seed = 42L) {
  .log <- function(msg, step, total) {
    if (!is.null(log_file)) write_mirai_log(log_file, msg, step, total)
  }
  if (!requireNamespace("hoodscanR", quietly = TRUE)) {
    stop(errorCondition("Package 'hoodscanR' requis.", class = "spatial_niche_error"))
  }

  .log("Alignement des coordonnees / labels (hoodscanR)...", 1, 4)
  group_labels <- group_labels[!is.na(group_labels) & nzchar(as.character(group_labels))]
  common_ids <- intersect(coords$id, names(group_labels))
  if (length(common_ids) < 10L) {
    stop(errorCondition("Moins de 10 cellules communes pour hoodscanR.", class = "spatial_niche_error"))
  }

  cd <- coords[match(common_ids, coords$id), c("id", "x", "y"), drop = FALSE]
  cd <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  grp <- as.character(group_labels[cd$id])
  lv  <- sort(unique(grp))
  if (length(lv) < 2L) {
    stop(errorCondition("Au moins 2 groupes distincts sont requis pour hoodscanR.", class = "spatial_niche_error"))
  }

  n <- nrow(cd)
  k_eff <- max(3L, min(as.integer(k), n - 1L))
  n_clust_eff <- max(2L, min(as.integer(n_clusters), n - 1L))

  pos_df <- data.frame(
    cell_id = as.character(cd$id),
    x = as.numeric(cd$x),
    y = as.numeric(cd$y),
    stringsAsFactors = FALSE
  )
  anno_df <- data.frame(
    cell_id = as.character(cd$id),
    cell_annotation = grp,
    stringsAsFactors = FALSE
  )

  .log(sprintf("Scan probabiliste des %d voisins (hoodscanR)...", k_eff), 2, 4)
  spe <- hoodscanR::readHoodData(cell_pos_dat = pos_df, cell_anno_dat = anno_df)
  fnc <- hoodscanR::findNearCells(spe, k = k_eff, reportDist = TRUE)
  pm <- if (is.null(tau) || !is.finite(as.numeric(tau))) {
    hoodscanR::scanHoods(fnc[["distance"]])
  } else {
    hoodscanR::scanHoods(fnc[["distance"]], tau = as.numeric(tau))
  }
  pm_grp <- hoodscanR::mergeByGroup(pm, fnc[["cells"]])
  spe <- hoodscanR::mergeHoodSpe(spe, pm_grp)

  .log("Calcul d'entropie, perplexite et clustering de voisinage...", 3, 4)
  pm_cols <- colnames(pm_grp)
  spe <- hoodscanR::calcMetrics(spe, pm_cols = pm_cols)
  spe <- if (!is.null(seed) && is.finite(as.numeric(seed))) {
    withr::with_seed(as.integer(seed), hoodscanR::clustByHood(spe, pm_cols = pm_cols, k = n_clust_eff))
  } else {
    hoodscanR::clustByHood(spe, pm_cols = pm_cols, k = n_clust_eff)
  }

  cd_out <- as.data.frame(SummarizedExperiment::colData(spe), stringsAsFactors = FALSE)
  prob_mat <- as.matrix(cd_out[, pm_cols, drop = FALSE])
  rownames(prob_mat) <- as.character(cd$id)

  colocal_mat <- suppressWarnings(stats::cor(prob_mat, use = "pairwise.complete.obs"))
  colocal_mat[is.na(colocal_mat)] <- 0
  diag(colocal_mat) <- 1

  hood_lbl <- paste0("H", as.character(cd_out$clusters))
  assignments <- data.frame(
    id = as.character(cd$id),
    hood_cluster = hood_lbl,
    entropy = as.numeric(cd_out$entropy),
    perplexity = as.numeric(cd_out$perplexity),
    cell_annotation = as.character(cd_out$cell_annotation),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  .log("Finalisation de la synthese par cluster...", 4, 4)
  split_idx <- split(seq_len(nrow(assignments)), assignments$hood_cluster)
  summary_rows <- lapply(names(split_idx), function(cl_nm) {
    idx <- split_idx[[cl_nm]]
    sub_df <- assignments[idx, , drop = FALSE]
    tab_g <- sort(table(sub_df$cell_annotation), decreasing = TRUE)
    data.frame(
      hood_cluster = cl_nm,
      n_cells = length(idx),
      mean_entropy = round(mean(sub_df$entropy, na.rm = TRUE), 3),
      mean_perplexity = round(mean(sub_df$perplexity, na.rm = TRUE), 3),
      dominant_group = names(tab_g)[1L],
      stringsAsFactors = FALSE
    )
  })
  cluster_summary <- do.call(rbind, summary_rows)
  cluster_summary <- cluster_summary[order(cluster_summary$hood_cluster), , drop = FALSE]
  rownames(cluster_summary) <- NULL

  list(
    assignments = assignments,
    prob_matrix = prob_mat,
    colocal_matrix = colocal_mat,
    cluster_summary = cluster_summary,
    k = k_eff,
    n_clusters = n_clust_eff
  )
}

#' Plot hoodscanR co-localization correlation heatmap
plot_spatial_hoodscan_colocal <- function(colocal_mat,
                                          title = "Co-localisation probabiliste (hoodscanR)") {
  if (!is.matrix(colocal_mat) || nrow(colocal_mat) < 2L) {
    return(ggplot2::ggplot() + ggplot2::annotate("text", x = 1, y = 1, label = "Aucune matrice de co-localisation.") + ts_theme("minimal", 12))
  }
  df <- expand.grid(
    group_x = rownames(colocal_mat),
    group_y = colnames(colocal_mat),
    stringsAsFactors = FALSE
  )
  df$corr <- as.numeric(colocal_mat)
  df$group_x <- factor(df$group_x, levels = rownames(colocal_mat))
  df$group_y <- factor(df$group_y, levels = rev(colnames(colocal_mat)))

  ggplot2::ggplot(df, ggplot2::aes(x = group_x, y = group_y, fill = corr)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", corr)), size = 3.2) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                                  midpoint = 0, limits = c(-1, 1), name = "Corrélation") +
    ts_theme("minimal", 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)) +
    ggplot2::labs(x = NULL, y = NULL, title = title)
}

#' Plot hoodscanR neighborhood entropy distribution per cluster
plot_spatial_hoodscan_entropy <- function(assignments,
                                          title = "Entropie de voisinage (hoodscanR)") {
  if (!is.data.frame(assignments) || nrow(assignments) == 0L || !"entropy" %in% colnames(assignments)) {
    return(ggplot2::ggplot() + ggplot2::annotate("text", x = 1, y = 1, label = "Aucune donnée d'entropie.") + ts_theme("minimal", 12))
  }
  df <- assignments[is.finite(assignments$entropy), , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x = hood_cluster, y = entropy, fill = hood_cluster)) +
    ggplot2::geom_violin(alpha = 0.65, trim = TRUE, show.legend = FALSE) +
    ggplot2::geom_boxplot(width = 0.18, outlier.size = 0.6, fill = "white", alpha = 0.85, show.legend = FALSE) +
    ts_theme("minimal", 12) +
    ggplot2::labs(x = "Cluster de voisinage", y = "Entropie", title = title)
}
