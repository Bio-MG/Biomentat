# =============================================================================
# tools/pkg_skeleton/R/spatial_stats.R — Spatial statistics (Phase 6 / vague 4-5)
# =============================================================================
# CONFIRMED CANONICAL (vague 5): this is the file actually preloaded by
# init_spatial_daemons() (tools/pkg_skeleton/R/spatial_async.R's source_files) and the
# one .verify_spatial_daemons() checks against (has_enrichment/has_hotspots/
# has_diffcomp/has_ripley). If your running app still reports "has_enrichment;
# has_ripley" missing, the daemon pool was started with an EARLIER/partial
# copy of this file -- click "Reinitialiser les daemons" (onglet Spatial >
# menu "Session") after replacing the file on disk; init_spatial_daemons()
# itself will NOT re-source an already-`daemons_ready` pool (idempotent by
# design), only a full reset respawns workers with the new file content.
#
# Four functions, two execution profiles:
#   - spatial_neighborhood_enrichment() [B1] and ripley_k_random_labeling()
#     [B6] run PERMUTATIONS (n_perm draws) -- genuinely async-worthy, called
#     from inside a mirai daemon (see mod_spatial_niche.R).
#   - compute_getis_ord_hotspots() [B4] and compute_composition_differential()
#     [B3] are cheap, closed-form (no permutation) -- called SYNCHRONOUSLY
#     from the main Shiny process, same convention as compute_qc_metrics_fast()
#     / mod_spatial_deconv.R's own colocalisation heatmap.
#
# All four reuse the SAME physical k-NN pattern already used by
# compute_spatial_niches()/BANKSY-lite (RANN::nn2 in (x,y) space) -- no new
# heavy dependency beyond RANN (already required, see global.R). spdep is
# NOT used (compute_getis_ord_hotspots() is a zero-dependency
# reimplementation of Getis-Ord Gi*, not a spdep::localG() wrapper).
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Spatial neighborhood enrichment / co-occurrence (squidpy nhood_enrichment-lite)
#'
#' Tests whether pairs of groups (clusters or dominant cell types) occur as
#' spatial neighbors more/less often than expected under label permutation
#' (topology fixed, node labels reshuffled) -- reveals spatial associations
#' between populations a per-spot clustering/deconvolution alone can't show.
#'
#' @param coords data.frame(id, x, y, ...).
#' @param group_labels Named character/factor vector (names = ids).
#' @param k_neighbors Integer, spatial k-NN size.
#' @param n_perm Integer, permutations for the null distribution.
#' @param log_file Optional path for write_mirai_log() progress lines.
#' @return list(enrichment = data.frame(from, to, observed, z_score),
#'   matrix = z-score matrix (levels x levels), levels =, k_neighbors =, n_perm =)
spatial_neighborhood_enrichment <- function(coords, group_labels, k_neighbors = 30,
                                            n_perm = 200, log_file = NULL) {
  .log <- function(msg, step, total) if (!is.null(log_file)) write_mirai_log(log_file, msg, step, total)
  if (!requireNamespace("RANN", quietly = TRUE)) stop(errorCondition("Package 'RANN' requis (install.packages('RANN')).", class = "spatial_stats_error"))
  
  .log("Alignement coordonnees / labels...", 1, 4)
  group_labels <- group_labels[!is.na(group_labels) & nzchar(as.character(group_labels))]
  common_ids <- intersect(coords$id, names(group_labels))
  if (length(common_ids) < 10) stop(errorCondition("Moins de 10 elements communs entre coordonnees et regroupement.", class = "spatial_stats_error"))
  cd  <- coords[match(common_ids, coords$id), c("id", "x", "y")]
  cd  <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  grp <- as.character(group_labels[cd$id])
  lv  <- sort(unique(grp)); L <- length(lv)
  if (L < 2) stop(errorCondition("Le regroupement choisi n'a qu'une seule categorie.", class = "spatial_stats_error"))
  
  n <- nrow(cd)
  k_eff <- max(2, min(k_neighbors, n - 1))
  .log(sprintf("Voisinage spatial (k=%d, RANN)...", k_eff), 2, 4)
  nn <- RANN::nn2(as.matrix(cd[, c("x", "y")]), k = min(k_eff + 1, n))
  neighbor_idx <- nn$nn.idx[, -1, drop = FALSE]
  kk <- ncol(neighbor_idx)
  lab_int <- match(grp, lv)
  
  .log("Comptage des voisinages observes...", 3, 4)
  from_vec <- rep(lab_int, times = kk)
  to_vec   <- lab_int[as.vector(neighbor_idx)]
  combined <- (from_vec - 1L) * L + to_vec
  observed <- t(matrix(tabulate(combined, nbins = L * L), nrow = L, ncol = L))
  dimnames(observed) <- list(lv, lv)
  
  .log(sprintf("Permutations (n=%d)...", n_perm), 4, 4)
  perm_sum <- matrix(0, L, L); perm_sumsq <- matrix(0, L, L)
  for (p in seq_len(n_perm)) {
    lab_perm <- sample(lab_int)
    from_p <- rep(lab_perm, times = kk)
    to_p   <- lab_perm[as.vector(neighbor_idx)]
    mat_p  <- t(matrix(tabulate((from_p - 1L) * L + to_p, nbins = L * L), nrow = L, ncol = L))
    perm_sum <- perm_sum + mat_p; perm_sumsq <- perm_sumsq + mat_p^2
    if (!is.null(log_file) && p %% 40 == 0) write_mirai_log(log_file, sprintf("  ...permutation %d/%d", p, n_perm))
  }
  perm_mean <- perm_sum / n_perm
  perm_sd   <- sqrt(pmax(perm_sumsq / n_perm - perm_mean^2, 0))
  z <- (observed - perm_mean) / pmax(perm_sd, 1e-6)
  
  long <- expand.grid(from = lv, to = lv, stringsAsFactors = FALSE)
  idx  <- cbind(match(long$from, lv), match(long$to, lv))
  long$observed <- as.vector(observed[idx])
  long$z_score  <- as.vector(z[idx])
  
  list(enrichment = long, matrix = z, levels = lv, k_neighbors = k_eff, n_perm = n_perm)
}

#' Local Getis-Ord Gi* hotspot statistic (self-included, binary k-NN weights)
#'
#' Zero-dependency reimplementation (no 'spdep') -- for each point, compares
#' the sum of a numeric metric over its k nearest neighbors (+itself) to
#' what would be expected if values were randomly distributed. Standard
#' formula (Getis & Ord 1992/1995, ESRI "Hot Spot Analysis").
#'
#' @param coords data.frame(id, x, y, ...).
#' @param values Named numeric vector (names = ids matching coords$id).
#' @param k_neighbors Integer, spatial k-NN size (self is added automatically).
#' @return data.frame(id, value, gi_star, p_value, hotspot).
compute_getis_ord_hotspots <- function(coords, values, k_neighbors = 30) {
  if (!requireNamespace("RANN", quietly = TRUE)) stop(errorCondition("Package 'RANN' requis (install.packages('RANN')).", class = "spatial_stats_error"))
  common_ids <- intersect(coords$id, names(values))
  if (length(common_ids) < 10) stop(errorCondition("Moins de 10 elements communs entre coordonnees et valeurs.", class = "spatial_stats_error"))
  cd <- coords[match(common_ids, coords$id), c("id", "x", "y")]
  x  <- as.numeric(values[cd$id])
  keep <- stats::complete.cases(cd[, c("x", "y")]) & is.finite(x)
  cd <- cd[keep, , drop = FALSE]; x <- x[keep]
  n <- nrow(cd)
  if (n < 10) stop(errorCondition("Moins de 10 elements valides (coordonnees + valeur finie).", class = "spatial_stats_error"))
  
  k_eff <- max(1, min(k_neighbors, n - 1))
  nn <- RANN::nn2(as.matrix(cd[, c("x", "y")]), k = k_eff + 1)  # col 1 = self (distance 0)
  x_nbr <- matrix(x[nn$nn.idx], nrow = n, ncol = k_eff + 1)
  Wsum <- k_eff + 1
  weighted_sum <- rowSums(x_nbr)
  Xbar <- mean(x); S <- sqrt(mean(x^2) - Xbar^2)
  if (!is.finite(S) || S == 0) stop(errorCondition("Variance nulle pour cette metrique -- Getis-Ord non calculable.", class = "spatial_stats_error"))
  
  numerator <- weighted_sum - Xbar * Wsum
  denom <- S * sqrt((n * Wsum - Wsum^2) / (n - 1))
  gi_star <- numerator / denom
  p_value <- 2 * stats::pnorm(-abs(gi_star))
  p_adj <- stats::p.adjust(p_value, method = "BH")
  hotspot <- ifelse(gi_star > 0 & p_adj < 0.05, "Hotspot (chaud)",
                    ifelse(gi_star < 0 & p_adj < 0.05, "Coldspot (froid)", "NS"))
  
  data.frame(id = cd$id, value = x, gi_star = gi_star, p_value = p_value,
             p_adj = p_adj, hotspot = hotspot, row.names = NULL, stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# Composition differentielle inter-echantillons (B3)
# -----------------------------------------------------------------------------

#' Differential composition test across samples (clusters per dataset)
#'
#' Chi-carre d'independance (dataset x cluster) sur
#' global_data$spatial_multi_integration$embeddings (colonnes dataset,
#' cluster -- voir integrate_spatial_sketches()). Repli automatique sur
#' chisq.test(simulate.p.value=TRUE, B=2000) si un effectif attendu < 5
#' (frequent avec peu d'echantillons / beaucoup de clusters) plutot que de
#' faire confiance a un p asymptotique non fiable. Les residus standardises
#' par cellule (dataset,cluster) sont la sortie biologiquement actionnable --
#' le p global dit seulement "quelque chose differe".
#'
#' @param embeddings data.frame avec au moins les colonnes `dataset` et `cluster`.
#' @return list(contingency=, chisq=list(statistic=,p_value=,method=),
#'   residuals=data.frame(dataset,cluster,std_resid),
#'   proportions=data.frame(dataset,cluster,proportion,n)).
compute_composition_differential <- function(embeddings) {
  if (!all(c("dataset", "cluster") %in% colnames(embeddings))) {
    stop(errorCondition("embeddings doit contenir les colonnes 'dataset' et 'cluster'.", class = "spatial_stats_error"))
  }
  df <- embeddings[!is.na(embeddings$dataset) & !is.na(embeddings$cluster), ]
  if (length(unique(as.character(df$dataset))) < 2) {
    stop(errorCondition("Au moins 2 echantillons requis pour un test de composition differentielle.", class = "spatial_stats_error"))
  }
  
  tab <- table(dataset = df$dataset, cluster = df$cluster)
  test_res <- suppressWarnings(stats::chisq.test(tab))
  if (any(test_res$expected < 5)) {
    test_res  <- stats::chisq.test(tab, simulate.p.value = TRUE, B = 2000)
    method_lbl <- "Chi-carre (p simule, B=2000 -- effectifs attendus faibles)"
  } else {
    method_lbl <- "Chi-carre (asymptotique)"
  }
  
  resid_df <- as.data.frame(as.table(test_res$stdres))
  colnames(resid_df) <- c("dataset", "cluster", "std_resid")
  
  prop_df <- as.data.frame(as.table(prop.table(tab, margin = 1)))
  colnames(prop_df) <- c("dataset", "cluster", "proportion")
  n_df <- as.data.frame(as.table(tab)); colnames(n_df) <- c("dataset", "cluster", "n")
  prop_df$n <- n_df$n[match(paste(prop_df$dataset, prop_df$cluster), paste(n_df$dataset, n_df$cluster))]
  
  list(contingency = tab,
       chisq = list(statistic = unname(test_res$statistic), p_value = test_res$p.value, method = method_lbl),
       residuals = resid_df, proportions = prop_df)
}

# -----------------------------------------------------------------------------
# Ripley's K par etiquetage aleatoire (bonus statistique -- pattern spatial)
# -----------------------------------------------------------------------------

#' Ripley's K/L-style clustering test via random labeling (zero dependance)
#'
#' Teste si UN niveau choisi (cluster/niche/type cellulaire) est plus
#' AGREGE ou plus DISPERSE spatialement que le hasard, a plusieurs echelles
#' r. Hypothese nulle : etiquetage aleatoire -- on reshuffle QUI porte le
#' label cible parmi les MEMES positions observees (n_perm fois), plutot que
#' de modeliser explicitement une fenetre/frontiere de tissu (machinerie
#' d'edge-correction classique de spatstat, non pertinente ici puisque la
#' forme du tissu est arbitraire et qu'aucun contrat de "fenetre" n'existe
#' ailleurs dans cette app). Meme philosophie de permutation que
#' spatial_neighborhood_enrichment() ci-dessus.
#'
#' @param coords data.frame(id, x, y, ...).
#' @param group_labels Named character/factor vector (names = ids).
#' @param target_level Character, le SEUL niveau de group_labels a tester.
#' @param n_perm Integer, permutations pour l'enveloppe.
#' @param max_total,max_target Integer, plafonds RAM/vitesse (distances
#'   O(n^2)) -- sous-echantillonnage stratifie si depasses (garde jusqu'a
#'   max_target points cibles, complete avec du fond jusqu'a max_total).
#' @param log_file Optionnel, chemin pour write_mirai_log().
#' @return list(curve=data.frame(r,k_observed,k_perm_mean,k_perm_lo,
#'   k_perm_hi,signif), target_level=, n_target=, n_total=, n_perm=,
#'   subsampled=logical).
ripley_k_random_labeling <- function(coords, group_labels, target_level,
                                     n_perm = 199, max_total = 6000L,
                                     max_target = 2000L, log_file = NULL) {
  .log <- function(msg, step, total) if (!is.null(log_file)) write_mirai_log(log_file, msg, step, total)
  
  .log("Alignement coordonnees / labels...", 1, 4)
  group_labels <- group_labels[!is.na(group_labels) & nzchar(as.character(group_labels))]
  common_ids <- intersect(coords$id, names(group_labels))
  if (length(common_ids) < 20) stop(errorCondition("Moins de 20 elements communs entre coordonnees et regroupement.", class = "spatial_stats_error"))
  cd  <- coords[match(common_ids, coords$id), c("id", "x", "y")]
  cd  <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  grp <- as.character(group_labels[cd$id])
  if (!target_level %in% grp) stop(errorCondition(sprintf("Niveau cible '%s' introuvable.", target_level), class = "spatial_stats_error"))
  
  is_target <- grp == target_level
  if (sum(is_target) < 10) stop(errorCondition("Moins de 10 elements dans le groupe cible -- test non fiable.", class = "spatial_stats_error"))
  
  subsampled <- FALSE
  if (length(is_target) > max_total || sum(is_target) > max_target) {
    subsampled <- TRUE
    set.seed(1)
    idx_t <- which(is_target); if (length(idx_t) > max_target) idx_t <- sample(idx_t, max_target)
    idx_bg <- which(!is_target); budget_bg <- max(0, max_total - length(idx_t))
    if (length(idx_bg) > budget_bg) idx_bg <- sample(idx_bg, budget_bg)
    keep <- sort(c(idx_t, idx_bg))
    cd <- cd[keep, , drop = FALSE]; is_target <- is_target[keep]
  }
  
  n_total <- nrow(cd); n_target <- sum(is_target)
  coords_mat <- as.matrix(cd[, c("x", "y")])
  scale_ref <- min(diff(range(cd$x)), diff(range(cd$y)))
  if (!is.finite(scale_ref) || scale_ref <= 0) stop(errorCondition("Etendue spatiale nulle -- test impossible.", class = "spatial_stats_error"))
  r_values <- seq(scale_ref * 0.02, scale_ref * 0.3, length.out = 8)
  
  compute_k <- function(is_t) {
    pts <- coords_mat[is_t, , drop = FALSE]; nt <- nrow(pts)
    if (nt < 2) return(rep(0, length(r_values)))
    d <- stats::dist(pts)
    vapply(r_values, function(r) 2 * sum(d <= r) / nt, numeric(1))
  }
  
  .log(sprintf("Calcul K observe (n_cible=%d / n_total=%d)...", n_target, n_total), 2, 4)
  k_obs <- compute_k(is_target)
  
  .log(sprintf("Permutations (n=%d, etiquetage aleatoire)...", n_perm), 3, 4)
  k_perm <- matrix(NA_real_, nrow = n_perm, ncol = length(r_values))
  for (p in seq_len(n_perm)) {
    k_perm[p, ] <- compute_k(sample(is_target))
    if (!is.null(log_file) && p %% 40 == 0) write_mirai_log(log_file, sprintf("  ...permutation %d/%d", p, n_perm))
  }
  
  .log("Termine.", 4, 4)
  k_mean <- colMeans(k_perm); k_lo <- apply(k_perm, 2, stats::quantile, probs = 0.025)
  k_hi <- apply(k_perm, 2, stats::quantile, probs = 0.975)
  curve <- data.frame(
    r = r_values, k_observed = k_obs, k_perm_mean = k_mean, k_perm_lo = k_lo, k_perm_hi = k_hi,
    signif = ifelse(k_obs > k_hi, "Agregation", ifelse(k_obs < k_lo, "Dispersion", "NS")),
    row.names = NULL
  )
  list(curve = curve, target_level = target_level, n_target = n_target,
       n_total = n_total, n_perm = n_perm, subsampled = subsampled)
}
# -----------------------------------------------------------------------------
# B5. Score d'interaction ligand-recepteur spatial (leger)
# -----------------------------------------------------------------------------

#' Spatial ligand-receptor interaction scoring (lightweight, local-first)
#'
#' Pour chaque paire L-R : score par spot = L(spot) * R_moyenne(voisinage) +
#' R(spot) * L_moyenne(voisinage), en reutilisant EXACTEMENT le meme trick
#' matrice-indicatrice creuse que BANKSY-lite (nbr_mat) et les niches --
#' PAS un modele statistique complet type CellPhoneDB/CellChat. Significativite
#' par permutation (meme logique que spatial_neighborhood_enrichment()) :
#' le graphe spatial (W) reste fixe, on permute QUEL spot porte quel profil
#' d'expression, n_perm fois.
#'
#' @param coords data.frame(id, x, y).
#' @param expr_mat Matrice genes x spots normalisee (dense ou sparse), ex.
#'   SeuratObject::LayerData(sketch, layer="data") -- SOUS-ECHANTILLONNEZ aux
#'   genes de lr_pairs AVANT l'appel pour rester leger.
#' @param lr_pairs data.frame(ligand, receptor) -- symboles de genes.
#' @param k_neighbors Integer, voisinage spatial k-NN (defaut 30).
#' @param n_perm Integer, permutations (0 = scores seuls, pas de p-value).
#' @param log_file Optionnel, chemin write_mirai_log().
#' @return list(pair_scores=data.frame(ligand,receptor,mean_score,z_score,
#'   p_value), spot_scores=data.frame(id, <top 20 paires>), skipped=data.frame(ligand,receptor,reason)).
spatial_lr_score <- function(coords, expr_mat, lr_pairs, k_neighbors = 30,
                             n_perm = 100, log_file = NULL) {
  .log <- function(msg, step, total) if (!is.null(log_file)) write_mirai_log(log_file, msg, step, total)
  if (!requireNamespace("RANN", quietly = TRUE)) stop(errorCondition("Package 'RANN' requis.", class = "spatial_stats_error"))
  
  .log("Alignement coordonnees / expression...", 1, 5)
  common_ids <- intersect(coords$id, colnames(expr_mat))
  if (length(common_ids) < 10) stop(errorCondition("Moins de 10 elements communs entre coordonnees et matrice d'expression.", class = "spatial_stats_error"))
  cd <- coords[match(common_ids, coords$id), c("id", "x", "y")]
  cd <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  expr_mat <- expr_mat[, cd$id, drop = FALSE]
  n <- nrow(cd)
  
  avail <- rownames(expr_mat)
  ok <- lr_pairs$ligand %in% avail & lr_pairs$receptor %in% avail
  skipped <- if (any(!ok)) {
    data.frame(ligand = lr_pairs$ligand[!ok], receptor = lr_pairs$receptor[!ok],
               reason = "gene absent de la matrice", stringsAsFactors = FALSE)
  } else {
    data.frame(ligand = character(0), receptor = character(0),
               reason = character(0), stringsAsFactors = FALSE)
  }
  lr_pairs <- lr_pairs[ok, , drop = FALSE]
  if (nrow(lr_pairs) == 0) stop(errorCondition("Aucune paire ligand-recepteur exploitable (genes absents).", class = "spatial_stats_error"))
  
  k_eff <- max(2, min(k_neighbors, n - 1))
  .log(sprintf("Graphe spatial (k=%d, RANN)...", k_eff), 2, 5)
  nn <- RANN::nn2(as.matrix(cd[, c("x", "y")]), k = min(k_eff + 1, n))
  neighbor_idx <- nn$nn.idx[, -1, drop = FALSE]
  kk <- ncol(neighbor_idx)
  W <- Matrix::sparseMatrix(i = rep(seq_len(n), each = kk), j = as.vector(t(neighbor_idx)),
                            x = 1 / kk, dims = c(n, n))
  
  genes_needed <- unique(c(lr_pairs$ligand, lr_pairs$receptor))
  own_mat <- t(as.matrix(expr_mat[genes_needed, cd$id, drop = FALSE]))
  nbr_mat <- as.matrix(W %*% own_mat); dimnames(nbr_mat) <- dimnames(own_mat)
  
  .log(sprintf("Score par paire (%d paires)...", nrow(lr_pairs)), 3, 5)
  lig_idx <- match(lr_pairs$ligand, genes_needed)
  rec_idx <- match(lr_pairs$receptor, genes_needed)
  score_mat <- (own_mat[, lig_idx, drop = FALSE] * nbr_mat[, rec_idx, drop = FALSE] +
                own_mat[, rec_idx, drop = FALSE] * nbr_mat[, lig_idx, drop = FALSE]) / 2
  colnames(score_mat) <- paste(lr_pairs$ligand, lr_pairs$receptor, sep = "-")
  mean_score <- colMeans(score_mat)
  
  z_score <- rep(NA_real_, ncol(score_mat)); p_value <- rep(NA_real_, ncol(score_mat))
  if (n_perm > 0) {
    .log(sprintf("Permutations (n=%d) pour la significativite...", n_perm), 4, 5)
    perm_means <- matrix(NA_real_, nrow = n_perm, ncol = ncol(score_mat))
    hb_step <- max(1L, as.integer(floor(n_perm / 10L)))
    for (p in seq_len(n_perm)) {
      perm_idx <- sample(n)
      own_p <- own_mat[perm_idx, , drop = FALSE]
      nbr_p <- as.matrix(W %*% own_p)
      perm_means[p, ] <- colMeans(
        (own_p[, lig_idx, drop = FALSE] * nbr_p[, rec_idx, drop = FALSE] +
         own_p[, rec_idx, drop = FALSE] * nbr_p[, lig_idx, drop = FALSE]) / 2
      )
      if ((p %% hb_step) == 0L || p == n_perm) {
        .log(sprintf("Permutations : %d/%d (%d%% — actif)", p, n_perm, as.integer(round(100 * p / n_perm))), 4, 5)
      }
    }
    pm <- colMeans(perm_means); psd <- apply(perm_means, 2, stats::sd)
    psd[psd == 0 | !is.finite(psd)] <- NA_real_
    z_score <- (mean_score - pm) / psd
    p_value <- 2 * stats::pnorm(-abs(z_score))
  }
  
  .log("Termine.", 5, 5)
  pair_df <- data.frame(ligand = lr_pairs$ligand, receptor = lr_pairs$receptor, mean_score = mean_score,
                        z_score = z_score, p_value = p_value, row.names = NULL, stringsAsFactors = FALSE)
  pair_df <- pair_df[order(-abs(ifelse(is.na(pair_df$z_score), pair_df$mean_score, pair_df$z_score))), ]
  top_n <- min(20, ncol(score_mat))
  top_cols <- match(utils::head(paste(pair_df$ligand, pair_df$receptor, sep = "-"), top_n), colnames(score_mat))
  spot_df <- data.frame(id = cd$id, score_mat[, top_cols, drop = FALSE], row.names = NULL, check.names = FALSE)
  
  list(pair_scores = pair_df, spot_scores = spot_df, skipped = skipped)
}

# =============================================================================
# H-11 : Voyager Spatial Autocorrelation (Moran's I, Geary's C, Local Moran, Lee's L)
# =============================================================================

#' Compute spatial autocorrelation metrics via Voyager / SpatialFeatureExperiment
#'
#' Builds a SpatialFeatureExperiment with a k-NN spatial graph and runs
#' Voyager::runUnivariate() (moran, geary, localmoran) or
#' Voyager::calculateBivariate() (lee). Returns plain R data.frames safe for
#' mirai IPC.
#'
#' @param coords data.frame(id, x, y, ...).
#' @param expr_mat Numeric/sparse matrix (genes x spots) with rownames/colnames.
#' @param features Character vector of gene names to analyze.
#' @param k_neighbors Integer k-NN size (default 15L).
#' @param method One of "moran", "geary", "localmoran", "lee".
#' @param feature2 Optional second gene (for method = "lee"); if NULL, all pairs
#'   among `features` are evaluated.
#' @param log_file Optional path for write_mirai_log().
#' @return List with `method`, `k_neighbors`, `n_spots`, `features`,
#'   `global_stats`, `local_df`, and `lee_df`.
compute_spatial_voyager_autocorr <- function(coords,
                                             expr_mat,
                                             features,
                                             k_neighbors = 15L,
                                             method = c("moran", "geary", "localmoran", "lee"),
                                             feature2 = NULL,
                                             log_file = NULL) {
  method <- match.arg(method)
  .log <- function(msg, step, total) {
    if (!is.null(log_file) && exists("write_mirai_log", mode = "function")) {
      write_mirai_log(log_file, msg, step, total)
    }
  }
  if (!requireNamespace("Voyager", quietly = TRUE) ||
      !requireNamespace("SpatialFeatureExperiment", quietly = TRUE)) {
    stop(errorCondition(
      "Packages 'Voyager' et 'SpatialFeatureExperiment' requis.",
      class = "spatial_stats_error"
    ))
  }
  if (is.null(coords) || !is.data.frame(coords) || nrow(coords) < 10L) {
    stop(errorCondition("Coordonnees spatiales invalides (< 10 spots).", class = "spatial_stats_error"))
  }
  if (is.null(expr_mat) || is.null(rownames(expr_mat)) || is.null(colnames(expr_mat))) {
    stop(errorCondition("Matrice d'expression spatiale invalide.", class = "spatial_stats_error"))
  }

  .log("Alignement coordonnees / expression...", 1, 4)
  common_ids <- intersect(as.character(coords$id), colnames(expr_mat))
  if (length(common_ids) < 10L) {
    stop(errorCondition("Moins de 10 spots communs entre coordonnees et matrice.", class = "spatial_stats_error"))
  }
  cd <- coords[match(common_ids, as.character(coords$id)), c("id", "x", "y"), drop = FALSE]
  cd <- cd[stats::complete.cases(cd[, c("x", "y")]), , drop = FALSE]
  n <- nrow(cd)
  if (n < 10L) {
    stop(errorCondition("Moins de 10 spots avec coordonnees finies.", class = "spatial_stats_error"))
  }

  req_feats <- unique(c(as.character(features), if (!is.null(feature2)) as.character(feature2)))
  req_feats <- intersect(req_feats[!is.na(req_feats) & nzchar(req_feats)], rownames(expr_mat))
  if (length(req_feats) == 0L) {
    stop(errorCondition("Aucun gene valide trouve dans la matrice d'expression.", class = "spatial_stats_error"))
  }

  sub_mat <- as.matrix(expr_mat[req_feats, as.character(cd$id), drop = FALSE])
  vars <- apply(sub_mat, 1L, stats::var, na.rm = TRUE)
  valid_feats <- names(vars)[is.finite(vars) & vars > 0]
  if (length(valid_feats) == 0L) {
    stop(errorCondition("Les genes selectionnes ont une variance nulle.", class = "spatial_stats_error"))
  }
  sub_mat <- sub_mat[valid_feats, , drop = FALSE]

  k_eff <- max(2L, min(as.integer(k_neighbors %||% 15L), n - 1L))
  .log(sprintf("Construction graphe SFE (k=%d, %d genes)...", k_eff, length(valid_feats)), 2, 4)
  sfe <- SpatialFeatureExperiment::SpatialFeatureExperiment(
    assays = list(logcounts = sub_mat),
    spatialCoords = as.matrix(cd[, c("x", "y"), drop = FALSE])
  )
  SpatialFeatureExperiment::colGraph(sfe, "knn") <- SpatialFeatureExperiment::findSpatialNeighbors(
    sfe, method = "knearneigh", k = k_eff, style = "W"
  )

  global_stats <- data.frame(feature = character(0), metric = character(0),
                             value = numeric(0), stringsAsFactors = FALSE)
  local_df <- data.frame(id = character(0), x = numeric(0), y = numeric(0),
                         feature = character(0), local_i = numeric(0),
                         z_score = numeric(0), p_value = numeric(0),
                         quadrant = character(0), stringsAsFactors = FALSE)
  lee_df <- data.frame(feature1 = character(0), feature2 = character(0),
                       lee_L = numeric(0), stringsAsFactors = FALSE)

  .log(sprintf("Calcul Voyager (%s)...", method), 3, 4)
  if (method %in% c("moran", "geary")) {
    sfe <- Voyager::runUnivariate(sfe, features = valid_feats, colGraphName = "knn",
                                  type = method, exprs_values = "logcounts")
    rd <- as.data.frame(SummarizedExperiment::rowData(sfe))
    val_col <- grep(paste0("^", method), colnames(rd), value = TRUE)[1L]
    vals <- if (!is.na(val_col)) as.numeric(rd[valid_feats, val_col]) else rep(NA_real_, length(valid_feats))
    global_stats <- data.frame(
      feature = valid_feats,
      metric = rep(if (identical(method, "moran")) "Moran's I" else "Geary's C", length(valid_feats)),
      value = vals,
      stringsAsFactors = FALSE
    )
    ord <- if (identical(method, "moran")) order(-global_stats$value) else order(global_stats$value)
    global_stats <- global_stats[ord, , drop = FALSE]
    rownames(global_stats) <- NULL
  } else if (identical(method, "localmoran")) {
    sfe <- Voyager::runUnivariate(sfe, features = valid_feats, colGraphName = "knn",
                                  type = "localmoran", exprs_values = "logcounts")
    local_list <- lapply(valid_feats, function(f) {
      lr <- as.data.frame(SpatialFeatureExperiment::localResult(sfe, type = "localmoran", feature = f))
      pval <- as.numeric(lr[["Pr(z != E(Ii))"]] %||% rep(1, nrow(lr)))
      quad_raw <- as.character(lr$pysal %||% lr$mean %||% rep("NS", nrow(lr)))
      quad <- ifelse(!is.na(pval) & pval < 0.05, quad_raw, "NS")
      data.frame(
        id = as.character(cd$id),
        x = as.numeric(cd$x),
        y = as.numeric(cd$y),
        feature = f,
        local_i = as.numeric(lr$Ii),
        z_score = as.numeric(lr$Z.Ii),
        p_value = pval,
        quadrant = quad,
        stringsAsFactors = FALSE
      )
    })
    local_df <- do.call(rbind, local_list)
    rownames(local_df) <- NULL
    global_stats <- stats::aggregate(local_i ~ feature, data = local_df, FUN = mean, na.rm = TRUE)
    colnames(global_stats) <- c("feature", "value")
    global_stats$metric <- "Mean Local Moran's I"
    global_stats <- global_stats[order(-global_stats$value), c("feature", "metric", "value"), drop = FALSE]
    rownames(global_stats) <- NULL
  } else if (identical(method, "lee")) {
    if (length(valid_feats) < 2L) {
      stop(errorCondition("Lee's L (bivarie) requiert au moins 2 genes valides.", class = "spatial_stats_error"))
    }
    pairs <- if (!is.null(feature2) && feature2 %in% valid_feats) {
      f1s <- setdiff(valid_feats, feature2)
      if (length(f1s) == 0L) f1s <- valid_feats[1L]
      lapply(f1s, function(f1) c(f1, feature2))
    } else {
      utils::combn(valid_feats, 2L, simplify = FALSE)
    }
    lee_rows <- lapply(pairs, function(pr) {
      val <- Voyager::calculateBivariate(sfe, feature1 = pr[1L], feature2 = pr[2L],
                                         colGraphName = "knn", type = "lee",
                                         exprs_values = "logcounts")
      data.frame(feature1 = pr[1L], feature2 = pr[2L],
                 lee_L = as.numeric(val)[1L], stringsAsFactors = FALSE)
    })
    lee_df <- do.call(rbind, lee_rows)
    lee_df <- lee_df[order(-abs(lee_df$lee_L)), , drop = FALSE]
    rownames(lee_df) <- NULL
    global_stats <- data.frame(
      feature = paste(lee_df$feature1, lee_df$feature2, sep = " ~ "),
      metric = "Lee's L",
      value = lee_df$lee_L,
      stringsAsFactors = FALSE
    )
  }

  .log("Termine.", 4, 4)
  list(
    method = method,
    k_neighbors = k_eff,
    n_spots = n,
    features = valid_feats,
    global_stats = global_stats,
    local_df = local_df,
    lee_df = lee_df
  )
}

#' Plot global Voyager spatial autocorrelation barplot (Moran / Geary / Lee)
#'
#' @param res Result from compute_spatial_voyager_autocorr().
#' @param top_n Maximum features/pairs to show.
#' @param title Optional plot title.
#' @return A ggplot object.
plot_spatial_voyager_global <- function(res, top_n = 20L, title = NULL) {
  df <- res$global_stats
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "Voyager — aucune donnee"))
  }
  df <- utils::head(df, as.integer(top_n))
  df$feature <- factor(df$feature, levels = rev(df$feature))
  metric_lbl <- unique(df$metric)[1L] %||% "Score"
  ggplot2::ggplot(df, ggplot2::aes(x = .data$feature, y = .data$value, fill = .data$value)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_gradient2(low = "#2C7BB6", mid = "#E5E7EB", high = "#D7191C",
                                  midpoint = if (identical(res$method, "geary")) 1 else 0) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = NULL,
      y = metric_lbl,
      fill = metric_lbl,
      title = title %||% sprintf("Voyager — %s (k = %d, n = %d)",
                                 metric_lbl, res$k_neighbors, res$n_spots)
    )
}

#' Plot Local Moran's I / LISA quadrants in spatial coordinates
#'
#' @param res Result from compute_spatial_voyager_autocorr(method = "localmoran").
#' @param feature Optional feature name to plot (defaults to first feature).
#' @param title Optional plot title.
#' @return A ggplot object.
plot_spatial_voyager_local <- function(res, feature = NULL, title = NULL) {
  df <- res$local_df
  if (is.null(df) || nrow(df) == 0L) {
    return(plot_spatial_voyager_global(res, title = title))
  }
  feat <- feature %||% df$feature[1L]
  sub <- df[df$feature == feat, , drop = FALSE]
  pal <- c("High-High" = "#D7191C", "Low-Low" = "#2C7BB6",
           "High-Low" = "#FDAE61", "Low-High" = "#ABD9E9", "NS" = "#D1D5DB")
  ggplot2::ggplot(sub, ggplot2::aes(x = .data$x, y = .data$y, color = .data$quadrant)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.9) +
    ggplot2::scale_color_manual(values = pal, drop = FALSE) +
    ggplot2::coord_fixed() +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = "x", y = "y", color = "LISA (p < 0.05)",
      title = title %||% sprintf("Voyager Local Moran (LISA) — %s", feat)
    )
}

# =============================================================================
# H-19: Imaging Spatial QC (SpaceTrooper-style GLM / MAD / FOV border QC)
# =============================================================================

.pick_first_col <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) > 0L) hit[1L] else NULL
}

.robust_z_vec <- function(x) {
  ok <- is.finite(x)
  out <- rep(0, length(x))
  if (sum(ok) < 3L) return(out)
  med <- stats::median(x[ok])
  sc <- stats::mad(x[ok], constant = 1.4826)
  if (!is.finite(sc) || sc <= 1e-8) sc <- stats::sd(x[ok])
  if (!is.finite(sc) || sc <= 1e-8) return(out)
  out[ok] <- (x[ok] - med) / sc
  out
}

#' Imaging-spatial QC scoring (SpaceTrooper-style GLM + FOV border + density)
#'
#' Evaluates cell/spot quality for targeted imaging spatial transcriptomics
#' (Xenium, CosMx, MERFISH) where droplet `%mito` is unavailable. Computes
#' `log2_count`, `log2_area`, `count_density` (`count / area`), per-FOV border
#' distance, and a bounded `[0, 1]` `qc_score` from standardized linear-model
#' residuals (`log2_count ~ log2_area + log2_feature`).
#'
#' @param meta_df Cell/spot metadata `data.frame`, or a `SpatialExperiment`.
#' @param coords Optional 2-column coordinate matrix/data.frame (`x`, `y`).
#' @param area_col,count_col,feature_col,fov_col Optional column overrides.
#' @param border_dist_min Minimum distance to per-FOV bounding box edge before
#'   flagging `"BORDER_ARTIFACT"` (default `10`).
#' @param mad_thresh Standardized residual threshold for `"OUTLIER_SCORE"` (default `3`).
#' @param use_spacetrooper Logical: attempt `SpaceTrooper::computeQCScore()` when
#'   `meta_df` is a `SpatialExperiment` and `SpaceTrooper` is installed.
#' @return `list(scores, summary, params)`.
ts_spatial_imaging_qc <- function(meta_df, coords = NULL, area_col = NULL,
                                  count_col = NULL, feature_col = NULL,
                                  fov_col = NULL, border_dist_min = 10,
                                  mad_thresh = 3, use_spacetrooper = TRUE) {
  engine <- "pure_r_glm"
  if (inherits(meta_df, "SpatialExperiment")) {
    if (isTRUE(use_spacetrooper) && requireNamespace("SpaceTrooper", quietly = TRUE)) {
      st_res <- tryCatch(SpaceTrooper::computeQCScore(meta_df), error = function(e) NULL)
      if (!is.null(st_res)) {
        meta_df <- st_res
        engine <- "SpaceTrooper"
      }
    }
    if (is.null(coords) && requireNamespace("SpatialExperiment", quietly = TRUE)) {
      coords <- tryCatch(as.data.frame(SpatialExperiment::spatialCoords(meta_df)),
                         error = function(e) NULL)
    }
    if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      meta_df <- as.data.frame(SummarizedExperiment::colData(meta_df))
    } else {
      meta_df <- as.data.frame(meta_df@colData)
    }
  }
  if (!is.data.frame(meta_df) || nrow(meta_df) == 0L) {
    stop("ts_spatial_imaging_qc(): meta_df must be a non-empty data.frame or SpatialExperiment.",
         call. = FALSE)
  }

  c_col <- count_col %||% .pick_first_col(
    meta_df, c("nCount_Spatial", "nCount_RNA", "transcript_counts", "total_counts", "nCount")
  )
  if (is.null(c_col)) {
    stop("ts_spatial_imaging_qc(): could not find a transcript count column.", call. = FALSE)
  }
  f_col <- feature_col %||% .pick_first_col(
    meta_df, c("nFeature_Spatial", "nFeature_RNA", "n_genes", "nFeature")
  )
  a_col <- area_col %||% .pick_first_col(
    meta_df, c("cell_area", "area", "Area", "Area.um2", "nucleus_area")
  )
  v_col <- fov_col %||% .pick_first_col(meta_df, c("fov", "FOV", "fov_id"))

  counts <- suppressWarnings(as.numeric(meta_df[[c_col]]))
  counts[!is.finite(counts) | counts < 0] <- 0
  log2_count <- log2(counts + 1)

  n <- nrow(meta_df)
  log2_feature <- if (!is.null(f_col)) {
    fv <- suppressWarnings(as.numeric(meta_df[[f_col]]))
    fv[!is.finite(fv) | fv < 0] <- 0
    log2(fv + 1)
  } else {
    rep(NA_real_, n)
  }

  area <- if (!is.null(a_col)) {
    av <- suppressWarnings(as.numeric(meta_df[[a_col]]))
    av[!is.finite(av) | av <= 0] <- NA_real_
    av
  } else {
    rep(NA_real_, n)
  }
  log2_area <- ifelse(is.finite(area), log2(area + 1), NA_real_)
  count_density <- ifelse(is.finite(area), counts / pmax(area, 1e-6), NA_real_)

  x_coord <- rep(NA_real_, n)
  y_coord <- rep(NA_real_, n)
  if (!is.null(coords) && ncol(coords) >= 2L && nrow(coords) == n) {
    x_coord <- suppressWarnings(as.numeric(coords[[1L]]))
    y_coord <- suppressWarnings(as.numeric(coords[[2L]]))
  } else if (all(c("x", "y") %in% colnames(meta_df))) {
    x_coord <- suppressWarnings(as.numeric(meta_df$x))
    y_coord <- suppressWarnings(as.numeric(meta_df$y))
  } else if (all(c("x_centroid", "y_centroid") %in% colnames(meta_df))) {
    x_coord <- suppressWarnings(as.numeric(meta_df$x_centroid))
    y_coord <- suppressWarnings(as.numeric(meta_df$y_centroid))
  }

  fov_vec <- if (!is.null(v_col)) as.character(meta_df[[v_col]]) else rep("FOV_1", n)
  fov_border_dist <- rep(NA_real_, n)
  if (any(is.finite(x_coord)) && any(is.finite(y_coord))) {
    for (fv in unique(fov_vec)) {
      idx <- which(fov_vec == fv & is.finite(x_coord) & is.finite(y_coord))
      if (length(idx) < 4L) next
      xr <- range(x_coord[idx])
      yr <- range(y_coord[idx])
      if (diff(xr) <= 0 || diff(yr) <= 0) next
      fov_border_dist[idx] <- pmin(
        x_coord[idx] - xr[1L], xr[2L] - x_coord[idx],
        y_coord[idx] - yr[1L], yr[2L] - y_coord[idx]
      )
    }
  }

  # Fit linear model on available predictors and score via robust residual z
  pred_df <- data.frame(y = log2_count)
  rhs <- character(0)
  if (sum(is.finite(log2_area)) >= 5L && stats::sd(log2_area, na.rm = TRUE) > 0) {
    pred_df$log2_area <- log2_area
    rhs <- c(rhs, "log2_area")
  }
  if (sum(is.finite(log2_feature)) >= 5L && stats::sd(log2_feature, na.rm = TRUE) > 0) {
    pred_df$log2_feature <- log2_feature
    rhs <- c(rhs, "log2_feature")
  }

  resid_z <- rep(0, n)
  if (length(rhs) >= 1L) {
    complete_idx <- stats::complete.cases(pred_df)
    if (sum(complete_idx) >= 5L) {
      fml <- stats::as.formula(paste("y ~", paste(rhs, collapse = " + ")))
      fit <- tryCatch(stats::lm(fml, data = pred_df[complete_idx, , drop = FALSE]),
                      error = function(e) NULL)
      if (!is.null(fit)) {
        res_vals <- rep(NA_real_, n)
        res_vals[complete_idx] <- log2_count[complete_idx] - stats::predict(fit, newdata = pred_df[complete_idx, , drop = FALSE])
        resid_z <- .robust_z_vec(res_vals)
      }
    }
  } else {
    resid_z <- .robust_z_vec(log2_count)
  }

  # Flags (priority: LOW_COUNT > LOW_DENSITY > BORDER_ARTIFACT > OUTLIER_SCORE > PASS)
  cnt_med <- stats::median(counts, na.rm = TRUE)
  low_count_cut <- max(5, 0.1 * cnt_med)
  dens_z <- if (sum(is.finite(count_density)) >= 5L) .robust_z_vec(log2(count_density + 1e-6)) else rep(0, n)

  is_low_cnt <- counts < low_count_cut
  is_low_dens <- is.finite(count_density) & (dens_z < -abs(mad_thresh))
  is_border <- is.finite(fov_border_dist) & (fov_border_dist < border_dist_min)
  is_outlier <- abs(resid_z) > abs(mad_thresh)

  qc_flag <- rep("PASS", n)
  qc_flag[is_outlier] <- "OUTLIER_SCORE"
  qc_flag[is_border] <- "BORDER_ARTIFACT"
  qc_flag[is_low_dens] <- "LOW_DENSITY"
  qc_flag[is_low_cnt] <- "LOW_COUNT"

  penalty <- ifelse(is_low_cnt, 1.8, 0) + ifelse(is_low_dens, 1.2, 0) + ifelse(is_border, 0.8, 0)
  qc_score <- stats::plogis(2 - abs(resid_z) - penalty)
  qc_score <- pmin(1, pmax(0, qc_score))

  cell_id <- rownames(meta_df) %||% paste0("cell_", seq_len(n))
  scores_df <- data.frame(
    cell_id = cell_id,
    x = x_coord,
    y = y_coord,
    fov = fov_vec,
    count = counts,
    log2_count = log2_count,
    area = area,
    log2_area = log2_area,
    count_density = count_density,
    fov_border_dist = fov_border_dist,
    resid_z = resid_z,
    qc_score = qc_score,
    qc_flag = factor(qc_flag, levels = c("PASS", "OUTLIER_SCORE", "BORDER_ARTIFACT", "LOW_DENSITY", "LOW_COUNT")),
    stringsAsFactors = FALSE
  )

  flag_tbl <- as.list(table(scores_df$qc_flag))
  n_pass <- sum(qc_flag == "PASS")
  list(
    scores = scores_df,
    summary = list(
      n_cells = n,
      n_pass = n_pass,
      pass_rate = n_pass / n,
      median_qc_score = stats::median(qc_score, na.rm = TRUE),
      flag_counts = flag_tbl,
      engine = engine
    ),
    params = list(
      count_col = c_col, feature_col = f_col, area_col = a_col, fov_col = v_col,
      border_dist_min = border_dist_min, mad_thresh = mad_thresh
    )
  )
}

#' Plot Imaging Spatial QC diagnostics (H-19)
#'
#' @param qc_res Result list from [ts_spatial_imaging_qc()].
#' @param plot_type `"score_map"`, `"density_vs_area"`, or `"fov_summary"`.
#' @param title Optional plot title.
#' @return A `ggplot2` object.
ts_plot_spatial_imaging_qc <- function(qc_res,
                                       plot_type = c("score_map", "density_vs_area", "fov_summary"),
                                       title = NULL) {
  plot_type <- match.arg(plot_type)
  df <- qc_res$scores
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot() + ts_theme("minimal", 12) +
             ggplot2::labs(title = title %||% "Imaging Spatial QC — no cells"))
  }

  flag_pal <- c(
    "PASS" = "#16A34A",
    "OUTLIER_SCORE" = "#F59E0B",
    "BORDER_ARTIFACT" = "#8B5CF6",
    "LOW_DENSITY" = "#EC4899",
    "LOW_COUNT" = "#DC2626"
  )

  if (identical(plot_type, "score_map")) {
    sub <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
    if (nrow(sub) == 0L) {
      return(ggplot2::ggplot() + ts_theme("minimal", 12) +
               ggplot2::labs(title = title %||% "Imaging Spatial QC — coordinates unavailable"))
    }
    return(
      ggplot2::ggplot(sub, ggplot2::aes(x = .data$x, y = .data$y, color = .data$qc_score)) +
        ggplot2::geom_point(size = 1.6, alpha = 0.88) +
        ggplot2::scale_color_gradientn(colors = c("#DC2626", "#F59E0B", "#16A34A"), limits = c(0, 1)) +
        ggplot2::coord_fixed() +
        ts_theme("minimal", 12) +
        ggplot2::labs(
          x = "x", y = "y", color = "QC Score",
          title = title %||% sprintf("Spatial Imaging QC Score (pass %.1f%%)", 100 * qc_res$summary$pass_rate)
        )
    )
  }

  if (identical(plot_type, "density_vs_area")) {
    sub <- df[is.finite(df$log2_area) & is.finite(df$log2_count), , drop = FALSE]
    if (nrow(sub) == 0L) {
      sub <- df
      sub$log2_area <- seq_len(nrow(sub))
    }
    return(
      ggplot2::ggplot(sub, ggplot2::aes(x = .data$log2_area, y = .data$log2_count, color = .data$qc_flag)) +
        ggplot2::geom_point(size = 1.6, alpha = 0.82) +
        ggplot2::scale_color_manual(values = flag_pal, drop = FALSE) +
        ts_theme("minimal", 12) +
        ggplot2::labs(
          x = "log2(Area + 1)", y = "log2(Counts + 1)", color = "QC Flag",
          title = title %||% "Imaging QC: Transcripts vs Cell Area"
        )
    )
  }

  # fov_summary
  fov_agg <- stats::aggregate(
    list(pass = as.numeric(df$qc_flag == "PASS")),
    by = list(fov = df$fov),
    FUN = function(v) c(pass_rate = mean(v), n = length(v))
  )
  fov_df <- data.frame(
    fov = fov_agg$fov,
    pass_rate = 100 * fov_agg$pass[, "pass_rate"],
    n_cells = as.integer(fov_agg$pass[, "n"]),
    stringsAsFactors = FALSE
  )
  fov_df$fov <- factor(fov_df$fov, levels = fov_df$fov[order(fov_df$pass_rate)])
  ggplot2::ggplot(fov_df, ggplot2::aes(x = .data$fov, y = .data$pass_rate, fill = .data$pass_rate)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_gradient(low = "#DC2626", high = "#16A34A", limits = c(0, 100)) +
    ts_theme("minimal", 12) +
    ggplot2::labs(
      x = "FOV", y = "Pass Rate (%)", fill = "Pass %",
      title = title %||% "Imaging QC: Per-FOV Pass Rate"
    )
}
