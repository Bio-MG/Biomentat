# =============================================================================
# test-sketch-fidelity-gate12.R — Quantitative Sketch vs Full & error bounds
# =============================================================================

source_project_file("tools/pkg_skeleton/R/sc_helpers.R")

test_that("ts_adjusted_rand_index matches known exact identities", {
  lbl <- rep(c("A", "B", "C", "D"), each = 25)
  expect_equal(ts_adjusted_rand_index(lbl, lbl), 1.0, tolerance = 1e-12)

  # Relabeling invariance
  relbl <- rep(c("c4", "c2", "c1", "c3"), each = 25)
  expect_equal(ts_adjusted_rand_index(lbl, relbl), 1.0, tolerance = 1e-12)

  # Single-cluster identity
  one <- rep("X", 20)
  expect_equal(ts_adjusted_rand_index(one, one), 1.0, tolerance = 1e-12)

  # Independent random labels ~ 0
  set.seed(101)
  r1 <- sample(letters[1:4], 400, replace = TRUE)
  r2 <- sample(letters[1:4], 400, replace = TRUE)
  expect_lt(abs(ts_adjusted_rand_index(r1, r2)), 0.05)

  # Partial noise strictly in (0, 1)
  noisy <- lbl
  noisy[1:15] <- "D"
  ari_noisy <- ts_adjusted_rand_index(lbl, noisy)
  expect_gt(ari_noisy, 0.4)
  expect_lt(ari_noisy, 0.95)
})

test_that("Quantitative Sketch vs Full benchmark preserves clusters, distances, and shrinks 95% bounds", {
  set.seed(2026)
  n_total <- 2000L
  n_dims <- 15L
  cluster_sizes <- c(650L, 550L, 450L, 300L, 50L) # Cluster 5 = 2.5% rare cluster
  stopifnot(sum(cluster_sizes) == n_total)
  true_lbl <- rep(seq_along(cluster_sizes), times = cluster_sizes)

  centers <- matrix(0, nrow = 5L, ncol = n_dims)
  centers[1, 1:3] <- c(5, 0, 0)
  centers[2, 1:3] <- c(-5, 0, 0)
  centers[3, 1:3] <- c(0, 5, 0)
  centers[4, 1:3] <- c(0, -5, 0)
  centers[5, 4:6] <- c(6, 6, 0)

  X <- centers[true_lbl, , drop = FALSE] + matrix(stats::rnorm(n_total * n_dims, sd = 1.0), nrow = n_total)
  pca_full <- stats::prcomp(X, center = TRUE, scale. = FALSE)
  emb_full <- pca_full$x[, 1:6, drop = FALSE]

  # Helper: sketch PCA + nearest-centroid projection back onto full cells
  run_sketch_cmp <- function(n_sketch) {
    if (n_sketch >= n_total) {
      idx <- seq_len(n_total)
    } else {
      set.seed(77)
      idx <- sample.int(n_total, n_sketch)
    }
    pca_sk <- stats::prcomp(X[idx, , drop = FALSE], center = TRUE, scale. = FALSE)
    emb_proj <- scale(X, center = pca_sk$center, scale = FALSE) %*% pca_sk$rotation[, 1:6, drop = FALSE]

    km_sk <- stats::kmeans(pca_sk$x[, 1:6, drop = FALSE], centers = 5L, nstart = 10L)
    # Assign full cells to nearest sketch centroid
    dists <- apply(km_sk$centers, 1L, function(mu) rowSums(sweep(emb_proj, 2L, mu, "-")^2))
    proj_lbl <- max.col(-dists)

    ts_sketch_fidelity_metrics(
      full_labels = true_lbl,
      projected_labels = proj_lbl,
      full_embeddings = emb_full,
      projected_embeddings = emb_proj,
      n_sketch = n_sketch,
      n_total = n_total,
      rare_threshold = 0.05,
      max_dist_cells = 300L,
      seed = 42L
    )
  }

  res_300 <- run_sketch_cmp(300L)
  res_1000 <- run_sketch_cmp(1000L)
  res_2000 <- run_sketch_cmp(2000L)

  expect_gte(res_300$ari, 0.85)
  expect_identical(res_300$grade, "HIGH")
  expect_gte(res_300$nmi, 0.85)
  expect_gte(res_300$embedding_dist_spearman, 0.90)

  expect_gte(res_1000$ari, 0.85)
  expect_identical(res_1000$grade, "HIGH")
  expect_gte(res_1000$embedding_dist_spearman, 0.90)

  # Finite-population 95% error bounds strictly shrink as n_sketch increases and hit 0 at full
  expect_gt(res_300$max_proportion_se_95, res_1000$max_proportion_se_95)
  expect_gt(res_1000$max_proportion_se_95, res_2000$max_proportion_se_95)
  expect_equal(res_2000$max_proportion_se_95, 0.0)

  expect_gt(res_300$min_detectable_prevalence_95, res_1000$min_detectable_prevalence_95)
  expect_gt(res_1000$min_detectable_prevalence_95, res_2000$min_detectable_prevalence_95)
  expect_equal(res_2000$min_detectable_prevalence_95, 0.0)

  # Rare cluster recall computed (50/2000 = 2.5% < 5%)
  expect_false(is.na(res_1000$rare_cluster_recall))
  expect_equal(res_1000$rare_cluster_recall, 1.0)
})

test_that("ts_sketch_disclosure_badge emits accurate FR and EN disclosure strings", {
  fid <- list(ari = 0.912, grade = "HIGH")
  b_fr <- ts_sketch_disclosure_badge(1000L, 10000L, fidelity = fid, lang = "fr")
  expect_true(b_fr$is_subsampled)
  expect_equal(b_fr$sampling_fraction, 0.1)
  expect_match(b_fr$text, "1000/10000", fixed = TRUE)
  expect_match(b_fr$text, "95%", fixed = TRUE)
  expect_match(b_fr$text, "ARI=0.912", fixed = TRUE)

  b_en <- ts_sketch_disclosure_badge(1000L, 10000L, fidelity = fid, lang = "en")
  expect_true(b_en$is_subsampled)
  expect_match(b_en$text, "Subsampled (Sketch): 1000/10000", fixed = TRUE)
  expect_match(b_en$text, "ARI=0.912", fixed = TRUE)

  b_full <- ts_sketch_disclosure_badge(5000L, 5000L, lang = "en")
  expect_false(b_full$is_subsampled)
  expect_equal(b_full$max_proportion_se_95, 0.0)
  expect_equal(b_full$min_detectable_prevalence_95, 0.0)
})
