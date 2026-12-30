test_that("LIT-10 LISA Moran computes global I, quadrants, and plot", {
  set.seed(101)
  n <- 64L
  grid <- expand.grid(x = seq_len(8), y = seq_len(8))
  # Strong positive spatial autocorrelation
  z <- grid$x + 0.5 * grid$y + rnorm(n, sd = 0.2)
  res <- ts_compute_lisa_moran(grid$x, grid$y, z, k = 4L, n_perm = 0L)
  expect_true(is.list(res))
  expect_gt(res$global_I, 0.5)
  expect_equal(nrow(res$data), n)
  expect_true(all(c("HH", "LL") %in% as.character(res$data$quadrant)))

  p <- ts_plot_lisa_moran_cockpit(res, feature_name = "TestGene")
  expect_s3_class(p, "patchwork")

  # Permutation mode
  res_p <- ts_compute_lisa_moran(grid$x, grid$y, z, k = 4L, n_perm = 19L)
  expect_true(all(is.finite(res_p$data$p_value)))
  expect_true(all(res_p$data$p_value > 0 & res_p$data$p_value <= 1))

  # Edge case: constant vector returns NULL
  expect_null(ts_compute_lisa_moran(grid$x, grid$y, rep(1, n)))
})

test_that("LIT-10 variogram computes omnidirectional, correlogram, and anisotropy", {
  set.seed(102)
  grid <- expand.grid(x = seq_len(10), y = seq_len(10))
  z <- sin(grid$x / 2) + rnorm(nrow(grid), sd = 0.1)
  v <- ts_compute_variogram(grid$x, grid$y, z, n_bins = 8L, anisotropic = TRUE)
  expect_true(is.list(v))
  expect_true(nrow(v$omni) >= 5L)
  expect_true(is.finite(v$sill) && v$sill > 0)
  expect_true(is.finite(v$nugget) && v$nugget >= 0)
  expect_true(!is.null(v$directional) && nrow(v$directional) > 0L)
  expect_true(all(c("0° (E-W)", "90° (N-S)") %in% as.character(v$directional$sector)))

  p <- ts_plot_variogram_suite(v, feature_name = "SinWave")
  expect_s3_class(p, "patchwork")
})

test_that("LIT-11 deconvolution QC computes entropy, margin, GoF, and residual genes", {
  set.seed(103)
  n_spots <- 30L
  n_genes <- 20L
  cts <- c("Tumor", "Tcell", "Macro")
  ids <- paste0("S", seq_len(n_spots))

  sig <- matrix(abs(rnorm(n_genes * length(cts), mean = 5, sd = 2)),
                nrow = n_genes, ncol = length(cts),
                dimnames = list(paste0("G", seq_len(n_genes)), cts))
  w <- matrix(stats::runif(n_spots * length(cts)), nrow = n_spots, ncol = length(cts))
  w <- w / rowSums(w)
  colnames(w) <- cts
  props_df <- data.frame(id = ids, w, check.names = FALSE)
  coords_df <- data.frame(id = ids, x = runif(n_spots, 0, 100), y = runif(n_spots, 0, 100))

  expr <- sig %*% t(w) + matrix(rnorm(n_genes * n_spots, sd = 0.3), nrow = n_genes)
  # Inject missing-reference signal in 5 spots for G1
  expr[1L, 1:5] <- expr[1L, 1:5] + 15
  colnames(expr) <- ids

  # Fallback without expr/sig
  qc_min <- ts_compute_deconv_qc(props_df)
  expect_false(qc_min$has_gof)
  expect_false(qc_min$has_coords)
  expect_true(all(qc_min$spots$norm_entropy >= 0 & qc_min$spots$norm_entropy <= 1))
  p_min <- ts_plot_deconv_qc(qc_min)
  expect_s3_class(p_min, "patchwork")

  # Full GoF with coords, expr, sig
  qc_full <- ts_compute_deconv_qc(props_df, coords_df = coords_df, expr_mat = expr, sig_mat = sig)
  expect_true(qc_full$has_gof)
  expect_true(qc_full$has_coords)
  expect_true(!is.null(qc_full$residual_genes))
  expect_equal(qc_full$residual_genes$gene[1L], "G1")
  p_full <- ts_plot_deconv_qc(qc_full)
  expect_s3_class(p_full, "patchwork")
})

test_that("LIT-12 Cross-L(r), interface gradients, and L-R vector field work cleanly", {
  set.seed(104)
  n <- 80L
  x <- runif(n, 0, 100)
  y <- runif(n, 0, 100)
  lbl <- ifelse(x < 50, "A", "B")

  cl <- ts_compute_cross_l(x, y, lbl, type_a = "A", type_b = "B", n_radii = 8L, n_perm = 9L)
  expect_true(is.list(cl))
  expect_equal(nrow(cl$data), 8L)
  expect_true(all(is.finite(cl$data$cross_L_minus_r)))
  expect_true(all(is.finite(cl$data$csr_lo)))
  p_cl <- ts_plot_cross_l(cl)
  expect_s3_class(p_cl, "patchwork")

  # Interface gene gradients
  sdist <- x - 50
  expr <- matrix(rnorm(12 * n, sd = 0.5), nrow = 12, ncol = n,
                 dimnames = list(paste0("G", seq_len(12)), paste0("C", seq_len(n))))
  expr[1L, ] <- expr[1L, ] + exp(-((sdist)^2) / 200) * 5 # Border gene
  expr[2L, ] <- expr[2L, ] + ifelse(sdist < 0, 4, 0)     # Inside gene
  grad <- ts_compute_interface_gradients(expr, sdist, max_genes = 12L)
  expect_true(is.data.frame(grad) && nrow(grad) == 12L)
  expect_true(grad$gene[1L] %in% c("G1", "G2"))
  expect_gt(grad$r2[1L], 0.5)
  p_grad <- ts_plot_interface_gradients(grad, expr, sdist, top_n = 8L)
  expect_s3_class(p_grad, "ggplot")

  # Directional L-R vector field
  lig <- pmax(0, 100 - x) / 100
  rec <- pmax(0, x) / 100
  vf <- ts_compute_lr_vector_field(x, y, lig, rec, k = 6L, grid_n = 8L)
  expect_true(is.list(vf))
  expect_equal(nrow(vf$spots), n)
  expect_true(nrow(vf$vectors) > 0L)
  p_vf <- ts_plot_lr_vector_field(vf, pair_name = "LIG_REC")
  expect_s3_class(p_vf, "ggplot")
})
