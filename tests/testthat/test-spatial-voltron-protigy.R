# =============================================================================
# tests/testthat/test-spatial-voltron-protigy.R
# Pure-R tests for VoltRon Spatial Registration + ProTIGY v2 Multi-Layer Stack
# + Docker BH-01 / BK-85 BPCells RemoteSha verification
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "spatial_voltron_protigy.R"))
})

test_that("VoltRon ts_spatial_estimate_affine recovers exact 2D affine transform (n >= 3)", {
  src <- data.frame(x = c(0, 10, 0, 10), y = c(0, 0, 10, 10))
  # Apply rotation + scale + translation: x' = 1.2*x - 0.5*y + 15, y' = 0.5*x + 1.1*y - 8
  dst <- data.frame(
    x = 1.2 * src$x - 0.5 * src$y + 15,
    y = 0.5 * src$x + 1.1 * src$y - 8
  )
  fit <- ts_spatial_estimate_affine(src, dst)
  expect_equal(fit$method, "affine_ls")
  expect_equal(fit$n_landmarks, 4L)
  expect_lt(fit$rmse, 1e-6)
  expect_equal(unname(fit$affine_matrix[1, ]), c(1.2, -0.5, 15), tolerance = 1e-6)
  expect_equal(unname(fit$affine_matrix[2, ]), c(0.5, 1.1, -8), tolerance = 1e-6)
})

test_that("VoltRon ts_spatial_estimate_affine supports 2-point similarity Procrustes", {
  src <- data.frame(x = c(0, 10), y = c(0, 0))
  # 90 deg rotation + scale 2 + translation (5, 10) -> (0,0)->(5,10), (10,0)->(5,30)
  dst <- data.frame(x = c(5, 5), y = c(10, 30))
  fit <- ts_spatial_estimate_affine(src, dst)
  expect_equal(fit$method, "similarity_procrustes")
  expect_equal(fit$n_landmarks, 2L)
  expect_lt(fit$rmse, 1e-6)
})

test_that("VoltRon ts_spatial_estimate_affine rejects < 2 or collinear landmarks", {
  expect_error(
    ts_spatial_estimate_affine(data.frame(x = 1, y = 1), data.frame(x = 2, y = 2)),
    "Au moins 2"
  )
  expect_error(
    ts_spatial_estimate_affine(
      data.frame(x = c(0, 1, 2), y = c(0, 1, 2)),
      data.frame(x = c(0, 1, 2), y = c(0, 2, 4))
    ),
    "colineaires"
  )
})

test_that("VoltRon ts_spatial_register_slices produces registered coords and overlay", {
  ref_c <- data.frame(id = paste0("r", 1:5), x = c(0, 10, 0, 10, 5), y = c(0, 0, 10, 10, 5))
  qry_c <- data.frame(id = paste0("q", 1:5), x = c(0, 5, 0, 5, 2.5), y = c(0, 0, 5, 5, 2.5))
  src_lm <- data.frame(x = c(0, 5, 0), y = c(0, 0, 5))
  dst_lm <- data.frame(x = c(0, 10, 0), y = c(0, 0, 10))
  reg <- ts_spatial_register_slices(ref_c, qry_c, src_lm, dst_lm)
  expect_lt(reg$fit$rmse, 1e-6)
  expect_equal(reg$registered_query$x_reg, ref_c$x, tolerance = 1e-6)
  expect_equal(reg$registered_query$y_reg, ref_c$y, tolerance = 1e-6)
  expect_equal(nrow(reg$overlay_df), 10L)
  expect_setequal(unique(reg$overlay_df$slice), c("reference", "registered_query"))
})

test_that("ProTIGY v2 multi-layer stack aligns layers and computes cross-layer correlation", {
  spots <- paste0("spot_", 1:20)
  coords <- data.frame(id = spots, x = seq_len(20), y = seq_len(20) * 2, stringsAsFactors = FALSE)
  rna <- matrix(seq_len(60), nrow = 3, ncol = 20,
                dimnames = list(c("CD3D", "EPCAM", "MS4A1"), spots))
  # Protein layer in transposed orientation (cells x features)
  prot <- data.frame(
    CD3_ADT = as.numeric(rna["CD3D", ]) * 2.5 + 1.0,
    EPCAM_ADT = rev(as.numeric(rna["EPCAM", ])),
    row.names = spots
  )

  st <- ts_protigy_create_stack(coords)
  st <- ts_protigy_add_layer(st, "rna", rna, modality = "rna")
  st <- ts_protigy_add_layer(st, "protein", prot, modality = "protein")

  summ <- ts_protigy_layer_summary(st)
  expect_equal(nrow(summ), 2L)
  expect_equal(summ$n_cells, c(20L, 20L))
  expect_equal(summ$n_features, c(3L, 2L))

  cc <- ts_protigy_cross_layer_corr(st, "rna", "CD3D", "protein", "CD3_ADT", method = "pearson")
  expect_equal(cc$cor, 1.0, tolerance = 1e-8)
  expect_equal(cc$n_shared, 20L)
})

test_that("Docker BH-01 files and BK-85 BPCells RemoteSha pin are present", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  expect_true(file.exists(file.path(root, "docker", "Dockerfile.bh01")))
  expect_true(file.exists(file.path(root, "scripts", "verify_bh01_docker.sh")))
  lk <- jsonlite::fromJSON(file.path(root, "renv.lock"), simplifyVector = FALSE)
  expect_equal(lk[["Packages"]][["BPCells"]][["RemoteSha"]],
               "5f2a5d21a21f6e75cf3650dee8b65f6220f50a41")
})
