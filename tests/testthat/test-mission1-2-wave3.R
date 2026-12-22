# =============================================================================
# test-mission1-2-wave3.R — Mission 1 & 2 Wave 3 Verification Tests
# =============================================================================

test_that("sc_parse_resolution_ladder parses, filters, deduplicates, and falls back", {
  root <- ts_project_root()
  source(file.path(root, "tools/pkg_skeleton/R/sc_pipeline.R"), local = TRUE, encoding = "UTF-8")

  expect_equal(sc_parse_resolution_ladder("1.2, 0.2; 0.5  0.2 0.8"), c(0.2, 0.5, 0.8, 1.2))
  expect_equal(sc_parse_resolution_ladder("0, -1, 9, abc"), 0.5)
  expect_equal(sc_parse_resolution_ladder("", fallback = c(0.2, 0.6)), c(0.2, 0.6))
  expect_equal(sc_parse_resolution_ladder(c(1.0, 0.3, 0.3)), c(0.3, 1.0))
})

test_that("sc_compute_layout_quality returns exact bounds for identical and scrambled embeddings", {
  root <- ts_project_root()
  source(file.path(root, "tools/pkg_skeleton/R/sc_pipeline.R"), local = TRUE, encoding = "UTF-8")

  set.seed(123L)
  hi <- matrix(stats::rnorm(60L * 5L), nrow = 60L, ncol = 5L)
  # Identical projection -> perfect neighborhood preservation
  lq_same <- sc_compute_layout_quality(hi, hi[, 1:5], k = 8L, max_cells = 100L)
  expect_equal(lq_same$kept, 1, tolerance = 1e-12)
  expect_equal(lq_same$torn, 0, tolerance = 1e-12)
  expect_equal(lq_same$crushed, 0, tolerance = 1e-12)
  expect_equal(lq_same$trustworthiness, 1, tolerance = 1e-12)
  expect_equal(lq_same$continuity, 1, tolerance = 1e-12)

  # Scrambled 2D embedding -> degraded neighborhood preservation
  lo_rand <- matrix(stats::rnorm(60L * 2L), nrow = 60L, ncol = 2L)
  lq_rand <- sc_compute_layout_quality(hi, lo_rand, k = 8L, max_cells = 100L)
  expect_lt(lq_rand$kept, 0.5)
  expect_gt(lq_rand$torn, 0.5)
  expect_equal(lq_rand$kept + lq_rand$torn, 1, tolerance = 1e-12)
  expect_true(lq_rand$trustworthiness >= 0 && lq_rand$trustworthiness <= 1)
  expect_true(lq_rand$continuity >= 0 && lq_rand$continuity <= 1)

  # Deterministic subsampling restores .Random.seed
  set.seed(777L)
  seed_before <- get(".Random.seed", envir = globalenv())
  lq_sub <- sc_compute_layout_quality(hi, lo_rand, k = 6L, max_cells = 30L, seed = 99L)
  seed_after <- get(".Random.seed", envir = globalenv())
  expect_equal(lq_sub$n_eval, 30L)
  expect_equal(lq_sub$n_total, 60L)
  expect_identical(seed_before, seed_after)
})

test_that("WebGL2 density ink mode and D shortcut are wired in JS assets", {
  root <- ts_project_root()
  gl_js <- paste(readLines(file.path(root, "www/js/biomentat_webgl2_scatter.js"),
                           encoding = "UTF-8", warn = FALSE), collapse = "\n")
  sh_js <- paste(readLines(file.path(root, "www/js/biomentat_shortcuts.js"),
                           encoding = "UTF-8", warn = FALSE), collapse = "\n")

  expect_match(gl_js, "u_densityMode", fixed = TRUE)
  expect_match(gl_js, "data-bmnt-density", fixed = TRUE)
  expect_match(gl_js, "biomentat:toggle-density", fixed = TRUE)
  expect_match(gl_js, "toggleDensity", fixed = TRUE)
  expect_match(sh_js, "biomentat:toggle-density", fixed = TRUE)
  expect_match(sh_js, 'key: "D"', fixed = TRUE)
})

test_that("WebGL2 density ink stays visible on light background and HUD toolbar never overlaps legend", {
  root <- ts_project_root()
  gl_js <- paste(readLines(file.path(root, "www/js/biomentat_webgl2_scatter.js"),
                           encoding = "UTF-8", warn = FALSE), collapse = "\n")

  # Additive blending on a near-white canvas washes colored points out to white:
  # additive is valid on dark only; light must use standard alpha compositing.
  expect_match(gl_js, "gl.blendFunc(gl.SRC_ALPHA, dark ? gl.ONE : gl.ONE_MINUS_SRC_ALPHA)", fixed = TRUE)
  expect_match(gl_js, "0.36 * g", fixed = TRUE)

  # Toolbar wraps inside the space left of the 196px legend, never under it.
  expect_match(gl_js, "flex-wrap: wrap;", fixed = TRUE)
  expect_match(gl_js, "right: 214px;", fixed = TRUE)
  expect_match(gl_js, 'state.legendOpen ? "214px" : "10px"', fixed = TRUE)
})

test_that("WGCNA and SC Communication GraphML/SIF exporters produce valid outputs", {
  skip_if_not_installed("igraph")
  root <- ts_project_root()
  source(file.path(root, "modules/bulk/mod_bulk_network_export.R"), local = TRUE, encoding = "UTF-8")

  # WGCNA mock
  md <- list(colors = stats::setNames(c("blue", "blue", "turquoise", "grey"),
                                      c("TP53", "MDM2", "CD3D", "GAPDH")))
  tc <- list(cor = matrix(c(0.65, -0.1, 0.42), nrow = 3L, ncol = 1L,
                          dimnames = list(c("MEblue", "MEturquoise", "MEgrey"), c("Age"))))

  f_w_gml <- tempfile(fileext = ".graphml")
  f_w_sif <- tempfile(fileext = ".sif")
  on.exit(unlink(c(f_w_gml, f_w_sif)), add = TRUE)

  write_wgcna_network_graphml(md, f_w_gml, trait_cor = tc)
  write_wgcna_network_sif(md, f_w_sif, trait_cor = tc)
  expect_true(file.exists(f_w_gml) && file.size(f_w_gml) > 100)
  g_w <- igraph::read_graph(f_w_gml, format = "graphml")
  expect_false(igraph::is_directed(g_w))
  expect_true("TP53" %in% igraph::V(g_w)$name)
  expect_true("trait:Age" %in% igraph::V(g_w)$name)

  sif_w <- readLines(f_w_sif, encoding = "UTF-8")
  expect_true(any(grepl("TP53\tbelongs_to\tMEblue", sif_w, fixed = TRUE)))
  expect_true(any(grepl("MEblue\tcorrelated_with\ttrait:Age", sif_w, fixed = TRUE)))

  # SC Communication mock
  ccc <- data.frame(
    source   = c("T_cell", "Macrophage"),
    target   = c("B_cell", "T_cell"),
    ligand   = c("CD40LG", "CCL5"),
    receptor = c("CD40", "CCR5"),
    pathway  = c("CD40", "CCL"),
    prob     = c(0.45, 0.32),
    pval     = c(0.01, 0.02),
    stringsAsFactors = FALSE
  )
  f_c_gml <- tempfile(fileext = ".graphml")
  f_c_sif <- tempfile(fileext = ".sif")
  on.exit(unlink(c(f_c_gml, f_c_sif)), add = TRUE)

  write_sc_comm_graphml(ccc, f_c_gml)
  write_sc_comm_sif(ccc, f_c_sif)
  expect_true(file.exists(f_c_gml) && file.size(f_c_gml) > 100)
  g_c <- igraph::read_graph(f_c_gml, format = "graphml")
  expect_true(igraph::is_directed(g_c))
  expect_equal(igraph::ecount(g_c), 2L)

  sif_c <- readLines(f_c_sif, encoding = "UTF-8")
  expect_equal(sif_c[1L], "T_cell\tCD40LG_CD40\tB_cell")
  expect_equal(sif_c[2L], "Macrophage\tCCL5_CCR5\tT_cell")
})

test_that("ts_write_parquet_safe writes readable parquet when nanoparquet or arrow is installed", {
  skip_if_not(requireNamespace("nanoparquet", quietly = TRUE) ||
              requireNamespace("arrow", quietly = TRUE),
              "Neither nanoparquet nor arrow installed")
  root <- ts_project_root()
  source(file.path(root, "modules/bulk/mod_bulk_network_export.R"), local = TRUE, encoding = "UTF-8")

  df <- data.frame(gene = c("TP53", "EGFR"), log2FC = c(2.1, -1.4), padj = c(0.001, 0.02),
                   stringsAsFactors = FALSE)
  f_pq <- tempfile(fileext = ".parquet")
  on.exit(unlink(f_pq), add = TRUE)
  ts_write_parquet_safe(df, f_pq)
  expect_true(file.exists(f_pq) && file.size(f_pq) > 20)
  df_in <- if (requireNamespace("nanoparquet", quietly = TRUE)) {
    as.data.frame(nanoparquet::read_parquet(f_pq))
  } else {
    as.data.frame(arrow::read_parquet(f_pq))
  }
  expect_equal(nrow(df_in), 2L)
  expect_equal(df_in$gene, c("TP53", "EGFR"))
})

test_that("Wave 3 UI/server export and diagnostic hooks are wired across all modules", {
  root <- ts_project_root()
  read_txt <- function(rel) paste(readLines(file.path(root, rel), encoding = "UTF-8", warn = FALSE), collapse = "\n")

  pip <- read_txt("modules/sc/mod_sc_pipeline.R")
  expect_match(pip, "clust_res_ladder", fixed = TRUE)
  expect_match(pip, "run_res_ladder", fixed = TRUE)
  expect_match(pip, "run_layout_quality", fixed = TRUE)
  expect_match(pip, "layout_quality_badge", fixed = TRUE)

  wgc <- read_txt("modules/bulk/mod_bulk_wgcna.R")
  expect_match(wgc, "dl_wgcna_graphml", fixed = TRUE)
  expect_match(wgc, "dl_wgcna_sif", fixed = TRUE)

  ccc <- read_txt("modules/sc/mod_sc_communication.R")
  expect_equal(length(gregexpr('output\\$dl_comm_graphml', ccc)[[1L]]), 1L)
  expect_equal(length(gregexpr('output\\$dl_comm_sif', ccc)[[1L]]), 1L)

  xo <- read_txt("modules/session/mod_cross_omics_hub.R")
  expect_match(xo, "conc_alluvial_png_dl", fixed = TRUE)
  expect_match(xo, "conc_marsilea_png_dl", fixed = TRUE)
  expect_match(xo, "conc_me_png_dl", fixed = TRUE)
  expect_match(xo, "conc_me_dl_parquet", fixed = TRUE)

  pb <- read_txt("modules/sc/mod_sc_pseudobulk.R")
  expect_match(pb, "dl_pb_parquet", fixed = TRUE)

  sn <- read_txt("modules/spatial/mod_spatial_niche.R")
  expect_match(sn, "dl_niche_comp_png", fixed = TRUE)
  expect_match(sn, "dl_enrichment_png", fixed = TRUE)
  expect_match(sn, "dl_ripley_png", fixed = TRUE)
  expect_match(sn, "dl_voyager_png", fixed = TRUE)

  slr <- read_txt("modules/spatial/mod_spatial_lr.R")
  expect_match(slr, "dl_lr_spot_png", fixed = TRUE)
  expect_match(slr, "dl_lr_hist_png", fixed = TRUE)
})
