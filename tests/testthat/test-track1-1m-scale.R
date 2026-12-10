# =============================================================================
# test-track1-1m-scale.R — Unit tests for Track 1 Pure-R 1M+ Scale (S4/C1/S2/D1)
# =============================================================================

skip_if_not_installed("SeuratObject")
skip_if_not_installed("Seurat")
suppressPackageStartupMessages(library(SeuratObject))

.root <- if (exists("ts_project_root", mode = "function")) ts_project_root() else "."
for (.f in c("defaults.R", "thresholds.R", "capability_registry.R", "theme.R", "sc_bpcells.R", "sc_plotting.R")) {
  .p <- file.path(.root, "tools", "pkg_skeleton", "R", .f)
  if (file.exists(.p)) source(.p, local = FALSE)
}

.make_tiny_seurat <- function(n_genes = 60L, n_cells = 40L, seed = 42L) {
  set.seed(seed)
  mat <- Matrix::rsparsematrix(n_genes, n_cells, density = 0.25)
  mat@x <- abs(round(mat@x * 10)) + 1
  rownames(mat) <- paste0("Gene", seq_len(n_genes))
  colnames(mat) <- paste0("Cell", seq_len(n_cells))
  SeuratObject::CreateSeuratObject(counts = methods::as(mat, "CsparseMatrix"))
}

test_that("S4 ts_resolve_bpcells_auto respects count ceiling and RAM budget", {
  expect_identical(TS_BPCELLS_AUTO_THRESHOLD, 100000L)
  res_hi <- ts_resolve_bpcells_auto(n_cells = 110000L, n_genes = 30000L, available_ram_mb = 64000)
  expect_true(res_hi$use_bpcells)
  expect_true(grepl("cell_count", res_hi$reason))

  res_ram <- ts_resolve_bpcells_auto(n_cells = 80000L, n_genes = 35000L, available_ram_mb = 1000, ram_fraction = 0.25)
  expect_true(res_ram$use_bpcells)
  expect_true(grepl("ram_budget", res_ram$reason))

  res_ok <- ts_resolve_bpcells_auto(n_cells = 10000L, n_genes = 20000L, available_ram_mb = 32000)
  expect_false(res_ok$use_bpcells)
  expect_identical(res_ok$reason, "in_memory_within_budget")
})

test_that("S2 & C1 BPCells gene-major store + native svds PCA work end-to-end", {
  skip_if_not_installed("BPCells")
  obj <- .make_tiny_seurat(n_genes = 80L, n_cells = 50L)
  bp_dir <- tempfile("test_bp_s2_")
  on.exit(unlink(c(bp_dir, paste0(bp_dir, "_genemajor")), recursive = TRUE), add = TRUE)

  conv <- convert_seurat_to_bpcells(obj, dir = bp_dir, create_gene_major = TRUE)
  expect_false(conv$already_disk)
  expect_true(dir.exists(conv$gene_major_dir))
  expect_identical(conv$object@misc$bpcells_gene_major_dir, conv$gene_major_dir)

  gv <- bpcells_fetch_gene_vector(conv$object, "Gene1", layer = "counts")
  expect_length(gv, 50L)
  expect_identical(names(gv), colnames(conv$object))

  obj_norm <- Seurat::NormalizeData(conv$object, verbose = FALSE)
  obj_norm <- Seurat::FindVariableFeatures(obj_norm, selection.method = "vst", nfeatures = 40L, verbose = FALSE)
  obj_pca  <- run_bpcells_svds_pca(obj_norm, npcs = 10L)

  expect_true("pca" %in% SeuratObject::Reductions(obj_pca))
  emb <- SeuratObject::Embeddings(obj_pca, "pca")
  expect_identical(dim(emb), c(50L, 10L))
  expect_true(all(is.finite(emb)))
})

test_that("D1 scattermore raster threshold and ggplot builder work with ragg", {
  skip_if_not_installed("scattermore")
  skip_if_not_installed("ragg")

  expect_false(sc_use_scattermore_raster(10000L, threshold = 50000L))
  expect_true(sc_use_scattermore_raster(100000L, threshold = 50000L))

  df <- data.frame(x = stats::rnorm(200), y = stats::rnorm(200), expr = stats::runif(200))
  p <- sc_render_scattermore_plot(df, color_col = "expr", title = "D1 Test", pixels = c(256L, 256L))
  expect_s3_class(p, "ggplot")

  png_file <- tempfile(fileext = ".png")
  on.exit(unlink(png_file), add = TRUE)
  ragg::agg_png(png_file, width = 256L, height = 256L)
  print(p)
  grDevices::dev.off()
  expect_true(file.exists(png_file) && file.info(png_file)$size > 500)
})
