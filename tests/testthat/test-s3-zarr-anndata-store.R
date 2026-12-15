# =============================================================================
# tests/testthat/test-s3-zarr-anndata-store.R — S3 Zarr / AnnData / Parquet
# =============================================================================

.s3_root <- ts_project_root()
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/sc_zarr_anndata_store.R")

.s3_make_test_seurat <- function() {
  set.seed(42)
  counts <- Matrix::Matrix(rpois(300, lambda = 3), nrow = 15, ncol = 20, sparse = TRUE)
  rownames(counts) <- paste0("Gene", seq_len(15))
  colnames(counts) <- paste0("Cell", seq_len(20))
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu$cluster <- factor(rep(c("C0", "C1"), each = 10))

  pca_emb <- matrix(rnorm(20 * 5), nrow = 20, ncol = 5)
  rownames(pca_emb) <- colnames(seu)
  colnames(pca_emb) <- paste0("PC_", seq_len(5))
  seu[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = pca_emb, key = "PC_", assay = "RNA")

  umap_emb <- matrix(rnorm(20 * 2), nrow = 20, ncol = 2)
  rownames(umap_emb) <- colnames(seu)
  colnames(umap_emb) <- paste0("UMAP_", seq_len(2))
  seu[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = umap_emb, key = "UMAP_", assay = "RNA")
  seu
}

test_that("ts_export_s3_store exports manifest, h5ad, zarr, obs.parquet and obsm parquets", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("arrow")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_export_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  res <- ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)
  expect_true(isTRUE(res$ok))
  expect_identical(res$n_cells, 20L)
  expect_identical(res$n_genes, 15L)
  expect_true(file.exists(res$manifest_path))
  expect_true(file.exists(res$h5ad_path))
  expect_true(dir.exists(res$zarr_path))
  expect_true(file.exists(res$obs_parquet))
  expect_true(file.exists(file.path(out_dir, "obsm", "pca.parquet")))
  expect_true(file.exists(file.path(out_dir, "obsm", "umap.parquet")))

  man <- jsonlite::read_json(res$manifest_path, simplifyVector = TRUE)
  expect_identical(man$contract, "biomentat-s3-store/v1")
  expect_identical(as.integer(man$n_cells), 20L)
  expect_identical(as.integer(man$n_genes), 15L)
  expect_true(all(c("h5ad", "zarr") %in% man$formats))
})

test_that("ts_inspect_s3_store inspects S3 dir, standalone .zarr, and standalone .h5ad", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("arrow")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_inspect_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  res <- ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)

  insp_dir <- ts_inspect_s3_store(out_dir)
  expect_true(isTRUE(insp_dir$ok))
  expect_identical(insp_dir$store_type, "s3_dir")
  expect_identical(insp_dir$n_cells, 20L)
  expect_identical(insp_dir$n_genes, 15L)
  expect_true("cluster" %in% insp_dir$obs_cols)
  expect_true(all(c("pca", "umap") %in% insp_dir$reductions))
  expect_true(all(c("zarr", "h5ad", "parquet") %in% insp_dir$formats))

  insp_zarr <- ts_inspect_s3_store(res$zarr_path)
  expect_true(isTRUE(insp_zarr$ok))
  expect_identical(insp_zarr$store_type, "zarr")
  expect_identical(insp_zarr$n_cells, 20L)
  expect_identical(insp_zarr$n_genes, 15L)

  insp_h5ad <- ts_inspect_s3_store(res$h5ad_path)
  expect_true(isTRUE(insp_h5ad$ok))
  expect_identical(insp_h5ad$store_type, "h5ad")
  expect_identical(insp_h5ad$n_cells, 20L)
  expect_identical(insp_h5ad$n_genes, 15L)
})

test_that("ts_read_s3_slice reads obs, embeddings, and single gene slices accurately", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("arrow")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_slice_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)

  obs_slice <- ts_read_s3_slice(out_dir, what = "obs")
  expect_s3_class(obs_slice, "data.frame")
  expect_identical(nrow(obs_slice), 20L)
  expect_identical(as.character(obs_slice$cluster), as.character(seu$cluster))

  umap_slice <- ts_read_s3_slice(out_dir, what = "embedding", name = "umap")
  expect_true(is.matrix(umap_slice))
  expect_identical(dim(umap_slice), c(20L, 2L))
  expect_equal(unname(umap_slice), unname(SeuratObject::Embeddings(seu, "umap")), tolerance = 1e-6)

  g_slice <- ts_read_s3_slice(out_dir, what = "gene", name = "Gene3")
  expect_true(is.numeric(g_slice))
  expect_identical(length(g_slice), 20L)
  expect_identical(names(g_slice), colnames(seu))

  expect_error(ts_read_s3_slice(out_dir, what = "gene", name = "MISSING_GENE_XYZ"))
  expect_error(ts_read_s3_slice(out_dir, what = "embedding", name = "missing_red"))
})

test_that("ts_import_s3_store round-trips zarr and h5ad back into Seurat", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("arrow")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_import_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)

  rt_zarr <- ts_import_s3_store(out_dir, prefer = "zarr")
  expect_s4_class(rt_zarr, "Seurat")
  expect_identical(as.integer(ncol(rt_zarr)), 20L)
  expect_identical(as.integer(nrow(rt_zarr)), 15L)
  expect_true(all(c("pca", "umap") %in% SeuratObject::Reductions(rt_zarr)))
  expect_true("cluster" %in% colnames(rt_zarr@meta.data))

  rt_h5ad <- ts_import_s3_store(out_dir, prefer = "h5ad")
  expect_s4_class(rt_h5ad, "Seurat")
  expect_identical(as.integer(ncol(rt_h5ad)), 20L)
  expect_identical(as.integer(nrow(rt_h5ad)), 15L)
  expect_true(all(c("pca", "umap") %in% SeuratObject::Reductions(rt_h5ad)))
})

test_that("mod_sc.R exposes S3 interchange format selector and zip download handler", {
  sc_path <- file.path(.s3_root, "modules", "sc", "mod_sc.R")
  txt <- paste(readLines(sc_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("sc_s3_format", txt, fixed = TRUE))
  expect_true(grepl("dl_sc_s3_store", txt, fixed = TRUE))
  expect_true(grepl("ts_export_s3_store", txt, fixed = TRUE))
})
