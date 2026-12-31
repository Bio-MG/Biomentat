# =============================================================================
# tests/testthat/test-s3-zarr-anndata-store.R — S3 Zarr / AnnData / Parquet
# =============================================================================

.s3_root <- ts_project_root()
source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/sc_zarr_anndata_store.R")
source_project_file("tools/pkg_skeleton/R/sc_duckdb_query.R")

.s3_make_test_seurat <- function() {
  set.seed(42)
  counts <- Matrix::Matrix(stats::rpois(300, lambda = 3), nrow = 15, ncol = 20, sparse = TRUE)
  rownames(counts) <- paste0("Gene", seq_len(15))
  colnames(counts) <- paste0("Cell", seq_len(20))
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu$cluster <- factor(rep(c("C0", "C1"), each = 10))

  pca_emb <- matrix(stats::rnorm(20 * 5), nrow = 20, ncol = 5)
  rownames(pca_emb) <- colnames(seu)
  colnames(pca_emb) <- paste0("PC_", seq_len(5))
  seu[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = pca_emb, key = "PC_", assay = "RNA")

  umap_emb <- matrix(stats::rnorm(20 * 2), nrow = 20, ncol = 2)
  rownames(umap_emb) <- colnames(seu)
  colnames(umap_emb) <- paste0("UMAP_", seq_len(2))
  seu[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = umap_emb, key = "UMAP_", assay = "RNA")
  seu
}

test_that("ts_export_s3_store exports manifest, h5ad, zarr, obs.parquet and obsm parquets", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("nanoparquet")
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

test_that("ts_inspect_s3_store inspects S3 dir, standalone .zarr, and standalone .h5ad lazily", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("nanoparquet")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_inspect_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  res <- ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)

  insp_dir <- ts_inspect_s3_store(out_dir)
  expect_true(isTRUE(insp_dir$ok))
  expect_identical(insp_dir$store_type, "s3_dir")
  expect_identical(insp_dir$backend, "nanoparquet")
  expect_identical(insp_dir$n_cells, 20L)
  expect_identical(insp_dir$n_genes, 15L)
  expect_true("cluster" %in% insp_dir$obs_cols)
  expect_true(all(c("pca", "umap") %in% insp_dir$reductions))
  expect_true(all(c("zarr", "h5ad", "parquet") %in% insp_dir$formats))
  expect_false(isTRUE(insp_dir$has_spatial))

  insp_zarr <- ts_inspect_s3_store(res$zarr_path)
  expect_true(isTRUE(insp_zarr$ok))
  expect_identical(insp_zarr$store_type, "zarr")
  expect_identical(insp_zarr$n_cells, 20L)
  expect_identical(insp_zarr$n_genes, 15L)
  expect_true(all(c("pca", "umap") %in% insp_zarr$reductions))

  insp_h5ad <- ts_inspect_s3_store(res$h5ad_path)
  expect_true(isTRUE(insp_h5ad$ok))
  expect_identical(insp_h5ad$store_type, "h5ad")
  expect_identical(insp_h5ad$n_cells, 20L)
  expect_identical(insp_h5ad$n_genes, 15L)
  expect_true(all(c("pca", "umap") %in% insp_h5ad$reductions))
})

test_that("ts_inspect_s3_store fails honestly on corrupt manifest and respects allowed_roots", {
  bad_dir <- tempfile("s3_corrupt_")
  dir.create(bad_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(bad_dir, recursive = TRUE), add = TRUE)
  writeLines("{not valid json", file.path(bad_dir, "store_manifest.json"))

  res <- ts_inspect_s3_store(bad_dir)
  expect_false(isTRUE(res$ok))
  expect_identical(res$state, "corrupt_manifest")
  expect_match(res$error, "corrompu", ignore.case = TRUE)

  # Prefix-trap confinement test (roots-EVIL must be rejected)
  safe_root <- tempfile("s3_root_")
  evil_root <- paste0(safe_root, "-EVIL")
  dir.create(safe_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(evil_root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(c(safe_root, evil_root), recursive = TRUE), add = TRUE)
  writeLines('{"contract":"biomentat-s3-store/v1"}', file.path(evil_root, "store_manifest.json"))

  conf_bad <- ts_inspect_s3_store(evil_root, allowed_roots = safe_root)
  expect_false(isTRUE(conf_bad$ok))
  expect_identical(conf_bad$state, "path_outside_root")

  trav_bad <- ts_inspect_s3_store(file.path(safe_root, "..", basename(evil_root)), allowed_roots = safe_root)
  expect_false(isTRUE(trav_bad$ok))
  expect_identical(trav_bad$state, "path_traversal")
})

test_that("ts_read_s3_slice reads obs, embeddings, single gene, and enforces security/guardrails", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("nanoparquet")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_slice_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  res <- ts_export_s3_store(seu, out_dir = out_dir, format = "both", include_parquet = TRUE)

  obs_slice <- ts_read_s3_slice(out_dir, what = "obs")
  expect_s3_class(obs_slice, "data.frame")
  expect_identical(nrow(obs_slice), 20L)
  expect_identical(as.character(obs_slice$cluster), as.character(seu$cluster))

  # where_col / where_values pushdown + limit validation
  filt_obs <- ts_read_s3_slice(out_dir, what = "obs", columns = c("cluster"),
                               where_col = "cluster", where_values = "C1", limit = 4L)
  expect_identical(nrow(filt_obs), 4L)
  expect_true(all(filt_obs$cluster == "C1"))
  expect_error(ts_read_s3_slice(out_dir, what = "obs", limit = -1L), class = "s3_store_error")
  expect_error(ts_read_s3_slice(out_dir, what = "obs", limit = 0L), class = "s3_store_error")

  # Embedding from Parquet + standalone .h5ad (rownames MUST be preserved!)
  umap_slice <- ts_read_s3_slice(out_dir, what = "embedding", name = "umap")
  expect_true(is.matrix(umap_slice))
  expect_identical(dim(umap_slice), c(20L, 2L))
  expect_identical(rownames(umap_slice), colnames(seu))
  expect_equal(unname(umap_slice), unname(SeuratObject::Embeddings(seu, "umap")), tolerance = 1e-6)

  umap_h5 <- ts_read_s3_slice(res$h5ad_path, what = "embedding", name = "umap")
  expect_true(is.matrix(umap_h5))
  expect_identical(rownames(umap_h5), colnames(seu))
  expect_equal(unname(umap_h5), unname(SeuratObject::Embeddings(seu, "umap")), tolerance = 1e-6)

  # Regression Bug #1: path traversal name = "../obs" MUST be refused
  err_trav <- tryCatch(
    ts_read_s3_slice(out_dir, what = "embedding", name = "../obs"),
    error = function(e) e
  )
  expect_s3_class(err_trav, "s3_store_error")
  expect_identical(err_trav$state, "path_traversal")
  expect_error(ts_read_s3_slice(out_dir, what = "embedding", name = "sub/umap"), class = "s3_store_error")

  # Gene slice below cap + capacity_exceeded guard above cap
  g_slice <- ts_read_s3_slice(out_dir, what = "gene", name = "Gene3")
  expect_true(is.numeric(g_slice))
  expect_identical(length(g_slice), 20L)
  expect_identical(names(g_slice), colnames(seu))

  err_cap <- tryCatch(
    ts_read_s3_slice(out_dir, what = "gene", name = "Gene3", max_cells_in_memory = 10L),
    error = function(e) e
  )
  expect_s3_class(err_cap, "s3_store_error")
  expect_identical(err_cap$state, "capacity_exceeded")

  expect_error(ts_read_s3_slice(out_dir, what = "gene", name = "MISSING_GENE_XYZ"), class = "s3_store_error")
  expect_error(ts_read_s3_slice(out_dir, what = "embedding", name = "missing_red"), class = "s3_store_error")
})

test_that("Regression Bug #2: ts_read_s3_slice DuckDB path works on obs.parquet without cell_id", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  nocid_dir <- tempfile("s3_nocid_")
  dir.create(nocid_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(nocid_dir, recursive = TRUE), add = TRUE)
  jsonlite::write_json(list(contract = "biomentat-s3-store/v1", n_cells = 4L, n_genes = 2L),
                       file.path(nocid_dir, "store_manifest.json"), auto_unbox = TRUE)
  nanoparquet::write_parquet(
    data.frame(cluster = c("A", "B", "A", "C"), score = c(1.1, 2.2, 3.3, 4.4), stringsAsFactors = FALSE),
    file.path(nocid_dir, "obs.parquet")
  )

  sub_df <- ts_read_s3_slice(nocid_dir, what = "obs", columns = "cluster", limit = 2L)
  expect_identical(nrow(sub_df), 2L)
  expect_identical(colnames(sub_df), "cluster")

  filt_df <- ts_read_s3_slice(nocid_dir, what = "obs", columns = c("cluster", "score"),
                              where_col = "cluster", where_values = "A")
  expect_identical(nrow(filt_df), 2L)
  expect_true(all(filt_df$cluster == "A"))
})

test_that("ts_read_s3_slice what='gene' uses BPCells gene-major companion in O(1) even above cell cap", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("nanoparquet")
  seu <- .s3_make_test_seurat()
  out_dir <- tempfile("s3_gm_")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  cnt <- SeuratObject::LayerData(seu[["RNA"]], layer = "counts")
  gm_mat <- BPCells::transpose_storage_order(methods::as(cnt, "IterableMatrix"))
  BPCells::write_matrix_dir(gm_mat, file.path(out_dir, "bpcells_gene_major"), overwrite = TRUE)
  jsonlite::write_json(list(contract = "biomentat-s3-store/v1", n_cells = 20L, n_genes = 15L),
                       file.path(out_dir, "store_manifest.json"), auto_unbox = TRUE)

  insp <- ts_inspect_s3_store(out_dir)
  expect_true(isTRUE(insp$has_bpcells_gene_major))
  expect_true("bpcells_gene_major" %in% insp$formats)

  # Even with max_cells_in_memory = 5L, gene-major BPCells path succeeds without OOM
  v <- ts_read_s3_slice(out_dir, what = "gene", name = "Gene3", max_cells_in_memory = 5L)
  expect_equal(unname(v), as.numeric(cnt["Gene3", ]))
  expect_identical(names(v), colnames(seu))
})

test_that("ts_import_s3_store round-trips cleanly, drops duplicate X layer, guards Parquet-only & cell_mismatch", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("nanoparquet")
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
  # Seurat 6.0.1 duplicate "X" layer MUST be dropped while preserving counts & data
  z_lyrs <- SeuratObject::Layers(rt_zarr[["RNA"]])
  expect_true(all(c("counts", "data") %in% z_lyrs))
  expect_false("X" %in% z_lyrs)
  expect_equal(
    as.numeric(SeuratObject::LayerData(rt_zarr[["RNA"]], layer = "counts")["Gene3", ]),
    as.numeric(SeuratObject::LayerData(seu[["RNA"]], layer = "counts")["Gene3", ])
  )
  expect_identical(rt_zarr@misc$s3_store_contract, "biomentat-s3-store/v1")

  rt_h5ad <- ts_import_s3_store(out_dir, prefer = "h5ad")
  expect_s4_class(rt_h5ad, "Seurat")
  expect_false("X" %in% SeuratObject::Layers(rt_h5ad[["RNA"]]))

  # Regression Bug #4: Parquet-only S3 dir MUST raise missing_matrix (never read_h5ad(NULL))
  pq_only <- tempfile("s3_pqonly_")
  dir.create(pq_only, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(pq_only, recursive = TRUE), add = TRUE)
  file.copy(file.path(out_dir, "store_manifest.json"), file.path(pq_only, "store_manifest.json"))
  file.copy(file.path(out_dir, "obs.parquet"), file.path(pq_only, "obs.parquet"))
  err_pq <- tryCatch(ts_import_s3_store(pq_only), error = function(e) e)
  expect_s3_class(err_pq, "s3_store_error")
  expect_identical(err_pq$state, "missing_matrix")

  # Cell barcode mismatch in obsm parquet MUST raise cell_mismatch
  bad_emb_df <- data.frame(
    cell_id = paste0("WRONG_CELL_", seq_len(20)),
    EXTRA_1 = stats::rnorm(20),
    EXTRA_2 = stats::rnorm(20),
    stringsAsFactors = FALSE
  )
  nanoparquet::write_parquet(bad_emb_df, file.path(out_dir, "obsm", "extra_bad.parquet"))
  err_mm <- tryCatch(ts_import_s3_store(out_dir, prefer = "zarr"), error = function(e) e)
  expect_s3_class(err_mm, "s3_store_error")
  expect_identical(err_mm$state, "cell_mismatch")
  unlink(file.path(out_dir, "obsm", "extra_bad.parquet"))

  # Zarr-only over max_cells_in_memory cap raises capacity_exceeded
  z_only <- tempfile("s3_zonly_")
  dir.create(z_only, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(z_only, recursive = TRUE), add = TRUE)
  file.copy(file.path(out_dir, "adata.zarr"), z_only, recursive = TRUE)
  err_big <- tryCatch(
    ts_import_s3_store(file.path(z_only, "adata.zarr"), max_cells_in_memory = 10L),
    error = function(e) e
  )
  expect_s3_class(err_big, "s3_store_error")
  expect_identical(err_big$state, "capacity_exceeded")
})

test_that("mod_sc.R exposes S3 interchange format selector and zip download handler", {
  sc_path <- file.path(.s3_root, "modules", "sc", "mod_sc.R")
  txt <- paste(readLines(sc_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("sc_s3_format", txt, fixed = TRUE))
  expect_true(grepl("dl_sc_s3_store", txt, fixed = TRUE))
  expect_true(grepl("ts_export_s3_store", txt, fixed = TRUE))
})
