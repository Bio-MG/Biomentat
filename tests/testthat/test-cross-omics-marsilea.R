test_that("F-05 Marsilea builds cross-omics matrix across Bulk + SC + Spatial", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")

  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/cross_omics_marsilea_heatmap.R"))

  set.seed(42)
  genes <- paste0("Gene", 1:12)
  bulk_vst <- matrix(rnorm(12 * 4, mean = 6, sd = 1.5), nrow = 12,
                     dimnames = list(genes, c("Mock1", "Mock2", "Treat1", "Treat2")))
  bulk_de <- data.frame(
    gene = tolower(genes), # test case-insensitive match
    log2FoldChange = seq(-2.2, 2.2, length.out = 12),
    padj = c(1e-6, 1e-4, 0.002, 0.01, 0.04, 0.1, 0.2, 0.5, 0.8, 0.9, 0.001, 1e-5),
    stringsAsFactors = FALSE
  )

  # Minimal Seurat objects for SC and Spatial
  sc_counts <- Matrix::Matrix(rpois(12 * 20, lambda = 4), nrow = 12, sparse = TRUE,
                              dimnames = list(genes, paste0("cell", 1:20)))
  sc_obj <- SeuratObject::CreateSeuratObject(counts = sc_counts)
  sc_obj[["RNA"]] <- SeuratObject::SetAssayData(sc_obj[["RNA"]], layer = "data",
                                               new.data = log1p(sc_counts))
  sc_obj$seurat_clusters <- rep(c("0", "1"), each = 10)

  sp_counts <- Matrix::Matrix(rpois(12 * 16, lambda = 3), nrow = 12, sparse = TRUE,
                              dimnames = list(genes, paste0("spot", 1:16)))
  sp_sk <- SeuratObject::CreateSeuratObject(counts = sp_counts)
  sp_sk[["RNA"]] <- SeuratObject::SetAssayData(sp_sk[["RNA"]], layer = "data",
                                              new.data = log1p(sp_counts))
  sp_sk$seurat_clusters <- rep(c("NicheA", "NicheB"), each = 8)
  spatial_obj <- list(sketch = sp_sk)

  bundle <- build_cross_omics_marsilea_matrix(
    sc_obj = sc_obj,
    spatial_obj = spatial_obj,
    bulk_de_df = bulk_de,
    bulk_vst = bulk_vst,
    max_genes = 10L
  )

  expect_type(bundle, "list")
  expect_true(is.matrix(bundle$mat))
  expect_equal(bundle$n_genes, 10L)
  expect_equal(sort(bundle$modalities_used), c("Bulk", "Single-Cell", "Spatial"))
  expect_true(all(bundle$mat >= -2.5 & bundle$mat <= 2.5, na.rm = TRUE))
  expect_equal(nrow(bundle$row_tracks), 10L)
  expect_true(all(is.finite(bundle$row_tracks$bulk_lfc)))
  expect_true(all(is.finite(bundle$row_tracks$sc_pct_expr)))
  expect_true(all(is.finite(bundle$row_tracks$spatial_mean)))

  ht <- plot_cross_omics_marsilea_heatmap(
    bundle,
    tracks = c("bulk_lfc", "bulk_padj", "sc_pct", "spatial_mean"),
    cluster_rows = TRUE
  )
  expect_s4_class(ht, "Heatmap")
})

test_that("F-05 Marsilea handles single-modality DE-only and empty inputs gracefully", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")

  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/cross_omics_marsilea_heatmap.R"))

  expect_null(build_cross_omics_marsilea_matrix())
  expect_null(plot_cross_omics_marsilea_heatmap(NULL))

  de_only <- data.frame(
    gene = c("TP53", "EGFR", "MYC"),
    logFC = c(1.8, -2.1, 0.9),
    FDR = c(1e-4, 1e-5, 0.03),
    stringsAsFactors = FALSE
  )
  b1 <- build_cross_omics_marsilea_matrix(bulk_de_df = de_only, max_genes = 10L)
  expect_equal(b1$modalities_used, "Bulk")
  expect_equal(b1$n_genes, 3L)
  expect_equal(b1$n_cols, 1L)
  ht1 <- plot_cross_omics_marsilea_heatmap(b1, tracks = "bulk_lfc")
  expect_s4_class(ht1, "Heatmap")
})
