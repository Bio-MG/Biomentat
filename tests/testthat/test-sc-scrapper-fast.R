source_project_file("tools/pkg_skeleton/R/sc_scrapper_fast.R")

test_that("ts_scrapper_available detects scrapper in R 4.6", {
  expect_true(ts_scrapper_available())
})

test_that("ts_sc_scrapper_markers scores Seurat clusters rapidly", {
  set.seed(42)
  mat <- Matrix::Matrix(matrix(rpois(80 * 30, lambda = 1.5), nrow = 80, ncol = 30), sparse = TRUE)
  rownames(mat) <- c("MT-CO1", "MT-ND1", paste0("GENE", seq_len(78)))
  colnames(mat) <- paste0("CELL", seq_len(30))
  mat[3:8, 1:10] <- mat[3:8, 1:10] + 12
  mat[9:14, 11:20] <- mat[9:14, 11:20] + 12

  obj <- SeuratObject::CreateSeuratObject(counts = mat)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$seurat_clusters <- factor(rep(c("C0", "C1", "C2"), each = 10))
  Seurat::Idents(obj) <- obj$seurat_clusters

  mk <- ts_sc_scrapper_markers(obj, group_col = "seurat_clusters",
                               min_pct = 0.1, logfc_threshold = 0.25, only_pos = TRUE)
  expect_s3_class(mk, "data.frame")
  expect_true(nrow(mk) > 0L)
  expect_true(all(c("gene", "cluster", "avg_log2FC", "pct.1", "pct.2", "auc", "cohens_d") %in% names(mk)))
  expect_true(all(mk$avg_log2FC >= 0.25))
  expect_true(any(mk$gene %in% paste0("GENE", 1:12)))
})

test_that("ts_sc_scrapper_qc computes sum, detected, and mito_pct", {
  set.seed(7)
  mat <- Matrix::Matrix(matrix(rpois(50 * 15, lambda = 3), nrow = 50, ncol = 15), sparse = TRUE)
  rownames(mat) <- c("MT-CO1", "MT-ATP6", paste0("G", seq_len(48)))
  colnames(mat) <- paste0("C", seq_len(15))

  qc <- ts_sc_scrapper_qc(mat)
  expect_s3_class(qc, "data.frame")
  expect_equal(nrow(qc), 15L)
  expect_true(all(c("cell", "sum", "detected", "mito_pct", "keep") %in% names(qc)))
  expect_true(all(qc$sum > 0))
  expect_true(all(qc$mito_pct >= 0))
})
