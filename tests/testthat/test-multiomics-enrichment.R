source_project_file("tools/pkg_skeleton/R/multiomics_enrichment.R")

test_that("ts_enrichit_available detects enrichit in R 4.6", {
  expect_true(ts_enrichit_available())
})

test_that("ts_multiomics_extract_signals and aggregate_omics work end-to-end", {
  bulk_df <- data.frame(
    gene = c("TP53", "EGFR", "MYC", "CD3D", "MS4A1"),
    log2FoldChange = c(2.4, -1.9, 1.5, 0.8, -0.4),
    padj = c(1e-5, 2e-4, 0.01, 0.04, 0.5),
    stringsAsFactors = FALSE
  )
  sc_df <- data.frame(
    gene = c("TP53", "EGFR", "MYC", "NKG7"),
    avg_log2FC = c(1.8, -1.2, -0.9, 2.1),
    p_val_adj = c(1e-6, 5e-3, 0.02, 1e-4),
    stringsAsFactors = FALSE
  )
  sp_mat <- Matrix::Matrix(
    matrix(c(10, 2, 5, 8, 9, 1, 4, 7), nrow = 4, ncol = 2),
    sparse = TRUE
  )
  rownames(sp_mat) <- c("TP53", "EGFR", "MYC", "CD3D")
  colnames(sp_mat) <- c("S1", "S2")

  sigs <- ts_multiomics_extract_signals(bulk_df, sc_df, sp_mat, input_mode = "signed_score")
  expect_setequal(names(sigs), c("Bulk", "SingleCell", "Spatial"))

  agg <- ts_multiomics_aggregate_omics(sigs, method = "mean", input_mode = "signed_score", conflict_policy = "penalty")
  expect_s3_class(agg$table, "data.frame")
  expect_true(all(c("gene", "meta_score", "n_modalities", "concordant") %in% names(agg$table)))
  expect_true("TP53" %in% agg$table$gene)
  tp53_row <- agg$table[agg$table$gene == "TP53", ]
  expect_equal(tp53_row$n_modalities, 3L)
  expect_true(tp53_row$concordant)

  sigs_p <- ts_multiomics_extract_signals(bulk_df, sc_df, sp_mat, input_mode = "pvalue")
  agg_p <- ts_multiomics_aggregate_omics(sigs_p, method = "fisher", input_mode = "pvalue")
  expect_true(all(is.finite(agg_p$table$meta_pvalue)))
  expect_equal(agg_p$method, "fisher")

  p <- ts_multiomics_plot_consensus(agg, top_n = 5L)
  expect_s3_class(p, "ggplot")
})
