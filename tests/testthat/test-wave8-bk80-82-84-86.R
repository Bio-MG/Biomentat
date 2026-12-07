# =============================================================================
# test-wave8-bk80-82-84-86.R — Tests for BK-80, BK-82, BK-84, BK-86
# =============================================================================

skip_if_not_installed("SeuratObject")
skip_if_not_installed("Seurat")

.root <- if (exists("ts_project_root", mode = "function")) ts_project_root() else "."
for (.f in c("panel_bus_repro.R", "sc_qc_report.R", "cross_omics_bridge.R")) {
  .p <- file.path(.root, "tools", "pkg_skeleton", "R", .f)
  if (file.exists(.p)) source(.p, local = FALSE)
}

.make_bk_seurat <- function(n_genes = 60L, n_cells = 30L, seed = 7L) {
  set.seed(seed)
  mat <- Matrix::rsparsematrix(n_genes, n_cells, density = 0.35)
  mat@x <- abs(round(mat@x * 8)) + 1
  rownames(mat) <- c("MT-CO1", "RPL10", paste0("G", seq_len(n_genes - 2L)))
  colnames(mat) <- paste0("C", seq_len(n_cells))
  obj <- SeuratObject::CreateSeuratObject(counts = methods::as(mat, "CsparseMatrix"))
  obj$orig.ident <- rep(c("DonorA", "DonorB"), length.out = n_cells)
  obj$seurat_clusters <- factor(rep(c("0", "1", "2"), length.out = n_cells))
  obj$is_doublet <- c(rep(TRUE, 3L), rep(FALSE, n_cells - 3L))
  obj$ambient_frac <- stats::runif(n_cells, 0.01, 0.08)
  Seurat::NormalizeData(obj, verbose = FALSE)
}

test_that("BK-80 versioned selection bus and panel R code generator work", {
  bus0 <- ts_selection_bus_init()
  expect_identical(bus0$version, 0L)

  bus1 <- ts_selection_bus_publish(bus0, c("C1", "C2", "C1"), source = "sc_viz", mode = "replace")
  expect_identical(bus1$version, 1L)
  expect_identical(bus1$ids, c("C1", "C2"))

  r1 <- ts_selection_bus_read(bus1, consumer_version = 0L)
  expect_true(r1$changed)
  expect_identical(r1$n_selected, 2L)

  r_same <- ts_selection_bus_read(bus1, consumer_version = 1L)
  expect_false(r_same$changed)

  bus2 <- ts_selection_bus_publish(bus1, c("C3"), source = "spatial_viz", mode = "add")
  expect_identical(bus2$ids, c("C1", "C2", "C3"))

  code_dim <- ts_generate_panel_r_code("sc_dim", list(reduction = "umap", group_by = "seurat_clusters"))
  expect_true(grepl("DimPlot", code_dim, fixed = TRUE))
  code_xo <- ts_generate_panel_r_code("cross_omics_score", list(genes = c("G1", "G2"), score_name = "Sig1"))
  expect_true(grepl("AddModuleScore", code_xo, fixed = TRUE))
})

test_that("BK-84 multiview color limits, plotly relayout parser, and sync init work", {
  lims <- ts_resolve_color_limits(list(sc = c(0, 5), sp = c(2, 10)), mode = "shared")
  expect_equal(lims$limits, c(0, 10))

  lims_fix <- ts_resolve_color_limits(list(sc = c(0, 5)), mode = "fixed", fixed_min = 1, fixed_max = 4)
  expect_equal(lims_fix$limits, c(1, 4))

  rel <- ts_parse_plotly_relayout(list("xaxis.range[0]" = -5, "xaxis.range[1]" = 5,
                                       "yaxis.range[0]" = -2, "yaxis.range[1]" = 8))
  expect_true(rel$has_range)
  expect_equal(rel$x_range, c(-5, 5))
  expect_equal(rel$y_range, c(-2, 8))

  sync <- ts_multiview_sync_init()
  expect_false(sync$lock_camera)
  expect_true(sync$lock_selection)
})

test_that("BK-82 standardized multi-sample SC QC report and donor filter work", {
  obj <- .make_bk_seurat(n_genes = 60L, n_cells = 30L)
  qc <- sc_qc_compute_sample_metrics(
    obj, sample_col = "orig.ident",
    doublets_col = "is_doublet", ambient_col = "ambient_frac",
    min_features = 5L, max_mito = 50
  )
  expect_identical(nrow(qc$per_sample), 2L)
  expect_identical(qc$global$n_cells, 30L)
  expect_equal(qc$global$doublet_rate_pct, 10)

  filt <- sc_qc_filter_by_donor(
    obj, sample_col = "orig.ident",
    min_features = 5L, max_mito = 50,
    drop_doublets = TRUE, doublets_col = "is_doublet"
  )
  expect_identical(filt$after_n, 27L)
  expect_identical(filt$dropped_n, 3L)

  html <- sc_qc_build_html_report(qc)
  expect_true(grepl("Biomentat Single-Cell QC Report", html, fixed = TRUE))
  expect_true(grepl("DonorA", html, fixed = TRUE))
})

test_that("BK-86 cross-omics signature bridge extracts, projects, and summarizes", {
  de_df <- data.frame(
    gene = c("G1", "G2", "G3", "G4"),
    log2FoldChange = c(2.5, 1.8, -2.1, 0.1),
    padj = c(0.001, 0.01, 0.005, 0.8),
    stringsAsFactors = FALSE
  )
  sig <- ts_extract_bulk_signature(de_df, top_n = 10L, direction = "up", p_cutoff = 0.05, lfc_cutoff = 0.5)
  expect_identical(sig$genes, c("G1", "G2"))

  sc_obj <- .make_bk_seurat(n_genes = 60L, n_cells = 24L)
  sp_obj <- .make_bk_seurat(n_genes = 60L, n_cells = 18L, seed = 99L)

  sc_proj <- ts_project_signature_to_seurat(sc_obj, sig$genes, score_name = "CrossOmics_Sig")
  sp_proj <- ts_project_signature_to_seurat(sp_obj, sig$genes, score_name = "CrossOmics_Sig")
  expect_true("CrossOmics_Sig" %in% colnames(sc_proj$object@meta.data))
  expect_true("CrossOmics_Sig" %in% colnames(sp_proj$object@meta.data))

  summary_df <- ts_summarize_cross_omics_bridge(sc_proj$object, sp_proj$object, score_name = "CrossOmics_Sig")
  expect_true(all(c("Single-Cell", "Spatial") %in% summary_df$modality))
  expect_identical(nrow(summary_df), 6L)
})
