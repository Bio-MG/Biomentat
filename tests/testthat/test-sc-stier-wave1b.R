# =============================================================================
# tests/testthat/test-sc-stier-wave1b.R — SC-09, SC-10, SC-11, SC-16, SC-17
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "sc_stier_wave1b.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "sc_stier_wave1b.R")
  )
  src_file <- candidates[file.exists(candidates)][1L]
  if (!is.na(src_file) && nzchar(src_file)) source(src_file, local = FALSE)
})

make_sc_w1b_fixture <- function(seed = 123L) {
  set.seed(seed)
  n_genes <- 20L
  n_cells <- 90L

  # Expression matrix with clear KO vs escaping NP vs NT structure
  expr <- matrix(stats::rnorm(n_genes * n_cells, mean = 0, sd = 0.6), nrow = n_genes, ncol = n_cells)
  rownames(expr) <- paste0("Gene", seq_len(n_genes))
  colnames(expr) <- paste0("Cell", seq_len(n_cells))

  labels <- c(rep("NT", 30L), rep("KO_guide", 60L))
  # First 40 perturbed cells show strong shift; last 20 escape (remain NT-like)
  expr[1:5, 31:70] <- expr[1:5, 31:70] + 3.0

  # 3D embedding with 3 clusters (C1 & C2 somewhat close, C3 distant)
  emb <- rbind(
    matrix(stats::rnorm(30L * 3L, mean = 0, sd = 0.5), nrow = 30L, ncol = 3L),
    matrix(stats::rnorm(30L * 3L, mean = 1.2, sd = 0.5), nrow = 30L, ncol = 3L),
    matrix(stats::rnorm(30L * 3L, mean = 8.0, sd = 0.5), nrow = 30L, ncol = 3L)
  )
  colnames(emb) <- c("PC1", "PC2", "PC3")
  rownames(emb) <- colnames(expr)
  clusters <- rep(c("C1", "C2", "C3"), each = 30L)

  meta <- data.frame(
    nCount = stats::rpois(n_cells, lambda = 1200) + 0.0,
    mito_pct = stats::runif(n_cells, min = 0.5, max = 12.0),
    cluster = clusters,
    batch = rep(c("B1", "B2"), length.out = n_cells),
    stringsAsFactors = FALSE
  )

  alt_mat <- matrix(
    c(
      "MUT", "",    "MUT", "AMP", "",    "",
      "",    "DEL", "",    "DEL", "CNV", "",
      "AMP", "AMP", "",    "",    "",    "MUT"
    ),
    nrow = 3L, ncol = 6L, byrow = TRUE,
    dimnames = list(c("TP53", "PTEN", "MYC"), paste0("S", 1:6))
  )

  list(expr = expr, labels = labels, emb = emb, clusters = clusters, meta = meta, alt_mat = alt_mat)
}

testthat::test_that("SC-09 Mixscape separates KO-affected, NP, and NT cells and plots density", {
  fx <- make_sc_w1b_fixture()
  res <- ts_sc_mixscape_scores(fx$expr, is_perturbed = fx$labels, control_label = "NT")
  testthat::expect_s3_class(res, "ts_sc_mixscape")
  testthat::expect_true(all(c("scores", "summary", "control_label", "threshold") %in% names(res)))
  testthat::expect_equal(nrow(res$scores), ncol(fx$expr))
  testthat::expect_true(all(c("NT", "NP", "KO") %in% as.character(res$scores$classification)))
  # Strong shifted cells should mostly be KO; NT cells must stay NT with posterior 0
  testthat::expect_true(all(res$scores$posterior_ko[1:30] == 0))
  testthat::expect_true(mean(res$scores$classification[31:70] == "KO") > 0.8)

  # Logical vector interface
  res_log <- ts_sc_mixscape_scores(fx$expr, is_perturbed = fx$labels != "NT")
  testthat::expect_s3_class(res_log, "ts_sc_mixscape")

  p <- ts_plot_sc_mixscape_density(res)
  testthat::expect_s3_class(p, "ggplot")

  testthat::expect_error(
    ts_sc_mixscape_scores(fx$expr, is_perturbed = rep("NT", ncol(fx$expr))),
    class = "sc_stier_wave1b_error"
  )
  testthat::expect_error(
    ts_plot_sc_mixscape_density(list(bad = TRUE)),
    class = "sc_stier_wave1b_error"
  )
})

testthat::test_that("SC-10 pairwise energy distance matrix is symmetric and plots heatmap", {
  fx <- make_sc_w1b_fixture()
  ed <- ts_sc_edistance_matrix(fx$emb, fx$clusters)
  testthat::expect_true(is.matrix(ed))
  testthat::expect_equal(dim(ed), c(3L, 3L))
  testthat::expect_equal(rownames(ed), c("C1", "C2", "C3"))
  testthat::expect_equal(diag(ed), c(C1 = 0, C2 = 0, C3 = 0))
  testthat::expect_equal(ed, t(ed))
  testthat::expect_true(ed["C1", "C3"] > ed["C1", "C2"])

  p <- ts_plot_sc_edistance(ed)
  testthat::expect_s3_class(p, "ggplot")

  testthat::expect_error(
    ts_sc_edistance_matrix(fx$emb, rep("OnlyOne", nrow(fx$emb))),
    class = "sc_stier_wave1b_error"
  )
  testthat::expect_error(
    ts_plot_sc_edistance(matrix(1:6, nrow = 2L)),
    class = "sc_stier_wave1b_error"
  )
})

testthat::test_that("SC-11 PAGA graph computes bounded cross-cluster weights and plots cleanly", {
  fx <- make_sc_w1b_fixture()
  pg <- ts_sc_paga_graph(fx$emb, fx$clusters, k = 8L)
  testthat::expect_s3_class(pg, "ts_sc_paga")
  testthat::expect_equal(nrow(pg$nodes), 3L)
  testthat::expect_equal(nrow(pg$edges), 3L)
  testthat::expect_true(all(pg$edges$weight >= 0 & pg$edges$weight <= 1))
  testthat::expect_equal(pg$connectivity, t(pg$connectivity))
  testthat::expect_equal(pg$connectivity["C1", "C3"], 0)
  testthat::expect_true(pg$connectivity["C1", "C2"] > 0)

  p <- ts_plot_sc_paga(pg)
  testthat::expect_s3_class(p, "ggplot")

  testthat::expect_error(
    ts_sc_paga_graph(fx$emb, fx$clusters, k = 0L),
    class = "sc_stier_wave1b_error"
  )
  testthat::expect_error(
    ts_plot_sc_paga(list()),
    class = "sc_stier_wave1b_error"
  )
})

testthat::test_that("SC-16 adaptive coldata plot selects scatter, violin/box, or proportion tile", {
  fx <- make_sc_w1b_fixture()
  p_nn <- ts_plot_sc_adaptive_coldata(fx$meta, "nCount", "mito_pct")
  testthat::expect_s3_class(p_nn, "ggplot")
  testthat::expect_equal(attr(p_nn, "plot_type"), "scatter")

  p_cn <- ts_plot_sc_adaptive_coldata(fx$meta, "cluster", "nCount")
  testthat::expect_s3_class(p_cn, "ggplot")
  testthat::expect_equal(attr(p_cn, "plot_type"), "violin_box")

  p_nc <- ts_plot_sc_adaptive_coldata(fx$meta, "nCount", "cluster")
  testthat::expect_s3_class(p_nc, "ggplot")
  testthat::expect_equal(attr(p_nc, "plot_type"), "violin_box")

  p_cc <- ts_plot_sc_adaptive_coldata(fx$meta, "cluster", "batch")
  testthat::expect_s3_class(p_cc, "ggplot")
  testthat::expect_equal(attr(p_cc, "plot_type"), "proportion_tile")

  testthat::expect_error(
    ts_plot_sc_adaptive_coldata(fx$meta, "missing_col", "batch"),
    class = "sc_stier_wave1b_error"
  )
})

testthat::test_that("SC-17 OncoPrint plots discrete alteration matrix and rejects invalid codes", {
  fx <- make_sc_w1b_fixture()
  p <- ts_plot_sc_oncoprint(fx$alt_mat)
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_equal(p$labels$title, "Cohort OncoPrint")
  testthat::expect_equal(nrow(p$data), length(fx$alt_mat))

  bad_mat <- fx$alt_mat
  bad_mat[1L, 1L] <- "INVALID"
  testthat::expect_error(
    ts_plot_sc_oncoprint(bad_mat),
    class = "sc_stier_wave1b_error"
  )
})

# =============================================================================
# A-AI-03 — OmicVerse CellVote Multi-Annotator Consensus & Confidence
# =============================================================================

testthat::test_that("A-AI-03 CellVote computes weighted consensus, tie-breakers, aliases, abstention, and kappa", {
  # Construct deterministic test matrix covering:
  # - Cell 1: unanimous after alias mapping ("CD4 T" + "T_CD4" + "CD4+ T cell")
  # - Cell 2: weighted victory (S3 weight 0.50 beats S1 0.25 + S2 0.25? No: tie 0.5 vs 0.5 -> S3 has higher single-source weight 0.5 > 0.25!)
  # - Cell 3: equal weights & equal max single weight -> broken by global frequency (B cell > NK cell)
  # - Cell 4: equal weights, equal max single weight, equal global freq -> alphabetical ("Alpha" < "Zeta")
  # - Cell 5: partial unknown abstention ("Unknown", NA) -> remaining source decides
  # - Cell 6: all-NA / unknown fallback -> "Unassigned", confidence = 0, n_valid_sources = 0
  meta <- data.frame(
    seurat_clusters = c("0", "0", "0", "1", "1", "1"),
    S1 = c("CD4 T",       "B cell", "B cell",  "Zeta",    "Unknown",    NA_character_),
    S2 = c("T_CD4",       "B cell", "NK cell", "Alpha",   "NA",         "unassigned"),
    S3 = c("CD4+ T cell", "T cell", "NK cell", "Unknown", "Monocyte",   ""),
    stringsAsFactors = FALSE
  )
  rownames(meta) <- paste0("C", seq_len(6L))

  # 1. Weighted tie-breaking: S3 has weight 2, S1=1, S2=1 -> normalized (0.25, 0.25, 0.50)
  # On Cell 2: B cell gets 0.25+0.25 = 0.50 (max single = 0.25), T cell gets 0.50 (max single = 0.50)
  # Tie on total weight 0.50 vs 0.50 broken by highest single-source weight -> "T cell" wins with confidence 0.
  res_w <- ts_sc_cellvote_consensus(
    meta_df = meta,
    source_cols = c("S1", "S2", "S3"),
    weights = c(S1 = 1, S2 = 1, S3 = 2),
    cluster_col = "seurat_clusters",
    alias_map = c("CD4 T" = "CD4+ T cell", "T_CD4" = "CD4+ T cell")
  )
  testthat::expect_s3_class(res_w, "ts_sc_cellvote")
  ct <- res_w$cell_table
  testthat::expect_equal(ct$consensus_label[1L], "CD4+ T cell")
  testthat::expect_equal(ct$confidence[1L], 1.0)
  testthat::expect_equal(ct$n_agreeing[1L], 3L)
  testthat::expect_equal(ct$consensus_label[2L], "T cell")
  testthat::expect_equal(ct$confidence[2L], 0.0)
  testthat::expect_equal(ct$consensus_label[5L], "Monocyte")
  testthat::expect_equal(ct$n_valid_sources[5L], 1L)
  testthat::expect_equal(ct$consensus_label[6L], "Unassigned")
  testthat::expect_equal(ct$confidence[6L], 0.0)
  testthat::expect_equal(ct$n_valid_sources[6L], 0L)
  testthat::expect_equal(ct$n_agreeing[6L], 0L)

  # 2. Equal weights: verify global frequency tie-break and alphabetical tie-break
  meta_tie <- data.frame(
    cluster = c("0", "0", "0", "0"),
    A = c("B cell", "B cell", "B cell", "Zeta"),
    B = c("B cell", "NK cell", "NK cell", "Alpha"),
    stringsAsFactors = FALSE
  )
  res_tie <- ts_sc_cellvote_consensus(
    meta_df = meta_tie,
    source_cols = c("A", "B"),
    cluster_col = "cluster"
  )
  # Row 2 & 3: B cell (global freq 3) vs NK cell (global freq 2) -> B cell wins
  testthat::expect_equal(res_tie$cell_table$consensus_label[2L], "B cell")
  # Row 4: Alpha (freq 1) vs Zeta (freq 1) -> alphabetical "Alpha" wins
  testthat::expect_equal(res_tie$cell_table$consensus_label[4L], "Alpha")
  testthat::expect_equal(res_tie$cluster_summary$consensus_label[1L], "B cell")
  testthat::expect_equal(res_tie$cluster_summary$runner_up[1L], "Alpha")
  testthat::expect_true(res_tie$cluster_summary$entropy[1L] > 0)

  # 3. Analytical Cohen's kappa check on two 4-cell raters
  meta_k <- data.frame(
    R1 = c("T", "T", "B", "B"),
    R2 = c("T", "B", "B", "B"),
    stringsAsFactors = FALSE
  )
  # p_o = 3/4 = 0.75; p_e = (0.5 * 0.25) + (0.5 * 0.75) = 0.50; kappa = (0.75 - 0.50)/(1 - 0.50) = 0.50
  res_k <- ts_sc_cellvote_consensus(meta_k, source_cols = c("R1", "R2"))
  testthat::expect_equal(diag(res_k$agreement_matrix), c(R1 = 1, R2 = 1))
  testthat::expect_equal(res_k$agreement_matrix["R1", "R2"], 0.5, tolerance = 1e-8)
  testthat::expect_equal(res_k$agreement_matrix["R2", "R1"], 0.5, tolerance = 1e-8)
  testthat::expect_equal(res_k$exact_match_matrix["R1", "R2"], 0.75, tolerance = 1e-8)
  testthat::expect_equal(res_k$cluster_summary$cluster, "All")

  # 4. Plots
  p_conf <- ts_plot_sc_cellvote_confidence(res_w)
  testthat::expect_s3_class(p_conf, "ggplot")
  p_agree <- ts_plot_sc_cellvote_agreement(res_w)
  testthat::expect_s3_class(p_agree, "ggplot")

  # 5. Error handling (French sc_cellvote_error)
  testthat::expect_error(
    ts_sc_cellvote_consensus(meta, source_cols = "S1"),
    class = "sc_cellvote_error"
  )
  testthat::expect_error(
    ts_sc_cellvote_consensus(meta, source_cols = c("S1", "missing_col")),
    class = "sc_cellvote_error"
  )
  testthat::expect_error(
    ts_sc_cellvote_consensus(meta, source_cols = c("S1", "S2"), weights = c(-1, 2)),
    class = "sc_cellvote_error"
  )
  testthat::expect_error(
    ts_plot_sc_cellvote_confidence(list()),
    class = "sc_cellvote_error"
  )
  testthat::expect_error(
    ts_plot_sc_cellvote_agreement(list(agreement_matrix = matrix(1, 1, 1))),
    class = "sc_cellvote_error"
  )
})

testthat::test_that("A-AI-03 mod_sc_annotation_server writes CellVote metadata without bumping sc_obj_epoch", {
  testthat::skip_if_not_installed("SeuratObject")
  testthat::skip_if_not_installed("shiny")
  testthat::skip_if_not_installed("DT")
  suppressPackageStartupMessages({
    library(SeuratObject)
    library(Matrix)
    library(DT)
  })
  load_project_pkg()
  source_project_file("tools/pkg_skeleton/R/sc_bpcells.R")
  source_project_file("tools/pkg_skeleton/R/sc_communication_input.R")
  source_project_file("modules/sc/mod_sc_annotation.R")

  cnt <- Matrix::sparseMatrix(
    i = rep(1:3, 6L),
    j = rep(1:6, each = 3L),
    x = 1,
    dims = c(3L, 6L),
    dimnames = list(c("CD3D", "MS4A1", "LYZ"), paste0("cell_", 1:6))
  )
  obj <- SeuratObject::CreateSeuratObject(counts = cnt)
  obj$seurat_clusters <- factor(c("0", "0", "0", "1", "1", "1"))
  obj$SingleR_hpca_main <- c("CD4 T", "CD4 T", "B cell", "B cell", "Mono", NA_character_)
  obj$predicted.celltype <- c("CD4+ T cell", "CD4+ T cell", "CD4+ T cell", "B cell", "Unknown", "NA")

  gd <- shiny::reactiveValues(
    sc_obj = obj,
    sc_obj_epoch = 2L,
    sc_datasets = list(),
    global_palette = "default",
    i18n = NULL,
    language = "fr"
  )
  shared_rv <- create_sc_shared_state()

  old_notif <- get0("showNotification", envir = globalenv())
  on.exit({
    if (!is.null(old_notif)) assign("showNotification", old_notif, envir = globalenv())
  }, add = TRUE)
  assign("showNotification", function(...) invisible(NULL), envir = globalenv())

  shiny::testServer(mod_sc_annotation_server, args = list(id = "annot", global_data = gd, shared_rv = shared_rv), {
    session$flushReact()

    # Too few columns -> warning, no cell_type_cellvote written
    session$setInputs(
      cellvote_cols = c("SingleR_hpca_main"),
      cellvote_weights = "",
      cellvote_aliases = "",
      annot_autosave_enabled = TRUE,
      run_cellvote = 1L
    )
    session$flushReact()
    testthat::expect_false("cell_type_cellvote" %in% colnames(shiny::isolate(gd$sc_obj)@meta.data))

    # Valid multi-annotator consensus with weights & aliases
    session$setInputs(
      cellvote_cols = c("SingleR_hpca_main", "predicted.celltype"),
      cellvote_weights = "1, 2",
      cellvote_aliases = "CD4 T=CD4+ T cell\nMono=Monocyte",
      annot_autosave_enabled = TRUE,
      run_cellvote = 2L
    )
    session$flushReact()

    out_obj <- shiny::isolate(gd$sc_obj)
    testthat::expect_true(all(c("cell_type_cellvote", "cellvote_confidence", "cellvote_n_sources") %in% colnames(out_obj@meta.data)))
    testthat::expect_identical(shiny::isolate(gd$sc_obj_epoch), 2L)
    testthat::expect_equal(as.character(out_obj$cell_type_cellvote[1L]), "CD4+ T cell")
    testthat::expect_equal(as.character(out_obj$cell_type_cellvote[6L]), "Unassigned")
    testthat::expect_equal(as.numeric(out_obj$cellvote_confidence[6L]), 0)
    testthat::expect_equal(as.integer(out_obj$cellvote_n_sources[6L]), 0L)
    testthat::expect_match(output$cellvote_status, "CellVote", fixed = TRUE)
    testthat::expect_true(!is.null(output$cellvote_kpis_ui))
    testthat::expect_true(!is.null(autosave_state_rv()))
    testthat::expect_identical(autosave_state_rv()$label_col, "cell_type_cellvote")

    # Shared .commit_annot_sc_obj() via apply_manual_label also preserves sc_obj_epoch
    session$setInputs(
      manual_cluster = "0",
      manual_label = "Activated T",
      apply_manual_label = 1L
    )
    session$flushReact()
    testthat::expect_identical(shiny::isolate(gd$sc_obj_epoch), 2L)
    testthat::expect_true("cell_type_manual" %in% colnames(shiny::isolate(gd$sc_obj)@meta.data))
  })
})
