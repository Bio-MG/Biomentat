# ==============================================================================
# test-bulk-e2e-autonomous.R — Autonomous Bulk RNA-seq E2E feature chain test
# ==============================================================================
# Self-contained, deterministic, offline synthetic E2E test covering:
#   1. Filtering (filter_bulk_counts)
#   2. Differential Expression (edgeR + limma-voom + DESeq2 if installed)
#   3. PCA visualization (plot_bulk_pca)
#   4. Pattern clustering (run_pattern_clustering + assert_bulk_pattern_result)
#   5. DTU isoform switch + visuals (run_bulk_dtu + summarize_dtu_gene + plots)
#   6. WGCNA trait preparation (bulk_wgcna_prepare_traits)
#   7. PCSF prize scoring (bulk_network_prize_from_padj)
#   8. Provenance logging (new_provenance_entry + provenance_append)
# ==============================================================================

.e2e_root <- function(rel) {
  if (file.exists(rel)) return(rel)
  file.path("..", "..", rel)
}

test_that("Autonomous Bulk RNA-seq E2E feature chain passes on synthetic dataset", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("limma")
  skip_if_not_installed("ggplot2")
  suppressPackageStartupMessages(library(ggplot2))

  for (f in c(
    "tools/pkg_skeleton/R/palettes.R",
    "tools/pkg_skeleton/R/theme.R",
    "tools/pkg_skeleton/R/bulk_helpers.R",
    "tools/pkg_skeleton/R/bulk_pattern.R",
    "tools/pkg_skeleton/R/bulk_dtu.R",
    "tools/pkg_skeleton/R/bulk_wgcna.R",
    "tools/pkg_skeleton/R/bulk_network.R",
    "tools/pkg_skeleton/R/provenance.R"
  )) {
    source(.e2e_root(f), local = TRUE)
  }

  set.seed(2026L)
  n_genes <- 200L
  n_samp  <- 8L
  genes   <- paste0("GENE", seq_len(n_genes))
  samples <- paste0("S", seq_len(n_samp))

  counts <- matrix(
    stats::rnbinom(n_genes * n_samp, mu = 120, size = 10),
    nrow = n_genes, ncol = n_samp,
    dimnames = list(genes, samples)
  )
  # Inject 30 strong DE genes (15 up, 15 down in case vs ctrl)
  counts[1:15, 5:8]  <- counts[1:15, 5:8] * 6L + 50L
  counts[16:30, 1:4] <- counts[16:30, 1:4] * 6L + 50L

  metadata <- data.frame(
    condition = factor(rep(c("ctrl", "case"), each = 4L), levels = c("ctrl", "case")),
    age = c(32, 35, 38, 40, 45, 48, 51, 55),
    row.names = samples,
    stringsAsFactors = FALSE
  )

  # 1. Filtering
  filtered <- filter_bulk_counts(counts, min_count = 10L, min_samples = 2L)
  expect_true(is.matrix(filtered))
  expect_gte(nrow(filtered), 150L)
  expect_equal(ncol(filtered), n_samp)

  # Log-CPM proxy for normalized matrix
  log_mat <- edgeR::cpm(filtered, log = TRUE, prior.count = 1)

  # 2. Differential Expression (edgeR + limma-voom)
  de_edger <- run_edger_de(filtered, metadata, condition_col = "condition",
                           group_target = "case", group_ref = "ctrl")
  de_limma <- run_limma_voom_de(filtered, metadata, condition_col = "condition",
                                group_target = "case", group_ref = "ctrl")
  for (de_df in list(de_edger, de_limma)) {
    expect_s3_class(de_df, "data.frame")
    expect_true(all(c("gene", "log2FoldChange", "padj") %in% colnames(de_df)))
    sig_n <- sum(!is.na(de_df$padj) & de_df$padj < 0.05)
    expect_gte(sig_n, 15L)
  }

  # 3. PCA visualization
  p_pca <- plot_bulk_pca(log_mat, metadata, color_by = "condition", ntop = 100L)
  expect_s3_class(p_pca, "ggplot")

  # 4. Pattern clustering
  sig_genes <- de_edger$gene[!is.na(de_edger$padj) & de_edger$padj < 0.05]
  pat <- run_pattern_clustering(
    vst_mat = log_mat,
    metadata = metadata,
    group_column = "condition",
    genes = sig_genes,
    k = 3L,
    seed = 42L
  )
  expect_silent(assert_bulk_pattern_result(pat, context = "e2e_autonomous"))
  expect_gte(length(unique(pat$clusters$cluster)), 2L)

  # 5. DTU + visualizations
  n_tx <- 12L
  tx_ids <- paste0("TX", seq_len(n_tx))
  tx_genes <- rep(paste0("G", seq_len(4L)), each = 3L)
  tx_counts <- matrix(stats::rpois(n_tx * n_samp, lambda = 80),
                      nrow = n_tx, ncol = n_samp,
                      dimnames = list(tx_ids, samples))
  tx_counts[1, 1:4] <- c(260, 250, 270, 240)
  tx_counts[1, 5:8] <- c(20, 25, 18, 22)
  tx_counts[2, 1:4] <- c(20, 22, 25, 18)
  tx_counts[2, 5:8] <- c(255, 260, 245, 250)
  tx2gene <- data.frame(transcript_id = tx_ids, gene_id = tx_genes, stringsAsFactors = FALSE)

  dtu_res <- run_bulk_dtu(tx_counts, tx2gene, metadata$condition)
  expect_true(is.list(dtu_res))
  expect_gte(dtu_res$n_genes_tested, 4L)
  g1_sub <- summarize_dtu_gene(dtu_res, "G1")
  expect_gte(nrow(g1_sub), 2L)
  expect_s3_class(plot_bulk_dtu_volcano(dtu_res), "ggplot")
  expect_s3_class(plot_bulk_dtu_gene(dtu_res, "G1"), "ggplot")

  # 6. WGCNA traits preparation (preserves sample rownames)
  traits <- bulk_wgcna_prepare_traits(metadata, candidate_cols = c("condition", "age"))
  expect_true(is.list(traits) && is.data.frame(traits$traits))
  expect_equal(rownames(traits$traits), samples)

  # 7. PCSF prize transformation
  prizes <- bulk_network_prize_from_padj(de_edger$padj[1:30])
  expect_length(prizes, 30L)
  expect_true(all(is.finite(prizes) & prizes >= 0))

  # 8. Provenance append
  prov_state <- new.env(parent = emptyenv())
  prov_state$provenance <- list()
  entry <- new_provenance_entry(
    analysis_id = "bulk-e2e-autonomous-1",
    method = "edgeR",
    parameters = list(n_genes = nrow(filtered), n_samples = ncol(filtered)),
    dataset = filtered
  )
  provenance_append(prov_state, entry)
  expect_length(prov_state$provenance, 1L)
})
