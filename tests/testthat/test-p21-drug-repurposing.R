# ==============================================================================
# test-p21-drug-repurposing.R — Tests for P2.1 (Pilier #4) Drug Repurposing
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/drug_repurposing.R")
source_project_file("modules/session/mod_drug_repurposing.R")

test_that("drug_validate_library_df validates schema and cleans rows", {
  demo <- drug_demo_library()
  expect_true(all(DRUG_PARQUET_SCHEMA$required %in% colnames(demo)))
  expect_true(all(DRUG_PARQUET_SCHEMA$optional %in% colnames(demo)))
  expect_equal(length(unique(demo$drug_id)), 12L)

  expect_error(drug_validate_library_df(data.frame(gene = "TP53", score = 1)), "missing required column")
  expect_error(drug_validate_library_df(data.frame()), "non-empty data.frame")
})

test_that("drug_write_demo_parquet and drug_read_parquet_library support full and filtered pushdown reads", {
  skip_if_not_installed("nanoparquet")
  tf <- tempfile(fileext = ".parquet")
  on.exit(unlink(tf), add = TRUE)

  drug_write_demo_parquet(tf)
  expect_true(file.exists(tf))

  full_lib <- drug_read_parquet_library(tf)
  expect_equal(nrow(full_lib), nrow(drug_demo_library()))

  sub_genes <- c("IL6", "TNF", "TP53")
  filt_lib <- drug_read_parquet_library(tf, genes_filter = sub_genes)
  expect_true(all(filt_lib$gene %in% sub_genes))
  expect_equal(nrow(filt_lib), 12L * 3L)

  # E7 slice 2: max_rows guard rejects unfiltered over-cap Parquet lazily
  expect_error(
    drug_read_parquet_library(tf, genes_filter = NULL, max_rows = 10L),
    class = "drug_repurposing_error"
  )

  # E7 slice 2: upfront schema validation rejects missing required columns without double-read
  tf_bad <- tempfile(fileext = ".parquet")
  on.exit(unlink(tf_bad), add = TRUE)
  nanoparquet::write_parquet(data.frame(gene = "TP53", score = 1.0), tf_bad)
  expect_error(
    drug_read_parquet_library(tf_bad, genes_filter = "TP53"),
    "missing required column"
  )

  # E7 slice 2: mixed-case Parquet falls back cleanly when exact uppercase returns 0 rows
  tf_mc <- tempfile(fileext = ".parquet")
  on.exit(unlink(tf_mc), add = TRUE)
  mc_df <- drug_demo_library()
  mc_df$gene <- tolower(mc_df$gene)
  nanoparquet::write_parquet(mc_df, tf_mc)
  mc_filt <- drug_read_parquet_library(tf_mc, genes_filter = c("IL6", "TP53"))
  expect_equal(nrow(mc_filt), 12L * 2L)
  expect_true(all(mc_filt$gene %in% c("IL6", "TP53")))
})

test_that("drug_score_connectivity ranks known reversals negative and mimics positive", {
  sig <- drug_demo_signature()
  lib <- drug_demo_library()
  sc <- drug_score_connectivity(sig, lib, min_overlap = 5L)

  expect_s3_class(sc, "data.frame")
  expect_equal(nrow(sc), 12L)
  expect_true(sc$connectivity_score[1L] < -0.5)
  expect_identical(sc$direction[1L], "Reversal")
  expect_true(sc$connectivity_score[nrow(sc)] > 0.5)
  expect_identical(sc$direction[nrow(sc)], "Mimic")
  expect_true(all(diff(sc$connectivity_score) >= -1e-12))

  p <- plot_drug_connectivity(sc, top_n = 10L)
  expect_s3_class(p, "ggplot")
})

test_that("drug_propagate_tf_perturbation infers TF activities and target deltas", {
  sig <- drug_demo_signature()
  res <- drug_propagate_tf_perturbation(
    sig,
    tf_name = "NFKB1",
    delta = -2.0,
    net = drug_demo_regulon()
  )
  expect_s3_class(res$tf_activities, "data.frame")
  expect_true(nrow(res$tf_activities) >= 1L)
  expect_identical(res$selected_tf, "NFKB1")
  expect_s3_class(res$predicted_targets, "data.frame")
  expect_true(all(res$predicted_targets$predicted_delta < 0))
})

test_that("mod_drug_repurposing_server imports Study Cart and scores connectivity", {
  gd <- shiny::reactiveValues(
    i18n = NULL,
    language = "fr",
    gene_scratchpad = list(genes = c("IL6", "TNF", "CXCL8", "STAT3", "NFKB1"))
  )
  shiny::testServer(mod_drug_repurposing_server, args = list(global_data = gd), {
    session$setInputs(
      btn_import_cart = 1L,
      btn_run_conn = 1L,
      tf_select = "NFKB1",
      tf_delta = -2.0,
      btn_run_tf = 1L
    )
    expect_equal(nrow(sig_rv()), 5L)
    expect_true(nrow(conn_rv()) >= 1L)
    expect_identical(tf_rv()$selected_tf, "NFKB1")
    expect_match(output$kpi_n_scored, "^[0-9]+$")
  })
})
