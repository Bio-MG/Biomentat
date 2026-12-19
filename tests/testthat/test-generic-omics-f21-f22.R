# =============================================================================
# test-generic-omics-f21-f22.R — F-21 (LION Lipidomics) & F-22 (PTM Volcano/KSEA/Motif)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "theme.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "generic_omics_t9.R"), local = FALSE)
})

test_that("F-21 ts_lion_curated_terms, ts_lipid_lion_enrichment, and ts_plot_lipid_lion_enrichment work offline", {
  lipids <- c(
    "PC(16:0_18:1)", "PC(18:0_18:2)", "PC(16:0_20:4)", "PC(18:0_22:6)",
    "PE(16:0_18:1)", "PE(18:0_20:4)", "PE(18:1_18:1)", "PE(16:0_22:6)",
    "TG(16:0_18:1_18:1)", "TG(18:0_18:1_18:2)", "TG(16:0_16:0_18:1)", "TG(18:1_18:1_18:1)",
    "SM(d18:1/16:0)", "SM(d18:1/24:1)", "SM(d18:1/18:0)", "Cer(d18:1/16:0)"
  )
  parsed <- ts_parse_lipid_species(lipids)
  terms <- ts_lion_curated_terms(parsed)
  expect_true(is.list(terms))
  expect_true("Headgroup: PC" %in% names(terms))
  expect_true("Saturation: PUFA (>=3 DB)" %in% names(terms))
  expect_true("Biophysics: Neutral Storage (TG/DG/CE)" %in% names(terms))

  # TG strongly up-regulated, PC down-regulated
  stats_vec <- c(
    -2.5, -2.1, -1.9, -1.7,
    -0.3, 0.2, -0.1, 0.4,
    3.1, 2.8, 2.6, 2.9,
    -0.8, -0.6, -0.9, -0.4
  )
  de_df <- data.frame(feature_id = lipids, stat = stats_vec, stringsAsFactors = FALSE)
  res <- ts_lipid_lion_enrichment(de_df, min_size = 3L)
  expect_true(is.data.frame(res) && nrow(res) >= 2L)
  expect_true(all(c("pathway", "NES", "pval", "padj", "size", "engine") %in% colnames(res)))
  tg_row <- res[res$pathway == "Headgroup: TG", , drop = FALSE]
  expect_equal(nrow(tg_row), 1L)
  expect_true(tg_row$NES > 0)

  p <- ts_plot_lipid_lion_enrichment(res)
  expect_s3_class(p, "ggplot")
})

test_that("F-22 ts_ptm_parse_sites and ts_ptm_ksea detect activated/inhibited kinases (default & BYO ks_table)", {
  parsed <- ts_ptm_parse_sites(c("AKT1_S473", "MAPK1-T185", "EGFR(Y1068)", "BAD_ID"))
  expect_identical(parsed$site_id[1:3], c("AKT1_S473", "MAPK1_T185", "EGFR_Y1068"))
  expect_true(is.na(parsed$site_id[4L]))

  de_df <- data.frame(
    feature_id = c(
      "AKT1_S473", "GSK3B_S9", "FOXO3_S253", "TSC2_S939",
      "CDK1_S1", "LMNA_S22", "RB1_S807", "NPM1_T199", "CDC25C_S216",
      "STAT3_Y705", "PXN_Y118", "CTNNB1_Y654"
    ),
    log2FoldChange = c(
      2.6, 2.3, 2.1, 2.4,
      0.1, -2.1, -2.4, -1.9, -2.2,
      0.2, -0.1, 0.3
    ),
    padj = c(
      1e-4, 2e-4, 5e-4, 3e-4,
      0.8, 1e-3, 5e-4, 2e-3, 8e-4,
      0.7, 0.9, 0.6
    ),
    stringsAsFactors = FALSE
  )

  ksea <- ts_ptm_ksea(de_df, min_substrates = 3L)
  expect_true(is.data.frame(ksea) && nrow(ksea) >= 2L)
  akt_row <- ksea[ksea$kinase == "AKT1", , drop = FALSE]
  cdk_row <- ksea[ksea$kinase == "CDK1", , drop = FALSE]
  expect_true(akt_row$z_score > 1.5)
  expect_true(cdk_row$z_score < -1.5)

  # BYO ks_table support
  byo_ks <- data.frame(
    kinase = rep("CUSTOM_KIN", 3L),
    site_id = c("STAT3_Y705", "PXN_Y118", "CTNNB1_Y654"),
    stringsAsFactors = FALSE
  )
  ksea_byo <- ts_ptm_ksea(de_df, ks_table = byo_ks, min_substrates = 3L)
  expect_identical(ksea_byo$kinase, "CUSTOM_KIN")

  p_vol <- ts_plot_ptm_volcano(de_df)
  p_ksea <- ts_plot_ptm_ksea(ksea)
  p_logo <- ts_plot_ptm_motif_logo(c(
    "RPRTSCFSPKGGGGG",
    "RPRTSCFSPKGGGGG",
    "KPRTSCFSPKAGGGG",
    "RPRTSCFSPKGGGGG"
  ))
  expect_s3_class(p_vol, "ggplot")
  expect_s3_class(p_ksea, "ggplot")
  expect_s3_class(p_logo, "ggplot")
})

test_that("mod_bulk_de_viz exposes F-21 LION and F-22 PTM outputs and DT tables via ts_datatable", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  src <- paste(readLines(file.path(root, "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")
  for (sym in c(
    "lipid_lion_enrichment_plot", "lipid_lion_table",
    "ptm_volcano_plot", "ptm_ksea_plot", "ptm_ksea_table", "ptm_motif_logo_plot",
    "ts_lipid_lion_enrichment", "ts_plot_lipid_lion_enrichment",
    "ts_ptm_parse_sites", "ts_ptm_ksea", "ts_plot_ptm_volcano",
    "ts_plot_ptm_ksea", "ts_plot_ptm_motif_logo", ".prepare_t9_de_df"
  )) {
    expect_match(src, sym, fixed = TRUE)
  }
  expect_match(src, 'filename_base = "lipid_lion_enrichment"', fixed = TRUE)
  expect_match(src, 'filename_base = "ptm_ksea"', fixed = TRUE)
})
