# =============================================================================
# test-generic-omics-f23.R — F-23 (Metabolomics MSEA + igraph Topology Bubble)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "theme.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "generic_omics_t9.R"), local = FALSE)
})

test_that("F-23 ts_normalize_metabolite_id handles prefixes, HMDB IDs, synonyms, and spacing", {
  raw_ids <- c(
    "L-lactate", " d-glucose ", "HMDB0000190", "HMDB0000243",
    "alpha-ketoglutarate", "GSH", "Oxidized glutathione", "G6P",
    "  citric_acid  ", "DL-malate", "beta-hydroxybutyrate", "uric acid"
  )
  got <- ts_normalize_metabolite_id(raw_ids)
  expected <- c(
    "LACTATE", "GLUCOSE", "LACTATE", "PYRUVATE",
    "2-OXOGLUTARATE", "GLUTATHIONE", "GSSG", "GLUCOSE 6-PHOSPHATE",
    "CITRATE", "MALATE", "3-HYDROXYBUTYRATE", "URATE"
  )
  expect_identical(got, expected)
  expect_identical(ts_normalize_metabolite_id(character(0)), character(0))
})

test_that("F-23 ts_metabolomics_curated_pathways bundles only Reactome/WikiPathways (no KEGG)", {
  pws <- ts_metabolomics_curated_pathways()
  expect_true(is.list(pws))
  expect_gte(length(pws), 12L)

  sources <- vapply(pws, function(p) p$source, character(1))
  expect_true(all(sources %in% c("Reactome (CC BY 4.0)", "WikiPathways (CC0)")))
  expect_false(any(grepl("KEGG", sources, ignore.case = TRUE)))

  for (nm in names(pws)) {
    pw <- pws[[nm]]
    expect_true(is.character(pw$pathway_id) && nzchar(pw$pathway_id))
    expect_gte(length(pw$metabolites), 6L)
    expect_true(is.matrix(pw$edges) && ncol(pw$edges) == 2L && nrow(pw$edges) >= 5L)
  }
})

test_that("F-23 ts_read_metabolomics_gmt parses .gmt and .tsv files and errors on missing path", {
  expect_error(
    ts_read_metabolomics_gmt(file.path(tempdir(), "does_not_exist_f23.gmt")),
    class = "biomentat_metabolomics_error"
  )

  gmt_file <- tempfile(fileext = ".gmt")
  on.exit(unlink(gmt_file), add = TRUE)
  writeLines(c(
    "Custom Energy\tBYO_001\tL-lactate\tpyruvic acid\tHMDB0000122",
    "Tiny Set\tBYO_002\tcitrate\tfumarate\tmalate"
  ), gmt_file)
  parsed_gmt <- ts_read_metabolomics_gmt(gmt_file)
  expect_true(all(c("Custom Energy", "Tiny Set") %in% names(parsed_gmt)))
  expect_identical(parsed_gmt[["Custom Energy"]]$source, "User BYO")
  expect_identical(parsed_gmt[["Custom Energy"]]$pathway_id, "BYO_001")
  expect_identical(sort(parsed_gmt[["Custom Energy"]]$metabolites),
                   sort(c("LACTATE", "PYRUVATE", "GLUCOSE")))

  tsv_file <- tempfile(fileext = ".tsv")
  on.exit(unlink(tsv_file), add = TRUE)
  writeLines(c(
    "pathway\tmetabolite",
    "Custom Redox\tGSH",
    "Custom Redox\tGSSG",
    "Custom Redox\tHMDB0000148"
  ), tsv_file)
  parsed_tsv <- ts_read_metabolomics_gmt(tsv_file)
  expect_true("Custom Redox" %in% names(parsed_tsv))
  expect_identical(sort(parsed_tsv[["Custom Redox"]]$metabolites),
                   sort(c("GLUTATHIONE", "GSSG", "GLUTAMATE")))
})

test_that("F-23 ts_metabolomics_msea computes fgsea NES, igraph topology impact, and BYO merging", {
  expect_error(
    ts_metabolomics_msea(data.frame(feature_id = c("GLUCOSE", "LACTATE"), stat = c(1, -1))),
    class = "biomentat_metabolomics_error"
  )

  # Glycolysis strongly up, TCA strongly down, background near 0
  de_df <- data.frame(
    feature_id = c(
      # Glycolysis (+), including HMDB and synonyms
      "HMDB0000122", "G6P", "F6P", "F1,6BP", "PEP", "L-lactate", "PYRUVATE",
      # TCA (-)
      "CITRATE", "ISOCITRATE", "alpha-ketoglutarate", "SUCCINATE", "FUMARATE", "MALATE", "OXALOACETATE",
      # Background metabolites (Glutathione / Urea / Amino acids)
      "UREA", "ORNITHINE", "CITRULLINE", "ARGININE", "GLUTATHIONE", "GSSG",
      "LEUCINE", "ISOLEUCINE", "VALINE", "TRYPTOPHAN", "KYNURENINE", "URATE"
    ),
    stat = c(
      3.8, 3.5, 3.2, 3.4, 2.9, 3.6, 2.5,
      -3.4, -3.1, -3.6, -2.9, -3.2, -3.5, -2.8,
      0.2, -0.3, 0.1, -0.2, 0.4, -0.1,
      0.05, -0.15, 0.3, -0.25, 0.1, -0.05
    ),
    stringsAsFactors = FALSE
  )

  res <- ts_metabolomics_msea(de_df, min_size = 3L)
  expect_true(is.list(res))
  expect_true(all(c("table", "n_matched", "n_pathways", "engine") %in% names(res)))
  expect_equal(res$engine, "fgsea")
  tbl <- res$table
  expect_true(is.data.frame(tbl) && nrow(tbl) >= 3L)
  expect_true(all(c(
    "pathway", "source", "pathway_id", "NES", "pval", "padj",
    "size", "total_size", "pathway_impact", "leading_edge", "engine"
  ) %in% colnames(tbl)))

  gly_row <- tbl[tbl$pathway == "Glycolysis & Gluconeogenesis", , drop = FALSE]
  tca_row <- tbl[tbl$pathway == "TCA Cycle (Citric Acid Cycle)", , drop = FALSE]
  expect_equal(nrow(gly_row), 1L)
  expect_equal(nrow(tca_row), 1L)
  expect_true(gly_row$NES > 0)
  expect_true(tca_row$NES < 0)
  expect_true(all(tbl$pathway_impact >= 0 & tbl$pathway_impact <= 1))
  expect_true(all(tbl$padj >= 0 & tbl$padj <= 1))

  # BYO GMT merge
  gmt_file <- tempfile(fileext = ".gmt")
  on.exit(unlink(gmt_file), add = TRUE)
  writeLines("BYO Custom Warburg\tBYO_W1\tGLUCOSE\tLACTATE\tPYRUVATE\tG6P", gmt_file)
  res_byo <- ts_metabolomics_msea(de_df, custom_gmt = gmt_file, min_size = 3L)
  expect_true("BYO Custom Warburg" %in% res_byo$table$pathway)
  byo_row <- res_byo$table[res_byo$table$pathway == "BYO Custom Warburg", , drop = FALSE]
  expect_identical(byo_row$source, "User BYO")
  expect_true(byo_row$NES > 0)

  # Bubble plot (non-empty and empty) + A-PM-12 impact_cutoff & y_metric
  expect_true("hit_ratio" %in% colnames(tbl))
  expect_equal(tbl$hit_ratio, round(tbl$size / pmax(1L, tbl$total_size), 4))
  expect_true(all(tbl$hit_ratio >= 0 & tbl$hit_ratio <= 1))

  p <- ts_plot_metabolomics_msea_bubble(res)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, "high-impact")
  p_layers <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
  expect_true("GeomVline" %in% p_layers)

  p_fdr <- ts_plot_metabolomics_msea_bubble(res, impact_cutoff = 0.15, y_metric = "padj")
  expect_s3_class(p_fdr, "ggplot")
  expect_match(p_fdr$labels$subtitle, "high-impact \\(>= 0\\.15\\)")

  p_novline <- ts_plot_metabolomics_msea_bubble(res, impact_cutoff = 0)
  expect_s3_class(p_novline, "ggplot")
  expect_false("GeomVline" %in% vapply(p_novline$layers, function(l) class(l$geom)[1L], character(1)))

  p_empty <- ts_plot_metabolomics_msea_bubble(tbl[0, , drop = FALSE])
  expect_s3_class(p_empty, "ggplot")
})
