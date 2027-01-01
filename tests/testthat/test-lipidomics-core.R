# =============================================================================
# test-lipidomics-core.R — Wave 1 Lipidomics Core (AM-PM-13..18, ZERO-DEP)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "theme.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "generic_omics_t9.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "lipidomics_core.R"), local = FALSE)
})

.sample_lipids <- function() {
  c(
    "PC(16:0_18:1)", "PC(18:0_18:2)", "PC(16:0_20:4)", "PC(18:0_22:6)",
    "PE(P-18:0/20:4)", "PE(O-16:0/18:1)", "PE(18:1_18:1)", "PE(16:0_22:6)",
    "TG(16:0_18:1_18:1)", "TG(18:0_18:1_18:2)", "TG(16:0_16:0_18:1)", "TG(18:1_18:1_18:1)",
    "SM(d18:1/16:0)", "SM(d18:1/24:1)", "LPC(18:0)", "Cer(d18:1/17:0)"
  )
}

test_that("AM-PM-15 ts_parse_lipid_characteristics parses class, bond type, parity, saturation, lyso, sphingoid", {
  ids <- c("PC(16:0_18:1)", "PE(P-18:0/20:4)", "PE(O-16:0/18:1)", "SM(d18:1/16:0)", "LPC(18:0)", "Cer(d18:1/17:0)", "TG 52:3")
  res <- ts_parse_lipid_characteristics(ids)
  expect_equal(nrow(res), length(ids))
  expect_identical(res$lipid_class, c("PC", "PE", "PE", "SM", "LPC", "Cer", "TG"))
  expect_identical(res$bond_type, c("ester", "plasmalogen", "ether", "ester", "ester", "ester", "ester"))
  expect_identical(res$total_carbons, c(34L, 38L, 34L, 34L, 18L, 35L, 52L))
  expect_identical(res$total_double_bonds, c(1L, 4L, 1L, 1L, 0L, 1L, 3L))
  expect_identical(res$carbon_parity[c(1L, 6L)], c("Even", "Odd"))
  expect_identical(res$saturation_class[c(1L, 2L, 5L)], c("MUFA", "PUFA", "SFA"))
  expect_true(res$is_lyso[5L])
  expect_false(res$is_lyso[1L])
  expect_identical(res$sphingoid_base[4L], "d18:1")
  expect_true(res$is_hydroxylated[4L])
  expect_identical(res$lipid_category[c(1L, 4L, 7L)], c("Glycerophospholipids", "Sphingolipids", "Glycerolipids"))
  expect_identical(res$headgroup_charge[c(1L, 7L)], c("Zwitterionic", "Neutral"))
  expect_equal(nrow(ts_parse_lipid_characteristics(character(0))), 0L)
})

test_that("AM-PM-13 ts_lipid_lsea and ts_plot_lipid_lsea enrich structural axes", {
  lipids <- .sample_lipids()
  stats_vec <- c(
    -2.6, -2.2, -1.8, -1.5,
    -0.2, 0.1, -0.3, 0.4,
    3.2, 2.9, 2.7, 3.0,
    -0.8, -0.7, -0.9, -0.4
  )
  de_df <- data.frame(feature_id = lipids, stat = stats_vec, padj = rep(0.01, length(lipids)), stringsAsFactors = FALSE)
  res <- ts_lipid_lsea(de_df, min_size = 3L)
  expect_true(is.data.frame(res) && nrow(res) >= 3L)
  expect_true(all(c("axis", "set_name", "NES", "pval", "padj", "size", "engine") %in% colnames(res)))
  expect_true("class" %in% res$axis)
  tg_row <- res[res$axis == "class" & res$set_name == "TG", , drop = FALSE]
  expect_equal(nrow(tg_row), 1L)
  expect_gt(tg_row$NES, 0)

  p <- ts_plot_lipid_lsea(res)
  expect_s3_class(p, "ggplot")
})

test_that("AM-PM-14 ts_plot_lipid_chain_trend renders both x_var modes", {
  lipids <- .sample_lipids()
  de_df <- data.frame(
    feature_id = lipids,
    log2FoldChange = seq(-1.5, 2.5, length.out = length(lipids)),
    padj = c(rep(0.01, 8L), rep(0.3, 8L)),
    stringsAsFactors = FALSE
  )
  p1 <- ts_plot_lipid_chain_trend(de_df, x_var = "total_carbons", min_species = 3L)
  p2 <- ts_plot_lipid_chain_trend(de_df, x_var = "total_double_bonds", min_species = 3L)
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
})

test_that("AM-PM-17 ts_lipid_trait_correlation and heatmap recover strong monotonic trait signal", {
  set.seed(42)
  lipids <- .sample_lipids()
  samples <- paste0("S", seq_len(12L))
  bmi <- seq(20, 36, length.out = 12L)
  age <- sample(30:70, 12L)
  mat <- matrix(rnorm(length(lipids) * 12L, sd = 0.2), nrow = length(lipids), ncol = 12L,
                dimnames = list(lipids, samples))
  # Make TG strongly positively correlated with BMI
  tg_idx <- startsWith(lipids, "TG(")
  mat[tg_idx, ] <- mat[tg_idx, ] + matrix(rep(bmi * 0.5, sum(tg_idx)), nrow = sum(tg_idx), byrow = TRUE)
  traits <- data.frame(sample_id = samples, BMI = bmi, Age = age, stringsAsFactors = FALSE)

  res_cls <- ts_lipid_trait_correlation(mat, traits, level = "class", method = "spearman")
  expect_true(is.list(res_cls))
  expect_true(is.matrix(res_cls$cor_matrix))
  expect_gt(res_cls$cor_matrix["TG", "BMI"], 0.85)
  expect_lt(res_cls$padj_matrix["TG", "BMI"], 0.05)

  p <- ts_plot_lipid_trait_heatmap(res_cls)
  expect_s3_class(p, "ggplot")

  res_sp <- ts_lipid_trait_correlation(mat, traits, level = "species", method = "pearson")
  expect_equal(nrow(res_sp$cor_matrix), length(lipids))
})

test_that("AM-PM-18 ts_lipid_pca_enrichment and heatmap score samples across ontology terms", {
  set.seed(7)
  lipids <- .sample_lipids()
  samples <- paste0("S", seq_len(10L))
  grp <- rep(c("Ctrl", "Disease"), each = 5L)
  mat <- matrix(rnorm(length(lipids) * 10L, sd = 0.4), nrow = length(lipids), ncol = 10L,
                dimnames = list(lipids, samples))
  mat[startsWith(lipids, "TG("), grp == "Disease"] <- mat[startsWith(lipids, "TG("), grp == "Disease"] + 2.5
  meta <- data.frame(sample_id = samples, condition = grp, stringsAsFactors = FALSE)

  res <- ts_lipid_pca_enrichment(mat, sample_meta = meta, n_pcs = 3L, min_size = 3L)
  expect_true(is.list(res))
  expect_true(is.matrix(res$score_matrix))
  expect_equal(ncol(res$score_matrix), 10L)
  expect_true(is.data.frame(res$term_stats) && nrow(res$term_stats) >= 2L)

  p <- ts_plot_lipid_pca_heatmap(res, top_terms = 10L, group_col = "condition")
  expect_s3_class(p, "ggplot")
})

# =============================================================================
# A-PM-17 — RefMet / Lipid Shorthand ID Harmonizer
# =============================================================================

test_that("A-PM-17 ts_refmet_curated_dictionary returns intact >120-entry offline dictionary", {
  dict <- ts_refmet_curated_dictionary()
  expect_true(is.data.frame(dict))
  expect_gte(nrow(dict), 120L)
  req_cols <- c("canonical_refmet", "super_class", "main_class", "sub_class",
                "formula_hint", "hmdb_id", "synonyms")
  expect_true(all(req_cols %in% colnames(dict)))
  expect_false(any(is.na(dict$canonical_refmet) | !nzchar(dict$canonical_refmet)))
  expect_equal(anyDuplicated(dict$canonical_refmet), 0L)
  non_empty_hmdb <- dict$hmdb_id[nzchar(dict$hmdb_id)]
  expect_true(all(grepl("^HMDB\\d{7}$", non_empty_hmdb)))
  expect_equal(anyDuplicated(non_empty_hmdb), 0L)
  expect_true(all(c(
    "Fatty Acyls", "Glycerolipids", "Glycerophospholipids",
    "Sphingolipids", "Sterol Lipids", "Amino Acids & Peptides", "Carbohydrates"
  ) %in% dict$super_class))
})

test_that("A-PM-17 ts_refmet_harmonize_ids normalizes lipid shorthand, class synonyms, HMDB, synonyms & collisions", {
  ids <- c(
    "PC(16:0_18:1)",
    "PC 16:0/18:1",
    "PC 16:0_18:1",
    "PC(16:0/18:1(9Z))",
    "TAG(16:0_18:1_18:1)",
    "DAG(16:0/18:1)",
    "MAG(18:1)",
    "LysoPC(18:0)",
    "PC-O(16:0/18:1)",
    "PE-P(18:0/20:4)",
    "Cer(d18:1/16:0)",
    "Ceramide(d18:1/16:0)",
    "SM(d18:1/16:0)",
    "Palmitic acid",
    "FA(16:0)",
    "Acetylcarnitine",
    "HMDB0000122",
    "HMDB00122",
    "Glucose",
    "D-Glucose",
    "Unknown_Peak_42",
    "",
    NA_character_
  )

  res <- ts_refmet_harmonize_ids(ids)
  expect_true(is.list(res))
  tbl <- res$table
  expect_equal(nrow(tbl), length(ids))
  expect_true(all(c(
    "input_id", "canonical_refmet", "match_type", "confidence",
    "super_class", "main_class", "sub_class", "duplicate_group"
  ) %in% colnames(tbl)))

  # Shorthand & class synonym normalization
  expect_identical(tbl$canonical_refmet[1:4], rep("PC 16:0_18:1", 4L))
  expect_identical(tbl$match_type[1:4], c("shorthand_normalized", "shorthand_normalized", "exact_refmet", "shorthand_normalized"))
  expect_identical(tbl$canonical_refmet[5L], "TG 16:0_18:1_18:1")
  expect_identical(tbl$canonical_refmet[6L], "DG 16:0_18:1")
  expect_identical(tbl$canonical_refmet[7L], "MG 18:1")
  expect_identical(tbl$canonical_refmet[8L], "LPC 18:0")
  expect_identical(tbl$canonical_refmet[9L], "PC O-16:0_18:1")
  expect_identical(tbl$canonical_refmet[10L], "PE P-18:0_20:4")
  expect_identical(tbl$canonical_refmet[11L], "Cer 18:1;O2/16:0")
  expect_identical(tbl$canonical_refmet[12L], "Cer 18:1;O2/16:0")
  expect_identical(tbl$canonical_refmet[13L], "SM 18:1;O2/16:0")

  # Synonym & HMDB lookup
  expect_identical(tbl$canonical_refmet[14L], "FA 16:0")
  expect_identical(tbl$match_type[14L], "synonym")
  expect_identical(tbl$canonical_refmet[15L], "FA 16:0")
  expect_identical(tbl$match_type[15L], "shorthand_normalized")
  expect_identical(tbl$canonical_refmet[16L], "CAR 2:0")
  expect_identical(tbl$canonical_refmet[17:20], rep("D-Glucose", 4L))
  expect_identical(tbl$match_type[17:20], c("hmdb_mapped", "hmdb_mapped", "synonym", "exact_refmet"))

  # Unmapped & empty/NA handling
  expect_identical(tbl$match_type[21:23], rep("unmapped", 3L))
  expect_true(all(is.na(tbl$canonical_refmet[21:23])))
  expect_true(all(is.na(tbl$duplicate_group[21:23])))

  # Duplicate group collision tracking
  expect_equal(length(unique(tbl$duplicate_group[1:4])), 1L)
  expect_false(is.na(tbl$duplicate_group[1L]))
  expect_identical(tbl$duplicate_group[11L], tbl$duplicate_group[12L])
  expect_identical(tbl$duplicate_group[14L], tbl$duplicate_group[15L])
  expect_equal(length(unique(tbl$duplicate_group[17:20])), 1L)
  # Non-colliding mapped IDs have NA duplicate_group
  expect_true(is.na(tbl$duplicate_group[5L]))
  expect_true(is.na(tbl$duplicate_group[16L]))

  # Summary consistency
  expect_equal(res$summary$n_total, length(ids))
  expect_equal(res$summary$n_mapped, 20L)
  expect_equal(res$summary$n_collisions, 4L)
  expect_gt(res$summary$pct_mapped, 80)
})

test_that("A-PM-17 ts_refmet_apply_harmonization resolves collisions across all 3 policies on matrix and data.frame", {
  ids <- c("PC(16:0_18:1)", "PC 16:0/18:1", "HMDB0000122", "Glucose", "Unknown_X")
  harm <- ts_refmet_harmonize_ids(ids)

  mat <- matrix(
    c(10, 20,
      30, 40,
      5,  15,
      15, 25,
      99, 99),
    nrow = 5L, ncol = 2L, byrow = TRUE,
    dimnames = list(ids, c("S1", "S2"))
  )

  # 1. Matrix: keep_first
  m_kf <- ts_refmet_apply_harmonization(mat, harm, collision_policy = "keep_first")
  expect_true(is.matrix(m_kf))
  expect_identical(rownames(m_kf), c("PC 16:0_18:1", "D-Glucose", "Unknown_X"))
  expect_equal(as.numeric(m_kf["PC 16:0_18:1", ]), c(10, 20))
  expect_equal(as.numeric(m_kf["D-Glucose", ]), c(5, 15))
  expect_equal(attr(m_kf, "refmet_apply_summary")$n_before, 5L)
  expect_equal(attr(m_kf, "refmet_apply_summary")$n_after, 3L)

  # 2. Matrix: suffix
  m_suf <- ts_refmet_apply_harmonization(mat, harm, collision_policy = "suffix")
  expect_true(is.matrix(m_suf))
  expect_equal(nrow(m_suf), 5L)
  expect_equal(anyDuplicated(rownames(m_suf)), 0L)
  expect_true(all(c("PC 16:0_18:1", "PC 16:0_18:1__1", "D-Glucose", "D-Glucose__1", "Unknown_X") %in% rownames(m_suf)))

  # 3. Matrix: aggregate_mean
  m_agg <- ts_refmet_apply_harmonization(mat, harm, collision_policy = "aggregate_mean")
  expect_true(is.matrix(m_agg))
  expect_identical(rownames(m_agg), c("PC 16:0_18:1", "D-Glucose", "Unknown_X"))
  expect_equal(as.numeric(m_agg["PC 16:0_18:1", ]), c(20, 30))
  expect_equal(as.numeric(m_agg["D-Glucose", ]), c(10, 20))
  expect_equal(as.numeric(m_agg["Unknown_X", ]), c(99, 99))

  # 4. Data.frame with feature_id column + mixed numeric/character columns
  df <- data.frame(
    feature_id = ids,
    S1 = mat[, "S1"],
    S2 = mat[, "S2"],
    note = c("a", "b", "c", "d", "e"),
    stringsAsFactors = FALSE
  )
  df_kf <- ts_refmet_apply_harmonization(df, harm, collision_policy = "keep_first")
  expect_true(is.data.frame(df_kf))
  expect_identical(df_kf$feature_id, c("PC 16:0_18:1", "D-Glucose", "Unknown_X"))
  expect_equal(df_kf$S1, c(10, 5, 99))

  df_suf <- ts_refmet_apply_harmonization(df, harm, collision_policy = "suffix")
  expect_equal(nrow(df_suf), 5L)
  expect_equal(anyDuplicated(df_suf$feature_id), 0L)

  df_agg <- ts_refmet_apply_harmonization(df, harm, collision_policy = "aggregate_mean")
  expect_identical(df_agg$feature_id, c("PC 16:0_18:1", "D-Glucose", "Unknown_X"))
  expect_equal(df_agg$S1, c(20, 10, 99))
  expect_equal(df_agg$S2, c(30, 20, 99))
  expect_identical(df_agg$note, c("a", "c", "e"))

  # 5. Data.frame indexed by rownames only
  df_rn <- as.data.frame(mat)
  df_rn_agg <- ts_refmet_apply_harmonization(df_rn, harm, collision_policy = "aggregate_mean")
  expect_identical(rownames(df_rn_agg), c("PC 16:0_18:1", "D-Glucose", "Unknown_X"))
  expect_equal(df_rn_agg["PC 16:0_18:1", "S1"], 20)
})

test_that("A-PM-17 ts_plot_refmet_coverage renders coverage plot cleanly", {
  harm <- ts_refmet_harmonize_ids(c(
    "PC(16:0_18:1)", "TAG(52:3)", "Palmitic acid", "HMDB0000122",
    "Cer(d18:1/16:0)", "Unknown_X"
  ))
  p <- ts_plot_refmet_coverage(harm)
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_true(length(built$data) >= 1L)
})

test_that("A-PM-17 RefMet harmonizer error cases throw refmet_harmonizer_error", {
  expect_error(ts_refmet_harmonize_ids(NULL), class = "refmet_harmonizer_error")
  expect_error(ts_refmet_harmonize_ids(character(0)), class = "refmet_harmonizer_error")
  expect_error(ts_refmet_harmonize_ids(list("PC(16:0_18:1)")), class = "refmet_harmonizer_error")

  harm <- ts_refmet_harmonize_ids(c("PC(16:0_18:1)", "D-Glucose"))
  expect_error(ts_refmet_apply_harmonization(NULL, harm), class = "refmet_harmonizer_error")
  expect_error(ts_refmet_apply_harmonization(matrix(1:4, 2, 2), harm), class = "refmet_harmonizer_error")
  expect_error(ts_refmet_apply_harmonization(data.frame(a = 1), NULL), class = "refmet_harmonizer_error")
  expect_error(
    ts_refmet_apply_harmonization(
      matrix(c("a", "b"), nrow = 2L, dimnames = list(c("PC(16:0_18:1)", "D-Glucose"), "S1")),
      harm,
      collision_policy = "aggregate_mean"
    ),
    class = "refmet_harmonizer_error"
  )
  expect_error(ts_plot_refmet_coverage(NULL), class = "refmet_harmonizer_error")
  expect_error(ts_plot_refmet_coverage(data.frame()), class = "refmet_harmonizer_error")
})
