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
