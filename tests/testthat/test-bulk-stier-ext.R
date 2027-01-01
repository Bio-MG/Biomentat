# =============================================================================
# tests/testthat/test-bulk-stier-ext.R — Wave 1 BE-01..BE-04
# =============================================================================

local({
  p1 <- file.path("tools", "pkg_skeleton", "R", "bulk_stier_ext.R")
  p2 <- file.path(testthat::test_path(), "..", "..", "tools", "pkg_skeleton", "R", "bulk_stier_ext.R")
  src_file <- if (file.exists(p1)) p1 else p2
  if (file.exists(src_file)) source(src_file, local = FALSE)
})

make_bulk_ext_fixture <- function(seed = 42L) {
  set.seed(seed)
  n_genes <- 20L
  n_samples <- 9L
  mat <- matrix(stats::rnorm(n_genes * n_samples, mean = 5, sd = 1.5), nrow = n_genes, ncol = n_samples)
  rownames(mat) <- paste0("G", seq_len(n_genes))
  colnames(mat) <- paste0("S", seq_len(n_samples))
  # Inject clear condition trajectories on G1 and G2.
  conditions <- factor(rep(c("Ctrl", "Early", "Late"), each = 3L), levels = c("Ctrl", "Early", "Late"))
  mat[1L, ] <- c(2, 2.2, 1.9, 5, 5.1, 4.9, 9, 9.2, 8.8)
  mat[2L, ] <- c(9, 8.8, 9.1, 5, 4.8, 5.2, 1, 1.2, 0.9)
  # Constant gene to verify z-scale guard.
  mat[3L, ] <- 4
  groups <- rep(c("Up", "Down", "Neutral", "Other"), each = 5L)
  list(mat = mat, conditions = conditions, groups = groups)
}

testthat::test_that("BE-01 ts_plot_bulk_parallel_coords renders trajectories with groups and highlights", {
  fx <- make_bulk_ext_fixture()
  p1 <- ts_plot_bulk_parallel_coords(fx$mat, fx$conditions, z_scale = TRUE)
  testthat::expect_s3_class(p1, "ggplot")

  p2 <- ts_plot_bulk_parallel_coords(
    fx$mat,
    conditions = as.character(fx$conditions),
    group_vec = fx$groups,
    highlight_genes = c("G1", "G2"),
    z_scale = FALSE
  )
  testthat::expect_s3_class(p2, "ggplot")
  testthat::expect_true(all(c("G1", "G2") %in% p2$data$gene[p2$data$highlighted]))

  testthat::expect_error(
    ts_plot_bulk_parallel_coords(fx$mat, c("Ctrl", "Late")),
    class = "bulk_stier_ext_error"
  )
})

testthat::test_that("BE-02 ts_bulk_feature_pca and ts_plot_bulk_feature_space project genes cleanly", {
  fx <- make_bulk_ext_fixture()
  res <- ts_bulk_feature_pca(fx$mat, n_pcs = 3L, scale = TRUE)
  testthat::expect_type(res, "list")
  testthat::expect_equal(nrow(res$coords), nrow(fx$mat))
  testthat::expect_equal(ncol(res$coords), 4L)
  testthat::expect_true(all(c("gene", "PC1", "PC2", "PC3") %in% names(res$coords)))
  testthat::expect_true(sum(res$var_explained) > 0.99 && sum(res$var_explained) <= 1.01)

  p <- ts_plot_bulk_feature_space(res, highlight_genes = c("G1", "G2"))
  testthat::expect_s3_class(p, "ggplot")

  # Verify zero-variance sample column is safely dropped when scale = TRUE.
  mat_const_col <- cbind(fx$mat, ConstCol = rep(7, nrow(fx$mat)))
  res2 <- ts_bulk_feature_pca(mat_const_col, n_pcs = 2L, scale = TRUE)
  testthat::expect_equal(res2$n_samples_used, ncol(fx$mat))

  testthat::expect_error(
    ts_bulk_feature_pca(fx$mat[1:2, , drop = FALSE]),
    class = "bulk_stier_ext_error"
  )
})

testthat::test_that("BE-03 ts_plot_enrichment_word_cloud creates non-overlapping pure-R text plot", {
  terms <- c(
    "Glycolysis", "Oxidative Phosphorylation", "Apoptosis", "Cell Cycle",
    "Hypoxia", "DNA Repair", "Interferon Alpha", "TNF Signaling",
    "E2F Targets", "MYC Targets", "P53 Pathway", "Angiogenesis"
  )
  scores <- c(12.4, 10.1, 8.5, 7.2, 6.8, 5.9, 5.1, 4.7, 3.8, 3.2, 2.5, 1.9)

  p <- ts_plot_enrichment_word_cloud(terms, scores, max_terms = 10L)
  testthat::expect_s3_class(p, "ggplot")
  d <- p$data
  testthat::expect_equal(nrow(d), 10L)

  # Verify zero pairwise bounding-box overlap.
  overlap_found <- FALSE
  for (i in seq_len(nrow(d) - 1L)) {
    for (j in seq(i + 1L, nrow(d))) {
      ov <- (d$xmin[i] < d$xmax[j]) && (d$xmax[i] > d$xmin[j]) &&
            (d$ymin[i] < d$ymax[j]) && (d$ymax[i] > d$ymin[j])
      if (ov) overlap_found <- TRUE
    }
  }
  testthat::expect_false(overlap_found)

  testthat::expect_error(
    ts_plot_enrichment_word_cloud(character(0), numeric(0)),
    class = "bulk_stier_ext_error"
  )
})

testthat::test_that("BE-04 ts_heatmap_reorder_matrix supports hclust, variance, mean, none, and overrides", {
  fx <- make_bulk_ext_fixture()
  m <- fx$mat[1:6, 1:5]

  r_hc <- ts_heatmap_reorder_matrix(m, row_method = "hclust", col_method = "hclust")
  testthat::expect_equal(dim(r_hc$mat), dim(m))
  testthat::expect_equal(r_hc$mat, m[r_hc$row_idx, r_hc$col_idx, drop = FALSE])
  testthat::expect_true(setequal(r_hc$row_idx, seq_len(nrow(m))))
  testthat::expect_true(setequal(r_hc$col_idx, seq_len(ncol(m))))

  r_var <- ts_heatmap_reorder_matrix(m, row_method = "variance", col_method = "none")
  rvs <- apply(r_var$mat, 1L, stats::var)
  testthat::expect_true(all(diff(rvs) <= 1e-12))

  r_mean <- ts_heatmap_reorder_matrix(m, row_method = "mean", col_method = "mean")
  testthat::expect_true(all(diff(rowMeans(r_mean$mat)) <= 1e-12))
  testthat::expect_true(all(diff(colMeans(r_mean$mat)) <= 1e-12))

  r_none <- ts_heatmap_reorder_matrix(m, row_method = "none", col_method = "none")
  testthat::expect_equal(r_none$row_idx, seq_len(nrow(m)))
  testthat::expect_equal(r_none$col_idx, seq_len(ncol(m)))

  r_ov <- ts_heatmap_reorder_matrix(m, row_order = rev(rownames(m)), col_order = rev(seq_len(ncol(m))))
  testthat::expect_equal(r_ov$row_idx, rev(seq_len(nrow(m))))
  testthat::expect_equal(r_ov$col_idx, rev(seq_len(ncol(m))))

  testthat::expect_error(
    ts_heatmap_reorder_matrix(m, row_order = c(1L, 2L)),
    class = "bulk_stier_ext_error"
  )
})

testthat::test_that("A-BE-12 maftools protein-domain mutation hotspot lollipop parses, aggregates, and plots", {
  # AA position parsing across MAF/HGVSp/cBioPortal formats
  pos <- ts_parse_aa_position(c("p.R175H", "p.Arg248Gln", "p.E746_A750del", "p.Q61*", "12", "invalid", NA))
  testthat::expect_identical(pos, c(175L, 248L, 746L, 61L, 12L, NA_integer_, NA_integer_))
  testthat::expect_identical(ts_parse_aa_position(c(10, 0, -5, 250)), c(10L, NA_integer_, NA_integer_, 250L))

  # Builtin domain presets & demo fixture
  tp53_preset <- .bulk_st_builtin_domains("TP53")
  testthat::expect_equal(tp53_preset$length, 393L)
  testthat::expect_gte(nrow(tp53_preset$domains), 4L)

  demo <- ts_mutation_lollipop_demo_data()
  obj <- ts_mutation_lollipop_data(demo, gene = "TP53")
  testthat::expect_s3_class(obj, "ts_mutation_lollipop")
  testthat::expect_identical(obj$gene, "TP53")
  testthat::expect_equal(obj$protein_length, 393L)
  testthat::expect_equal(obj$n_mutations, nrow(demo))
  # R248 has 9 (R248Q) + 6 (R248W) = 15 mutations -> top hotspot!
  testthat::expect_equal(obj$hotspots$aa_pos[1L], 248L)
  testthat::expect_equal(obj$hotspots$count[1L], 15L)

  # Custom domain override on arbitrary gene
  cust_df <- data.frame(
    gene = c("MYGENE", "MYGENE", "MYGENE"),
    aa_change = c("p.A50T", "p.A50V", "p.G120D"),
    consequence = c("Missense_Mutation", "Missense_Mutation", "Nonsense_Mutation"),
    stringsAsFactors = FALSE
  )
  cust_dom <- data.frame(domain = "Kinase", start = 30L, end = 140L, color = "#38BDF8", stringsAsFactors = FALSE)
  obj_c <- ts_mutation_lollipop_data(cust_df, domains_df = cust_dom, protein_length = 200L)
  testthat::expect_identical(obj_c$gene, "MYGENE")
  testthat::expect_equal(obj_c$protein_length, 200L)
  testthat::expect_equal(nrow(obj_c$domains), 1L)

  p1 <- ts_plot_mutation_lollipop(obj, label_top = 5L)
  p2 <- ts_plot_mutation_lollipop(obj_c, show_domains = TRUE)
  testthat::expect_s3_class(p1, "ggplot")
  testthat::expect_s3_class(p2, "ggplot")

  # Error guards
  testthat::expect_error(ts_mutation_lollipop_data(data.frame()), class = "bulk_stier_ext_error")
  testthat::expect_error(ts_mutation_lollipop_data(demo, gene = "ABSENT_GENE"), class = "bulk_stier_ext_error")
  testthat::expect_error(ts_plot_mutation_lollipop(list()), class = "bulk_stier_ext_error")

  # UI & server wiring check
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  ui_txt <- paste(readLines(file.path(root, "modules", "bulk_de", "mod_bulk_de_ui.R"), warn = FALSE), collapse = "\n")
  vz_txt <- paste(readLines(file.path(root, "modules", "bulk_de", "mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")
  testthat::expect_match(ui_txt, "maf_lollipop_plot", fixed = TRUE)
  testthat::expect_match(vz_txt, "ts_mutation_lollipop_data", fixed = TRUE)
  testthat::expect_match(vz_txt, "ts_plot_mutation_lollipop", fixed = TRUE)
})
