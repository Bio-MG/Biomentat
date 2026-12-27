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
  testthat::expect_equal(p$labels$title, "Cohort OncoPrint (SC-17)")
  testthat::expect_equal(nrow(p$data), length(fx$alt_mat))

  bad_mat <- fx$alt_mat
  bad_mat[1L, 1L] <- "INVALID"
  testthat::expect_error(
    ts_plot_sc_oncoprint(bad_mat),
    class = "sc_stier_wave1b_error"
  )
})
