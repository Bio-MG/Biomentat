# =============================================================================
# tests/testthat/test-stier-sc-wave1-rem.R — SC-12 (Split View) & SC-13 (Subcluster)
# =============================================================================

local({
  src_file <- file.path(testthat::test_path(), "..", "..", "tools", "pkg_skeleton", "R", "sc_stier_wave1b.R")
  if (file.exists(src_file)) source(src_file, local = FALSE)
})

make_sc_rem_coords <- function(seed = 101L) {
  set.seed(seed)
  n <- 120L
  df <- data.frame(
    UMAP_1 = stats::rnorm(n, mean = 0, sd = 2.5),
    UMAP_2 = stats::rnorm(n, mean = 0, sd = 2.5),
    condition = rep(paste0("G", seq_len(10L)), times = c(25, 20, 18, 15, 12, 10, 8, 5, 4, 3)),
    score = stats::runif(n, 0, 10),
    stringsAsFactors = FALSE
  )
  df
}

test_that("SC-12 ts_sc_split_view_spec validates inputs, computes shared bounds, and groups rare levels", {
  df <- make_sc_rem_coords()
  spec <- ts_sc_split_view_spec(df, category_col = "condition", max_facets = 5L)

  expect_s3_class(spec, "ts_sc_split_view")
  expect_equal(spec$x_col, "UMAP_1")
  expect_equal(spec$y_col, "UMAP_2")
  expect_equal(spec$n_cells, nrow(df))
  expect_equal(spec$n_facets, 5L)
  expect_equal(spec$xlim, range(df$UMAP_1))
  expect_equal(spec$ylim, range(df$UMAP_2))
  expect_true("Other" %in% spec$facet_levels)
  expect_equal(sum(spec$facet_counts$n), nrow(df))
  expect_equal(length(spec$grouped_levels), 6L)

  # Top 4 levels preserved verbatim; rare 6 levels collapsed into Other (n = 42)
  other_n <- spec$facet_counts$n[spec$facet_counts$facet == "Other"]
  expect_equal(other_n, 42L)

  # Avoid collision when 'Other' is already a frequent level
  df_other <- df
  df_other$condition[df_other$condition == "G1"] <- "Other"
  spec_other <- ts_sc_split_view_spec(df_other, category_col = "condition", max_facets = 5L)
  expect_true("Other" %in% spec_other$facet_levels)
  expect_true("Other (grouped)" %in% spec_other$facet_levels)
  expect_equal(spec_other$n_facets, 5L)

  # NA and blank categories become 'Unknown'
  df_na <- df[1:12, ]
  df_na$condition[1:2] <- c(NA_character_, "")
  df_na$UMAP_1[3] <- Inf
  spec_na <- ts_sc_split_view_spec(df_na, category_col = "condition", max_facets = 8L)
  expect_equal(spec_na$n_cells, 11L)
  expect_true("Unknown" %in% spec_na$facet_levels)

  # max_facets = 1 collapses all cells into a single facet
  spec_1 <- ts_sc_split_view_spec(df, category_col = "condition", max_facets = 1L)
  expect_equal(spec_1$n_facets, 1L)
  expect_equal(spec_1$facet_counts$n, nrow(df))

  # Validation errors
  expect_error(ts_sc_split_view_spec(data.frame(), "condition"), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_split_view_spec(df, "missing_col"), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_split_view_spec(df, "condition", max_facets = 0), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_split_view_spec(data.frame(a = "x", b = "y"), "a"), class = "sc_stier_wave1b_error")
  df_bad <- data.frame(x = c(NA_real_, Inf), y = c(1, 2), cat = c("A", "B"))
  expect_error(ts_sc_split_view_spec(df_bad, "cat"), class = "sc_stier_wave1b_error")
})

test_that("SC-12 ts_plot_sc_split_view builds faceted ggplot with ghost background and shared axes", {
  skip_if_not_installed("ggplot2")
  df <- make_sc_rem_coords()

  p_def <- ts_plot_sc_split_view(df, category_col = "condition", max_facets = 4L, point_size = 0.9)
  expect_s3_class(p_def, "ggplot")
  expect_equal(length(p_def$layers), 2L)
  # First layer is gray ghost context WITHOUT the facet column
  expect_false(".ts_facet" %in% names(p_def$layers[[1L]]$data))
  expect_equal(nrow(p_def$layers[[1L]]$data), nrow(df))
  expect_true(".ts_facet" %in% names(p_def$layers[[2L]]$data))
  expect_equal(p_def$coordinates$limits$x, range(df$UMAP_1))
  expect_equal(p_def$coordinates$limits$y, range(df$UMAP_2))
  expect_s3_class(p_def$facet, "FacetWrap")

  # Numeric and discrete color_col modes both render cleanly
  p_num <- ts_plot_sc_split_view(df, category_col = "condition", color_col = "score", max_facets = 4L)
  expect_s3_class(p_num, "ggplot")
  df$batch <- rep(c("B1", "B2"), length.out = nrow(df))
  p_cat <- ts_plot_sc_split_view(df, category_col = "condition", color_col = "batch", max_facets = 4L)
  expect_s3_class(p_cat, "ggplot")

  expect_error(ts_plot_sc_split_view(df, "condition", color_col = "nope"), class = "sc_stier_wave1b_error")
  expect_error(ts_plot_sc_split_view(df, "condition", point_size = -1), class = "sc_stier_wave1b_error")
})

test_that("SC-13 subcluster prepare, run, and merge-back round-trip deterministically", {
  set.seed(77L)
  n_genes <- 12L
  n_cells <- 60L
  expr <- matrix(stats::rnorm(n_genes * n_cells, sd = 0.4), nrow = n_genes, ncol = n_cells)
  rownames(expr) <- paste0("G", seq_len(n_genes))
  colnames(expr) <- paste0("C", seq_len(n_cells))

  # Cluster 'Tcell' (cells 1:30) has 3 distinct sub-populations
  expr[1:3, 1:10] <- expr[1:3, 1:10] + 4.0
  expr[4:6, 11:20] <- expr[4:6, 11:20] + 4.0
  expr[7:9, 21:30] <- expr[7:9, 21:30] + 4.0

  parent <- stats::setNames(c(rep("Tcell", 30L), rep("Bcell", 15L), rep("Mono", 15L)), colnames(expr))

  # 1) genes x cells layout (with shuffled columns to verify name-based matching)
  shuffled_expr <- expr[, sample(seq_len(n_cells))]
  ws <- ts_sc_subcluster_prepare(parent, target_clusters = "Tcell", feature_mat = shuffled_expr)
  expect_s3_class(ws, "ts_sc_subcluster_workspace")
  expect_equal(ws$n_total, n_cells)
  expect_equal(ws$n_selected, 30L)
  expect_equal(ws$cell_ids, paste0("C", seq_len(30L)))
  expect_equal(dim(ws$feature_subset), c(30L, n_genes))

  # 2) cells x features layout yields identical subset
  ws_t <- ts_sc_subcluster_prepare(parent, target_clusters = "Tcell", feature_mat = t(expr))
  expect_equal(ws_t$feature_subset, ws$feature_subset)

  # 3) feature_mat = NULL allowed for index/id preparation
  ws_null <- ts_sc_subcluster_prepare(parent, target_clusters = c("Bcell", "Mono"))
  expect_equal(ws_null$n_selected, 30L)
  expect_null(ws_null$feature_subset)
  expect_error(ts_sc_subcluster_run(ws_null, k = 2L), class = "sc_stier_wave1b_error")

  # 4) Deterministic PCA + k-means run preserves caller .Random.seed
  set.seed(999L)
  seed_before <- get(".Random.seed", envir = .GlobalEnv)
  run1 <- ts_sc_subcluster_run(ws, k = 3L, seed = 42L)
  seed_after <- get(".Random.seed", envir = .GlobalEnv)
  run2 <- ts_sc_subcluster_run(ws, k = 3L, seed = 42L)

  expect_s3_class(run1, "ts_sc_subcluster_result")
  expect_identical(seed_before, seed_after)
  expect_identical(run1$sublabels, run2$sublabels)
  expect_equal(length(unique(run1$sublabels)), 3L)
  expect_equal(sort(unname(run1$cluster_counts$n)), c(10L, 10L, 10L))

  # 5) Merge-back with default parent prefix and custom prefix
  merged_def <- ts_sc_subcluster_merge_back(parent, run1$cell_ids, run1$sublabels)
  expect_equal(names(merged_def), names(parent))
  expect_true(all(merged_def[31:60] == parent[31:60]))
  expect_true(all(grepl("^Tcell_sub[123]$", merged_def[1:30])))

  merged_pfx <- ts_sc_subcluster_merge_back(parent, run1$cell_ids, run1$sublabels, prefix = "CD4")
  expect_true(all(merged_pfx[31:60] == parent[31:60]))
  expect_true(all(grepl("^CD4_[123]$", merged_pfx[1:30])))

  # 6) k = 1 edge case
  run_k1 <- ts_sc_subcluster_run(ws, k = 1L)
  expect_true(all(run_k1$sublabels == "1"))

  # 7) Error guards
  expect_error(ts_sc_subcluster_prepare(parent, "NonExistent"), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_subcluster_run(ws, k = 31L), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_subcluster_merge_back(parent, c("C1", "C1"), c("1", "2")), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_subcluster_merge_back(parent, c("C1", "UNKNOWN"), c("1", "2")), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_subcluster_merge_back(parent, c("C1", "C2"), c("1")), class = "sc_stier_wave1b_error")
  expect_error(ts_sc_subcluster_merge_back(parent, c("C1", "C2"), c("1", NA_character_)), class = "sc_stier_wave1b_error")

  # All-zero-variance subset rejected for k >= 2
  const_mat <- matrix(5, nrow = 4L, ncol = 10L)
  ws_const <- ts_sc_subcluster_prepare(rep("A", 10L), "A", feature_mat = const_mat)
  expect_error(ts_sc_subcluster_run(ws_const, k = 2L), class = "sc_stier_wave1b_error")
})
