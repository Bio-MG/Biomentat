# =============================================================================
# tests/testthat/test-aminus-pm-wave1.R
# Surgical unit tests for Wave 1 A-Minus AM-PM-06 & AM-PM-11
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "theme.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "figure_studio.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "proteomics_qc_stats.R"), local = FALSE)
})

# ── AM-PM-06: Programmatic .plotting_data tidy data access ──────────────────
test_that("AM-PM-06: ts_attach_plotting_data and ts_get_plotting_data round-trip on ggplot", {
  df <- data.frame(
    gene = c("TP53", "BRCA1", "MYC"),
    log2FC = c(2.1, -1.8, 0.4),
    padj = c(0.001, 0.01, 0.6),
    stringsAsFactors = FALSE
  )
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$log2FC, y = -log10(.data$padj))) +
    ggplot2::geom_point()

  p2 <- ts_attach_plotting_data(p, df, meta = list(source = "volcano", contrast = "T_vs_C"))
  expect_s3_class(p2, "ggplot")
  expect_silent(ggplot2::ggplot_build(p2))

  got <- ts_get_plotting_data(p2)
  expect_true(is.data.frame(got))
  expect_equal(nrow(got), 3L)
  expect_equal(got$gene, df$gene)
  meta <- attr(got, "plotting_data_meta")
  expect_equal(meta$source, "volcano")
  expect_equal(meta$contrast, "T_vs_C")
  expect_equal(meta$nrow, 3L)

  # Fallback on raw ggplot without attached plotting_data
  got_raw_gg <- ts_get_plotting_data(p)
  expect_true(is.data.frame(got_raw_gg))
  expect_equal(nrow(got_raw_gg), 3L)
})

test_that("AM-PM-06: ts_get_plotting_data extracts best-effort traces from raw plotly objects", {
  fake_plotly <- structure(
    list(
      x = list(
        data = list(
          list(name = "Up", type = "scatter", x = c(1.5, 2.3), y = c(3.1, 4.5), text = c("G1", "G2")),
          list(name = "Down", type = "scatter", x = c(-2.0), y = c(2.8))
        )
      )
    ),
    class = c("plotly", "htmlwidget")
  )
  got <- ts_get_plotting_data(fake_plotly)
  expect_true(is.data.frame(got))
  expect_equal(nrow(got), 3L)
  expect_equal(got$trace, c("Up", "Up", "Down"))
  expect_equal(got$x, c(1.5, 2.3, -2.0))
  expect_equal(got$text, c("G1", "G2", NA_character_))

  # Attached tidy data takes priority over raw x$data extraction
  custom_df <- data.frame(feature = c("P1", "P2"), value = c(10, 20), stringsAsFactors = FALSE)
  attached_plotly <- ts_attach_plotting_data(fake_plotly, custom_df)
  expect_s3_class(attached_plotly, "plotly")
  expect_equal(ts_get_plotting_data(attached_plotly)$feature, c("P1", "P2"))

  expect_null(ts_get_plotting_data(NULL))
  expect_null(ts_get_plotting_data(list(foo = 1)))
  expect_error(ts_attach_plotting_data(fake_plotly, "not_a_df"), class = "plotting_data_error")
  expect_error(ts_attach_plotting_data(fake_plotly, custom_df, meta = "bad"), class = "plotting_data_error")
})

# ── AM-PM-11: Self-logging ts_mass_dataset provenance object ────────────────
test_that("AM-PM-11: ts_mass_dataset logs immutable provenance across filter and transform", {
  mat <- matrix(
    c(10, 12, 11, 20, 22, 21,
      5,  NA, 6,  5,  6,  5,
      100, 105, 102, 200, 198, 205),
    nrow = 3, ncol = 6, byrow = TRUE,
    dimnames = list(c("P1", "P2", "P3"), paste0("S", 1:6))
  )
  smeta <- data.frame(group = rep(c("Ctrl", "Treat"), each = 3), row.names = paste0("S", 1:6))
  fmeta <- data.frame(gene = c("G1", "G2", "G3"), row.names = c("P1", "P2", "P3"))

  md0 <- ts_mass_dataset_new(mat, sample_meta = smeta, feature_meta = fmeta, name = "prot_run1")
  expect_s3_class(md0, "ts_mass_dataset")
  expect_equal(length(md0$process_info), 1L)
  expect_equal(md0$process_info[[1L]]$step, "init")

  # Filter out P2 (has NA)
  md1 <- ts_mass_dataset_filter_features(md0, keep = c(TRUE, FALSE, TRUE))
  expect_equal(nrow(md0$expr_mat), 3L) # original unchanged (immutable)
  expect_equal(nrow(md1$expr_mat), 2L)
  expect_equal(nrow(md1$feature_meta), 2L)
  expect_equal(rownames(md1$expr_mat), c("P1", "P3"))

  # Transform with log2
  md2 <- ts_mass_dataset_transform(md1, fn = log2, step_name = "log2_transform", params = list(base = 2))
  expect_equal(md2$expr_mat, log2(md1$expr_mat))
  expect_equal(length(md2$process_info), 3L)

  # Manual custom log entry
  md3 <- ts_mass_dataset_log(md2, step = "qc_review", params = list(reviewer = "auto"), summary = "QC passed")
  expect_equal(length(md2$process_info), 3L) # immutable
  expect_equal(length(md3$process_info), 4L)

  audit <- ts_mass_dataset_audit_df(md3)
  expect_true(is.data.frame(audit))
  expect_equal(nrow(audit), 4L)
  expect_equal(audit$step, c("init", "filter_features", "log2_transform", "qc_review"))
  expect_equal(audit$nrow, c(3L, 2L, 2L, 2L))
  expect_equal(audit$n_na, c(1L, 0L, 0L, 0L))
  expect_true(all(nzchar(audit$timestamp_utc)))
  expect_true(grepl("base=2", audit$params_text[3L], fixed = TRUE))

  # Numeric and character keep also work
  md_num <- ts_mass_dataset_filter_features(md0, keep = c(1L, 3L))
  expect_equal(rownames(md_num$expr_mat), c("P1", "P3"))
  md_chr <- ts_mass_dataset_filter_features(md0, keep = c("P3"))
  expect_equal(rownames(md_chr$expr_mat), "P3")
})

test_that("AM-PM-11: ts_mass_dataset rejects mismatched metadata and bad transforms", {
  mat <- matrix(1:6, nrow = 2, ncol = 3)
  expect_error(ts_mass_dataset_new(mat, sample_meta = data.frame(a = 1:2)))
  expect_error(ts_mass_dataset_new(mat, feature_meta = data.frame(a = 1:4)))
  expect_error(ts_mass_dataset_new(matrix(numeric(0), nrow = 0, ncol = 0)))

  md <- ts_mass_dataset_new(mat)
  expect_error(ts_mass_dataset_filter_features(md, keep = c(TRUE)))
  expect_error(ts_mass_dataset_filter_features(md, keep = c(1L, 99L)))
  expect_error(ts_mass_dataset_transform(md, fn = function(m) m[1, , drop = FALSE]))
  expect_error(ts_mass_dataset_transform(md, fn = "not_a_fn"))
  expect_error(ts_mass_dataset_audit_df(list()))
})
