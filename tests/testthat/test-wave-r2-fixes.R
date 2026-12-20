load_project_pkg()
source_project_file("tools/pkg_skeleton/R/bulk_helpers.R")
source_project_file("tools/pkg_skeleton/R/plotomics_widgets.R")
source_project_file("tools/pkg_skeleton/R/spatial_bin_lasso.R")

test_that("D2: build_dds enforces explicit ref_level regardless of alphabetical order", {
  skip_if_not_installed("DESeq2")
  set.seed(42)
  # 80 genes spanning low-to-high means so DESeq2 dispersion fit succeeds cleanly
  base_mu <- rep(c(5, 15, 40, 120, 400), each = 16L)
  counts <- matrix(stats::rnbinom(80L * 6L, mu = base_mu, size = 10), nrow = 80L, ncol = 6L,
                   dimnames = list(paste0("G", seq_len(80L)), paste0("S", seq_len(6L))))
  counts[1:10, 1:3] <- counts[1:10, 1:3] * 3L
  meta <- data.frame(
    condition = c("CoV2", "CoV2", "CoV2", "mock", "mock", "mock"),
    row.names = colnames(counts),
    stringsAsFactors = FALSE
  )

  # Without ref_level: alphabetical default puts "CoV2" first
  dds_alpha <- build_dds(counts, meta, design_formula = "~ condition", run_deseq = FALSE)
  expect_equal(levels(SummarizedExperiment::colData(dds_alpha)$condition)[1L], "CoV2")

  # With ref_level = "mock": "mock" is explicitly first -> CoV2_vs_mock coefficient
  dds_mock <- build_dds(counts, meta, design_formula = "~ condition", run_deseq = TRUE,
                        ref_col = "condition", ref_level = "mock")
  expect_equal(levels(SummarizedExperiment::colData(dds_mock)$condition)[1L], "mock")
  expect_true("condition_CoV2_vs_mock" %in% DESeq2::resultsNames(dds_mock))
})

test_that("D5: ts_webgl_volcano_plotly builds faithful WebGL2 scattergl volcano", {
  skip_if_not_installed("plotly")
  de_df <- data.frame(
    gene = paste0("G", seq_len(20L)),
    log2FoldChange = c(2.5, 3.1, -2.2, -2.8, seq(-0.5, 0.5, length.out = 16L)),
    padj = c(1e-8, 1e-5, 1e-7, 1e-4, rep(0.4, 16L)),
    stringsAsFactors = FALSE
  )
  w <- ts_webgl_volcano_plotly(de_df, lfc_thresh = 1, padj_thresh = 0.05,
                               colors = c(Up = "#D55E00", Down = "#0072B2", NS = "#9E9E9E"),
                               label_top_n = 2L, height = 600L)
  expect_s3_class(w, "plotly")
  expect_s3_class(w, "htmlwidget")
  wb <- plotly::plotly_build(w)
  trace_types <- vapply(wb$x$data, function(tr) tr$type %||% "", character(1))
  trace_names <- vapply(wb$x$data, function(tr) tr$name %||% "", character(1))
  expect_true(all(trace_types == "scattergl"))
  expect_true(any(grepl("^Up \\(2\\)", trace_names)))
  expect_true(any(grepl("^Down \\(2\\)", trace_names)))
  expect_true(any(grepl("^NS \\(16\\)", trace_names)))
  expect_equal(length(wb$x$layout$shapes), 3L)
  expect_true(length(wb$x$layout$annotations) >= 4L)
  expect_equal(wb$x$layout$xaxis$title, "log2FoldChange")
  expect_equal(wb$x$layout$yaxis$title, "-log10(padj)")
})

test_that("D10: SC report template has balanced code fences and zero leaked R blocks", {
  root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
  lines <- readLines(file.path(root, "reports", "sc_report_template.Rmd"), warn = FALSE)
  in_chunk <- FALSE
  leaked <- character(0)
  for (i in seq_along(lines)) {
    ln <- lines[i]
    if (grepl("^```\\{r", ln)) {
      expect_false(in_chunk, info = paste("Unclosed chunk before line", i))
      in_chunk <- TRUE
    } else if (grepl("^```\\s*$", ln)) {
      expect_true(in_chunk, info = paste("Stray closing fence at line", i))
      in_chunk <- FALSE
    } else if (!in_chunk && grepl("^(if \\(\\.is_slingshot_traj\\)|cat\\(sprintf\\(\"\\*%d visualisation)", trimws(ln))) {
      leaked <- c(leaked, paste0(i, ": ", ln))
    }
  }
  expect_false(in_chunk, info = "Unclosed code chunk at EOF")
  expect_length(leaked, 0L)
  txt <- paste(lines, collapse = "\n")
  expect_true(grepl("\\.sc_not_run\\(", txt))
  expect_true(grepl("markers_not_run", txt))
  expect_true(grepl("pathway_not_run", txt))
  expect_true(grepl("traj_not_run", txt))
})

test_that("D10: Bulk report template includes placeholders for optional ticked sections", {
  root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
  txt <- paste(readLines(file.path(root, "reports", "bulk_report_template.Rmd"), warn = FALSE), collapse = "\n")
  expect_true(grepl("\\.bulk_not_run\\(", txt))
  for (sec in c("volcano_not_run", "heatmap_not_run", "table_not_run",
                "pathway_not_run", "signatures_not_run", "pattern_not_run",
                "wgcna_not_run", "network_not_run", "survival_not_run",
                "dose_not_run", "multi_not_run", "generic_omics_not_run")) {
    expect_true(grepl(sec, txt, fixed = TRUE), info = paste("Missing placeholder:", sec))
  }
})

test_that("D10: Spatial report wires hoodscanR/Voyager and has full i18n key parity", {
  root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
  mod_txt <- paste(readLines(file.path(root, "modules", "spatial", "mod_spatial_report.R"), warn = FALSE), collapse = "\n")
  parent_txt <- paste(readLines(file.path(root, "reports", "spatial_report_template.Rmd"), warn = FALSE), collapse = "\n")
  child_txt <- paste(readLines(file.path(root, "reports", "spatial_report_dataset_child.Rmd"), warn = FALSE), collapse = "\n")

  expect_true(grepl("\"hoodscan\"", mod_txt, fixed = TRUE))
  expect_true(grepl("\"voyager\"", mod_txt, fixed = TRUE))
  expect_true(grepl("hoodscan_ready", child_txt, fixed = TRUE))
  expect_true(grepl("voyager_ready", child_txt, fixed = TRUE))
  expect_true(grepl("\\.sp_not_run <-", parent_txt))
  expect_true(grepl("\\.sp_not_run\\(", child_txt))

  # Extract literal tr("...") keys from both Spatial Rmds and check each is in mod_spatial_report.R
  extract_keys <- function(s) {
    m <- gregexpr('tr\\("([^"\\\\]|\\\\.)*"\\)', s)
    hits <- regmatches(s, m)[[1L]]
    if (length(hits) == 0L) return(character(0))
    sub('^tr\\("(.*)"\\)$', '\\1', hits)
  }
  keys <- unique(c(extract_keys(parent_txt), extract_keys(child_txt)))
  keys <- setdiff(keys, c(""))
  missing_keys <- keys[!vapply(keys, function(k) grepl(k, mod_txt, fixed = TRUE), logical(1))]
  expect_equal(missing_keys, character(0), info = paste(missing_keys, collapse = " | "))
})

test_that("D11: spatial_aggregate_bins aggregates standard Visium pixel grids monotonically", {
  # Simulate standard Visium (65 x 64 = 4,160 spots, span ~12,000 px, pitch ~185 px)
  grid <- expand.grid(gx = seq_len(65L), gy = seq_len(64L))
  visium_df <- data.frame(
    id = paste0("spot_", seq_len(nrow(grid))),
    x = grid$gx * 185,
    y = grid$gy * 185,
    cluster = rep(c("C0", "C1", "C2", "C3"), length.out = nrow(grid)),
    value = seq_len(nrow(grid)) / nrow(grid),
    stringsAsFactors = FALSE
  )
  expect_equal(nrow(visium_df), 4160L)
  b0  <- spatial_aggregate_bins(visium_df, bin_size_um = 0, value_col = "value")
  b8  <- spatial_aggregate_bins(visium_df, bin_size_um = 8, value_col = "value")
  b16 <- spatial_aggregate_bins(visium_df, bin_size_um = 16, value_col = "value")
  b32 <- spatial_aggregate_bins(visium_df, bin_size_um = 32, value_col = "value")
  expect_equal(nrow(b0), 4160L)
  expect_lt(nrow(b8), nrow(visium_df))
  expect_lt(nrow(b16), nrow(b8))
  expect_lt(nrow(b32), nrow(b16))

  # Dense Visium HD-like grid (pitch 2 um, span 1000 px, 2,500 spots) keeps exact um aggregation
  hd_grid <- expand.grid(gx = seq_len(50L), gy = seq_len(50L))
  hd_df <- data.frame(
    id = paste0("hd_", seq_len(nrow(hd_grid))),
    x = hd_grid$gx * 2,
    y = hd_grid$gy * 2,
    cluster = "C0",
    value = 1,
    stringsAsFactors = FALSE
  )
  hd_b16 <- spatial_aggregate_bins(hd_df, bin_size_um = 16, value_col = "value")
  expect_lt(nrow(hd_b16), nrow(hd_df))
})
