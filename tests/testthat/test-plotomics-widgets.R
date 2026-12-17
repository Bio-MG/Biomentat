source_project_file("tools/pkg_skeleton/R/plotomics_widgets.R")

test_that("ts_plotomics_available detects plotomics in R 4.6", {
  expect_true(ts_plotomics_available())
})

test_that("ts_plotomics_volcano_df validates and cleans DE results", {
  expect_error(ts_plotomics_volcano_df(data.frame()), class = "plotomics_widget_error")
  expect_error(ts_plotomics_volcano_df(data.frame(a = 1)), class = "plotomics_widget_error")

  df <- data.frame(
    gene = c("TP53", "EGFR", "BAD1", "BAD2"),
    log2FoldChange = c(2.5, -1.8, NA_real_, Inf),
    padj = c(0, 1e-4, 0.05, 0.01),
    stringsAsFactors = FALSE
  )
  out <- ts_plotomics_volcano_df(df)
  expect_equal(nrow(out), 2L)
  expect_equal(out$label, c("TP53", "EGFR"))
  expect_true(all(is.finite(out$x)))
  expect_true(all(is.finite(out$y)))
  expect_equal(out$y[1L], 300)
})

test_that("ts_plotomics_volcano and ts_plotomics_embedding return htmlwidgets", {
  de_df <- data.frame(
    gene = paste0("G", seq_len(25)),
    log2FoldChange = seq(-3, 3, length.out = 25),
    padj = c(1e-6, 1e-4, rep(0.2, 23)),
    stringsAsFactors = FALSE
  )
  w_vol <- ts_plotomics_volcano(de_df, lfc_thresh = 1, padj_thresh = 0.05, label_top_n = 5L)
  expect_s3_class(w_vol, "htmlwidget")
  expect_s3_class(w_vol, "volcano")

  emb_df <- data.frame(
    x = rnorm(30),
    y = rnorm(30),
    cluster = rep(c("C0", "C1", "C2"), each = 10),
    stringsAsFactors = FALSE
  )
  w_emb <- ts_plotomics_embedding(emb_df, group_col = "cluster", color_mode = "categorical")
  expect_s3_class(w_emb, "htmlwidget")
  expect_s3_class(w_emb, "embedding")
})
