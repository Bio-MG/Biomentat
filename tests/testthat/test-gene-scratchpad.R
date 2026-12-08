# tests/testthat/test-gene-scratchpad.R
# BH-28 : Global Gene Scratchpad unit tests + app wiring checks

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
source(file.path(ts_project_root(), "tools/pkg_skeleton/R/gene_scratchpad.R"))

test_that("ts_scratchpad_new creates valid canonical state", {
  pad <- ts_scratchpad_new()
  expect_identical(pad$version, 1L)
  expect_identical(pad$genes, character(0))
  expect_identical(pad$sources, list())

  pad2 <- ts_scratchpad_new(c(" CD4 ", "TP53", "CD4", "", NA), source = "bulk_de", label = "A_vs_B")
  expect_identical(pad2$genes, c("CD4", "TP53"))
  expect_identical(length(pad2$sources), 1L)
  expect_identical(pad2$sources[[1L]]$source, "bulk_de")
  expect_identical(pad2$sources[[1L]]$label, "A_vs_B")
  expect_identical(pad2$active_label, "A_vs_B")
})

test_that("ts_scratchpad_parse handles CSV, newlines, and R vector syntax", {
  expect_identical(ts_scratchpad_parse("TP53, CD4; PTPRC\nMS4A1  TP53"),
                   c("TP53", "CD4", "PTPRC", "MS4A1"))
  expect_identical(ts_scratchpad_parse('c("CD3D", "CD8A", "CD3D")'),
                   c("CD3D", "CD8A"))
  expect_identical(ts_scratchpad_parse("   "), character(0))
  expect_identical(ts_scratchpad_parse(NULL), character(0))
})

test_that("ts_scratchpad_add, remove, and clear mutate version and preserve order", {
  p0 <- ts_scratchpad_new(c("TP53", "CD4"), source = "manual")
  p1 <- ts_scratchpad_add(p0, c("CD4", "PTPRC", "MS4A1"), source = "sc_viz", label = "feature")
  expect_identical(p1$version, 2L)
  expect_identical(p1$genes, c("TP53", "CD4", "PTPRC", "MS4A1"))
  expect_identical(p1$sources[[2L]]$n_added, 2L)

  p2 <- ts_scratchpad_remove(p1, c("CD4", "MISSING"))
  expect_identical(p2$version, 3L)
  expect_identical(p2$genes, c("TP53", "PTPRC", "MS4A1"))

  p3 <- ts_scratchpad_clear(p2)
  expect_identical(p3$version, 4L)
  expect_identical(p3$genes, character(0))
})

test_that("ts_scratchpad_intersect supports exact and case-insensitive matching with limit", {
  pad <- ts_scratchpad_new(c("TP53", "cd4", "PTPRC", "NOTFOUND"))
  univ <- c("Cd4", "PTPRC", "Tp53", "GAPDH")
  matched <- ts_scratchpad_intersect(pad, univ, case_insensitive = TRUE)
  expect_identical(matched, c("PTPRC", "Tp53", "Cd4"))

  exact_only <- ts_scratchpad_intersect(pad, univ, case_insensitive = FALSE)
  expect_identical(exact_only, "PTPRC")

  capped <- ts_scratchpad_intersect(pad, univ, case_insensitive = TRUE, limit = 2L)
  expect_identical(length(capped), 2L)
})

test_that("ts_scratchpad_format_r formats empty and populated baskets", {
  expect_identical(ts_scratchpad_format_r(character(0)), "character(0)")
  expect_identical(ts_scratchpad_format_r(c("CD4", "PTPRC")), 'c("CD4", "PTPRC")')
})

test_that("app.R wires gene_scratchpad.R, dock pill, and session state", {
  root <- if (file.exists("app.R")) "." else normalizePath(file.path("..", ".."), mustWork = FALSE)
  app_txt <- paste(readLines(file.path(root, "app.R"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl('tools/pkg_skeleton/R/gene_scratchpad.R', app_txt, fixed = TRUE))
  expect_true(grepl('ts_dock_pill_scratchpad', app_txt, fixed = TRUE))
  expect_true(grepl('global_scratchpad_pip', app_txt, fixed = TRUE))
  expect_true(grepl('gene_scratchpad = ts_scratchpad_new()', app_txt, fixed = TRUE))
})
