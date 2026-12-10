# tests/testthat/test-spatial-lr-autoload.R
# v1.4 P2.2 : CellChatDB / canonical LR auto-loader + collapsed CSV toggle

suppressPackageStartupMessages(library(shiny))
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
if (!exists("i18n", envir = globalenv(), inherits = FALSE)) {
  assign("i18n", list(t = function(key, ...) key), envir = globalenv())
}
source(file.path(ts_project_root(), "modules/spatial/mod_spatial_lr.R"))

test_that("P2.2 detects human vs mouse gene symbol conventions", {
  expect_identical(.spatial_lr_detect_species(c("CD274", "PDCD1", "CXCL12", "VEGFA")), "human")
  expect_identical(.spatial_lr_detect_species(c("Cd274", "Pdcd1", "Cxcl12", "Vegfa")), "mouse")
  expect_identical(.spatial_lr_detect_species(c("Gene_1", "Gene_2")), "human")
})

test_that("P2.2 auto-loads CellChatDB or embedded canonical LR pairs by species", {
  res_h <- .spatial_lr_load_database(species = "auto", avail_genes = c("CD274", "PDCD1", "VEGFA"))
  expect_true(is.data.frame(res_h$pairs))
  expect_true(all(c("ligand", "receptor") %in% colnames(res_h$pairs)))
  expect_true(nrow(res_h$pairs) >= 40L)
  expect_identical(res_h$species, "human")

  res_m <- .spatial_lr_load_database(species = "auto", avail_genes = c("Cd274", "Pdcd1", "Vegfa"))
  expect_identical(res_m$species, "mouse")
  expect_true("Cd274" %in% res_m$pairs$ligand)
})

test_that("P2.2 collapses custom CSV upload under details toggle in UI", {
  html <- as.character(mod_spatial_lr_controls_ui("lr_test"))
  expect_true(grepl("<details", html, fixed = TRUE))
  expect_true(grepl("lr_species", html, fixed = TRUE))
  expect_true(grepl("lr_db_badge", html, fixed = TRUE))
  expect_true(grepl("lr_csv", html, fixed = TRUE))
})
