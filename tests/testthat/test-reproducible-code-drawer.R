test_that("F-10 ts_collect_session_provenance and ts_generate_live_r_script work on empty and populated state", {
  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/reproducible_code_drawer.R"))

  # Empty state
  prov0 <- ts_collect_session_provenance(NULL)
  expect_false(prov0$modalities$single_cell$loaded)
  expect_false(prov0$modalities$spatial$loaded)
  expect_false(prov0$modalities$bulk_rna$loaded)

  scr0 <- ts_generate_live_r_script(NULL)
  expect_type(scr0, "character")
  expect_no_error(parse(text = scr0))

  # Populated state (including list-shaped bulk_obj as in live Shiny app)
  gd <- list(
    global_palette = "okabe_ito",
    language = "en",
    bulk_de_method = "limma-voom",
    bulk_obj = list(counts = matrix(1:20, nrow = 5, ncol = 4)),
    gene_scratchpad = list(
      genes = c("TP53", "EGFR", "SOD2"),
      clusters = "C0",
      rois = "ROI_10_spots",
      signatures = "Bulk_Top10"
    )
  )
  prov1 <- ts_collect_session_provenance(gd)
  expect_equal(prov1$active_palette, "okabe_ito")
  expect_true(prov1$modalities$bulk_rna$loaded)
  expect_equal(prov1$modalities$bulk_rna$n_features, 5L)
  expect_equal(prov1$modalities$bulk_rna$n_obs, 4L)
  expect_equal(prov1$study_cart$genes, c("TP53", "EGFR", "SOD2"))

  scr1 <- ts_generate_live_r_script(gd)
  expect_no_error(parse(text = scr1))
  expect_true(grepl("okabe_ito", scr1, fixed = TRUE))
  expect_true(grepl("TP53", scr1, fixed = TRUE))
  expect_true(grepl("limma-voom", scr1, fixed = TRUE))
})
