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

test_that("A-PM-18 R command history ledger records, validates, filters, renders, exports, and wires into ReproCapsule", {
  root <- normalizePath(file.path(test_path("..", "..")), winslash = "/")
  source(file.path(root, "tools/pkg_skeleton/R/defaults.R"))
  source(file.path(root, "tools/pkg_skeleton/R/reproducible_code_drawer.R"))

  expect_s3_class(.ts_rhist_stop("err"), "repro_history_error")

  h0 <- ts_r_history_init(session_id = "test_sess_1")
  expect_s3_class(h0, "ts_r_command_history")
  expect_identical(h0$schema, "biomentat-r-history/v1")

  # Append raw call + param-formatted call with assignment
  h1 <- ts_r_history_append(h0, step = "Set seed", call_expr = "set.seed(42L)", module = "session")
  h2 <- ts_r_history_append(
    h1,
    step = "Filter counts",
    call_expr = "filter_bulk_counts",
    params = list(min_count = 10L, min_samples = 3L),
    assign_to = "filtered_mat",
    module = "bulk_de",
    comment = "Standard low-count filter"
  )
  # Immutability check
  expect_equal(length(h0$entries), 0L)
  expect_equal(length(h2$entries), 2L)
  expect_match(h2$entries[[2L]]$r_code, "filtered_mat <- filter_bulk_counts(min_count = 10L, min_samples = 3L)", fixed = TRUE)

  # Render full and module-filtered scripts — both guaranteed parseable
  scr_full <- ts_r_history_render_script(h2)
  expect_no_error(parse(text = scr_full))
  expect_true(grepl("Step 2 [bulk_de]", scr_full, fixed = TRUE))
  expect_true(grepl("utils::sessionInfo()", scr_full, fixed = TRUE))

  scr_mod <- ts_r_history_render_script(h2, modules = "bulk_de", include_session_info = FALSE)
  expect_no_error(parse(text = scr_mod))
  expect_false(grepl("set.seed(42L)", scr_mod, fixed = TRUE))
  expect_true(grepl("filtered_mat <- filter_bulk_counts", scr_mod, fixed = TRUE))

  # Auto-synthesize from session state
  gd <- list(
    global_palette = "okabe_ito",
    language = "fr",
    bulk_de_method = "DESeq2",
    bulk_obj = list(counts = matrix(1:20, nrow = 5, ncol = 4)),
    gene_scratchpad = list(genes = c("TP53", "MYC"))
  )
  hs <- ts_r_history_from_session(gd)
  expect_gte(length(hs$entries), 3L)
  scr_s <- ts_r_history_render_script(hs)
  expect_no_error(parse(text = scr_s))
  expect_true(grepl("study_cart_genes", scr_s, fixed = TRUE))

  # Confined export to disk + traversal refusal
  tmp_root <- tempfile("rhist_root_")
  dir.create(tmp_root, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE, force = TRUE), add = TRUE)
  out_r <- file.path(tmp_root, "Rhistory.R")
  expect_true(nzchar(.ts_rhist_confine(out_r, allowed_roots = tmp_root)))
  ex <- ts_r_history_export(h2, path = out_r, allowed_roots = tmp_root)
  expect_true(file.exists(ex$path))
  expect_equal(ex$n_commands, 2L)
  expect_gt(ex$bytes, 50L)
  expect_true(nzchar(ex$sha256))
  expect_no_error(parse(file = ex$path))

  # Validation & security error guards
  expect_error(ts_r_history_append(h0, step = "Broken", call_expr = "x <- (1 + "), class = "repro_history_error")
  expect_error(ts_r_history_export(h2, path = file.path(tmp_root, "..", "escape.R"), allowed_roots = tmp_root),
               class = "repro_history_error")
  expect_error(ts_r_history_export(h2, path = paste0(tmp_root, "_evil/a.R"), allowed_roots = tmp_root),
               class = "repro_history_error")

  # ReproCapsule integration & UI wiring check
  cap_txt <- paste(readLines(file.path(root, "tools", "pkg_skeleton", "R", "repro_capsule.R"), warn = FALSE), collapse = "\n")
  hub_txt <- paste(readLines(file.path(root, "modules", "session", "mod_cross_omics_hub.R"), warn = FALSE), collapse = "\n")
  expect_match(cap_txt, "Rhistory.R", fixed = TRUE)
  expect_match(hub_txt, "conc_r_history_dl", fixed = TRUE)
  expect_match(hub_txt, "conc_r_history_ui", fixed = TRUE)
})
