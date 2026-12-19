# =============================================================================
# test-report-coverage-f20.R — M3 (F-20) Full-Report Coverage Sprint (>= 65%)
# =============================================================================

test_that("F-20 OUTPUT_DIRECTORY.json meets >= 65% analytical coverage across Bulk, SC, Spatial, and >= 80% Proteomics", {
  skip_if_not_installed("jsonlite")
  root <- ts_project_root()
  json_path <- file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.json")
  expect_true(file.exists(json_path))

  od <- jsonlite::fromJSON(json_path, simplifyVector = TRUE)
  expect_true(is.data.frame(od$summary))
  expect_true(is.data.frame(od$outputs))

  sum_by_branch <- stats::setNames(od$summary$coverage_pct, od$summary$branch)
  expect_gte(sum_by_branch[["Bulk RNA-seq"]], 65.0)
  expect_gte(sum_by_branch[["Single-Cell RNA-seq"]], 65.0)
  expect_gte(sum_by_branch[["Spatial Transcriptomics"]], 65.0)
  expect_gte(sum_by_branch[["Generic Omics \u2014 Proteomics & PTM"]], 80.0)

  # Recompute coverage_pct directly from analytical Plot + Table rows
  for (br in c("Bulk RNA-seq", "Single-Cell RNA-seq", "Spatial Transcriptomics",
               "Generic Omics \u2014 Proteomics & PTM")) {
    rows <- od$outputs[od$outputs$branch == br & od$outputs$type %in% c("Plot", "Table"), , drop = FALSE]
    expect_true(nrow(rows) > 0L, info = paste("No analytical rows for", br))
    n_in <- sum(rows$report_status %in% c("In Report", "In Consolidated"))
    n_ui <- sum(rows$report_status == "UI-only")
    n_ms <- sum(rows$report_status == "Missing (Blind Spot)")
    denom <- n_in + n_ui + n_ms
    expect_gt(denom, 0L)
    calc_pct <- round(100 * n_in / denom, 1)
    expect_equal(calc_pct, sum_by_branch[[br]], tolerance = 0.05,
                 info = paste("Summary vs rows mismatch for", br))
  }
})

test_that("F-20 generate_output_directory.R is truthful against .Rmd templates (no stale regex inflation)", {
  root <- ts_project_root()
  gen_path <- file.path(root, "tools", "generate_output_directory.R")
  expect_true(file.exists(gen_path))

  # Source helper functions cleanly in isolated env without executing main()
  lines <- readLines(gen_path, warn = FALSE, encoding = "UTF-8")
  # Strip top-level execution block (if any) by parsing and evaluating function defs only
  exprs <- parse(text = lines)
  env <- new.env(parent = globalenv())
  for (ex in exprs) {
    if (is.call(ex) && identical(as.character(ex[[1L]]), "<-")) {
      rhs <- ex[[3L]]
      if (is.call(rhs) && identical(as.character(rhs[[1L]]), "function")) {
        eval(ex, envir = env)
      }
    }
  }
  env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  expect_true(is.function(env$.determine_report_status))
  expect_true(is.function(env$.scan_report_coverage))

  withr::local_dir(root)
  rpt <- env$.scan_report_coverage()
  empty_rpt <- list(
    bulk_sections = character(0), bulk_text = "",
    sc_sections = character(0), sc_text = "",
    spatial_sections = character(0), spatial_text = ""
  )

  # Adversarial truthfulness check: empty rpt MUST downgrade report-wired rows to UI-only
  expect_identical(
    env$.determine_report_status("Bulk RNA-seq", "modules/bulk/mod_bulk_signatures.R",
                                 "sig_heatmap", "Plot", empty_rpt),
    "UI-only"
  )
  expect_identical(
    env$.determine_report_status("Bulk RNA-seq", "modules/bulk/mod_bulk_signatures.R",
                                 "sig_heatmap", "Plot", rpt),
    "In Report"
  )
  expect_identical(
    env$.determine_report_status("Single-Cell RNA-seq", "modules/sc/mod_sc_communication.R",
                                 "comm_dotplot", "Plot", empty_rpt),
    "UI-only"
  )
  expect_identical(
    env$.determine_report_status("Single-Cell RNA-seq", "modules/sc/mod_sc_communication.R",
                                 "comm_dotplot", "Plot", rpt),
    "In Report"
  )
  expect_identical(
    env$.determine_report_status("Spatial Transcriptomics", "modules/spatial/mod_spatial_lr.R",
                                 "lr_pairs_table", "Table", empty_rpt),
    "UI-only"
  )
  expect_identical(
    env$.determine_report_status("Spatial Transcriptomics", "modules/spatial/mod_spatial_lr.R",
                                 "lr_pairs_table", "Table", rpt),
    "In Report"
  )
})

test_that("F-20 OUTPUT_DIRECTORY.json report_sections and In Report tokens match .Rmd templates", {
  skip_if_not_installed("jsonlite")
  root <- ts_project_root()
  od <- jsonlite::fromJSON(
    file.path(root, "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.json"),
    simplifyVector = TRUE
  )

  bulk_txt <- paste(readLines(file.path(root, "reports", "bulk_report_template.Rmd"),
                              warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  sc_txt <- paste(readLines(file.path(root, "reports", "sc_report_template.Rmd"),
                            warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  sp_child_lines <- readLines(file.path(root, "reports", "spatial_report_dataset_child.Rmd"),
                              warn = FALSE, encoding = "UTF-8")
  sp_txt <- paste(c(
    readLines(file.path(root, "reports", "spatial_report_template.Rmd"),
              warn = FALSE, encoding = "UTF-8"),
    sp_child_lines
  ), collapse = "\n")

  # Section checks
  expect_true(all(c("pca", "qc", "volcano", "heatmap", "table", "pathway",
                    "signatures", "pattern", "wgcna", "network",
                    "survival", "dose", "multi", "generic_omics") %in% od$report_sections$bulk))
  expect_true(all(c("qc", "dim", "annotation", "rarity", "markers", "correlation",
                    "pathway", "trajectory", "velocity", "communication",
                    "da", "custom_viz", "pseudobulk", "datasets") %in% od$report_sections$sc))
  expect_true(all(c("overview", "qc", "cluster", "deconv", "moran", "niche",
                    "lr", "hotspot", "umap", "custom_viz", "multi") %in% od$report_sections$spatial))

  # Newly wired helper/render tokens verified verbatim in templates
  bulk_tokens <- c(
    "plot_bulk_batch_scree", "plot_volcano_replicate_drilldown",
    "plot_updown_barchart", "plot_venn_contrasts", "plot_pathway_dotplot",
    "plot_pathway_network", "build_pathway_scores_export",
    "plot_pathway_scores_heatmap", "plot_pathway_scores_pca",
    "build_signature_scores_export", "plot_pattern_profiles",
    "build_pattern_table_export", "plot_wgcna_soft_threshold",
    "build_wgcna_export", "plot_wgcna_trait_heatmap", "plot_bulk_network",
    "build_bulk_network_table_export", "plot_survival_km",
    "build_survival_export", "plot_dose_response_curve",
    "build_dose_table_export", "bulk_multi_summary",
    "ts_plot_mnar_missingness", "ts_plot_missingness_heatmap",
    "ts_plot_imputation_diagnostic"
  )
  for (tok in bulk_tokens) {
    expect_match(bulk_txt, tok, fixed = TRUE, info = paste("Missing Bulk .Rmd token:", tok))
  }

  sc_tokens <- c(
    "sc_qc_compute_sample_metrics", "plot_pathway_network",
    "plot_communication_dotplot", "plot_communication_pathway_heatmap",
    "plot_communication_circle", "plot_communication_alluvial",
    "plot_milo_da_embedding", "plot_sccoda_effects",
    "plot_da_cross_concordance", "plot_volcano_bulk", "plot_ma_bulk",
    "sc_plot_traj_de_volcano", "sc_prop_de_plot"
  )
  for (tok in sc_tokens) {
    expect_match(sc_txt, tok, fixed = TRUE, info = paste("Missing SC .Rmd token:", tok))
  }
  # Broken build_qc_summary_table() removed from sc_report_template.Rmd
  expect_false(grepl("build_qc_summary_table(", sc_txt, fixed = TRUE))

  sp_tokens <- c(
    "plot_spatial_hoodscan_colocal", "plot_spatial_hoodscan_entropy",
    "plot_spatial_voyager_local", "compute_composition_differential",
    "hotspot_result", "lr_result", "enrichment_result", "ripley_result"
  )
  for (tok in sp_tokens) {
    expect_match(sp_txt, tok, fixed = TRUE, info = paste("Missing Spatial .Rmd token:", tok))
  }

  # Spatial child template chunks must remain strictly anonymous (no named chunks)
  chunk_headers <- sp_child_lines[grepl("^```\\{r", sp_child_lines)]
  expect_gt(length(chunk_headers), 5L)
  expect_true(all(grepl("^```\\{r(\\s*,|\\s*\\})", chunk_headers)),
              info = "All chunks in spatial_report_dataset_child.Rmd must remain anonymous")
})

test_that("F-20 Bulk, SC, and Spatial report modules expose expanded sections and forward state snapshots", {
  skip_if_not_installed("shiny")
  suppressPackageStartupMessages(library(shiny))
  root <- ts_project_root()

  # --- 1. Bulk report module UI + render_params ---
  old_i18n <- if (exists("i18n", envir = globalenv())) get("i18n", envir = globalenv()) else NULL
  old_trp <- if (exists(".tr_plain", envir = globalenv())) get(".tr_plain", envir = globalenv()) else NULL
  old_ip <- if (exists("i18n_plain", envir = globalenv())) get("i18n_plain", envir = globalenv()) else NULL
  assign("i18n", list(t = function(k) k), envir = globalenv())
  assign(".tr_plain", function(k) k, envir = globalenv())
  assign("i18n_plain", function(k) k, envir = globalenv())
  on.exit({
    if (is.null(old_i18n)) rm("i18n", envir = globalenv()) else assign("i18n", old_i18n, envir = globalenv())
    if (is.null(old_trp)) rm(".tr_plain", envir = globalenv()) else assign(".tr_plain", old_trp, envir = globalenv())
    if (is.null(old_ip)) rm("i18n_plain", envir = globalenv()) else assign("i18n_plain", old_ip, envir = globalenv())
  }, add = TRUE)

  bulk_env <- new.env(parent = globalenv())
  bulk_env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  sys.source(file.path(root, "modules", "bulk", "mod_bulk_report.R"), envir = bulk_env)

  bulk_ui_html <- as.character(bulk_env$mod_bulk_report_ui("b_rep"))
  for (sec in c("signatures", "pattern", "wgcna", "network", "survival", "dose", "multi", "generic_omics")) {
    expect_match(bulk_ui_html, sprintf('value="%s"', sec), fixed = TRUE)
  }

  bulk_mod_src <- paste(readLines(file.path(root, "modules", "bulk", "mod_bulk_report.R"),
                                  warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  for (prm in c("filtered_counts", "pathway_scores", "pathway_dir_results",
                "pathway_comp_results", "signature_scores", "wgcna_power",
                "wgcna_modules", "pattern_result", "dose_result",
                "survival_km", "survival_cox", "network_result",
                "bulk_datasets", "bulk_multi_comparison")) {
    expect_match(bulk_mod_src, paste0(prm, "\\s*="), perl = TRUE,
                 info = paste("Missing Bulk render_params forwarding:", prm))
  }

  # --- 2. SC report module UI, render_params & additive state publishing ---
  sc_mod_src <- paste(readLines(file.path(root, "modules", "sc", "mod_sc.R"),
                                warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(sc_mod_src, '"pseudobulk"', fixed = TRUE)
  expect_match(sc_mod_src, '"datasets"', fixed = TRUE)
  for (prm in c("traj_de_result", "pseudobulk_result", "pseudobulk_agg_meta",
                "prop_de_result", "sc_datasets")) {
    expect_match(sc_mod_src, paste0(prm, "\\s*="), perl = TRUE,
                 info = paste("Missing SC render_params forwarding:", prm))
  }
  sc_traj_src <- paste(readLines(file.path(root, "modules", "sc", "mod_sc_trajectory.R"),
                                 warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(sc_traj_src, "traj_de_result", fixed = TRUE)
  sc_pb_src <- paste(readLines(file.path(root, "modules", "sc", "mod_sc_pseudobulk.R"),
                               warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(sc_pb_src, "pseudobulk_agg_meta", fixed = TRUE)
  expect_match(sc_pb_src, "prop_de_result", fixed = TRUE)

  # --- 3. Spatial report module testServer snapshot forwarding + mod_spatial.R caching ---
  sp_mod_src <- paste(readLines(file.path(root, "modules", "spatial", "mod_spatial.R"),
                                warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  for (fld in c("hoodscan_result", "voyager_result", "lr_result", "lr_params", "hotspot_params")) {
    expect_match(sp_mod_src, sprintf('"%s"', fld), fixed = TRUE,
                 info = paste("Missing .cacheable_fields entry:", fld))
  }

  sp_rep_env <- new.env(parent = globalenv())
  sp_rep_env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  sp_rep_env$.t_fmt <- function(tpl, ...) {
    vals <- list(...)
    for (nm in names(vals)) tpl <- gsub(paste0("{", nm, "}"), format(vals[[nm]]), tpl, fixed = TRUE)
    tpl
  }
  sys.source(file.path(root, "tools", "pkg_skeleton", "R", "spatial_report.R"), envir = sp_rep_env)
  sys.source(file.path(root, "modules", "spatial", "mod_spatial_report.R"), envir = sp_rep_env)

  sp_ui_html <- as.character(sp_rep_env$mod_spatial_report_controls_ui("sp_rep"))
  expect_match(sp_ui_html, 'value="lr"', fixed = TRUE)
  expect_match(sp_ui_html, 'value="hotspot"', fixed = TRUE)

  gd_sp <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    spatial_obj = list(project = "DemoSp", technology = "Visium", n_total = 10L),
    spatial_datasets = list(),
    active_spatial_dataset = "DemoSp",
    spatial_results_cache = list(),
    spatial_multi_integration = NULL
  )
  srv_sp <- shiny::reactiveValues(
    qc_metrics = data.frame(nCount_Spatial = 1:5),
    enrichment_result = list(z_scores = matrix(1, 2, 2)),
    ripley_result = list(curves = data.frame(r = 1:3)),
    hoodscan_result = list(cluster_summary = data.frame(cluster = "C1")),
    voyager_result = list(global_moran = data.frame(gene = "G1", I = 0.4)),
    lr_result = list(pair_scores = data.frame(ligand = "L1", receptor = "R1", z_score = 3.1)),
    lr_params = list(radius = 50),
    hotspot_result = list(scores = 1:5),
    hotspot_params = list(k = 6L),
    last_report = NULL
  )

  shiny::testServer(
    sp_rep_env$mod_spatial_report_server,
    args = list(global_data = gd_sp, shared_rv = srv_sp),
    {
      snap <- .snapshot_results()
      for (k in c("enrichment_result", "ripley_result", "hoodscan_result",
                  "voyager_result", "lr_result", "lr_params",
                  "hotspot_result", "hotspot_params")) {
        expect_false(is.null(snap[[k]]), info = paste("Snapshot dropped:", k))
      }
    }
  )
})

test_that("F-20 pandoc-guarded rmarkdown::render() smoke check succeeds for Bulk, SC, and Spatial templates", {
  if (!rmarkdown::pandoc_available()) {
    cands <- c(
      Sys.getenv("RSTUDIO_PANDOC", unset = ""),
      "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
      dirname(Sys.which("pandoc"))
    )
    pd <- cands[nzchar(cands) & (file.exists(file.path(cands, "pandoc.exe")) |
                                   file.exists(file.path(cands, "pandoc")))][1L]
    if (!is.na(pd) && nzchar(pd)) {
      withr::local_envvar(RSTUDIO_PANDOC = pd)
    }
  }
  skip_if_not(rmarkdown::pandoc_available(), "pandoc is required for rmarkdown::render() smoke test")

  root <- ts_project_root()
  suppressPackageStartupMessages({
    for (pkg in c("ggplot2", "dplyr", "ggrepel", "viridis", "RColorBrewer", "patchwork", "DT", "scattermore", "Matrix")) {
      if (requireNamespace(pkg, quietly = TRUE)) library(pkg, character.only = TRUE)
    }
  })
  render_env <- new.env(parent = globalenv())
  manifest <- readLines(file.path(root, "R", ".sources_manifest.txt"), warn = FALSE)
  pure_files <- manifest[grepl("^tools/pkg_skeleton/R/.*\\.R$", manifest)]
  for (rel in pure_files) {
    p <- file.path(root, rel)
    if (file.exists(p)) sys.source(p, envir = render_env)
  }

  tmp_dir <- tempfile("f20_render_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

  # 1. Bulk smoke render
  bulk_rmd <- file.path(tmp_dir, "bulk_report_template.Rmd")
  file.copy(file.path(root, "reports", "bulk_report_template.Rmd"), bulk_rmd, overwrite = TRUE)
  vst <- matrix(rnorm(60, 10, 2), nrow = 10L, ncol = 6L,
                dimnames = list(paste0("G", 1:10), c("C1", "C2", "C3", "T1", "T2", "T3")))
  meta_b <- data.frame(
    sample = colnames(vst),
    condition = c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"),
    row.names = colnames(vst),
    stringsAsFactors = FALSE
  )
  de_b <- data.frame(
    gene = rownames(vst), baseMean = rep(100, 10L),
    log2FoldChange = c(2.5, -2.1, 1.8, -1.5, 0.2, 0.1, -0.3, 1.4, -1.2, 0.05),
    padj = c(0.001, 0.002, 0.01, 0.02, 0.5, 0.6, 0.7, 0.03, 0.04, 0.9),
    stringsAsFactors = FALSE
  )
  bulk_out <- file.path(tmp_dir, "bulk_smoke.html")
  res_b <- rmarkdown::render(
    input = bulk_rmd,
    output_format = "html_document",
    output_file = bulk_out,
    params = list(
      vst_mat = vst,
      metadata = meta_b,
      de_results = de_b,
      contrast_name = "treat_vs_ctrl",
      sections = c("pca", "qc", "volcano", "heatmap", "table"),
      interactive = FALSE
    ),
    envir = new.env(parent = render_env),
    quiet = TRUE
  )
  expect_true(file.exists(res_b))
  expect_gt(file.info(res_b)$size, 1000)

  # 2. SC smoke render
  sc_rmd <- file.path(tmp_dir, "sc_report_template.Rmd")
  file.copy(file.path(root, "reports", "sc_report_template.Rmd"), sc_rmd, overwrite = TRUE)
  sc_out <- file.path(tmp_dir, "sc_smoke.html")
  res_sc <- rmarkdown::render(
    input = sc_rmd,
    output_format = "html_document",
    output_file = sc_out,
    params = list(
      sc_obj = NULL,
      sections = c("qc", "pseudobulk", "datasets"),
      interactive = FALSE
    ),
    envir = new.env(parent = render_env),
    quiet = TRUE
  )
  expect_true(file.exists(res_sc))
  expect_gt(file.info(res_sc)$size, 1000)

  # 3. Spatial smoke render (including matrix sketch + direct spatial_lr_score() output)
  sp_rmd <- file.path(tmp_dir, "spatial_report_template.Rmd")
  file.copy(file.path(root, "reports", "spatial_report_template.Rmd"), sp_rmd, overwrite = TRUE)
  file.copy(file.path(root, "reports", "spatial_report_dataset_child.Rmd"),
            file.path(tmp_dir, "spatial_report_dataset_child.Rmd"), overwrite = TRUE)
  sp_ids <- paste0("s", 1:12)
  sp_coords <- data.frame(
    id = sp_ids,
    x = rep(1:4, times = 3L),
    y = rep(1:3, each = 4L),
    stringsAsFactors = FALSE
  )
  sp_expr <- matrix(
    abs(sin(seq_len(48L))) + 0.5,
    nrow = 4L, ncol = 12L,
    dimnames = list(c("L1", "R1", "L2", "R2"), sp_ids)
  )
  lr_res <- render_env$spatial_lr_score(
    coords = sp_coords,
    expr_mat = sp_expr,
    lr_pairs = data.frame(ligand = c("L1", "L2"), receptor = c("R1", "R2"), stringsAsFactors = FALSE),
    k_neighbors = 4,
    n_perm = 5
  )
  expect_false("pair_name" %in% names(lr_res$pair_scores))
  expect_false("signif" %in% names(lr_res$pair_scores))

  ds1 <- render_env$build_spatial_report_dataset(
    list(project = "DemoSp", technology = "Visium", n_total = 12L,
         coords = sp_coords,
         sketch = sp_expr),
    results = list(lr_result = lr_res)
  )
  sp_out <- file.path(tmp_dir, "spatial_smoke.html")
  res_sp <- rmarkdown::render(
    input = sp_rmd,
    output_format = "html_document",
    output_file = sp_out,
    params = list(
      datasets = list(DemoSp = ds1),
      active_dataset = "DemoSp",
      sections = c("overview", "qc", "lr", "hotspot"),
      interactive = FALSE
    ),
    envir = new.env(parent = render_env),
    quiet = TRUE
  )
  expect_true(file.exists(res_sp))
  expect_gt(file.info(res_sp)$size, 1000)
})
