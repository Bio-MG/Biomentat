# =============================================================================
# test-mod-bulk-de-pm04.R — Acceptance & regression tests for PM-04 UI wiring
# (modules/bulk_de/mod_bulk_de_viz.R + tools/pkg_skeleton/R/perseus_gnps_views.R)
# =============================================================================

source_project_file("tools/pkg_skeleton/R/perseus_gnps_views.R")

.pm04_load_viz_env <- function() {
  viz_env <- new.env(parent = globalenv())
  viz_env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  if (!exists(".strip_i18n_html", envir = viz_env, mode = "function")) {
    viz_env$.strip_i18n_html <- function(x) x
  }
  if (!exists(".tr_fn", envir = viz_env, mode = "function")) {
    viz_env$.tr_fn <- function(gd) function(k) k
  }
  if (!exists("bulk_de_engine_of", envir = viz_env, mode = "function")) {
    viz_env$bulk_de_engine_of <- function(res) attr(res, "de_engine", exact = TRUE)
  }
  sys.source(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_viz.R"),
             envir = viz_env)
  viz_env
}

.pm04_expect_c10_error <- function(expr) {
  err <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) e)
  expect_s3_class(err, "error")
  expect_true(is.null(conditionCall(err)))
}

.pm04_extract_tag <- function(html, id_suffix, tag_name) {
  pattern <- sprintf("<%s\\b[^>]*id=\"[^\"]*%s\"[\\s\\S]*?</%s>|<%s\\b[^>]*id=\"[^\"]*%s\"[^>]*>",
                     tag_name, id_suffix, tag_name, tag_name, id_suffix)
  m <- regexpr(pattern, html, perl = TRUE)
  if (m[1L] < 0L) return("")
  regmatches(html, m)
}

test_that("PM-04 .prepare_pm04_signature_df normalizes columns, trims, deduplicates, and clamps top_n", {
  viz_env <- .pm04_load_viz_env()
  prep <- viz_env$.prepare_pm04_signature_df

  expect_null(prep(NULL))
  expect_null(prep(list(gene = "A", log2FoldChange = 1)))
  expect_null(prep(matrix(1:4, nrow = 2L)))
  expect_null(prep(data.frame()))

  # Table-driven column name normalization (feature / gene / feature_id / rownames + score cols)
  cases <- list(
    list(df = data.frame(gene = c("G1", "G2"), log2FoldChange = c(1.5, -2.5), stringsAsFactors = FALSE)),
    list(df = data.frame(feature_id = c("G1", "G2"), logFC = c(1.5, -2.5), stringsAsFactors = FALSE)),
    list(df = data.frame(feature = c("G1", "G2"), score = c(1.5, -2.5), stringsAsFactors = FALSE)),
    list(df = data.frame(log2FC = c(1.5, -2.5), row.names = c("G1", "G2"), stringsAsFactors = FALSE)),
    list(df = data.frame(value = c(1.5, -2.5), row.names = c("G1", "G2"), stringsAsFactors = FALSE))
  )
  for (cs in cases) {
    out <- prep(cs$df, top_n = 10L)
    expect_s3_class(out, "data.frame")
    expect_identical(colnames(out), c("feature", "score"))
    expect_identical(out$feature, c("G2", "G1"))
    expect_equal(out$score, c(-2.5, 1.5))
  }

  # Whitespace trimming, invalid row filtering, deduplication keeping max abs(score)
  dirty <- data.frame(
    gene = c("  TP53 ", "TP53", "", "   ", NA_character_, "EGFR", "MYC", "KRAS", "BRCA1", "BRCA1"),
    log2FoldChange = c(1.2, -3.8, 5.0, 2.0, 4.0, NA_real_, Inf, NaN, 2.4, -0.5),
    stringsAsFactors = FALSE
  )
  cleaned <- prep(dirty, top_n = 30L)
  expect_identical(cleaned$feature, c("TP53", "BRCA1"))
  expect_equal(cleaned$score, c(-3.8, 2.4))

  all_bad <- data.frame(gene = c("", "  ", NA), log2FoldChange = c(1.0, NA, Inf), stringsAsFactors = FALSE)
  expect_null(prep(all_bad))

  # top_n sanitization (NA / non-finite / non-numeric -> 30L) and [5L, 100L] clamping
  big_df <- data.frame(
    gene = sprintf("F%03d", seq_len(120L)),
    log2FoldChange = seq(0.1, 12.0, length.out = 120L),
    stringsAsFactors = FALSE
  )
  for (bad_n in list(NA, NA_integer_, Inf, -Inf, "abc", numeric(0))) {
    expect_equal(nrow(prep(big_df, top_n = bad_n)), 30L)
  }
  expect_equal(nrow(prep(big_df, top_n = 1L)), 5L)
  expect_equal(nrow(prep(big_df, top_n = -10L)), 5L)
  expect_equal(nrow(prep(big_df, top_n = 500L)), 100L)
  res_12 <- prep(big_df, top_n = 12L)
  expect_equal(nrow(res_12), 12L)
  expect_identical(res_12$feature[1L], "F120")
})

test_that("PM-04 .build_pm04_mirror_plot computes cosine, disambiguates identical labels, and rejects bad inputs cleanly", {
  viz_env <- .pm04_load_viz_env()
  build <- viz_env$.build_pm04_mirror_plot

  c1 <- data.frame(
    gene = paste0("G", 1:8),
    log2FoldChange = c(2.4, -1.8, 1.2, -0.9, 3.1, -2.2, 0.5, -0.3),
    stringsAsFactors = FALSE
  )
  c2 <- data.frame(
    feature_id = paste0("G", 1:8),
    logFC = c(2.0, -1.5, 1.0, -1.1, 2.8, -1.9, -0.4, 0.2),
    stringsAsFactors = FALSE
  )
  contrasts <- list(C1_vs_Ctrl = c1, C2_vs_Ctrl = c2)

  paired <- build(contrasts, "C1_vs_Ctrl", "C2_vs_Ctrl", top_n = 6L)
  expect_true(is.list(paired))
  expect_true(is.numeric(paired$mirror$cosine) && is.finite(paired$mirror$cosine))
  expect_true(paired$mirror$n_matched >= 1L)
  expect_s3_class(paired$plot, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(paired$plot))

  # Identical query_name and ref_name must not collide on scale_color_manual keys
  self_res <- build(contrasts, "C1_vs_Ctrl", "C1_vs_Ctrl", top_n = 6L)
  expect_equal(self_res$mirror$cosine, 1.0, tolerance = 1e-6)
  expect_s3_class(self_res$plot, "ggplot")
  expect_equal(length(unique(as.character(self_res$plot$data$side))), 2L)
  expect_no_warning(ggplot2::ggplot_build(self_res$plot))

  # C10-clean errors on invalid/missing/non-df/empty contrasts
  bad_contrasts <- list(
    C1_vs_Ctrl = c1,
    NotDF = list(gene = "G1", log2FoldChange = 1.0),
    EmptyDF = data.frame(gene = character(0), log2FoldChange = numeric(0)),
    AllNA = data.frame(gene = c("G1", "G2"), log2FoldChange = c(NA_real_, Inf))
  )
  .pm04_expect_c10_error(build(NULL, "C1_vs_Ctrl", "C2_vs_Ctrl"))
  .pm04_expect_c10_error(build("not_a_list", "C1_vs_Ctrl", "C2_vs_Ctrl"))
  .pm04_expect_c10_error(build(bad_contrasts, "Missing", "C1_vs_Ctrl"))
  .pm04_expect_c10_error(build(bad_contrasts, "C1_vs_Ctrl", "Missing"))
  .pm04_expect_c10_error(build(bad_contrasts, "C1_vs_Ctrl", "NotDF"))
  .pm04_expect_c10_error(build(bad_contrasts, "EmptyDF", "C1_vs_Ctrl"))
  .pm04_expect_c10_error(build(bad_contrasts, "C1_vs_Ctrl", "AllNA"))
})

test_that("PM-04 .de_viz_server wires UI tab/controls, preserves selections, guards 1 contrast, and renders 2 contrasts", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")

  viz_env <- .pm04_load_viz_env()

  mat_raw <- matrix(
    seq(16.0, 22.0, length.out = 72L),
    nrow = 12L, ncol = 6L,
    dimnames = list(paste0("P", 1:12), c("C1", "C2", "C3", "T1", "T2", "T3"))
  )
  vst_mat <- mat_raw
  mat_raw[1L, 1L] <- NA_real_

  meta <- data.frame(
    sample_id = colnames(mat_raw),
    condition = c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"),
    row.names = colnames(mat_raw),
    stringsAsFactors = FALSE
  )

  df1 <- data.frame(
    gene = paste0("P", 1:12),
    log2FoldChange = c(2.4, -1.9, 1.5, -0.8, 3.1, -2.2, 0.9, -1.1, 0.4, -0.3, 1.8, -1.4),
    pvalue = rep(0.001, 12L),
    padj = rep(0.01, 12L),
    stringsAsFactors = FALSE
  )
  df2 <- data.frame(
    gene = paste0("P", 1:12),
    log2FoldChange = c(2.1, -1.6, 1.1, -1.0, 2.7, -1.8, -0.6, 0.5, 0.3, -0.2, 1.4, -1.2),
    pvalue = rep(0.002, 12L),
    padj = rep(0.02, 12L),
    stringsAsFactors = FALSE
  )

  wrapper <- function(id, global_data, shared_rv) {
    shiny::moduleServer(id, function(input, output, session) {
      viz_env$.de_viz_server(input, output, session, session$ns, global_data, shared_rv)
    })
  }

  # 1) Single-contrast validate(need(...)) produces shiny.silent.error (no unhandled crash)
  gd1 <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(data_type = "generic_omics", modality = "proteomics", counts = mat_raw, metadata = meta)
  )
  srv1 <- shiny::reactiveValues(
    filtered_counts = mat_raw,
    vst_mat = vst_mat,
    contrasts = list(C1_vs_Ctrl = df1),
    active_contrast = "C1_vs_Ctrl",
    active_condition_col = "condition"
  )
  shiny::testServer(wrapper, args = list(global_data = gd1, shared_rv = srv1), {
    session$setInputs(
      pm04_query_contrast = "C1_vs_Ctrl",
      pm04_ref_contrast = "C1_vs_Ctrl",
      pm04_top_n = 20L
    )
    err <- tryCatch(output$perseus_gnps_mirror_plot, error = function(e) e)
    expect_s3_class(err, "shiny.silent.error")
    expect_s3_class(err, "validation")
  })

  # 2) Two contrasts: UI controls present, selections preserved across renderUI re-render, and mirror plot renders
  gd2 <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(data_type = "generic_omics", modality = "proteomics", counts = mat_raw, metadata = meta)
  )
  srv2 <- shiny::reactiveValues(
    filtered_counts = mat_raw,
    vst_mat = vst_mat,
    contrasts = list(C1_vs_Ctrl = df1, C2_vs_Ctrl = df2),
    active_contrast = "C1_vs_Ctrl",
    active_condition_col = "condition"
  )
  shiny::testServer(wrapper, args = list(global_data = gd2, shared_rv = srv2), {
    ui_txt <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_txt, "bulk_pca_wave1_tabs", fixed = TRUE)
    expect_match(ui_txt, "Miroir GNPS2 (cosinus)", fixed = TRUE)
    expect_match(ui_txt, "pm04_query_contrast", fixed = TRUE)
    expect_match(ui_txt, "pm04_ref_contrast", fixed = TRUE)
    expect_match(ui_txt, "pm04_top_n", fixed = TRUE)
    expect_match(ui_txt, "perseus_gnps_mirror_plot", fixed = TRUE)

    # Set user selections and force renderUI re-render via active_contrast change
    session$setInputs(
      pm04_query_contrast = "C2_vs_Ctrl",
      pm04_ref_contrast = "C1_vs_Ctrl",
      pm04_top_n = 15L
    )
    srv2$active_contrast <- "C2_vs_Ctrl"
    session$flushReact()

    ui_txt2 <- as.character(output$generic_omics_viz_ui$html)
    q_sel_html <- .pm04_extract_tag(ui_txt2, "pm04_query_contrast", "select")
    r_sel_html <- .pm04_extract_tag(ui_txt2, "pm04_ref_contrast", "select")
    n_inp_html <- .pm04_extract_tag(ui_txt2, "pm04_top_n", "input")
    expect_match(q_sel_html, '<option[^>]*value="C2_vs_Ctrl"[^>]*selected', perl = TRUE)
    expect_match(r_sel_html, '<option[^>]*value="C1_vs_Ctrl"[^>]*selected', perl = TRUE)
    expect_match(n_inp_html, 'value="15"', fixed = TRUE)

    plt_out <- output$perseus_gnps_mirror_plot
    expect_true(is.list(plt_out))
    expect_true(is.character(plt_out$src) && nzchar(plt_out$src))
    expect_true(grepl("^data:image/png;base64,", plt_out$src) || file.exists(plt_out$src))

    # Empty/all-NA second contrast produces clean validate(need(...)) rather than crashing
    srv2$contrasts <- list(
      C1_vs_Ctrl = df1,
      C2_vs_Ctrl = data.frame(gene = c("P1", "P2"), log2FoldChange = c(NA_real_, Inf), stringsAsFactors = FALSE)
    )
    session$flushReact()
    err_bad <- tryCatch(output$perseus_gnps_mirror_plot, error = function(e) e)
    expect_s3_class(err_bad, "shiny.silent.error")
    expect_s3_class(err_bad, "validation")
  })
})

test_that("PM-04 regression: factor score columns parse numeric labels instead of factor codes", {
  viz_env <- .pm04_load_viz_env()
  prep <- viz_env$.prepare_pm04_signature_df

  fac_df <- data.frame(
    gene = factor(c("G1", "G2", "G3")),
    log2FoldChange = factor(c("2.5", "-1.5", "0.8")),
    stringsAsFactors = FALSE
  )
  fac_out <- prep(fac_df, top_n = 10L)
  expect_identical(fac_out$feature, c("G1", "G2", "G3"))
  expect_equal(fac_out$score, c(2.5, -1.5, 0.8))
})

test_that("PM-04 regression: huge finite top_n (> INT_MAX) clamps cleanly without NA coercion", {
  viz_env <- .pm04_load_viz_env()
  prep <- viz_env$.prepare_pm04_signature_df

  big_df <- data.frame(
    gene = sprintf("F%03d", seq_len(120L)),
    log2FoldChange = seq(0.1, 12.0, length.out = 120L),
    stringsAsFactors = FALSE
  )
  expect_no_warning(huge_out <- prep(big_df, top_n = 1e10))
  expect_equal(nrow(huge_out), 100L)
})

test_that("PM-04 regression: .resolve_pm04_contrast_selection handles multi-length cur_q/cur_r", {
  viz_env <- .pm04_load_viz_env()
  sel_fn <- viz_env$.resolve_pm04_contrast_selection

  sel_multi <- sel_fn(c("A", "B"), cur_q = c("A", "B"), cur_r = character(0), active_contrast = "A")
  expect_true(is.character(sel_multi$query) && length(sel_multi$query) == 1L)
  expect_true(is.character(sel_multi$ref) && length(sel_multi$ref) == 1L)
})

test_that("PM-04 regression: language toggle FR <-> EN re-renders generic_omics_viz_ui labels", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("shiny.i18n")

  viz_env <- .pm04_load_viz_env()
  tr <- shiny.i18n::Translator$new(
    translation_json_path = file.path(ts_project_root(), "i18n", "translation.json")
  )
  tr$set_translation_language("fr")

  mat_raw <- matrix(
    seq(16.0, 22.0, length.out = 72L),
    nrow = 12L, ncol = 6L,
    dimnames = list(paste0("P", 1:12), c("C1", "C2", "C3", "T1", "T2", "T3"))
  )
  mat_raw[1L, 1L] <- NA_real_
  meta <- data.frame(
    sample_id = colnames(mat_raw),
    condition = c("ctrl", "ctrl", "ctrl", "treat", "treat", "treat"),
    row.names = colnames(mat_raw),
    stringsAsFactors = FALSE
  )
  df1 <- data.frame(gene = paste0("P", 1:12), log2FoldChange = seq(-2, 2, length.out = 12L), pvalue = 0.01, padj = 0.05)
  df2 <- data.frame(gene = paste0("P", 1:12), log2FoldChange = seq(2, -2, length.out = 12L), pvalue = 0.01, padj = 0.05)

  wrapper <- function(id, global_data, shared_rv) {
    shiny::moduleServer(id, function(input, output, session) {
      viz_env$.de_viz_server(input, output, session, session$ns, global_data, shared_rv)
    })
  }
  gd <- shiny::reactiveValues(
    language = "fr",
    i18n = tr,
    bulk_obj = list(data_type = "generic_omics", modality = "proteomics", counts = mat_raw, metadata = meta)
  )
  srv <- shiny::reactiveValues(
    filtered_counts = mat_raw,
    vst_mat = mat_raw,
    contrasts = list(C1_vs_Ctrl = df1, C2_vs_Ctrl = df2),
    active_contrast = "C1_vs_Ctrl",
    active_condition_col = "condition"
  )
  shiny::testServer(wrapper, args = list(global_data = gd, shared_rv = srv), {
    session$setInputs(pm04_query_contrast = "C1_vs_Ctrl", pm04_ref_contrast = "C2_vs_Ctrl", pm04_top_n = 15L)
    ui_fr <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_fr, "Miroir GNPS2 (cosinus)", fixed = TRUE)
    expect_match(ui_fr, "Signature Requête (Query)", fixed = TRUE)

    gd$language <- "en"
    gd$i18n$set_translation_language("en")
    session$flushReact()
    ui_en <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_en, "GNPS2 Mirror (Cosine)", fixed = TRUE)
    expect_match(ui_en, "Query Signature", fixed = TRUE)

    gd$language <- "fr"
    gd$i18n$set_translation_language("fr")
    session$flushReact()
    ui_fr2 <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_fr2, "Miroir GNPS2 (cosinus)", fixed = TRUE)
  })
})
