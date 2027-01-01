# =============================================================================
# test-mod-bulk-de-pm-wave1.R — Tests for A-PM-06, A-PM-14 & A-PM-17 UI/Server
# (modules/bulk_de/mod_bulk_de_ui.R + modules/bulk_de/mod_bulk_de_viz.R)
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
  library(DT)
})

source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/theme.R")
source_project_file("tools/pkg_skeleton/R/palettes.R")
source_project_file("tools/pkg_skeleton/R/bulk_helpers.R")
source_project_file("tools/pkg_skeleton/R/plotomics_widgets.R")
source_project_file("tools/pkg_skeleton/R/proteomics_qc_stats.R")
source_project_file("tools/pkg_skeleton/R/perseus_gnps_views.R")
source_project_file("tools/pkg_skeleton/R/lipidomics_core.R")
source_project_file("tools/pkg_skeleton/R/generic_omics_t9.R")

.pm_w1_load_ui_env <- function() {
  ui_env <- new.env(parent = globalenv())
  ui_env$i18n <- list(t = function(k) k)
  ui_env$.tr_plain <- function(k) k
  ui_env$i18n_plain <- function(k) k
  ui_env$TS_PADJ_METHODS <- c("BH", "BY", "bonferroni", "holm")
  ui_env$TS_PADJ_METHOD_DEFAULT <- "BH"
  ui_env$TS_THEME_CHOICES <- c("minimal", "classic", "bw", "void")
  ui_env$TS_BASE_SIZE_DEFAULT <- 11
  ui_env$TS_HEATMAP_DISTANCES <- c("euclidean", "pearson", "spearman")
  ui_env$TS_HEATMAP_METHODS <- c("complete", "ward.D2", "average")
  ui_env$ts_export_format_choices_ui <- function() c(PNG = "png", PDF = "pdf", SVG = "svg")
  sys.source(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_ui.R"), envir = ui_env)
  ui_env
}

.pm_w1_load_viz_env <- function() {
  viz_env <- new.env(parent = globalenv())
  viz_env$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  viz_env$.strip_i18n_html <- function(x) x
  viz_env$.tr_fn <- function(gd) function(k) k
  viz_env$.t_fmt <- function(fmt, ...) {
    args <- list(...)
    out <- fmt
    for (nm in names(args)) out <- gsub(paste0("{", nm, "}"), as.character(args[[nm]]), out, fixed = TRUE)
    out
  }
  viz_env$bulk_de_engine_of <- function(res) attr(res, "de_engine", exact = TRUE)
  viz_env$bulk_de_active_engine_label <- function(contrasts, ac) "DESeq2"
  viz_env$TS_THEME_DEFAULT <- "minimal"
  viz_env$TS_BASE_SIZE_DEFAULT <- 11
  viz_env$ts_datatable <- function(df, page_length = 10L, filename_base = "tbl", filter = "none") {
    DT::datatable(df, options = list(pageLength = page_length), filter = filter)
  }
  viz_env$ts_export_plot <- function(file, p, width = 8, height = 6, dpi = 150, format = "png", bg = "white") {
    ggplot2::ggsave(filename = file, plot = p, width = width, height = height, dpi = dpi, device = format, bg = bg)
  }
  sys.source(file.path(ts_project_root(), "modules", "bulk_de", "mod_bulk_de_viz.R"), envir = viz_env)
  viz_env
}

test_that("A-PM-06 UI builds Curtain theme selector, highlight input, and Volcano JSON controls (C13-safe)", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  ui_env <- .pm_w1_load_ui_env()
  html_txt <- as.character(ui_env$mod_bulk_de_volcano_ui("de"))

  for (id in c("volcano_named_theme", "volcano_highlight_genes",
               "dl_volcano_session_json", "volcano_session_json_upload",
               "volcano_session_status_ui")) {
    expect_match(html_txt, id, fixed = TRUE)
  }
  for (th_id in names(ts_volcano_named_themes())) {
    expect_match(html_txt, paste0('value="', th_id, '"'), fixed = TRUE)
  }
})

test_that("A-PM-06 .de_viz_server applies Curtain themes across plots, preserves volcano_role_colors, and roundtrips JSON", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("plotly")

  viz_env <- .pm_w1_load_viz_env()

  de1 <- data.frame(
    gene = c("TP53", "MYC", "EGFR", "BRCA1", "CDK2", "GAPDH", "ACTB", "PTEN", "KRAS", "RB1"),
    log2FoldChange = c(2.6, 1.9, -2.2, -1.7, 1.4, 0.2, -0.1, -2.8, 2.1, -0.4),
    pvalue = c(1e-6, 1e-4, 2e-5, 5e-4, 0.002, 0.5, 0.8, 1e-7, 3e-5, 0.4),
    padj = c(5e-6, 3e-4, 6e-5, 1e-3, 0.005, 0.7, 0.9, 1e-6, 8e-5, 0.6),
    baseMean = seq(100, 1000, length.out = 10L),
    stringsAsFactors = FALSE
  )
  de2 <- de1
  de2$log2FoldChange <- -de2$log2FoldChange

  mat <- matrix(seq(5, 12, length.out = 60L), nrow = 10L, ncol = 6L,
                dimnames = list(de1$gene, paste0("S", 1:6)))
  meta <- data.frame(sample_id = colnames(mat),
                     condition = c("Ctrl", "Ctrl", "Ctrl", "Treat", "Treat", "Treat"),
                     row.names = colnames(mat), stringsAsFactors = FALSE)

  gd <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(data_type = "rnaseq", counts = mat, metadata = meta)
  )
  srv <- shiny::reactiveValues(
    filtered_counts = mat,
    vst_mat = mat,
    contrasts = list(Treat_vs_Ctrl = de1, Ctrl_vs_Treat = de2),
    active_contrast = "Treat_vs_Ctrl",
    active_condition_col = "condition",
    bulk_palette = "default",
    manual_role_colors = NULL,
    volcano_role_colors = NULL
  )

  wrapper <- function(id, global_data, shared_rv) {
    shiny::moduleServer(id, function(input, output, session) {
      viz_env$.de_viz_server(input, output, session, session$ns, global_data, shared_rv)
    })
  }

  shiny::testServer(wrapper, args = list(global_data = gd, shared_rv = srv), {
    session$setInputs(
      lfc_thresh = 1,
      padj_thresh = 0.05,
      plot_theme = "minimal",
      base_size = 11,
      volcano_interactive = FALSE,
      volcano_gpu_canvas = FALSE
    )
    session$flushReact()

    # 1) Legacy default preserved when volcano_named_theme is unset
    expect_identical(unname(srv$volcano_role_colors[c("Up", "Down", "NS")]),
                     c("#E74C3C", "#2980B9", "#BDC3C7"))

    # 2) Selecting dark_slate updates shared_rv$volcano_role_colors and dark ggplot/plotly/webgl2
    dark_th <- ts_volcano_theme_get("dark_slate")
    session$setInputs(
      volcano_named_theme = "dark_slate",
      volcano_highlight_genes = "TP53, MYC, UNKNOWN_GENE"
    )
    session$flushReact()
    expect_identical(unname(srv$volcano_role_colors[c("Up", "Down", "NS")]),
                     c(dark_th$up_col, dark_th$down_col, dark_th$ns_col))

    p_stat <- output$plot_volcano
    expect_true(is.list(p_stat) && nzchar(p_stat$src))

    # Plotly interactive & WebGL2 GPU modes render cleanly with Curtain theme + highlight trace
    session$setInputs(volcano_interactive = TRUE)
    session$flushReact()
    expect_true(is.character(output$plot_volcano_ly) && nzchar(output$plot_volcano_ly))
    ly_spec <- jsonlite::fromJSON(output$plot_volcano_ly, simplifyVector = FALSE)
    expect_identical(ly_spec$x$layout$paper_bgcolor, dark_th$bg_col)
    expect_gte(length(ly_spec$x$data), 2L)

    session$setInputs(volcano_gpu_canvas = TRUE)
    session$flushReact()
    expect_true(is.character(output$plot_volcano_gpu_gl) && nzchar(output$plot_volcano_gpu_gl))
    gl_spec <- jsonlite::fromJSON(output$plot_volcano_gpu_gl, simplifyVector = FALSE)
    expect_identical(gl_spec$x$layout$paper_bgcolor, dark_th$bg_col)

    # 3) Explicit manual override takes precedence over Curtain theme in shared_rv$volcano_role_colors
    srv$manual_role_colors <- list(Up = "#112233")
    session$flushReact()
    expect_identical(srv$volcano_role_colors[["Up"]], "#112233")
    expect_identical(srv$volcano_role_colors[["Down"]], dark_th$down_col)
    srv$manual_role_colors <- NULL
    session$flushReact()

    # 4) Export Volcano JSON and round-trip via upload (with partial skip reporting)
    json_out <- output$dl_volcano_session_json
    expect_true(is.character(json_out) && file.exists(json_out))

    loaded <- ts_volcano_session_load_json(json_out, allowed_roots = dirname(json_out))
    expect_identical(loaded$schema, "biomentat-curtain-volcano/v1")
    expect_identical(loaded$theme$id, "dark_slate")
    expect_identical(loaded$contrast_name, "Treat_vs_Ctrl")
    expect_true(all(c("TP53", "MYC", "UNKNOWN_GENE") %in% loaded$highlights$genes))

    # Modify saved JSON to point to Ctrl_vs_Treat & lfc=1.5, then upload
    mod_sess <- ts_volcano_session_serialize(
      contrast_name = "Ctrl_vs_Treat",
      lfc_thresh = 1.5,
      padj_thresh = 0.01,
      theme_id = "high_contrast_cb",
      highlight_genes = c("EGFR", "MISSING_X"),
      selected_gene = "EGFR",
      interactive = FALSE
    )
    json_in <- tempfile(fileext = ".json")
    on.exit(unlink(json_in), add = TRUE)
    ts_volcano_session_save_json(mod_sess, json_in, allowed_roots = tempdir())

    session$setInputs(volcano_session_json_upload = list(
      name = basename(json_in), size = file.info(json_in)$size,
      type = "application/json", datapath = json_in
    ))
    session$flushReact()

    expect_identical(srv$active_contrast, "Ctrl_vs_Treat")
    st_html <- as.character(output$volcano_session_status_ui$html)
    expect_match(st_html, "contrast_name", fixed = TRUE)
    expect_match(st_html, "MISSING_X", fixed = TRUE)

    # 5) Malformed JSON upload reports clean error status without crashing
    bad_json <- tempfile(fileext = ".json")
    on.exit(unlink(bad_json), add = TRUE)
    writeLines("{not_valid_json", bad_json)
    session$setInputs(volcano_session_json_upload = list(
      name = basename(bad_json), size = file.info(bad_json)$size,
      type = "application/json", datapath = bad_json
    ))
    session$flushReact()
    err_html <- as.character(output$volcano_session_status_ui$html)
    expect_match(err_html, "alert-danger", fixed = TRUE)
  })
})

test_that("A-PM-14 Pattern Hunter template & feature modes + exports work in bulk_pca_wave1_tabs", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("DT")

  viz_env <- .pm_w1_load_viz_env()

  set.seed(123)
  mat <- rbind(
    Metab_Up1  = c(1.0, 1.0, 3.0, 3.0, 5.0, 5.0),
    Metab_Up2  = c(1.1, 0.9, 2.8, 3.2, 5.1, 4.9),
    Metab_Dn1  = c(5.2, 4.8, 3.0, 3.1, 1.0, 1.1),
    Metab_Peak = c(1.0, 1.1, 5.0, 5.2, 1.2, 1.0),
    matrix(rnorm(36L, mean = 3, sd = 0.4), nrow = 6L, ncol = 6L,
           dimnames = list(paste0("Metab_Noise_", 1:6), NULL))
  )
  colnames(mat) <- c("T0_a", "T0_b", "T1_a", "T1_b", "T2_a", "T2_b")
  meta <- data.frame(
    sample_id = colnames(mat),
    condition = c("T0", "T0", "T1", "T1", "T2", "T2"),
    row.names = colnames(mat),
    stringsAsFactors = FALSE
  )

  gd <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(data_type = "generic_omics", modality = "metabolomics", counts = mat, metadata = meta)
  )
  srv <- shiny::reactiveValues(
    filtered_counts = mat,
    vst_mat = mat,
    contrasts = list(),
    active_contrast = NULL,
    active_condition_col = "condition"
  )

  wrapper <- function(id, global_data, shared_rv) {
    shiny::moduleServer(id, function(input, output, session) {
      viz_env$.de_viz_server(input, output, session, session$ns, global_data, shared_rv)
    })
  }

  shiny::testServer(wrapper, args = list(global_data = gd, shared_rv = srv), {
    ui_txt <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_txt, "bulk_pca_wave1_tabs", fixed = TRUE)
    expect_match(ui_txt, "Pattern Hunter (Corrélation)", fixed = TRUE)
    expect_match(ui_txt, "metab_pattern_hunter_plot", fixed = TRUE)
    expect_match(ui_txt, "metab_pattern_hunter_table", fixed = TRUE)

    # 1) Template mode (preset = linear_up)
    session$setInputs(
      ph_mode = "template",
      ph_preset = "linear_up",
      ph_custom_pattern = "",
      ph_method = "pearson",
      ph_top_n = 10L
    )
    session$flushReact()

    csv_up <- output$dl_pattern_hunter_csv
    expect_true(is.character(csv_up) && file.exists(csv_up))
    df_up <- utils::read.csv(csv_up, stringsAsFactors = FALSE)
    expect_identical(df_up$feature[1L], "Metab_Up1")
    expect_gt(df_up$cor[df_up$feature == "Metab_Up1"], 0.95)
    expect_lt(df_up$cor[df_up$feature == "Metab_Dn1"], -0.95)

    plt <- output$metab_pattern_hunter_plot
    expect_true(is.list(plt) && nzchar(plt$src))

    png_out <- output$dl_pattern_hunter_png
    expect_true(is.character(png_out) && file.exists(png_out) && file.info(png_out)$size > 1000L)

    # 2) Template mode with custom pattern string targeting peak_mid
    session$setInputs(ph_custom_pattern = "1-5-1", ph_preset = "peak_mid")
    session$flushReact()
    csv_peak <- output$dl_pattern_hunter_csv
    df_peak <- utils::read.csv(csv_peak, stringsAsFactors = FALSE)
    expect_identical(df_peak$feature[1L], "Metab_Peak")

    # 3) Feature mode targeting Metab_Up1
    session$setInputs(
      ph_mode = "feature",
      ph_target_feature = "Metab_Up1",
      ph_method = "spearman",
      ph_top_n = 8L
    )
    session$flushReact()
    csv_feat <- output$dl_pattern_hunter_csv
    df_feat <- utils::read.csv(csv_feat, stringsAsFactors = FALSE)
    expect_equal(nrow(df_feat), 9L)
    expect_false("Metab_Up1" %in% df_feat$feature)
    expect_true(df_feat$feature[1L] %in% c("Metab_Up2", "Metab_Dn1"))
  })
})

test_that("A-PM-17 RefMet harmonizer panel renders for lipidomics & metabolomics and applies collision policies", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("DT")

  viz_env <- .pm_w1_load_viz_env()

  ids <- c("PC(16:0_18:1)", "PC 16:0/18:1", "TAG 16:0/18:1/18:2",
           "HMDB0000122", "Palmitic acid", "Cer(d18:1/16:0)",
           "PC(18:0_20:4)", "PE(16:0_18:1)", "Unknown_Feature_XYZ", "SM(d18:1/16:0)")
  mat <- matrix(seq(10, 20, length.out = length(ids) * 6L),
                nrow = length(ids), ncol = 6L,
                dimnames = list(ids, c("C1", "C2", "C3", "T1", "T2", "T3")))
  meta <- data.frame(
    sample_id = colnames(mat),
    condition = c("Ctrl", "Ctrl", "Ctrl", "Treat", "Treat", "Treat"),
    row.names = colnames(mat),
    stringsAsFactors = FALSE
  )
  de_df <- data.frame(
    gene = ids,
    feature_id = ids,
    log2FoldChange = seq(-2, 2.5, length.out = length(ids)),
    pvalue = rep(0.001, length(ids)),
    padj = rep(0.01, length(ids)),
    stringsAsFactors = FALSE
  )

  wrapper <- function(id, global_data, shared_rv) {
    shiny::moduleServer(id, function(input, output, session) {
      viz_env$.de_viz_server(input, output, session, session$ns, global_data, shared_rv)
    })
  }

  # 1) Lipidomics mode
  gd_lip <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(data_type = "generic_omics", modality = "lipidomics", counts = mat, metadata = meta)
  )
  srv_lip <- shiny::reactiveValues(
    filtered_counts = mat,
    vst_mat = mat,
    contrasts = list(Treat_vs_Ctrl = de_df),
    active_contrast = "Treat_vs_Ctrl",
    active_condition_col = "condition"
  )

  shiny::testServer(wrapper, args = list(global_data = gd_lip, shared_rv = srv_lip), {
    ui_txt <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_txt, "lipid_wave1_tabs", fixed = TRUE)
    expect_match(ui_txt, "Harmonisation RefMet / Lipides", fixed = TRUE)
    expect_match(ui_txt, "refmet_collision_policy", fixed = TRUE)
    expect_match(ui_txt, "btn_run_refmet", fixed = TRUE)

    session$setInputs(refmet_collision_policy = "aggregate_mean", btn_run_refmet = 1L)
    session$flushReact()

    kpi_html <- as.character(output$refmet_kpi_pills$html)
    expect_match(kpi_html, "9 / 10 (90.0%)", fixed = TRUE)
    expect_match(kpi_html, "Collisions: 1", fixed = TRUE)
    expect_match(kpi_html, "aggregate_mean", fixed = TRUE)
    expect_match(kpi_html, "10 -&gt; 9", fixed = TRUE)

    cov_plt <- output$refmet_coverage_plot
    expect_true(is.list(cov_plt) && nzchar(cov_plt$src))

    csv_out <- output$dl_refmet_csv
    expect_true(is.character(csv_out) && file.exists(csv_out))
    tbl <- utils::read.csv(csv_out, stringsAsFactors = FALSE)
    expect_true(all(c("input_id", "canonical_refmet", "match_type", "super_class", "duplicate_group") %in% colnames(tbl)))
    expect_equal(nrow(tbl), 10L)
    expect_true("D-Glucose" %in% tbl$canonical_refmet)
    expect_true("FA 16:0" %in% tbl$canonical_refmet)
  })

  # 2) Metabolomics mode (has_metab == TRUE, has_lipid == FALSE) also exposes RefMet tab
  gd_met <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    bulk_obj = list(data_type = "generic_omics", modality = "metabolomics", counts = mat, metadata = meta)
  )
  srv_met <- shiny::reactiveValues(
    filtered_counts = mat,
    vst_mat = mat,
    contrasts = list(Treat_vs_Ctrl = de_df),
    active_contrast = "Treat_vs_Ctrl",
    active_condition_col = "condition"
  )
  shiny::testServer(wrapper, args = list(global_data = gd_met, shared_rv = srv_met), {
    ui_met <- as.character(output$generic_omics_viz_ui$html)
    expect_match(ui_met, "lipid_wave1_tabs", fixed = TRUE)
    expect_match(ui_met, "Harmonisation RefMet / Lipides", fixed = TRUE)
    expect_match(ui_met, "metab_wave2_tabs", fixed = TRUE)
  })
})
