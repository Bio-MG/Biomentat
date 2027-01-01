# =============================================================================
# tests/testthat/test-sc-stier-ext.R — SC-02, SC-05, SC-07, SC-15
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "sc_stier_ext.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "sc_stier_ext.R")
  )
  src_file <- candidates[file.exists(candidates)][1L]
  if (!is.na(src_file) && nzchar(src_file)) source(src_file, local = FALSE)
})

make_sc_ext_fixture <- function(seed = 42L) {
  set.seed(seed)
  n_genes <- 30L
  n_cells <- 60L
  expr <- matrix(stats::rpois(n_genes * n_cells, lambda = 4) + 0.0, nrow = n_genes, ncol = n_cells)
  rownames(expr) <- paste0("Gene", seq_len(n_genes))
  colnames(expr) <- paste0("Cell", seq_len(n_cells))

  clusters <- rep(c("Tcell", "Bcell", "Mono"), each = 20L)
  expr[1L, clusters == "Tcell"] <- expr[1L, clusters == "Tcell"] + 15
  expr[2L, clusters == "Bcell"] <- expr[2L, clusters == "Bcell"] + 12

  loadings <- matrix(stats::rnorm(n_genes * 4L), nrow = n_genes, ncol = 4L)
  rownames(loadings) <- rownames(expr)
  colnames(loadings) <- paste0("PC", seq_len(4L))
  loadings[1L, 1L] <- 3.5
  loadings[2L, 1L] <- -3.2

  coords <- data.frame(
    x = c(stats::rnorm(20L, 0, 0.5), stats::rnorm(20L, 5, 0.5), stats::rnorm(20L, -5, 0.5)),
    y = c(stats::rnorm(20L, 0, 0.5), stats::rnorm(20L, 4, 0.5), stats::rnorm(20L, -4, 0.5)),
    cluster = clusters,
    stringsAsFactors = FALSE
  )
  list(expr = expr, clusters = clusters, loadings = loadings, coords = coords)
}

testthat::test_that("SC-02 ts_plot_sc_tracks builds faceted area strips and respects max_cells", {
  fx <- make_sc_ext_fixture()
  p <- ts_plot_sc_tracks(fx$expr, genes = c("Gene1", "Gene2", "Gene3"), clusters = fx$clusters, max_cells = 30L)
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_equal(length(unique(p$data$cell_idx)), 30L)
  testthat::expect_equal(levels(p$data$gene), c("Gene1", "Gene2", "Gene3"))

  testthat::expect_error(
    ts_plot_sc_tracks(fx$expr, genes = c("MissingGene"), clusters = fx$clusters),
    class = "sc_stier_ext_error"
  )
  testthat::expect_error(
    ts_plot_sc_tracks(fx$expr, genes = c("Gene1"), clusters = fx$clusters[-1L]),
    class = "sc_stier_ext_error"
  )
})

testthat::test_that("SC-05 ts_plot_sc_dim_heatmap selects top pos/neg driver genes per PC", {
  fx <- make_sc_ext_fixture()
  p <- ts_plot_sc_dim_heatmap(fx$loadings, dims = 1:2, n_genes = 5L)
  testthat::expect_s3_class(p, "ggplot")
  testthat::expect_true(all(c("Gene1", "Gene2") %in% as.character(p$data$gene)))
  testthat::expect_equal(levels(p$data$dim), c("PC1", "PC2"))

  p_chr <- ts_plot_sc_dim_heatmap(fx$loadings, dims = c("PC1", "PC3"), n_genes = 4L)
  testthat::expect_s3_class(p_chr, "ggplot")
  testthat::expect_equal(levels(p_chr$data$dim), c("PC1", "PC3"))

  testthat::expect_error(
    ts_plot_sc_dim_heatmap(fx$loadings, dims = 99L),
    class = "sc_stier_ext_error"
  )
})

testthat::test_that("SC-07 ts_plot_sc_cell_scatter computes Pearson r and supports log_transform", {
  fx <- make_sc_ext_fixture()
  p_raw <- ts_plot_sc_cell_scatter(fx$expr, id_a = "Cell1", id_b = "Cell2", log_transform = FALSE)
  testthat::expect_s3_class(p_raw, "ggplot")
  testthat::expect_match(p_raw$labels$subtitle, "Pearson r =")

  p_log <- ts_plot_sc_cell_scatter(fx$expr, id_a = "Cell1", id_b = "Cell2", log_transform = TRUE)
  testthat::expect_s3_class(p_log, "ggplot")
  testthat::expect_match(p_log$labels$subtitle, "log1p")

  p_self <- ts_plot_sc_cell_scatter(fx$expr, id_a = "Cell1", id_b = "Cell1")
  testthat::expect_match(p_self$labels$subtitle, "1.000")

  testthat::expect_error(
    ts_plot_sc_cell_scatter(fx$expr, id_a = "Nope", id_b = "Cell2"),
    class = "sc_stier_ext_error"
  )
})

testthat::test_that("SC-15 ts_theme_dark returns a dark ggplot theme", {
  th <- ts_theme_dark(base_size = 12)
  testthat::expect_s3_class(th, "theme")
  testthat::expect_equal(th$plot.background$fill, "#0F172A")
  testthat::expect_equal(th$panel.background$fill, "#0F172A")
  testthat::expect_error(ts_theme_dark(base_size = -1), class = "sc_stier_ext_error")
})

testthat::test_that("SC-15 ts_sc_label_centroids computes median centroids per group", {
  fx <- make_sc_ext_fixture()
  cents <- ts_sc_label_centroids(fx$coords, group_col = "cluster", x_col = "x", y_col = "y")
  testthat::expect_s3_class(cents, "data.frame")
  testthat::expect_equal(names(cents), c("cluster", "x", "y", "n"))
  testthat::expect_equal(nrow(cents), 3L)
  testthat::expect_equal(cents$n, c(20L, 20L, 20L))

  exp_med_x <- stats::median(fx$coords$x[fx$coords$cluster == "Bcell"])
  testthat::expect_equal(cents$x[cents$cluster == "Bcell"], exp_med_x)

  testthat::expect_error(
    ts_sc_label_centroids(fx$coords, group_col = "missing_col"),
    class = "sc_stier_ext_error"
  )
})

# =============================================================================
# A-SC-14 — ShinyCell2 Editable Metadata Config Builder (scConf Table)
# =============================================================================

make_sc_conf_seurat_fixture <- function(n_cells = 12L) {
  testthat::skip_if_not_installed("SeuratObject")
  testthat::skip_if_not_installed("Matrix")
  cnt <- Matrix::sparseMatrix(
    i = rep(1:3, length.out = n_cells),
    j = seq_len(n_cells),
    x = rep(5, n_cells),
    dims = c(4L, n_cells),
    dimnames = list(paste0("G", seq_len(4L)), paste0("Cell_", seq_len(n_cells)))
  )
  meta <- data.frame(
    orig.ident = rep(c("S1", "S2"), each = n_cells / 2L),
    seurat_clusters = factor(rep(c("0", "1", "2"), length.out = n_cells), levels = c("0", "1", "2")),
    condition = rep(c("Ctrl", "Treat"), length.out = n_cells),
    batch_num = rep(c(1L, 2L), length.out = n_cells),
    percent.mt = seq(1.5, 8.5, length.out = n_cells),
    row.names = paste0("Cell_", seq_len(n_cells)),
    stringsAsFactors = FALSE
  )
  SeuratObject::CreateSeuratObject(counts = cnt, meta.data = meta)
}

testthat::test_that("A-SC-14 ts_sc_conf_build builds schema from data.frame and Seurat object", {
  seu <- make_sc_conf_seurat_fixture()
  conf_seu <- ts_sc_conf_build(seu)
  conf_df  <- ts_sc_conf_build(seu@meta.data)

  expected_cols <- c("ID", "UI_label", "is_categorical", "n_levels",
                     "fID", "fCL", "default_grp", "show")
  testthat::expect_s3_class(conf_seu, "ts_sc_conf")
  testthat::expect_s3_class(conf_seu, "data.frame")
  testthat::expect_identical(colnames(conf_seu), expected_cols)
  testthat::expect_identical(conf_seu$ID, conf_df$ID)

  # Categorical vs continuous detection
  testthat::expect_true(conf_seu$is_categorical[conf_seu$ID == "seurat_clusters"])
  testthat::expect_true(conf_seu$is_categorical[conf_seu$ID == "condition"])
  testthat::expect_true(conf_seu$is_categorical[conf_seu$ID == "batch_num"])
  testthat::expect_false(conf_seu$is_categorical[conf_seu$ID == "percent.mt"])
  testthat::expect_false(conf_seu$is_categorical[conf_seu$ID == "nCount_RNA"])

  # Hex format and matching fID/fCL lengths for multi-level categoricals
  cl_row <- conf_seu[conf_seu$ID == "seurat_clusters", ]
  fids <- strsplit(cl_row$fID, "|", fixed = TRUE)[[1L]]
  fcls <- strsplit(cl_row$fCL, "|", fixed = TRUE)[[1L]]
  testthat::expect_identical(fids, c("0", "1", "2"))
  testthat::expect_length(fcls, 3L)
  testthat::expect_true(all(grepl("^#[0-9A-F]{6}$", fcls)))

  # Exactly one default_grp prioritizing seurat_clusters
  testthat::expect_identical(sum(conf_seu$default_grp), 1L)
  testthat::expect_identical(conf_seu$ID[conf_seu$default_grp], "seurat_clusters")

  # Edge case: single-row / single-level metadata -> show = FALSE
  one_row <- data.frame(sample = "OnlyOne", cluster = "C0", stringsAsFactors = FALSE)
  conf_one <- ts_sc_conf_build(one_row)
  testthat::expect_false(any(conf_one$show))
  testthat::expect_identical(sum(conf_one$default_grp), 0L)

  # Edge case: > max_levels categorical -> show = FALSE with warning attribute
  hi_df <- data.frame(
    barcode = paste0("BC_", seq_len(60L)),
    grp = rep(c("A", "B"), each = 30L),
    stringsAsFactors = FALSE
  )
  conf_hi <- ts_sc_conf_build(hi_df, max_levels = 50L)
  testthat::expect_false(conf_hi$show[conf_hi$ID == "barcode"])
  testthat::expect_identical(conf_hi$fID[conf_hi$ID == "barcode"], "")
  testthat::expect_true(conf_hi$show[conf_hi$ID == "grp"])
  testthat::expect_false(is.null(attr(conf_hi, "warnings")))

  # Invalid inputs
  testthat::expect_error(ts_sc_conf_build(NULL), class = "sc_conf_error")
  testthat::expect_error(ts_sc_conf_build(data.frame()), class = "sc_conf_error")
  testthat::expect_error(ts_sc_conf_build(one_row, max_levels = 0L), class = "sc_conf_error")
})

testthat::test_that("A-SC-14 ts_sc_conf_validate enforces schema, hex colors, lengths, and meta_cols", {
  seu <- make_sc_conf_seurat_fixture()
  conf <- ts_sc_conf_build(seu)

  # String booleans normalize cleanly (e.g. after DT edit)
  conf_str <- conf
  conf_str$show <- ifelse(conf_str$show, "TRUE", "false")
  norm <- ts_sc_conf_validate(conf_str, meta_cols = colnames(seu@meta.data))
  testthat::expect_type(norm$show, "logical")

  # Missing required column
  testthat::expect_error(
    ts_sc_conf_validate(conf[, setdiff(colnames(conf), "fCL"), drop = FALSE]),
    class = "sc_conf_error"
  )

  # Duplicate ID
  dup_conf <- rbind(conf, conf[1L, , drop = FALSE])
  testthat::expect_error(ts_sc_conf_validate(dup_conf), class = "sc_conf_error")

  # Missing column in meta_cols
  bad_meta <- conf
  bad_meta$ID[1L] <- "nonexistent_meta_col"
  testthat::expect_error(
    ts_sc_conf_validate(bad_meta, meta_cols = colnames(seu@meta.data)),
    class = "sc_conf_error"
  )

  # Bad hex color
  bad_hex <- conf
  idx_cl <- which(bad_hex$ID == "seurat_clusters")
  bad_hex$fCL[idx_cl] <- "#112233|#ZZZZZZ|#445566"
  testthat::expect_error(ts_sc_conf_validate(bad_hex), class = "sc_conf_error")

  # Mismatched fID / fCL lengths
  bad_len <- conf
  bad_len$fCL[idx_cl] <- "#112233|#445566"
  testthat::expect_error(ts_sc_conf_validate(bad_len), class = "sc_conf_error")

  # Multiple default_grp
  bad_def <- conf
  bad_def$default_grp <- TRUE
  testthat::expect_error(ts_sc_conf_validate(bad_def), class = "sc_conf_error")
})

testthat::test_that("A-SC-14 ts_sc_conf_apply reorders factor levels without NA loss and stores @misc$scConf", {
  seu <- make_sc_conf_seurat_fixture()
  conf <- ts_sc_conf_build(seu)

  # Custom order listing only "2|0" (leaving observed "1" unlisted -> must append at end, never NA)
  idx_cl <- which(conf$ID == "seurat_clusters")
  conf$fID[idx_cl] <- "2|0"
  conf$fCL[idx_cl] <- "#E11D48|#2563EB"
  conf$UI_label[idx_cl] <- "Clusters Custom"

  res <- ts_sc_conf_apply(seu, conf)
  testthat::expect_s4_class(res$object, "Seurat")
  testthat::expect_identical(levels(res$object@meta.data$seurat_clusters), c("2", "0", "1"))
  testthat::expect_false(anyNA(res$object@meta.data$seurat_clusters))
  testthat::expect_identical(res$default_col, "seurat_clusters")
  testthat::expect_identical(res$object@misc$scConf$schema, "biomentat-scconf/v1")
  testthat::expect_identical(unname(res$object@misc$scConf$ui_labels[["seurat_clusters"]]), "Clusters Custom")
  testthat::expect_identical(
    unname(res$object@misc$scConf$color_map[["seurat_clusters"]][["2"]]),
    "#E11D48"
  )

  testthat::expect_error(ts_sc_conf_apply(list(), conf), class = "sc_conf_error")
})

testthat::test_that("A-SC-14 ts_sc_conf_to_json / ts_sc_conf_from_json roundtrip & path guards", {
  seu <- make_sc_conf_seurat_fixture()
  conf <- ts_sc_conf_build(seu)
  idx_cl <- which(conf$ID == "seurat_clusters")
  conf$UI_label[idx_cl] <- "Cell Clusters"

  js <- ts_sc_conf_to_json(conf)
  testthat::expect_type(js, "character")
  testthat::expect_match(js, "biomentat-scconf/v1", fixed = TRUE)

  rt_str <- ts_sc_conf_from_json(js, meta_cols = colnames(seu@meta.data))
  testthat::expect_s3_class(rt_str, "ts_sc_conf")
  testthat::expect_identical(rt_str$ID, conf$ID)
  testthat::expect_identical(rt_str$UI_label, conf$UI_label)
  testthat::expect_identical(rt_str$fCL, conf$fCL)
  testthat::expect_identical(rt_str$default_grp, conf$default_grp)

  tmp_json <- tempfile(fileext = ".json")
  on.exit(unlink(tmp_json, force = TRUE), add = TRUE)
  writeLines(js, tmp_json, useBytes = TRUE)
  rt_file <- ts_sc_conf_from_json(tmp_json, meta_cols = colnames(seu@meta.data))
  testthat::expect_identical(rt_file$UI_label, conf$UI_label)

  # Guards: traversal, missing file, bad schema, invalid JSON
  testthat::expect_error(ts_sc_conf_from_json("../escape.json"), class = "sc_conf_error")
  testthat::expect_error(ts_sc_conf_from_json(file.path(tempdir(), "does_not_exist_scconf.json")), class = "sc_conf_error")
  testthat::expect_error(ts_sc_conf_from_json('{"schema":"wrong/v0","rows":[]}'), class = "sc_conf_error")
  testthat::expect_error(ts_sc_conf_from_json("{bad json"), class = "sc_conf_error")
})

testthat::test_that("A-SC-14 mod_import_sc UI & testServer edit + apply + JSON export/import", {
  testthat::skip_if_not_installed("shiny")
  testthat::skip_if_not_installed("bslib")
  testthat::skip_if_not_installed("DT")
  testthat::skip_if_not_installed("bsicons")
  testthat::skip_if_not_installed("shinyFiles")
  testthat::skip_if_not_installed("Seurat")

  source_project_file("tools/pkg_skeleton/R/io_helpers.R")
  source_project_file("tools/pkg_skeleton/R/rdata_io.R")
  source_project_file("tools/pkg_skeleton/R/drive_allowlist.R")
  source_project_file("tools/pkg_skeleton/R/drive_watcher.R")
  source_project_file("tools/pkg_skeleton/R/session_checkpoint.R")
  source_project_file("tools/pkg_skeleton/R/biomentat_handoff.R")
  source_project_file("tools/pkg_skeleton/R/dataset_directory.R")
  source_project_file("tools/pkg_skeleton/R/sc_multi.R")
  source_project_file("modules/import/mod_rdata_picker.R")
  source_project_file("modules/import/mod_import_sc.R")

  saved <- list(
    i18n = get0("i18n", envir = globalenv(), inherits = FALSE),
    .tr = get0(".tr", envir = globalenv(), inherits = FALSE),
    .tr_plain = get0(".tr_plain", envir = globalenv(), inherits = FALSE),
    i18n_plain = get0("i18n_plain", envir = globalenv(), inherits = FALSE),
    showNotification = get0("showNotification", envir = globalenv(), inherits = FALSE)
  )
  on.exit({
    for (nm in names(saved)) {
      if (is.null(saved[[nm]])) {
        if (exists(nm, envir = globalenv(), inherits = FALSE)) {
          rm(list = nm, envir = globalenv())
        }
      } else {
        assign(nm, saved[[nm]], envir = globalenv())
      }
    }
  }, add = TRUE)

  assign("i18n", list(t = function(x) x), envir = globalenv())
  assign(".tr", function(x) x, envir = globalenv())
  assign(".tr_plain", function(x) x, envir = globalenv())
  assign("i18n_plain", function(x) x, envir = globalenv())
  assign("showNotification", function(...) invisible(NULL), envir = globalenv())

  # UI placement: card is in main panel, outside acc_sources, zero duplicate IDs
  ui_html <- paste(as.character(mod_import_sc_ui("import_sc")), collapse = "\n")
  testthat::expect_match(ui_html, "Configuration métadonnées (scConf — ShinyCell2)", fixed = TRUE)
  testthat::expect_match(ui_html, 'id="import_sc-scconf_dt"', fixed = TRUE)
  ids <- regmatches(ui_html, gregexpr('id="[^"]+"', ui_html))[[1L]]
  testthat::expect_identical(anyDuplicated(ids), 0L)

  seu <- make_sc_conf_seurat_fixture()
  gd <- shiny::reactiveValues(
    sc_obj = seu,
    sc_obj_epoch = 1L,
    sc_conf = NULL,
    i18n = NULL,
    language = "fr"
  )

  tmp_in <- tempfile(fileext = ".json")
  on.exit(unlink(tmp_in, force = TRUE), add = TRUE)

  shiny::testServer(mod_import_sc_server, args = list(global_data = gd), expr = {
    session$flushReact()
    init_conf <- scconf_rv()
    testthat::expect_s3_class(init_conf, "ts_sc_conf")
    cond_row <- which(init_conf$ID == "condition")
    ui_col_0 <- which(names(init_conf) == "UI_label") - 1L
    fcl_col_0 <- which(names(init_conf) == "fCL") - 1L

    # 1. Valid cell edit on UI_label
    session$setInputs(scconf_dt_cell_edit = data.frame(
      row = cond_row, col = ui_col_0, value = "Treatment Group", stringsAsFactors = FALSE
    ))
    session$flushReact()
    testthat::expect_identical(scconf_rv()$UI_label[cond_row], "Treatment Group")

    # 2. Invalid hex edit reverts cleanly
    session$setInputs(scconf_dt_cell_edit = data.frame(
      row = cond_row, col = fcl_col_0, value = "not_a_hex|#112233", stringsAsFactors = FALSE
    ))
    session$flushReact()
    testthat::expect_identical(scconf_rv()$fCL[cond_row], init_conf$fCL[cond_row])

    # 3. Apply publishes global_data$sc_conf without replacing global_data$sc_obj
    session$setInputs(scconf_apply = 1L)
    session$flushReact()
    pub <- shiny::isolate(gd$sc_conf)
    testthat::expect_s3_class(pub, "ts_sc_conf")
    testthat::expect_identical(pub$UI_label[cond_row], "Treatment Group")
    testthat::expect_identical(shiny::isolate(gd$sc_obj_epoch), 1L)
    testthat::expect_identical(shiny::isolate(gd$sc_obj), seu)

    # 4. JSON export + import roundtrip
    dl_path <- output$dl_scconf_json
    testthat::expect_true(file.exists(dl_path))
    exported <- ts_sc_conf_from_json(dl_path, meta_cols = colnames(seu@meta.data))
    testthat::expect_identical(exported$UI_label[cond_row], "Treatment Group")

    exported$UI_label[cond_row] <- "Imported Condition"
    writeLines(ts_sc_conf_to_json(exported), tmp_in, useBytes = TRUE)
    session$setInputs(scconf_json_upload = list(
      name = "scconf.json",
      size = file.info(tmp_in)$size,
      type = "application/json",
      datapath = tmp_in
    ))
    session$flushReact()
    testthat::expect_identical(scconf_rv()$UI_label[cond_row], "Imported Condition")

    session$setInputs(scconf_apply = 2L)
    session$flushReact()
    testthat::expect_identical(shiny::isolate(gd$sc_conf)$UI_label[cond_row], "Imported Condition")
  })
})
