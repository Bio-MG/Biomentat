# =============================================================================
# tests/testthat/test-spatial-stier-ext.R
# Surgical tests for SP-02, SP-05, SP-07, SP-11 (spatial_stier_ext.R)
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "spatial_stier_ext.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "spatial_stier_ext.R")
  )
  p <- candidates[file.exists(candidates)][1L]
  if (!is.na(p)) source(p, local = FALSE)
})

test_that("SP-02 ts_plot_spatial_boundaries supports both/filled/outlined modes", {
  df <- data.frame(
    x = c(0, 3, 6, 9),
    y = c(0, 2, 1, 4),
    cluster = c("A", "B", "A", "C"),
    score = c(0.1, 0.5, 0.8, 1.0),
    stringsAsFactors = FALSE
  )

  p_both <- ts_plot_spatial_boundaries(df, fill_col = "cluster", mode = "both")
  expect_s3_class(p_both, "ggplot")
  expect_equal(attr(p_both, "ts_boundary_mode"), "both")
  expect_equal(length(p_both$layers), 2L)

  p_fill <- ts_plot_spatial_boundaries(df, fill_col = "score", mode = "filled",
                                       cell_radius = 1.2, nucleus_ratio = 0.5)
  expect_s3_class(p_fill, "ggplot")
  expect_equal(attr(p_fill, "ts_boundary_mode"), "filled")

  p_out <- ts_plot_spatial_boundaries(df, fill_col = "cluster", mode = "outlined")
  expect_s3_class(p_out, "ggplot")
  expect_equal(attr(p_out, "ts_boundary_mode"), "outlined")

  p_null <- ts_plot_spatial_boundaries(df, fill_col = NULL, mode = "both")
  expect_s3_class(p_null, "ggplot")

  expect_error(
    ts_plot_spatial_boundaries(df, fill_col = "missing_col"),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_plot_spatial_boundaries(df, fill_col = "cluster", nucleus_ratio = 1.2),
    class = "spatial_stier_ext_error"
  )
})

test_that("SP-05 ts_spatial_obsset_boolean handles logical and ID sets", {
  # Logical mode
  a <- c(TRUE, TRUE, FALSE, FALSE)
  b <- c(TRUE, FALSE, TRUE, FALSE)
  c_set <- c(FALSE, TRUE, FALSE, FALSE)

  r_and <- ts_spatial_obsset_boolean(list(a, b), op = "AND")
  expect_equal(r_and$mask_or_ids, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(r_and$n_selected, 1L)
  expect_equal(r_and$op, "AND")
  expect_equal(r_and$n_sets, 2L)

  r_or <- ts_spatial_obsset_boolean(list(a, b), op = "OR")
  expect_equal(r_or$mask_or_ids, c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(r_or$n_selected, 3L)

  r_not1 <- ts_spatial_obsset_boolean(list(a), op = "NOT")
  expect_equal(r_not1$mask_or_ids, c(FALSE, FALSE, TRUE, TRUE))
  expect_equal(r_not1$n_selected, 2L)

  r_not2 <- ts_spatial_obsset_boolean(list(a, c_set), op = "NOT")
  expect_equal(r_not2$mask_or_ids, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(r_not2$n_selected, 1L)

  # ID mode
  univ <- c("c1", "c2", "c3", "c4", "c5")
  s1 <- c("c1", "c2", "c3")
  s2 <- c("c2", "c3", "c4")

  id_and <- ts_spatial_obsset_boolean(list(s1, s2), op = "AND", universe = univ)
  expect_equal(id_and$mask_or_ids, c("c2", "c3"))
  expect_equal(id_and$n_selected, 2L)

  id_or <- ts_spatial_obsset_boolean(list(s1, s2), op = "OR", universe = univ)
  expect_equal(id_or$mask_or_ids, c("c1", "c2", "c3", "c4"))
  expect_equal(id_or$n_selected, 4L)

  id_not1 <- ts_spatial_obsset_boolean(list(s1), op = "NOT", universe = univ)
  expect_equal(id_not1$mask_or_ids, c("c4", "c5"))
  expect_equal(id_not1$n_selected, 2L)

  id_not2 <- ts_spatial_obsset_boolean(list(s1, s2), op = "NOT")
  expect_equal(id_not2$mask_or_ids, "c1")
  expect_equal(id_not2$n_selected, 1L)

  expect_error(
    ts_spatial_obsset_boolean(list(s1), op = "NOT"),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_obsset_boolean(list(c(TRUE, FALSE), c("c1"))),
    class = "spatial_stier_ext_error"
  )
})

test_that("SP-07 bookmark serializer is compact, URL-safe, and reversible", {
  state <- list(
    zoom = 2.75,
    contrast = c(10, 250),
    palette = "viridis",
    opacity = 0.8,
    active_roi = "ROI_Tumor_01",
    show_nuclei = TRUE
  )

  enc <- ts_spatial_bookmark_encode(state)
  expect_true(is.character(enc) && length(enc) == 1L && nzchar(enc))
  expect_true(grepl("^[A-Za-z0-9_.-]+$", enc))

  dec <- ts_spatial_bookmark_decode(enc)
  expect_equal(dec$zoom, state$zoom, tolerance = 1e-10)
  expect_equal(dec$contrast, state$contrast, tolerance = 1e-10)
  expect_equal(dec$palette, state$palette)
  expect_equal(dec$opacity, state$opacity, tolerance = 1e-10)
  expect_equal(dec$active_roi, state$active_roi)
  expect_equal(dec$show_nuclei, state$show_nuclei)

  # Also verify fallback k1. typed key=val codec directly
  scalar_state <- list(zoom = 1.5, palette = "magma", opacity = 0.65, active_roi = NULL, flag = FALSE)
  k1_enc <- paste0("k1.", .sp_ext_b64url_encode(charToRaw(.sp_ext_kv_encode(scalar_state))))
  expect_true(grepl("^[A-Za-z0-9_.-]+$", k1_enc))
  k1_dec <- ts_spatial_bookmark_decode(k1_enc)
  expect_equal(k1_dec$zoom, 1.5, tolerance = 1e-10)
  expect_equal(k1_dec$palette, "magma")
  expect_equal(k1_dec$opacity, 0.65, tolerance = 1e-10)
  expect_null(k1_dec$active_roi)
  expect_false(k1_dec$flag)

  expect_error(ts_spatial_bookmark_decode("bad_prefix"), class = "spatial_stier_ext_error")
  expect_error(ts_spatial_bookmark_decode(""), class = "spatial_stier_ext_error")
})

test_that("SP-11 ts_plot_spatial_intensity_hist renders linear and log10 with window lines", {
  set.seed(42)
  vals <- c(0, rgamma(200, shape = 2, rate = 0.5))

  p_lin <- ts_plot_spatial_intensity_hist(vals, scale = "linear",
                                          window_low = 1, window_high = 8, bins = 25L)
  expect_s3_class(p_lin, "ggplot")
  expect_equal(attr(p_lin, "ts_hist_scale"), "linear")
  expect_equal(length(p_lin$layers), 3L) # histogram + 2 vlines

  p_log <- ts_plot_spatial_intensity_hist(vals, scale = "log10",
                                          window_low = 0.5, window_high = 10, bins = 30L)
  expect_s3_class(p_log, "ggplot")
  expect_equal(attr(p_log, "ts_hist_scale"), "log10")
  expect_equal(length(p_log$layers), 3L)

  p_plain <- ts_plot_spatial_intensity_hist(vals, scale = "linear")
  expect_s3_class(p_plain, "ggplot")
  expect_equal(length(p_plain$layers), 1L)

  expect_error(
    ts_plot_spatial_intensity_hist(vals, scale = "log10", window_low = 0),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_plot_spatial_intensity_hist(vals, scale = "linear", window_low = 10, window_high = 2),
    class = "spatial_stier_ext_error"
  )
})

# =============================================================================
# A-SP-09 — TissUUmaps 4 Lazy Load / Manual Unload Spatial Objects
# =============================================================================

test_that("A-SP-09 inventory, active protection, and memory summary work cleanly", {
  # Empty inventory
  inv0 <- ts_spatial_object_inventory(list())
  expect_s3_class(inv0, "data.frame")
  expect_equal(nrow(inv0), 0L)
  expect_true(all(c("dataset", "is_active", "state", "ram_mb", "sketch_cells",
                    "n_total", "has_bpcells_dir", "has_histology", "reloadable") %in% names(inv0)))

  ms0 <- ts_spatial_memory_summary(list())
  expect_equal(ms0$n_total_ds, 0L)
  expect_equal(ms0$n_loaded, 0L)
  expect_equal(ms0$n_unloaded, 0L)

  # Build two mock datasets with matrix-like sketch
  mat1 <- matrix(stats::rpois(200L, 3), nrow = 10L, ncol = 20L,
                 dimnames = list(paste0("G", 1:10), paste0("C", 1:20)))
  mat2 <- matrix(stats::rpois(300L, 4), nrow = 10L, ncol = 30L,
                 dimnames = list(paste0("G", 1:10), paste0("D", 1:30)))

  sds <- list(
    slice_A = list(
      sketch = mat1,
      n_total = 100L,
      bpcells_dir = NULL,
      raw_dir = "/raw/A",
      coords = data.frame(id = paste0("C", 1:20), x = seq_len(20L), y = seq_len(20L)),
      sample_name = "slice_A",
      histology = list(images = list(lowres = array(0.5, dim = c(32L, 32L, 3L))))
    ),
    slice_B = list(
      sketch = mat2,
      n_total = 150L,
      bpcells_dir = NULL,
      raw_dir = "/raw/B",
      coords = data.frame(id = paste0("D", 1:30), x = seq_len(30L), y = seq_len(30L)),
      sample_name = "slice_B",
      histology = NULL
    ),
    slice_C = list(
      sketch = NULL,
      n_total = 80L,
      bpcells_dir = NULL,
      coords = data.frame(id = "E1", x = 1, y = 1),
      unloaded = TRUE
    )
  )

  inv <- ts_spatial_object_inventory(sds, active_name = "slice_A")
  expect_equal(nrow(inv), 3L)
  expect_equal(inv$is_active, c(TRUE, FALSE, FALSE))
  expect_equal(inv$state, c("loaded", "loaded", "metadata_only"))
  expect_equal(inv$sketch_cells, c(20L, 30L, 0L))
  expect_equal(inv$n_total, c(100L, 150L, 80L))
  expect_equal(inv$has_histology, c(TRUE, FALSE, FALSE))

  ms <- ts_spatial_memory_summary(sds, active_name = "slice_A")
  expect_equal(ms$n_total_ds, 3L)
  expect_equal(ms$n_loaded, 2L)
  expect_equal(ms$n_unloaded, 1L)
  expect_gt(ms$total_ram_mb, 0)
  expect_gt(ms$reclaimable_inactive_mb, 0)
  expect_lt(ms$reclaimable_inactive_mb, ms$total_ram_mb)

  # Active dataset cannot be unloaded unless allow_active = TRUE
  expect_error(
    ts_spatial_unload_dataset(sds, "slice_A", allow_active = FALSE, active_name = "slice_A"),
    class = "spatial_lazy_error"
  )
  # Refuses unload with cache_dir = NULL when bpcells_dir is NULL or missing on disk
  expect_error(
    ts_spatial_unload_dataset(sds, "slice_B", cache_dir = NULL),
    class = "spatial_lazy_error"
  )
  sds_bad_bp <- sds
  sds_bad_bp$slice_B$bpcells_dir <- file.path(tempdir(), "nonexistent_bp_parent_xyz", "counts_bpcells")
  expect_error(
    ts_spatial_unload_dataset(sds_bad_bp, "slice_B", cache_dir = NULL),
    class = "spatial_lazy_error"
  )
  # Direct exercise of .sp_lazy_get_dataset helper
  expect_identical(.sp_lazy_get_dataset(sds, "slice_A")$sample_name, "slice_A")
  expect_error(.sp_lazy_get_dataset("not_a_list", "slice_A"), class = "spatial_lazy_error")
  # Missing / unknown dataset and traversal rejected
  expect_error(
    ts_spatial_unload_dataset(sds, "nonexistent"),
    class = "spatial_lazy_error"
  )
  expect_error(
    ts_spatial_unload_dataset(sds, ""),
    class = "spatial_lazy_error"
  )
  expect_error(
    ts_spatial_unload_dataset(sds, "slice_B", cache_dir = "../escape"),
    class = "spatial_lazy_error"
  )
  expect_error(
    ts_spatial_reload_dataset(sds, "nonexistent"),
    class = "spatial_lazy_error"
  )
  expect_error(
    ts_spatial_reload_dataset(sds, "slice_C"),
    class = "spatial_lazy_error"
  )
})

test_that("A-SP-09 unload & reload roundtrip via lazy_snapshot_path preserves metadata", {
  tmp_cache <- tempfile("lazy_cache_")
  dir.create(tmp_cache, recursive = TRUE)
  on.exit(unlink(tmp_cache, recursive = TRUE), add = TRUE)

  heavy_sketch <- matrix(stats::rnorm(20000L), nrow = 100L, ncol = 200L,
                         dimnames = list(paste0("Gene", 1:100), paste0("Spot", 1:200)))
  hist_payload <- list(images = list(hires = array(runif(3L * 64L * 64L), dim = c(64L, 64L, 3L))))

  sds <- list(
    active_ds = list(
      sketch = matrix(1, nrow = 5L, ncol = 5L),
      n_total = 5L,
      coords = data.frame(id = paste0("A", 1:5), x = 1:5, y = 1:5)
    ),
    inactive_ds = list(
      sketch = heavy_sketch,
      histology = hist_payload,
      n_total = 500L,
      bpcells_dir = NULL,
      raw_dir = "/data/visium/slice2",
      coords = data.frame(id = paste0("Spot", 1:200), x = seq_len(200L), y = seq_len(200L)),
      sample_name = "inactive_ds"
    )
  )

  unloaded <- ts_spatial_unload_dataset(
    sds, "inactive_ds", cache_dir = tmp_cache,
    allow_active = FALSE, active_name = "active_ds"
  )
  expect_equal(unloaded$state, "unloaded_disk")
  expect_gt(unloaded$freed_mb_est, 0)
  expect_true(file.exists(unloaded$snapshot_path))

  ds_after <- unloaded$spatial_datasets$inactive_ds
  expect_null(ds_after$sketch)
  expect_null(ds_after$histology)
  expect_true(isTRUE(ds_after$unloaded))
  expect_equal(ds_after$n_total, 500L)
  expect_equal(ds_after$raw_dir, "/data/visium/slice2")
  expect_equal(ds_after$sample_name, "inactive_ds")
  expect_equal(nrow(ds_after$coords), 200L)

  inv_mid <- ts_spatial_object_inventory(unloaded$spatial_datasets, active_name = "active_ds")
  row_inact <- inv_mid[inv_mid$dataset == "inactive_ds", ]
  expect_equal(row_inact$state, "unloaded_disk")
  expect_true(row_inact$reloadable)
  expect_false(row_inact$has_histology)

  # Idempotent re-unload returns 0 freed_mb_est cleanly
  unloaded2 <- ts_spatial_unload_dataset(
    unloaded$spatial_datasets, "inactive_ds", cache_dir = tmp_cache,
    allow_active = FALSE, active_name = "active_ds"
  )
  expect_equal(unloaded2$freed_mb_est, 0)

  # Reload from snapshot
  reloaded <- ts_spatial_reload_dataset(unloaded$spatial_datasets, "inactive_ds")
  expect_equal(reloaded$source, "snapshot")
  expect_equal(reloaded$state, "loaded")
  ds_back <- reloaded$spatial_datasets$inactive_ds
  expect_false(isTRUE(ds_back$unloaded))
  expect_equal(dim(ds_back$sketch), dim(heavy_sketch))
  expect_equal(dim(ds_back$histology$images$hires), c(64L, 64L, 3L))

  # Reloading already-loaded dataset returns already_loaded
  reloaded2 <- ts_spatial_reload_dataset(reloaded$spatial_datasets, "inactive_ds")
  expect_equal(reloaded2$source, "already_loaded")

  # allow_active = TRUE permits unloading active dataset
  act_unload <- ts_spatial_unload_dataset(
    reloaded$spatial_datasets, "active_ds", cache_dir = tmp_cache,
    allow_active = TRUE, active_name = "active_ds"
  )
  expect_true(isTRUE(act_unload$spatial_datasets$active_ds$unloaded))
  expect_null(act_unload$spatial_datasets$active_ds$sketch)
})

test_that("A-SP-09 lazy reload rebuilds sketch from BPCells directory when snapshot is absent", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("Matrix")

  bp_root <- tempfile("bp_lazy_")
  bp_dir <- file.path(bp_root, "counts_bpcells")
  dir.create(bp_root, recursive = TRUE)
  on.exit(unlink(bp_root, recursive = TRUE), add = TRUE)

  set.seed(123)
  mat <- Matrix::rsparsematrix(25, 15, density = 0.4)
  mat@x <- as.numeric(sample(1:10, length(mat@x), replace = TRUE))
  rownames(mat) <- paste0("Gene", seq_len(25L))
  colnames(mat) <- paste0("Spot", seq_len(15L))
  BPCells::write_matrix_dir(methods::as(mat, "dgCMatrix"), bp_dir, overwrite = TRUE)

  sds <- list(
    bp_ds = list(
      sketch = NULL,
      bpcells_dir = bp_dir,
      n_total = 15L,
      coords = data.frame(id = colnames(mat), x = seq_len(15L), y = seq_len(15L)),
      sample_name = "bp_ds",
      unloaded = TRUE
    )
  )

  reloaded <- ts_spatial_reload_dataset(sds, "bp_ds")
  expect_equal(reloaded$source, "bpcells_dir")
  expect_equal(reloaded$state, "loaded")
  ds_back <- reloaded$spatial_datasets$bp_ds
  expect_false(isTRUE(ds_back$unloaded))
  expect_true(inherits(ds_back$sketch, "Seurat"))
  expect_equal(ncol(ds_back$sketch), 15L)
  expect_equal(nrow(ds_back$sketch), 25L)
})

test_that("A-SP-09 mod_spatial_multi_server & mod_status_ram handle unloaded datasets safely", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("DT")
  skip_if_not_installed("bsicons")

  root <- ts_project_root()
  mod_multi_path <- file.path(root, "modules", "spatial", "mod_spatial_multi.R")
  mod_ram_path <- file.path(root, "modules", "session", "mod_status_ram.R")

  env_m <- new.env(parent = globalenv())
  sys.source(file.path(root, "tools", "pkg_skeleton", "R", "defaults.R"), envir = env_m)
  sys.source(file.path(root, "tools", "pkg_skeleton", "R", "spatial_async.R"), envir = env_m)
  env_m$card <- bslib::card
  env_m$card_header <- bslib::card_header
  env_m$card_body <- bslib::card_body
  env_m$div <- shiny::div
  env_m$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  env_m$.strip_i18n_html <- function(x) as.character(x)
  env_m$.tr_plain <- function(k) as.character(k)
  env_m$.t_fmt <- function(fmt, ...) {
    args <- list(...)
    out <- fmt
    for (nm in names(args)) out <- gsub(paste0("{", nm, "}"), as.character(args[[nm]]), out, fixed = TRUE)
    out
  }
  env_m$ts_datatable <- function(df, ...) DT::datatable(df)
  env_m$spatial_log_path <- function(session, tag) tempfile(fileext = ".log")
  env_m$create_reactive_tracker <- function(session, log_file) shiny::reactiveVal(character(0))
  env_m$spatial_discrete_colors <- function(v, shared_rv = NULL, kind = "cluster") {
    lv <- unique(as.character(v))
    stats::setNames(grDevices::hcl.colors(max(length(lv), 1L)), lv)
  }
  env_m$ts_spatial_object_inventory <- ts_spatial_object_inventory
  env_m$ts_spatial_unload_dataset <- ts_spatial_unload_dataset
  env_m$ts_spatial_reload_dataset <- ts_spatial_reload_dataset
  env_m$ts_spatial_memory_summary <- ts_spatial_memory_summary
  sys.source(mod_multi_path, envir = env_m)

  bp_root <- tempfile("mod_multi_lazy_")
  bp_dir_b <- file.path(bp_root, "B", "counts_bpcells")
  dir.create(bp_dir_b, recursive = TRUE)
  on.exit(unlink(bp_root, recursive = TRUE), add = TRUE)

  sk_a <- matrix(1:20, nrow = 4L, ncol = 5L, dimnames = list(paste0("G", 1:4), paste0("A", 1:5)))
  sk_b <- matrix(1:24, nrow = 4L, ncol = 6L, dimnames = list(paste0("G", 1:4), paste0("B", 1:6)))

  gd <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    active_spatial_dataset = "SliceA",
    spatial_datasets = list(
      SliceA = list(sketch = sk_a, n_total = 5L, bpcells_dir = bp_dir_b,
                    coords = data.frame(id = paste0("A", 1:5), x = 1:5, y = 1:5)),
      SliceB = list(sketch = sk_b, n_total = 6L, bpcells_dir = bp_dir_b,
                    coords = data.frame(id = paste0("B", 1:6), x = 1:6, y = 1:6))
    ),
    spatial_multi_integration = NULL,
    spatial_obj = NULL
  )
  shared_rv <- shiny::reactiveValues()

  shiny::testServer(
    env_m$mod_spatial_multi_server,
    args = list(global_data = gd, shared_rv = shared_rv),
    {
      session$flushReact()
      status_html_1 <- as.character(output$spatial_lazy_status_ui$html)
      expect_match(status_html_1, "2 total", fixed = TRUE)
      expect_match(status_html_1, "2 en RAM", fixed = TRUE)

      # Unload inactive SliceB
      session$setInputs(spatial_lazy_target = "SliceB", btn_spatial_unload = 1L)
      session$flushReact()
      expect_true(isTRUE(gd$spatial_datasets$SliceB$unloaded))
      expect_null(gd$spatial_datasets$SliceB$sketch)

      status_html_2 <- as.character(output$spatial_lazy_status_ui$html)
      expect_match(status_html_2, "1 en RAM", fixed = TRUE)
      expect_match(status_html_2, "1 déchargé", fixed = TRUE)

      # section_maps_ui must render placeholder for unloaded SliceB without crashing
      session$setInputs(selected_datasets = c("SliceA", "SliceB"))
      session$flushReact()
      maps_html <- as.character(output$section_maps_ui$html)
      expect_match(maps_html, "TissUUmaps 4", fixed = TRUE)

      # Reload SliceB
      session$setInputs(spatial_lazy_target = "SliceB", btn_spatial_reload = 1L)
      session$flushReact()
      expect_false(isTRUE(gd$spatial_datasets$SliceB$unloaded))
      expect_false(is.null(gd$spatial_datasets$SliceB$sketch))
    }
  )

  # In-memory dataset (bpcells_dir = NULL) unloads to session tempdir() lazy cache and reloads cleanly
  gd_mem <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    active_spatial_dataset = "MemA",
    spatial_datasets = list(
      MemA = list(sketch = sk_a, n_total = 5L, bpcells_dir = NULL,
                  coords = data.frame(id = paste0("A", 1:5), x = 1:5, y = 1:5)),
      MemB = list(sketch = sk_b, n_total = 6L, bpcells_dir = NULL,
                  coords = data.frame(id = paste0("B", 1:6), x = 1:6, y = 1:6))
    ),
    spatial_multi_integration = NULL,
    spatial_obj = NULL
  )
  shared_rv_mem <- shiny::reactiveValues()
  on.exit(unlink(file.path(tempdir(), "biomentat_spatial_lazy", "lazy_snapshot_MemB.rds")), add = TRUE)

  shiny::testServer(
    env_m$mod_spatial_multi_server,
    args = list(global_data = gd_mem, shared_rv = shared_rv_mem),
    {
      session$flushReact()
      session$setInputs(spatial_lazy_target = "MemB", btn_spatial_unload = 1L)
      session$flushReact()

      expect_true(isTRUE(gd_mem$spatial_datasets$MemB$unloaded))
      expect_null(gd_mem$spatial_datasets$MemB$sketch)
      snap_p <- gd_mem$spatial_datasets$MemB$lazy_snapshot_path
      expect_true(is.character(snap_p) && file.exists(snap_p))

      inv_mem <- ts_spatial_object_inventory(gd_mem$spatial_datasets, active_name = "MemA")
      expect_equal(inv_mem$state[inv_mem$dataset == "MemB"], "unloaded_disk")
      expect_true(inv_mem$reloadable[inv_mem$dataset == "MemB"])

      session$setInputs(spatial_lazy_target = "MemB", btn_spatial_reload = 1L)
      session$flushReact()
      expect_false(isTRUE(gd_mem$spatial_datasets$MemB$unloaded))
      expect_equal(dim(gd_mem$spatial_datasets$MemB$sketch), dim(sk_b))
    }
  )

  # mod_status_ram safety when active spatial_obj has sketch == NULL
  env_r <- new.env(parent = globalenv())
  env_r$`%||%` <- function(a, b) if (is.null(a)) b else a
  env_r$.strip_i18n_html <- function(x) as.character(x)
  env_r$.t_fmt <- env_m$.t_fmt
  env_r$ts_process_rss_mb <- function() 128
  env_r$clean_mem <- function() invisible(NULL)
  sys.source(mod_ram_path, envir = env_r)

  gd_ram <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    sc_obj = NULL,
    bulk_obj = NULL,
    spatial_obj = list(sketch = NULL, n_total = 120L, bpcells_dir = bp_dir_b, unloaded = TRUE),
    spatial_datasets = list(
      SliceA = list(sketch = sk_a, n_total = 5L),
      SliceB = list(sketch = NULL, n_total = 120L, bpcells_dir = bp_dir_b, unloaded = TRUE)
    ),
    spatial_reference = NULL
  )
  shiny::testServer(
    function(input, output, session) {
      env_r$register_status_ram_server(input, output, session, gd_ram)
    },
    {
      html_ram <- as.character(output$global_status_panel$html)
      expect_match(html_ram, "déchargé sur disque", fixed = TRUE)
      expect_match(html_ram, "1/2 en RAM (1 sur disque)", fixed = TRUE)
    }
  )
})

test_that("A-SP-09 mod_spatial_server auto-reloads unloaded dataset on active switch", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")

  root <- ts_project_root()
  tmp_cache <- tempfile("sp_switch_cache_")
  dir.create(tmp_cache, recursive = TRUE)
  on.exit(unlink(tmp_cache, recursive = TRUE), add = TRUE)

  sk_a <- matrix(1:12, nrow = 3L, ncol = 4L, dimnames = list(paste0("G", 1:3), paste0("A", 1:4)))
  sk_b <- matrix(1:15, nrow = 3L, ncol = 5L, dimnames = list(paste0("G", 1:3), paste0("B", 1:5)))

  sds <- list(
    SliceA = list(sketch = sk_a, n_total = 4L, coords = data.frame(id = paste0("A", 1:4), x = 1:4, y = 1:4)),
    SliceB = list(sketch = sk_b, n_total = 5L, coords = data.frame(id = paste0("B", 1:5), x = 1:5, y = 1:5))
  )
  unloaded_b <- ts_spatial_unload_dataset(sds, "SliceB", cache_dir = tmp_cache, allow_active = FALSE, active_name = "SliceA")
  expect_true(isTRUE(unloaded_b$spatial_datasets$SliceB$unloaded))
  expect_null(unloaded_b$spatial_datasets$SliceB$sketch)

  noop_srv <- function(id, global_data, shared_rv) NULL
  env_s <- new.env(parent = globalenv())
  env_s$`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a
  env_s$.strip_i18n_html <- function(x) as.character(x)
  env_s$.t_fmt <- function(fmt, ...) {
    args <- list(...)
    out <- fmt
    for (nm in names(args)) out <- gsub(paste0("{", nm, "}"), as.character(args[[nm]]), out, fixed = TRUE)
    out
  }
  env_s$spatial_daemons_ready <- function() TRUE
  env_s$init_spatial_daemons <- function(...) TRUE
  env_s$spatial_daemon_status <- function() "ready"
  env_s$ts_spatial_reload_dataset <- ts_spatial_reload_dataset
  for (fn in c("mod_spatial_qc_server", "mod_spatial_cluster_server", "mod_spatial_deconv_server",
              "mod_spatial_viz_server", "mod_spatial_multi_server", "mod_spatial_niche_server",
              "mod_spatial_lr_server", "mod_spatial_transfer_server", "mod_spatial_pipeline_server",
              "mod_spatial_export_server", "mod_spatial_report_server")) {
    env_s[[fn]] <- noop_srv
  }
  sys.source(file.path(root, "modules", "spatial", "mod_spatial.R"), envir = env_s)

  gd <- shiny::reactiveValues(
    language = "fr",
    i18n = list(t = function(k) k),
    spatial_obj = unloaded_b$spatial_datasets$SliceA,
    spatial_datasets = unloaded_b$spatial_datasets,
    active_spatial_dataset = "SliceA",
    spatial_results_cache = list(),
    workflow_display_mode = "specialise",
    wf_mode_version = 0L
  )

  shiny::testServer(
    env_s$mod_spatial_server,
    args = list(global_data = gd),
    {
      session$flushReact()
      # Switch active dataset to unloaded SliceB -> auto-reload kicks in
      gd$active_spatial_dataset <- "SliceB"
      session$flushReact()
      session$flushReact()

      expect_false(isTRUE(gd$spatial_datasets$SliceB$unloaded))
      expect_false(is.null(gd$spatial_datasets$SliceB$sketch))
      expect_false(is.null(gd$spatial_obj$sketch))
      expect_equal(dim(gd$spatial_obj$sketch), dim(sk_b))
    }
  )
})
