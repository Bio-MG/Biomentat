# =============================================================================
# tests/testthat/test-track2-3-webgl-gpu.R
# Pure-R tests for Track 3 (D2, D4, S1 WebGL2) and Track 2 (G2, G4 GPU contract)
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "sc_webgl_scatter.R"))
  source(file.path(root, "tools", "pkg_skeleton", "R", "sc_gpu_worker.R"))
})

test_that("S1 ts_encode_scatter_binary and ts_decode_scatter_binary round-trip BMNT Float32", {
  df <- data.frame(
    x = c(-1.5, 0.25, 12.75, 4.0),
    y = c(3.5, -8.0, 0.0, 9.25),
    expr = c(0.0, 1.5, 3.25, 10.0)
  )
  enc <- ts_encode_scatter_binary(df, x_col = "x", y_col = "y", color_col = "expr")
  expect_equal(enc$n_cells, 4L)
  expect_equal(enc$byte_length, 16L + 12L * 4L)
  expect_equal(rawToChar(enc$raw_bytes[1:4]), "BMNT")

  dec <- ts_decode_scatter_binary(enc$payload_b64)
  expect_equal(dec$n_cells, 4L)
  expect_equal(dec$vmin, 0.0, tolerance = 1e-6)
  expect_equal(dec$vmax, 10.0, tolerance = 1e-6)
  expect_equal(dec$df$x, df$x, tolerance = 1e-6)
  expect_equal(dec$df$y, df$y, tolerance = 1e-6)
  expect_equal(dec$df$val, df$expr, tolerance = 1e-6)
})

test_that("D4 sc_select_scatter_renderer routes plotly, webgl2, and scattermore_ragg", {
  expect_equal(sc_select_scatter_renderer(10000, has_webgl2 = TRUE), "plotly")
  expect_equal(sc_select_scatter_renderer(200000, has_webgl2 = TRUE), "webgl2")
  expect_equal(sc_select_scatter_renderer(200000, has_webgl2 = FALSE), "scattermore_ragg")
})

test_that("D2 WebGL2 JS asset exists with BMNT handler", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  js_path <- file.path(root, "www", "js", "biomentat_webgl2_scatter.js")
  expect_true(file.exists(js_path))
  js_txt <- paste(readLines(js_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("biomentat_webgl2_scatter", js_txt, fixed = TRUE))
  expect_true(grepl("parseBmntPayload", js_txt, fixed = TRUE))
})

test_that("G4 ts_detect_gpu_worker and scripts/gpu_worker_rapids.py --dry-run work safely", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  det <- ts_detect_gpu_worker(script_path = file.path(root, "scripts", "gpu_worker_rapids.py"))
  expect_true(is.list(det))
  expect_true("has_nvidia_gpu" %in% names(det))
  expect_true("ready" %in% names(det))

  skip_if_not_installed("Seurat")
  m <- methods::as(matrix(rpois(30 * 20, 2), nrow = 30, ncol = 20,
              dimnames = list(paste0("G", 1:30), paste0("C", 1:20))), "dgCMatrix")
  obj <- SeuratObject::CreateSeuratObject(counts = m)
  out_dir <- tempfile("gpu_test_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  prep <- ts_prepare_gpu_hvg_payload(obj, out_dir = out_dir, n_hvgs = 10L)
  expect_true(file.exists(prep$manifest_path))
  expect_equal(prep$hvg_count, 10L)
  expect_equal(prep$n_cells, 20L)

  py <- Sys.which("python")
  skip_if(!nzchar(py), "python not on PATH")
  out_json <- file.path(out_dir, "result.json")
  rc <- system2(py, args = c(
    shQuote(file.path(root, "scripts", "gpu_worker_rapids.py")),
    "--manifest", shQuote(prep$manifest_path),
    "--out", shQuote(out_json),
    "--dry-run"
  ))
  expect_equal(rc, 0L)
  expect_true(file.exists(out_json))
  res <- ts_import_gpu_worker_result(out_json)
  expect_equal(res$status, "dry_run_ok")
  expect_equal(res$n_cells, 20L)
})

test_that("D3 ts_build_scatter_quadtree and ts_query_scatter_lod return overview and viewport LOD", {
  set.seed(42)
  n <- 3000L
  df <- data.frame(
    x = runif(n, -10, 10),
    y = runif(n, -10, 10),
    expr = rnorm(n)
  )
  qt <- ts_build_scatter_quadtree(df, x_col = "x", y_col = "y", color_col = "expr",
                                  max_depth = 5L, leaf_capacity = 128L, overview_budget = 500L)
  expect_s3_class(qt, "ts_scatter_quadtree")
  expect_equal(qt$n_total, n)
  expect_true(qt$n_tiles > 1L)

  ov <- ts_query_scatter_lod(qt, zoom = 1.0, max_points = 500L)
  expect_equal(ov$lod_level, "overview")
  expect_equal(ov$n_returned, 500L)

  vp <- ts_query_scatter_lod(qt, viewport = list(xmin = -2, xmax = 2, ymin = -2, ymax = 2),
                             zoom = 4.0, max_points = 5000L)
  expect_true(vp$lod_level %in% c("viewport_full", "viewport_lod"))
  expect_true(vp$n_returned > 0L)
  expect_true(all(vp$df$x >= -2 & vp$df$x <= 2 & vp$df$y >= -2 & vp$df$y <= 2))
})

test_that("D2/D4 WebGL2 UI wiring exists in mod_sc_viz.R", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), mustWork = FALSE)
  viz_txt <- paste(readLines(file.path(root, "modules", "sc", "mod_sc_viz.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("biomentat_webgl2_scatter.js", viz_txt, fixed = TRUE))
  expect_true(grepl("viz_webgl2_mode", viz_txt, fixed = TRUE))
  expect_true(grepl("plot_webgl2_canvas", viz_txt, fixed = TRUE))
  expect_true(grepl("sc_select_scatter_renderer", viz_txt, fixed = TRUE))
  expect_true(grepl("paletteColors", viz_txt, fixed = TRUE))

  js_txt <- paste(readLines(file.path(root, "www", "js", "biomentat_webgl2_scatter.js"), warn = FALSE), collapse = "\n")
  expect_true(grepl("u_paletteTex", js_txt, fixed = TRUE))
  expect_true(grepl("paletteColors", js_txt, fixed = TRUE))

  pipe_txt <- paste(readLines(file.path(root, "modules", "sc", "mod_sc_pipeline.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("use_gpu_cuda", pipe_txt, fixed = TRUE))
  expect_true(grepl("ts_run_gpu_worker_seurat", pipe_txt, fixed = TRUE))
})
