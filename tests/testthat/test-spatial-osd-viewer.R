# =============================================================================
# test-spatial-osd-viewer.R — BK-79 Offline-First OpenSeadragon Viewer Tests
# =============================================================================

.osd_project_root <- function() {
  if (exists("ts_project_root", mode = "function")) {
    return(ts_project_root())
  }
  normalizePath(file.path("..", ".."), winslash = "/", mustWork = FALSE)
}

test_that("BK-79 vendored OpenSeadragon asset is present and non-stub", {
  root <- .osd_project_root()
  osd_js <- file.path(root, "www", "vendor", "openseadragon", "openseadragon.min.js")
  expect_true(file.exists(osd_js))
  expect_gt(file.info(osd_js)$size, 50000)
  txt <- paste(readLines(osd_js, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl("OpenSeadragon", txt, fixed = TRUE))
})

test_that("BK-79 biomentat_osd.js registers handler and has zero external URLs", {
  root <- .osd_project_root()
  shim_js <- file.path(root, "www", "js", "biomentat_osd.js")
  expect_true(file.exists(shim_js))
  txt <- paste(readLines(shim_js, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl("biomentat_osd_init", txt, fixed = TRUE))
  expect_true(grepl("OpenSeadragon(", txt, fixed = TRUE))
  expect_false(grepl("http://", txt, fixed = TRUE))
  expect_false(grepl("https://", txt, fixed = TRUE))
})

test_that("BK-79 ts_osd_render_tile_png returns valid PNG bytes on synthetic OME-NGFF", {
  root <- .osd_project_root()
  if (!exists("ts_osd_render_tile_png", mode = "function")) {
    sys.source(file.path(root, "tools", "pkg_skeleton", "R", "spatial_hd_ingest.R"),
               envir = globalenv())
  }
  zdir <- tempfile("osd_zarr_")
  dir.create(zdir, recursive = TRUE)
  on.exit(unlink(zdir, recursive = TRUE, force = TRUE), add = TRUE)

  zattrs <- list(
    multiscales = list(list(
      version = "0.4",
      name = "test_pyramid",
      axes = list(
        list(name = "c", type = "channel"),
        list(name = "y", type = "space"),
        list(name = "x", type = "space")
      ),
      datasets = list(
        list(path = "0", coordinateTransformations = list(list(type = "scale", scale = list(1, 1, 1)))),
        list(path = "1", coordinateTransformations = list(list(type = "scale", scale = list(1, 2, 2))))
      )
    ))
  )
  jsonlite::write_json(zattrs, file.path(zdir, ".zattrs"), auto_unbox = TRUE)

  meta <- read_ome_ngff_metadata(zdir)
  cfg <- build_openseadragon_tile_config(meta, tile_size = 128L, base_width = 1024L, base_height = 1024L)
  png_raw <- ts_osd_render_tile_png(zdir, cfg, level = 0L, x = 0L, y = 0L)

  expect_type(png_raw, "raw")
  expect_gt(length(png_raw), 100L)
  expect_identical(as.integer(png_raw[1:4]), c(0x89L, 0x50L, 0x4eL, 0x47L))
})

test_that("BK-79 mod_spatial_viz.R wires biomentat_osd_init, osd_viewer, and registerDataObj", {
  root <- .osd_project_root()
  mod_path <- file.path(root, "modules", "spatial", "mod_spatial_viz.R")
  expect_true(file.exists(mod_path))
  txt <- paste(readLines(mod_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_true(grepl("biomentat_osd_init", txt, fixed = TRUE))
  expect_true(grepl("osd_viewer", txt, fixed = TRUE))
  expect_true(grepl("registerDataObj", txt, fixed = TRUE))
})
