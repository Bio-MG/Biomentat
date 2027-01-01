# =============================================================================
# tests/testthat/test-spatial-stier-wave1b.R
# Surgical tests for SP-06, SP-08, SP-09, SP-10, SP-13, SP-14
# (tools/pkg_skeleton/R/spatial_stier_wave1b.R)
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "spatial_stier_wave1b.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "spatial_stier_wave1b.R")
  )
  p <- candidates[file.exists(candidates)][1L]
  if (!is.na(p)) source(p, local = FALSE)
})

test_that("SP-06 coordinationSpace initializes and toggles panel links", {
  sp <- ts_spatial_coord_space(c("p1", "p2"))
  expect_s3_class(sp, "ts_spatial_coord_space")
  expect_equal(dim(sp$links), c(2L, 4L))
  expect_true(all(sp$links))
  expect_equal(sp$linked_keys, c("zoom", "gene", "selection", "layer"))

  sp2 <- ts_spatial_toggle_link(sp, "p2", "zoom", linked = FALSE)
  expect_false(sp2$links["p2", "zoom"])
  expect_true(sp2$links["p1", "zoom"])
  # Original object remains unmodified
  expect_true(sp$links["p2", "zoom"])

  sp3 <- ts_spatial_toggle_link(sp2, "p2", "zoom", linked = TRUE)
  expect_true(sp3$links["p2", "zoom"])

  expect_error(ts_spatial_coord_space(character(0)), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_coord_space(c("p1", "p1")), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_toggle_link(sp, "p99", "zoom"), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_toggle_link(sp, "p1", "bad_key"), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_toggle_link(sp, "p1", "zoom", linked = NA), class = "spatial_stier_wave1b_error")
})

test_that("SP-08 coordinate system registry applies 2D affine transforms", {
  reg <- ts_spatial_coordsys_registry(list(
    raw = diag(3),
    scaled = list(scale_x = 2, scale_y = 0.5, tx = 10, ty = -5),
    rot90 = list(rotation = pi / 2)
  ))
  expect_s3_class(reg, "ts_spatial_coordsys_registry")
  expect_equal(reg$systems, c("raw", "scaled", "rot90"))

  coords <- data.frame(
    cell = c("c1", "c2"),
    x = c(1, 0),
    y = c(0, 2),
    stringsAsFactors = FALSE
  )

  out_raw <- ts_spatial_apply_coordsys(coords, reg, "raw")
  expect_equal(out_raw$x, coords$x)
  expect_equal(out_raw$y, coords$y)
  expect_equal(attr(out_raw, "ts_coordsys"), "raw")

  out_scaled <- ts_spatial_apply_coordsys(coords, reg, "scaled")
  expect_equal(out_scaled$x, c(12, 10))
  expect_equal(out_scaled$y, c(-5, -4))
  expect_equal(out_scaled$cell, coords$cell)

  out_rot <- ts_spatial_apply_coordsys(coords, reg, "rot90")
  expect_equal(out_rot$x, c(0, -2), tolerance = 1e-10)
  expect_equal(out_rot$y, c(1, 0), tolerance = 1e-10)

  expect_error(ts_spatial_coordsys_registry(list()), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_coordsys_registry(list(diag(3))), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_apply_coordsys(coords, reg, "unknown"), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_apply_coordsys(coords, reg, "raw", x_col = "missing"),
               class = "spatial_stier_wave1b_error")
})

test_that("SP-09 typed 4-layer stack initializes and updates metadata and order", {
  stk <- ts_spatial_layer_stack(
    images = list(he = "img_ref"),
    points = list(tx = "pts_ref")
  )
  expect_s3_class(stk, "ts_spatial_layer_stack")
  expect_equal(stk$order, c("images", "labels", "points", "shapes"))
  expect_true(stk$layers$images$visible)
  expect_equal(stk$layers$images$opacity, 1.0)
  expect_equal(stk$layers$images$data$he, "img_ref")

  stk2 <- ts_spatial_layer_update(stk, "labels", visible = FALSE, opacity = 0.4, order = 10)
  expect_false(stk2$layers$labels$visible)
  expect_equal(stk2$layers$labels$opacity, 0.4)
  expect_equal(stk2$order, c("images", "points", "shapes", "labels"))

  expect_error(ts_spatial_layer_stack(images = "not_a_list"), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_layer_update(stk, "missing_layer"), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_layer_update(stk, "points", opacity = 1.5), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_layer_update(stk, "points", visible = "yes"), class = "spatial_stier_wave1b_error")
})

test_that("SP-10 tri-mode toggle returns normalized layout flags", {
  m_mix <- ts_spatial_trimode_state()
  expect_s3_class(m_mix, "ts_spatial_trimode_state")
  expect_equal(m_mix$mode, "mixed")
  expect_true(m_mix$show_spatial)
  expect_true(m_mix$show_embedding)
  expect_true(m_mix$split_layout)
  expect_equal(m_mix$spatial_width, 0.5)
  expect_equal(m_mix$embedding_width, 0.5)

  m_sp <- ts_spatial_trimode_state("spatial")
  expect_true(m_sp$show_spatial)
  expect_false(m_sp$show_embedding)
  expect_false(m_sp$split_layout)
  expect_equal(m_sp$spatial_width, 1.0)
  expect_equal(m_sp$embedding_width, 0.0)
  expect_equal(m_sp$primary_panel, "spatial")

  m_em <- ts_spatial_trimode_state("embedding")
  expect_false(m_em$show_spatial)
  expect_true(m_em$show_embedding)
  expect_equal(m_em$spatial_width, 0.0)
  expect_equal(m_em$embedding_width, 1.0)
  expect_equal(m_em$primary_panel, "embedding")

  expect_error(ts_spatial_trimode_state("invalid"), class = "spatial_stier_wave1b_error")
})

test_that("SP-13 group-to-ROI convex hull builds valid polygon data.frames", {
  coords <- data.frame(
    x = c(0, 2, 2, 0, 1, 10, 12, 11, 20, 21),
    y = c(0, 0, 2, 2, 1, 10, 10, 12, 0, 1),
    roi = c(rep("Tumor", 5), rep("Stroma", 3), rep("Tiny", 2)),
    stringsAsFactors = FALSE
  )

  polys <- ts_spatial_group_to_roi_polygons(coords, group_col = "roi")
  expect_true(is.data.frame(polys))
  expect_equal(names(polys), c("roi_id", "group", "vertex_id", "x", "y", "n_cells"))
  expect_equal(unique(polys$group), c("Tumor", "Stroma"))
  # Interior point (1,1) excluded from Tumor hull
  tumor_hull <- polys[polys$group == "Tumor", ]
  expect_equal(nrow(tumor_hull), 4L)
  expect_equal(unique(tumor_hull$n_cells), 5L)
  # Group with < 3 points skipped
  expect_false("Tiny" %in% polys$group)

  # All groups < 3 points returns empty typed data.frame
  tiny_only <- coords[coords$roi == "Tiny", ]
  empty <- ts_spatial_group_to_roi_polygons(tiny_only, group_col = "roi")
  expect_equal(nrow(empty), 0L)
  expect_equal(names(empty), c("roi_id", "group", "vertex_id", "x", "y", "n_cells"))

  expect_error(ts_spatial_group_to_roi_polygons(coords, group_col = "missing"),
               class = "spatial_stier_wave1b_error")
})

test_that("SP-14 vector SVG export writes valid SVG via grDevices::svg()", {
  tmp_dir <- tempfile("sp_w1b_svg_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  out_path <- file.path(tmp_dir, "nested", "test_plot.svg")

  p <- ggplot2::ggplot(data.frame(x = 1:4, y = c(2, 1, 4, 3)), ggplot2::aes(x, y)) +
    ggplot2::geom_point()

  meta <- ts_spatial_export_svg(p, path = out_path, width = 6, height = 4)
  expect_true(file.exists(out_path))
  expect_gt(meta$size_bytes, 0)
  expect_equal(meta$device, "grDevices::svg")
  first_lines <- paste(readLines(out_path, n = 5L, warn = FALSE), collapse = "\n")
  expect_match(first_lines, "svg", ignore.case = TRUE)

  expect_error(ts_spatial_export_svg("not_a_plot", path = out_path),
               class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_export_svg(p, path = ""),
               class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_export_svg(p, path = out_path, width = -1),
               class = "spatial_stier_wave1b_error")
})

test_that("A-SP-05 GeoJSON ROI annotations round-trip, sanitize names, enforce confinement, and assign spots", {
  tmp_root <- tempfile("sp_geojson_root_")
  dir.create(tmp_root, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE, force = TRUE), add = TRUE)

  polys <- data.frame(
    roi_id = c(rep("ROI_Tumor", 4L), rep("ROI_Stroma", 4L)),
    group = c(rep("Tumor", 4L), rep("Stroma", 4L)),
    vertex_id = c(1:4, 1:4),
    x = c(0, 10, 10, 0,  20, 30, 30, 20),
    y = c(0,  0, 10, 10, 20, 20, 30, 30),
    n_cells = c(rep(12L, 4L), rep(8L, 4L)),
    stringsAsFactors = FALSE
  )

  gj_path <- file.path(tmp_root, "regions.geojson")
  expect_true(nzchar(.sp_w1b_confine_path(gj_path, allowed_roots = tmp_root)))
  gj_txt <- ts_spatial_roi_to_geojson(polys, path = gj_path, allowed_roots = tmp_root)
  expect_true(file.exists(gj_path))
  expect_match(gj_txt, '"FeatureCollection"', fixed = TRUE)

  # Round-trip from disk and from string literal
  back_disk <- ts_spatial_geojson_to_roi(gj_path, allowed_roots = tmp_root)
  back_str  <- ts_spatial_geojson_to_roi(gj_txt)
  expect_identical(back_disk, back_str)
  expect_equal(sort(unique(back_disk$roi_id)), c("ROI_Stroma", "ROI_Tumor"))
  expect_equal(nrow(back_disk), 8L)

  # Point-in-polygon spot assignment (pure-R ray casting)
  expect_identical(.sp_w1b_point_in_poly(c(5, 15), c(5, 5), c(0, 10, 10, 0), c(0, 0, 10, 10)), c(TRUE, FALSE))
  coords <- data.frame(
    id = c("c1", "c2", "c3", "c4"),
    x = c(5, 25, 15, 50),
    y = c(5, 25, 15, 50),
    stringsAsFactors = FALSE
  )
  assigned <- ts_spatial_points_in_roi_geojson(coords, back_disk)
  expect_identical(assigned$matched_ids, c("c1", "c2"))
  expect_equal(assigned$summary$n_spots[assigned$summary$roi_id == "ROI_Tumor"], 1L)
  expect_equal(assigned$summary$n_spots[assigned$summary$roi_id == "ROI_Stroma"], 1L)

  # MultiPolygon + XSS HTML-tag stripping
  mp_json <- paste0(
    '{"type":"FeatureCollection","features":[{"type":"Feature",',
    '"properties":{"name":"<script>ROI_Safe</script>"},',
    '"geometry":{"type":"MultiPolygon","coordinates":[',
    '[[[0,0],[4,0],[4,4],[0,4],[0,0]]],',
    '[[[10,10],[14,10],[14,14],[10,14],[10,10]]]',
    ']}}]}'
  )
  mp_df <- ts_spatial_geojson_to_roi(mp_json)
  expect_equal(length(unique(mp_df$roi_id)), 2L)
  expect_false(any(grepl("<|>", mp_df$roi_id)))

  # Security & validation guards (path traversal, prefix-collision escape, max_bytes, bad JSON)
  expect_error(ts_spatial_roi_to_geojson(polys, path = file.path(tmp_root, "..", "escape.geojson"),
                                         allowed_roots = tmp_root), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_geojson_to_roi(paste0(tmp_root, "_evil/a.geojson"),
                                         allowed_roots = tmp_root), class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_geojson_to_roi(gj_path, allowed_roots = tmp_root, max_bytes = 10L),
               class = "spatial_stier_wave1b_error")
  expect_error(ts_spatial_geojson_to_roi('{"type":"Point","coordinates":[0,0]}'),
               class = "spatial_stier_wave1b_error")
})
