# =============================================================================
# test-spatial-spatialdata-zarr-h22.R — H-22 SpatialData OME-NGFF Zarr + DuckDB
# =============================================================================

local({
  root <- ts_project_root()
  if (!exists("ts_export_spatialdata_zarr", mode = "function")) {
    source(file.path(root, "tools", "pkg_skeleton", "R", "spatial_export.R"), local = FALSE)
  }
  if (!exists("mod_spatial_export_controls_ui", mode = "function")) {
    source(file.path(root, "modules", "spatial", "mod_spatial_export.R"), local = FALSE)
  }
})

.make_h22_fixture <- function() {
  set.seed(20261219L)
  n_genes <- 30L
  n_cells <- 40L
  gene_names <- paste0("G", seq_len(n_genes))
  cell_names <- paste0("C", seq_len(n_cells))

  raw_counts <- Matrix::Matrix(
    stats::rpois(n_genes * n_cells, lambda = 3),
    nrow = n_genes, ncol = n_cells, sparse = TRUE,
    dimnames = list(gene_names, cell_names)
  )
  seu <- SeuratObject::CreateSeuratObject(counts = raw_counts, project = "h22_test")
  norm_mat <- log1p(raw_counts)
  seu <- SeuratObject::SetAssayData(seu, layer = "data", new.data = norm_mat)
  seu$sample_grp <- rep(c("A", "B"), each = n_cells / 2L)

  coords <- data.frame(
    id = cell_names,
    x = seq(0, 390, by = 10) + stats::runif(n_cells, -2, 2),
    y = rep(seq(0, 190, by = 10), times = 2L) + stats::runif(n_cells, -2, 2),
    stringsAsFactors = FALSE
  )
  rownames(coords) <- cell_names

  img_rgba <- array(stats::runif(32L * 32L * 3L), dim = c(32L, 32L, 3L))

  spatial_obj <- list(
    project = "h22_visium",
    technology = "Visium",
    coords = coords,
    sketch = seu,
    histology = list(rgba = img_rgba),
    n_total = n_cells
  )

  results <- list(
    cluster_labels = stats::setNames(rep(c("cl_1", "cl_2", "cl_3", "cl_4"), each = 10L), cell_names),
    niche_labels = stats::setNames(rep(c("niche_A", "niche_B"), each = 20L), cell_names),
    qc_metrics = data.frame(
      id = cell_names,
      nCount = as.numeric(Matrix::colSums(raw_counts)),
      nFeature = as.numeric(Matrix::colSums(raw_counts > 0)),
      pct_mt = stats::runif(n_cells, 0, 5),
      stringsAsFactors = FALSE
    )
  )

  list(spatial_obj = spatial_obj, results = results)
}

test_that("H-22 exports valid SpatialData OME-NGFF v0.4 Zarr v2 layout", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("Rarr")
  skip_if_not_installed("anndataR")
  skip_if_not_installed("SeuratObject")

  fx <- .make_h22_fixture()
  out_dir <- tempfile("h22_export_", fileext = ".zarr")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  res <- ts_export_spatialdata_zarr(fx$spatial_obj, out_dir = out_dir, results = fx$results)
  expect_true(isTRUE(res$ok))
  expect_equal(res$n_obs, 40L)
  expect_equal(res$n_vars, 30L)
  expect_true(res$has_anndata)
  expect_true(res$has_image_pyramid)
  expect_equal(res$image_levels, c(0L, 1L))
  expect_setequal(res$elements, c("tables/table", "points/cells", "shapes/cells", "images/histology"))

  # Root & element .zgroup / .zattrs
  expect_true(file.exists(file.path(out_dir, ".zgroup")))
  expect_true(file.exists(file.path(out_dir, ".zattrs")))
  expect_true(file.exists(file.path(out_dir, "spatialdata_manifest.json")))
  expect_true(file.exists(file.path(out_dir, "tables", "table", "obs.parquet")))
  expect_true(
    file.exists(file.path(out_dir, "tables", "table", ".zattrs")) ||
      file.exists(file.path(out_dir, "tables", "table", "zarr.json"))
  )
  expect_true(file.exists(file.path(out_dir, "points", "cells", "points.parquet")))
  expect_true(file.exists(file.path(out_dir, "points", "cells", ".zattrs")))
  expect_true(file.exists(file.path(out_dir, "shapes", "cells", "shapes.parquet")))
  expect_true(file.exists(file.path(out_dir, "shapes", "cells", ".zattrs")))

  t_attrs <- Rarr::read_zarr_attributes(file.path(out_dir, "tables", "table"))
  expect_equal(t_attrs[["spatialdata-encoding-type"]], "ngff:table")
  expect_equal(t_attrs[["region"]], "cells")
  expect_equal(t_attrs[["region_key"]], "region")
  expect_equal(t_attrs[["instance_key"]], "instance_id")

  # OME-NGFF v0.4 multiscales validation
  img_attrs <- jsonlite::read_json(file.path(out_dir, "images", "histology", ".zattrs"), simplifyVector = FALSE)
  ms <- img_attrs$multiscales[[1L]]
  expect_equal(ms$version, "0.4")
  axes_names <- vapply(ms$axes, function(a) a$name, character(1L))
  expect_equal(axes_names, c("c", "y", "x"))
  expect_length(ms$datasets, 2L)

  arr0 <- Rarr::read_zarr_array(file.path(out_dir, "images", "histology", "0"))
  arr1 <- Rarr::read_zarr_array(file.path(out_dir, "images", "histology", "1"))
  expect_equal(dim(arr0), c(3L, 32L, 32L))
  expect_equal(dim(arr1), c(3L, 16L, 16L))
})

test_that("H-22 inspects metadata and queries Parquet via DuckDB without loading X", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  skip_if_not_installed("SeuratObject")

  fx <- .make_h22_fixture()
  out_dir <- tempfile("h22_duck_", fileext = ".zarr")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  ts_export_spatialdata_zarr(fx$spatial_obj, out_dir = out_dir, results = fx$results)
  ins <- ts_inspect_spatialdata_zarr(out_dir)
  expect_true(isTRUE(ins$ok))
  expect_equal(ins$n_obs, 40L)
  expect_equal(ins$n_vars, 30L)
  expect_equal(ins$backend, "duckdb")
  expect_true(all(c("instance_id", "x", "y", "cluster", "niche") %in% ins$obs_columns))
  expect_true(ins$has_image_pyramid)

  # Column pruning
  q_cols <- ts_duckdb_query_spatialdata(out_dir, element = "obs", columns = c("instance_id", "cluster"), limit = 5L)
  expect_equal(ncol(q_cols), 2L)
  expect_equal(nrow(q_cols), 5L)

  # Spatial bbox pushdown matches exact R filter
  bbox <- c(50, 250, 20, 140)
  q_bbox <- ts_duckdb_query_spatialdata(out_dir, element = "points", bbox = bbox)
  co <- fx$spatial_obj$coords
  exp_n <- sum(co$x >= bbox[1L] & co$x <= bbox[2L] & co$y >= bbox[3L] & co$y <= bbox[4L])
  expect_equal(nrow(q_bbox), exp_n)
  expect_true(all(q_bbox$x >= bbox[1L] & q_bbox$x <= bbox[2L]))
  expect_true(all(q_bbox$y >= bbox[3L] & q_bbox$y <= bbox[4L]))

  # WHERE + GROUP BY
  q_where <- ts_duckdb_query_spatialdata(out_dir, element = "obs", where_col = "cluster", where_values = c("cl_1", "cl_3"))
  expect_equal(nrow(q_where), 20L)
  q_grp <- ts_duckdb_query_spatialdata(out_dir, element = "obs", group_by = "niche")
  expect_equal(nrow(q_grp), 2L)
  expect_true(all(q_grp$n_cells == 20))

  # Shapes element
  q_shp <- ts_duckdb_query_spatialdata(out_dir, element = "shapes", limit = 3L)
  expect_true("geometry_wkt" %in% colnames(q_shp))
  expect_equal(nrow(q_shp), 3L)

  # Typed errors
  expect_error(
    ts_duckdb_query_spatialdata(out_dir, element = "obs", columns = c("does_not_exist")),
    class = "biomentat_spatialdata_error"
  )
  expect_error(
    ts_duckdb_query_spatialdata(out_dir, element = "points", bbox = c(100, 10, 0, 50)),
    class = "biomentat_spatialdata_error"
  )
})

test_that("H-22 completes lossless roundtrip check for coords, expression, image, and DuckDB bbox", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("duckdb")
  skip_if_not_installed("DBI")
  skip_if_not_installed("Rarr")
  skip_if_not_installed("anndataR")
  skip_if_not_installed("SeuratObject")

  fx <- .make_h22_fixture()
  out_dir <- tempfile("h22_rt_", fileext = ".zarr")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  rt <- ts_spatialdata_roundtrip_check(fx$spatial_obj, results = fx$results, out_dir = out_dir)
  expect_true(isTRUE(rt$ok))
  expect_true(isTRUE(rt$n_obs_match))
  expect_true(isTRUE(rt$n_vars_match))
  expect_true(isTRUE(rt$image_match))
  expect_true(isTRUE(rt$duckdb_bbox_match))
  expect_lt(rt$coord_max_err, 1e-9)
  expect_lt(rt$expr_max_err, 1e-6)
})

test_that("H-22 export UI exposes dl_spatialdata_zarr button", {
  skip_if_not_installed("shiny")
  if (!exists("i18n", envir = globalenv()) || !exists(".tr_plain", mode = "function")) {
    skip("i18n runtime not loaded in standalone test context")
  }
  ui_html <- as.character(mod_spatial_export_controls_ui("test_sp_exp"))
  expect_true(grepl("test_sp_exp-dl_spatialdata_zarr", ui_html, fixed = TRUE))
})
