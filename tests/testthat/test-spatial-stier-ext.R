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
