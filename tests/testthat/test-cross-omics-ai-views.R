# =============================================================================
# tests/testthat/test-cross-omics-ai-views.R
# Surgical tests for AM-AI-08, AM-AI-09, AM-AI-13 (cross_omics_ai_views.R)
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "cross_omics_ai_views.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "cross_omics_ai_views.R")
  )
  p <- candidates[file.exists(candidates)][1L]
  if (!is.na(p)) source(p, local = FALSE)
})

test_that("AM-AI-09 quantile color bounds clip extreme outliers cleanly", {
  x <- c(-100, -1, -0.5, 0, 0.2, 0.5, 0.8, 1.0, 1.2, 50)
  qb <- ts_quantile_color_bounds(x, probs = c(0.10, 0.90), symmetric = TRUE, center = 0)
  expect_true(is.list(qb))
  expect_equal(length(qb$limits), 2L)
  expect_equal(qb$limits[1L], -qb$limits[2L], tolerance = 1e-8)
  expect_true(qb$n_low_clipped >= 1L)
  expect_true(qb$n_high_clipped >= 1L)
  expect_true(all(qb$clipped >= qb$limits[1L] & qb$clipped <= qb$limits[2L]))

  expect_error(ts_quantile_color_bounds(c(NA_real_, Inf)), class = "cross_omics_ai_views_error")
  expect_error(ts_quantile_color_bounds(1:5, probs = c(0.9, 0.1)), class = "cross_omics_ai_views_error")
})

test_that("AM-AI-08 pathway node grid heatmap renders with and without clipping", {
  mat <- matrix(
    c(-15, -1.2, 0.3, 1.4,
       0.2,  0.8, 1.1, 12.0,
      -0.9, -0.2, 0.5, 0.9),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("TP53", "STAT3", "IFNG"), c("Bulk_A", "Bulk_B", "SC_A", "Spatial_A"))
  )
  p_clip <- ts_plot_pathway_node_grid(
    mat,
    omics_layer = c("Bulk", "Bulk", "SC", "Spatial"),
    use_quantile_bounds = TRUE
  )
  expect_s3_class(p_clip, "ggplot")
  lims_clip <- attr(p_clip, "ts_color_limits")
  expect_true(lims_clip[2L] < 15)

  p_raw <- ts_plot_pathway_node_grid(mat, use_quantile_bounds = FALSE)
  expect_s3_class(p_raw, "ggplot")
  expect_equal(attr(p_raw, "ts_color_limits")[2L], 15, tolerance = 1e-6)
})

test_that("AM-AI-13 workflow plan diff classifies added, removed, changed, unchanged", {
  plan_a <- list(norm = "log1p", hvg = 2000, pca_dims = 30, old_step = TRUE)
  plan_b <- list(norm = "log1p", hvg = 3000, pca_dims = 30, new_step = "harmony")

  res <- ts_workflow_plan_diff(plan_a, plan_b)
  expect_equal(res$n_added, 1L)
  expect_equal(res$n_removed, 1L)
  expect_equal(res$n_changed, 1L)
  expect_equal(res$n_unchanged, 2L)

  txt <- ts_format_workflow_plan_diff(res)
  expect_match(txt, "\\+ new_step: harmony")
  expect_match(txt, "- old_step: TRUE")
  expect_match(txt, "~ hvg: 2000 -> 3000")
  expect_match(txt, "= norm: log1p")
})

test_that("A-SC-09 snapshot gallery supports CRUD, A-vs-B comparison, XSS URI filtering, thumbnails, and confined JSON I/O", {
  gal <- ts_snapshot_gallery_new()
  expect_equal(nrow(ts_snapshot_gallery_summary(gal)), 0L)

  # Render real compact base64 PNG thumbnail
  p_thumb <- ggplot2::ggplot(data.frame(x = 1:3, y = c(2, 4, 3)), ggplot2::aes(x, y)) +
    ggplot2::geom_col()
  uri <- ts_snapshot_render_thumb_b64(p_thumb, width_px = 200L, height_px = 120L)
  if (requireNamespace("base64enc", quietly = TRUE)) {
    expect_match(uri, "^data:image/png;base64,")
  }

  # Add two snapshots (second attempts unsafe javascript: URI -> must be stripped!)
  gal <- ts_snapshot_gallery_add(
    gal,
    label = "Baseline <QC>",
    domain = "Single-Cell",
    metrics = list(sc_cells = 5000, sc_clusters = 8, bulk_de_sig = 120),
    params = list(norm = "LogNormalize", res = 0.5, palette = "default"),
    notes = "Initial run",
    thumb_b64 = uri
  )
  gal <- ts_snapshot_gallery_add(
    gal,
    label = "Post-Harmony",
    domain = "Single-Cell",
    metrics = list(sc_cells = 4500, sc_clusters = 10, bulk_de_sig = 120),
    params = list(norm = "SCT", res = 0.5, batch = "harmony"),
    notes = "Filtered doublets",
    thumb_b64 = "javascript:alert(1)"
  )

  sm <- ts_snapshot_gallery_summary(gal)
  expect_equal(nrow(sm), 2L)
  expect_identical(sm$snapshot_id, c("snap_001", "snap_002"))
  expect_false(sm$has_thumb[2L])  # unsafe URI stripped

  # Compare A vs B
  cmp <- ts_snapshot_gallery_compare(gal, "snap_001", "snap_002")
  md <- cmp$metrics_diff
  expect_equal(md$delta[md$metric == "sc_cells"], -500)
  expect_equal(md$pct_change[md$metric == "sc_cells"], -10)
  expect_identical(md$status[md$metric == "sc_cells"], "decreased")
  expect_identical(md$status[md$metric == "sc_clusters"], "increased")
  expect_identical(md$status[md$metric == "bulk_de_sig"], "unchanged")
  expect_equal(cmp$params_diff$n_added, 1L)
  expect_equal(cmp$params_diff$n_removed, 1L)
  expect_equal(cmp$params_diff$n_changed, 1L)
  expect_match(cmp$summary_text, "snap_001")
  expect_match(cmp$summary_text, "snap_002")

  # Session state capture helper
  cap <- ts_snapshot_capture_session_state(
    state_list = list(
      bulk_obj = list(counts = matrix(1, nrow = 10, ncol = 4)),
      gene_scratchpad = list(genes = c("TP53", "MYC", "TP53")),
      language = "fr",
      global_palette = "okabe_ito"
    ),
    label = "Auto Capture",
    bulk_de = data.frame(gene = c("TP53", "MYC"), padj = c(0.001, 0.5))
  )
  expect_identical(cap$domain, "Bulk")
  expect_equal(cap$metrics$bulk_genes, 10L)
  expect_equal(cap$metrics$bulk_samples, 4L)
  expect_equal(cap$metrics$bulk_de_sig, 1L)
  expect_equal(cap$metrics$cart_genes, 2L)

  # Confined JSON save & reload round-trip + traversal/prefix refusal
  root_dir <- tempfile("snap_gal_root_")
  dir.create(root_dir, recursive = TRUE)
  on.exit(unlink(root_dir, recursive = TRUE, force = TRUE), add = TRUE)
  j_path <- file.path(root_dir, "gallery.json")
  sv <- ts_snapshot_gallery_save_json(gal, j_path, allowed_roots = root_dir)
  expect_true(file.exists(sv$path))
  expect_equal(sv$n_items, 2L)

  gal_back <- ts_snapshot_gallery_load_json(j_path, allowed_roots = root_dir)
  expect_equal(nrow(ts_snapshot_gallery_summary(gal_back)), 2L)

  # Remove entry
  gal_rm <- ts_snapshot_gallery_remove(gal_back, "snap_001")
  expect_identical(ts_snapshot_gallery_summary(gal_rm)$snapshot_id, "snap_002")

  # Confinement & validation errors
  expect_error(
    ts_snapshot_gallery_save_json(gal, file.path(root_dir, "..", "escape.json"), allowed_roots = root_dir),
    class = "cross_omics_ai_views_error"
  )
  expect_error(
    ts_snapshot_gallery_save_json(gal, paste0(root_dir, "_evil/g.json"), allowed_roots = root_dir),
    class = "cross_omics_ai_views_error"
  )
  expect_error(
    ts_snapshot_gallery_compare(gal, "snap_001", "does_not_exist"),
    class = "cross_omics_ai_views_error"
  )
})
