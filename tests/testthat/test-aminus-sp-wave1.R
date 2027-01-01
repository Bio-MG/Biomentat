# =============================================================================
# tests/testthat/test-aminus-sp-wave1.R
# Surgical tests for AM-SP-07, AM-SP-11, AM-SP-17 (spatial_stier_ext.R)
# =============================================================================

local({
  candidates <- c(
    file.path("tools", "pkg_skeleton", "R", "spatial_stier_ext.R"),
    file.path("..", "..", "tools", "pkg_skeleton", "R", "spatial_stier_ext.R")
  )
  p <- candidates[file.exists(candidates)][1L]
  if (!is.na(p)) source(p, local = FALSE)
})

# =============================================================================
# AM-SP-07 — Giotto Suite Spatial Deconvolution Pie-Chart Map per Spot
# =============================================================================

test_that("AM-SP-07 ts_spatial_pie_polygons normalizes rows and builds valid wedges", {
  coords <- data.frame(
    x = c(0, 10, 20, 30),
    y = c(0, 0, 5, 5),
    row.names = c("S1", "S2", "S3", "S4")
  )
  # Unnormalized weights, includes a pure spot (S3) and a zero-weight cell type (S4)
  props <- matrix(
    c(2, 2, 0,   # S1: 0.5, 0.5, 0
      1, 2, 1,   # S2: 0.25, 0.5, 0.25
      0, 5, 0,   # S3: pure CT_B
      3, 0, 1),  # S4: 0.75, 0, 0.25
    nrow = 4L, byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3", "S4"), c("Tcell", "Tumor", "Macrophage"))
  )

  polys <- ts_spatial_pie_polygons(coords, props, n_arc = 16L)
  expect_s3_class(polys, "data.frame")
  expect_true(all(c("poly_id", "spot_id", "x", "y", "cell_type", "proportion", "radius") %in% names(polys)))
  expect_equal(attr(polys, "ts_n_spots"), 4L)
  expect_equal(attr(polys, "ts_n_cell_types"), 3L)
  expect_equal(attr(polys, "ts_n_dropped_spots"), 0L)
  expect_gt(attr(polys, "ts_pie_radius"), 0)
  expect_equal(levels(polys$cell_type), c("Tcell", "Tumor", "Macrophage"))

  # Per-spot proportions sum to 1 exactly
  wedge_tbl <- unique(polys[, c("poly_id", "spot_id", "cell_type", "proportion")])
  spot_sums <- tapply(wedge_tbl$proportion, wedge_tbl$spot_id, sum)
  expect_equal(as.numeric(spot_sums), rep(1, 4L), tolerance = 1e-12)

  # Exact non-zero wedge counts: S1=2, S2=3, S3=1 (full circle), S4=2
  wedge_counts <- table(wedge_tbl$spot_id)
  expect_equal(as.integer(wedge_counts["S1"]), 2L)
  expect_equal(as.integer(wedge_counts["S2"]), 3L)
  expect_equal(as.integer(wedge_counts["S3"]), 1L)
  expect_equal(as.integer(wedge_counts["S4"]), 2L)

  # Explicit radius & data.frame input & reordered rownames alignment
  props_df <- as.data.frame(props[c("S4", "S2", "S1", "S3"), , drop = FALSE])
  polys_r <- ts_spatial_pie_polygons(coords, props_df, radius = 2.5, n_arc = 12L)
  expect_equal(attr(polys_r, "ts_pie_radius"), 2.5)
  s2_w <- unique(polys_r[polys_r$spot_id == "S2", c("cell_type", "proportion")])
  expect_equal(s2_w$proportion[s2_w$cell_type == "Tumor"], 0.5, tolerance = 1e-12)

  # Unnamed columns get CT_1, CT_2, ...
  props_noname <- unname(props)
  polys_nn <- ts_spatial_pie_polygons(coords, props_noname, radius = 1.0)
  expect_equal(levels(polys_nn$cell_type), c("CT_1", "CT_2", "CT_3"))
})

test_that("AM-SP-07 handles NA/zero/non-finite rows, subsampling, and invalid inputs", {
  coords <- data.frame(
    x = c(0, 5, 10, 15, 20),
    y = c(0, 0, 0, 0, 0)
  )
  props <- matrix(
    c(1, 1,       # ok
      NA, 2,      # partial NA -> replaced with 0
      NA, NA,     # all-NA -> dropped
      0, 0,       # zero-sum -> dropped
      1, 3),      # ok (but let's set coord NA)
    nrow = 5L, byrow = TRUE,
    dimnames = list(NULL, c("A", "B"))
  )
  coords$x[5L] <- NA_real_

  warns <- testthat::capture_warnings({
    polys <- ts_spatial_pie_polygons(coords, props, radius = 1.0)
  })
  expect_true(any(grepl("non-finite coordinates", warns)))
  expect_true(any(grepl("all-NA", warns)))
  expect_true(any(grepl("partial NA", warns)))
  expect_true(any(grepl("zero total proportion", warns)))
  expect_equal(attr(polys, "ts_n_spots"), 2L)
  expect_equal(attr(polys, "ts_n_dropped_spots"), 3L)

  # Subsampling when exceeding max_spots
  coords_big <- data.frame(x = seq_len(20), y = seq_len(20))
  props_big <- matrix(rep(c(0.6, 0.4), each = 20), nrow = 20L, dimnames = list(NULL, c("A", "B")))
  expect_warning(
    polys_sub <- ts_spatial_pie_polygons(coords_big, props_big, max_spots = 5L),
    "Subsampling"
  )
  expect_equal(attr(polys_sub, "ts_n_spots"), 5L)

  # Invalid inputs raise spatial_stier_ext_error
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], matrix(c(-0.1, 1.1, 0.5, 0.5), nrow = 2L, byrow = TRUE)),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], matrix(c(Inf, 1, 0.5, 0.5), nrow = 2L, byrow = TRUE)),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    suppressWarnings(
      ts_spatial_pie_polygons(coords_big[1:2, ], matrix(NA_real_, nrow = 2L, ncol = 2L))
    ),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], matrix(1, nrow = 3L, ncol = 2L)),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], matrix(1, nrow = 2L, ncol = 2L), radius = -1),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], matrix(1, nrow = 2L, ncol = 2L), n_arc = 1L),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], matrix(1, nrow = 2L, ncol = 2L), max_spots = 0L),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_pie_polygons(coords_big[1:2, ], data.frame(a = c("x", "y"), b = c(1, 2))),
    class = "spatial_stier_ext_error"
  )
})

test_that("AM-SP-07 ts_plot_spatial_deconv_pies renders ggplot with fixed aspect and legend", {
  coords <- data.frame(x = c(0, 4, 8), y = c(0, 2, 0))
  props <- matrix(
    c(0.7, 0.2, 0.1,
      0.1, 0.8, 0.1,
      0.0, 0.5, 0.5),
    nrow = 3L, byrow = TRUE,
    dimnames = list(NULL, c("Epi", "Immune", "Stroma"))
  )

  p <- ts_plot_spatial_deconv_pies(coords, props, title = "Custom Pie Title")
  expect_s3_class(p, "ggplot")
  expect_equal(p$coordinates$ratio, 1)
  expect_equal(p$labels$title, "Custom Pie Title")
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon"), logical(1))))

  # Named and unnamed custom palettes
  p_named <- ts_plot_spatial_deconv_pies(
    coords, props,
    palette = c(Immune = "#22C55E", Epi = "#3B82F6", Stroma = "#F97316")
  )
  expect_s3_class(p_named, "ggplot")

  p_unnamed <- ts_plot_spatial_deconv_pies(coords, props, palette = c("#111111", "#555555", "#999999"))
  expect_s3_class(p_unnamed, "ggplot")

  # Large number of cell types triggers HCL fallback cleanly
  props_22 <- matrix(runif(66), nrow = 3L, ncol = 22L)
  colnames(props_22) <- paste0("CT", seq_len(22))
  p_22 <- ts_plot_spatial_deconv_pies(coords, props_22)
  expect_s3_class(p_22, "ggplot")

  # Invalid palettes rejected
  expect_error(
    ts_plot_spatial_deconv_pies(coords, props, palette = c("#111111")),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_plot_spatial_deconv_pies(coords, props, palette = c(Epi = "#111111", Immune = "#222222")),
    class = "spatial_stier_ext_error"
  )
})

# =============================================================================
# AM-SP-11 — Sopa Transcript QV & Blank/Negative-Control Probe QC
# =============================================================================

test_that("AM-SP-11 ts_spatial_transcript_qv_qc computes exact metrics and blank summary", {
  tx <- data.frame(
    feature_name = c(
      "EPCAM", "EPCAM", "CD3D", "CD3D",
      "NegControlProbe_1", "NegControlProbe_1",
      "Blank_01", "BLANK_02", "UnassignedCodeword_1", "deprecated_gene",
      "MS4A1"
    ),
    qv = c(30, 15, 25, 20, 10, 22, 5, 18, 28, 12, NA_real_),
    x = seq_len(11),
    y = seq_len(11),
    stringsAsFactors = FALSE
  )

  res <- ts_spatial_transcript_qv_qc(tx, qv_thresh = 20)
  expect_s3_class(res, "ts_spatial_qv_qc")
  expect_true(all(c("summary", "blank_summary", "filtered_df", "qv_hist", "flags") %in% names(res)))

  s <- res$summary
  expect_equal(s$n_total, 11L)
  expect_equal(s$n_blank, 6L)          # NegControl x2, Blank, BLANK_, Unassigned, deprecated
  expect_equal(s$n_blank_pass_qv, 2L)  # NegControlProbe_1 (22), UnassignedCodeword_1 (28)
  expect_equal(s$n_na_qv, 1L)          # MS4A1 (NA)
  expect_equal(s$n_low_qv, 5L)         # 15, 10, 5, 18, 12
  expect_equal(s$n_retained, 3L)       # EPCAM(30), CD3D(25), CD3D(20)
  expect_equal(s$blank_false_pos_rate, 2 / 6, tolerance = 1e-5)
  expect_equal(s$pct_retained, round(100 * 3 / 11, 4))
  expect_equal(s$pct_blank, round(100 * 6 / 11, 4))
  expect_equal(s$pct_low_qv, round(100 * 5 / 11, 4))

  # filtered_df keeps strictly passing target transcripts
  expect_equal(nrow(res$filtered_df), 3L)
  expect_equal(res$filtered_df$feature_name, c("EPCAM", "CD3D", "CD3D"))

  # blank_summary sorted descending by n_total
  bs <- res$blank_summary
  expect_equal(nrow(bs), 5L)
  expect_equal(bs$gene[1L], "NegControlProbe_1")
  expect_equal(bs$n_total[1L], 2L)
  expect_equal(bs$n_pass_qv[1L], 1L)
  expect_equal(bs$n_low_qv[1L], 1L)
  expect_equal(bs$pct_pass_qv[1L], 50)

  # Histogram counts sum to number of finite QV values
  expect_equal(sum(res$qv_hist$count), 10L)
  expect_equal(sum(res$qv_hist$count[res$qv_hist$probe_type == "blank"]), 6L)
  expect_equal(sum(res$qv_hist$count[res$qv_hist$probe_type == "target"]), 4L)

  # Flags align row-for-row
  expect_equal(nrow(res$flags), nrow(tx))
  expect_equal(sum(res$flags$pass_qc), 3L)

  # Plot renders cleanly
  p <- ts_plot_spatial_qv_qc(res)
  expect_s3_class(p, "ggplot")
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomCol"), logical(1))))
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomVline"), logical(1))))
})

test_that("AM-SP-11 handles empty/no-blank/constant-QV edge cases and invalid inputs", {
  # 0-row data.frame
  empty_tx <- data.frame(feature_name = character(0), qv = numeric(0), stringsAsFactors = FALSE)
  res_e <- ts_spatial_transcript_qv_qc(empty_tx)
  expect_equal(res_e$summary$n_total, 0L)
  expect_true(is.na(res_e$summary$pct_retained))
  expect_true(is.na(res_e$summary$blank_false_pos_rate))
  expect_equal(nrow(res_e$blank_summary), 0L)
  expect_equal(nrow(res_e$qv_hist), 0L)
  expect_s3_class(ts_plot_spatial_qv_qc(res_e), "ggplot")

  # No blank probes + constant QV + custom column names
  tx_custom <- data.frame(gene = c("G1", "G2", "G3"), qual = c(25, 25, 25), stringsAsFactors = FALSE)
  res_c <- ts_spatial_transcript_qv_qc(tx_custom, qv_col = "qual", gene_col = "gene", qv_thresh = 20)
  expect_equal(res_c$summary$n_blank, 0L)
  expect_true(is.na(res_c$summary$blank_false_pos_rate))
  expect_equal(res_c$summary$n_retained, 3L)
  expect_equal(nrow(res_c$blank_summary), 0L)
  expect_equal(nrow(res_c$qv_hist), 2L) # 1 bin x 2 probe types
  expect_s3_class(ts_plot_spatial_qv_qc(res_c), "ggplot")

  # Invalid inputs
  expect_error(ts_spatial_transcript_qv_qc("not_a_df"), class = "spatial_stier_ext_error")
  expect_error(ts_spatial_transcript_qv_qc(tx_custom, qv_col = "missing"), class = "spatial_stier_ext_error")
  expect_error(ts_spatial_transcript_qv_qc(tx_custom, gene_col = "missing"), class = "spatial_stier_ext_error")
  expect_error(
    ts_spatial_transcript_qv_qc(data.frame(feature_name = "A", qv = "high")),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_transcript_qv_qc(tx_custom, qv_col = "qual", gene_col = "gene", qv_thresh = Inf),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_transcript_qv_qc(tx_custom, qv_col = "qual", gene_col = "gene", blank_pattern = "[unclosed"),
    class = "spatial_stier_ext_error"
  )
  expect_error(ts_plot_spatial_qv_qc(list(foo = 1)), class = "spatial_stier_ext_error")
})

# =============================================================================
# AM-SP-17 — spatialLIBD Lightweight Cluster-Only Import / Export
# =============================================================================

test_that("AM-SP-17 round-trips CSV, TSV, and JSON including alignment and metadata", {
  tmp_dir <- tempfile("sp_clusters_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  labels <- c(
    "BC_01" = "Layer 1",
    "BC_02" = "Layer 2, \"outer\"",
    "BC_03" = "Layer\t3",
    "BC_04" = NA_character_,
    "BC_05" = "White Matter"
  )
  meta <- list(sample = "DLPFC_151673", method = "BayesSpace", k = 5L)

  for (fmt in c("csv", "tsv", "json")) {
    out_path <- file.path(tmp_dir, "nested", fmt, paste0("clusters.", fmt))
    ret <- ts_spatial_export_clusters(labels, path = out_path, format = fmt, metadata = meta)
    expect_true(is.character(ret) && file.exists(ret))
    st <- attr(ret, "summary")
    expect_equal(st$n_exported, 5L)
    expect_equal(st$n_clusters, 4L)
    expect_equal(st$n_na_labels, 1L)
    expect_equal(st$format, fmt)

    imp <- ts_spatial_import_clusters(out_path)
    expect_equal(imp$n_imported, 5L)
    expect_equal(imp$n_matched, 5L)
    expect_equal(imp$n_missing, 0L)
    expect_equal(imp$n_extra, 0L)
    expect_equal(imp$match_rate, 1.0)
    expect_equal(imp$format, fmt)
    expect_equal(imp$labels, labels)
    if (identical(fmt, "json")) {
      expect_equal(imp$metadata$sample, "DLPFC_151673")
      expect_equal(imp$metadata$method, "BayesSpace")
    }
  }

  # Alignment against target_barcodes (subset + missing + reordered)
  csv_path <- file.path(tmp_dir, "nested", "csv", "clusters.csv")
  targets <- c("BC_05", "BC_01", "BC_MISSING", "BC_02")
  aligned <- ts_spatial_import_clusters(csv_path, target_barcodes = targets)
  expect_equal(names(aligned$labels), targets)
  expect_equal(aligned$n_imported, 5L)
  expect_equal(aligned$n_matched, 3L)
  expect_equal(aligned$n_missing, 1L)
  expect_equal(aligned$n_extra, 2L)
  expect_equal(aligned$match_rate, 0.75)
  expect_equal(unname(aligned$labels["BC_05"]), "White Matter")
  expect_true(is.na(aligned$labels["BC_MISSING"]))

  # Pure-R JSON fallback helpers round-trip cleanly (including NA, quotes, backslash+n)
  df_fb <- data.frame(
    barcode = c("A1", "B2", "C3", "D4"),
    cluster = c("L1", "L\"2", "path\\nval", NA_character_),
    stringsAsFactors = FALSE
  )
  jtxt <- .sp_ext_clusters_to_json(df_fb, metadata = list(note = "fallback"))
  parsed_fb <- .sp_ext_clusters_from_json_fallback(jtxt)
  expect_equal(parsed_fb$clusters$barcode, df_fb$barcode)
  expect_equal(parsed_fb$clusters$cluster, df_fb$cluster)
})

test_that("AM-SP-17 rejects duplicates, invalid paths, missing columns, and bad targets", {
  tmp_dir <- tempfile("sp_clusters_err_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  good_path <- file.path(tmp_dir, "good.csv")
  # Duplicate barcodes on export
  expect_error(
    ts_spatial_export_clusters(c("A", "B"), barcodes = c("BC1", "BC1"), path = good_path),
    class = "spatial_stier_ext_error"
  )
  # Missing barcodes
  expect_error(
    ts_spatial_export_clusters(c("A", "B"), path = good_path),
    class = "spatial_stier_ext_error"
  )
  # Path traversal
  expect_error(
    ts_spatial_export_clusters(c(BC1 = "A"), path = "../escape.csv"),
    class = "spatial_stier_ext_error"
  )
  expect_error(
    ts_spatial_import_clusters("../escape.csv"),
    class = "spatial_stier_ext_error"
  )
  # Unnamed metadata
  expect_error(
    ts_spatial_export_clusters(c(BC1 = "A"), path = good_path, metadata = list("x")),
    class = "spatial_stier_ext_error"
  )
  # Missing file & unrecognized extension
  expect_error(
    ts_spatial_import_clusters(file.path(tmp_dir, "does_not_exist.csv")),
    class = "spatial_stier_ext_error"
  )
  weird_path <- file.path(tmp_dir, "data.xyz")
  writeLines("barcode,cluster\nBC1,C1", weird_path)
  expect_error(ts_spatial_import_clusters(weird_path), class = "spatial_stier_ext_error")
  # Explicit format override works for .xyz
  imp_xyz <- ts_spatial_import_clusters(weird_path, format = "csv")
  expect_equal(imp_xyz$labels, c(BC1 = "C1"))

  # Missing required columns
  bad_cols <- file.path(tmp_dir, "bad_cols.csv")
  writeLines("cell_id,group\nBC1,C1", bad_cols)
  expect_error(ts_spatial_import_clusters(bad_cols), class = "spatial_stier_ext_error")

  # Duplicate barcodes on import
  dup_path <- file.path(tmp_dir, "dup.csv")
  writeLines("barcode,cluster\nBC1,C1\nBC1,C2", dup_path)
  expect_error(ts_spatial_import_clusters(dup_path), class = "spatial_stier_ext_error")

  # Duplicate target_barcodes
  writeLines("barcode,cluster\nBC1,C1\nBC2,C2", good_path)
  expect_error(
    ts_spatial_import_clusters(good_path, target_barcodes = c("BC1", "BC1")),
    class = "spatial_stier_ext_error"
  )
})
