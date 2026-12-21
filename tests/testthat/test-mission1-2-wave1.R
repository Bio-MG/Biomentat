# =============================================================================
# test-mission1-2-wave1.R — Verification for Mission 1 & Mission 2 Wave 1
# =============================================================================

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/bulk_network.R")
source_project_file("modules/bulk/mod_bulk_network_export.R")

test_that("write_bulk_network_graphml and write_bulk_network_sif handle connected and 0-edge fixtures", {
  skip_if_not_installed("igraph")

  # 1. Connected PCSF fixture
  net_conn <- list(
    edges = data.frame(from = c("A", "B"), to = c("B", "C"), stringsAsFactors = FALSE),
    nodes = c("A", "B", "C"), n_edges = 2L, n_nodes = 3L,
    mean_degree = 4 / 3, density = 2 / 3, n_pathways = 1L,
    n_raw_edges = 2L, n_dropped_non_protein = 0L,
    source_db = "reactome", source_version = "test",
    id_type = "UNIPROT", build_seconds = NA_real_, from_memo = TRUE
  )
  res_conn <- run_bulk_network_pcsf(c(A = 5, C = 5), network = net_conn, convert_ids = FALSE)

  f_gml <- tempfile(fileext = ".graphml")
  f_sif <- tempfile(fileext = ".sif")
  on.exit(unlink(c(f_gml, f_sif)), add = TRUE)

  expect_invisible(write_bulk_network_graphml(res_conn, f_gml))
  expect_true(file.exists(f_gml) && file.size(f_gml) > 0)
  g <- igraph::read_graph(f_gml, format = "graphml")
  expect_equal(igraph::vcount(g), nrow(res_conn$nodes))
  expect_equal(igraph::ecount(g), nrow(res_conn$edges))
  expect_true(all(c("name", "symbol", "role", "prize", "species", "source_db") %in% igraph::vertex_attr_names(g)))

  expect_invisible(write_bulk_network_sif(res_conn, f_sif))
  lines_conn <- readLines(f_sif, warn = FALSE)
  expect_equal(length(lines_conn), nrow(res_conn$edges))
  expect_true(all(grepl("\tco_pathway\t", lines_conn, fixed = TRUE)))

  # 2. Isolated 0-edge fixture
  net_iso <- list(
    edges = data.frame(from = c("X", "Y"), to = c("Y", "Z"), stringsAsFactors = FALSE),
    nodes = c("X", "Y", "Z"), n_edges = 2L, n_nodes = 3L,
    mean_degree = 4 / 3, density = 2 / 3, n_pathways = 1L,
    n_raw_edges = 2L, n_dropped_non_protein = 0L,
    source_db = "reactome", source_version = "test",
    id_type = "UNIPROT", build_seconds = NA_real_, from_memo = TRUE
  )
  res_iso <- run_bulk_network_pcsf(c(X = 5, Z = 5), network = net_iso,
                                   params = list(omega = 0.5, beta = 1, mu = 1),
                                   convert_ids = FALSE)
  expect_equal(nrow(res_iso$edges), 0L)
  expect_gte(nrow(res_iso$nodes), 1L)

  f_gml_iso <- tempfile(fileext = ".graphml")
  f_sif_iso <- tempfile(fileext = ".sif")
  on.exit(unlink(c(f_gml_iso, f_sif_iso)), add = TRUE)

  write_bulk_network_graphml(res_iso, f_gml_iso)
  g_iso <- igraph::read_graph(f_gml_iso, format = "graphml")
  expect_equal(igraph::vcount(g_iso), nrow(res_iso$nodes))
  expect_equal(igraph::ecount(g_iso), 0L)

  write_bulk_network_sif(res_iso, f_sif_iso)
  lines_iso <- readLines(f_sif_iso, warn = FALSE)
  expect_equal(length(lines_iso), nrow(res_iso$nodes))
  expect_false(any(grepl("\t", lines_iso, fixed = TRUE)))
})

test_that("OUTPUT_DIRECTORY.json has zero Missing (Blind Spot) rows for the 4 fixed Generic Omics IDs", {
  json_path <- file.path(ts_project_root(), "docs", "OUTPUT DIRECTORY", "OUTPUT_DIRECTORY.json")
  expect_true(file.exists(json_path))
  dat <- jsonlite::fromJSON(json_path, simplifyDataFrame = TRUE)
  # Locate the entries table regardless of top-level wrapper name
  tbl <- if (is.data.frame(dat)) dat else if (!is.null(dat$entries) && is.data.frame(dat$entries)) dat$entries else if (!is.null(dat$outputs) && is.data.frame(dat$outputs)) dat$outputs else NULL
  expect_true(!is.null(tbl))
  fixed_ids <- c("ptm_site_table_volcano", "lipid_class_bar_bubble", "lipid_pathway_reactome", "metab_kegg_msea")
  sub <- tbl[tbl$output_id %in% fixed_ids, , drop = FALSE]
  expect_equal(nrow(sub), 4L)
  expect_false(any(grepl("Missing \\(Blind Spot\\)", sub$report_status)))
})

test_that("mod_bulk_de_viz.R unifies plot_ma_ly and plot_volcano_ly without hardcoded color/label", {
  viz_txt <- paste(readLines(file.path(ts_project_root(), "modules/bulk_de/mod_bulk_de_viz.R"), warn = FALSE), collapse = "\n")
  expect_true(grepl("volcano_data <- reactive\\(", viz_txt))
  expect_true(grepl("ma_data <- reactive\\(", viz_txt))
  ma_block <- sub(".*output\\$plot_ma_ly <-", "", viz_txt)
  ma_block <- substr(ma_block, 1L, 1200L)
  expect_false(grepl("#E74C3C", ma_block, fixed = TRUE))
  expect_false(grepl("#BDC3C7", ma_block, fixed = TRUE))
  expect_true(grepl("volcano_role_colors\\(\\)", ma_block))
  expect_true(grepl('tr\\("Log10\\(Expression Moyenne \\+ 1\\)"\\)', ma_block))
})

test_that("Mission 1 JS assets contain required HUD, picking, isolation and shortcuts handlers", {
  gl_path <- file.path(ts_project_root(), "www", "js", "biomentat_webgl2_scatter.js")
  sc_path <- file.path(ts_project_root(), "www", "js", "biomentat_shortcuts.js")
  expect_true(file.exists(gl_path))
  expect_true(file.exists(sc_path))

  gl_txt <- paste(readLines(gl_path, warn = FALSE), collapse = "\n")
  for (tok in c("u_highlightCat", "buildSpatialGrid", "biomentat:reset-view", "biomentat:toggle-legend")) {
    expect_true(grepl(tok, gl_txt, fixed = TRUE), info = paste("missing in webgl2 js:", tok))
  }

  sc_txt <- paste(readLines(sc_path, warn = FALSE), collapse = "\n")
  for (tok in c("biomentat-shortcuts-modal", "biomentat:reset-view", "biomentat:toggle-legend")) {
    expect_true(grepl(tok, sc_txt, fixed = TRUE), info = paste("missing in shortcuts js:", tok))
  }
})
