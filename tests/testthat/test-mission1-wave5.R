# ==============================================================================
# tests/testthat/test-mission1-wave5.R
# Verification for Mission 1 Wave 5 (Cellucid Clean-Room 9/9):
#   - Candidate #6 (remaining half): WebGL2 Live Multiview (Keep View + Link)
#   - Candidate #8 (UI wiring): Bio-AI Data Guard, Selective Undo & Copy Methods
#   - Candidate #9: GPU PAGA & RNA velocity overlay (Sync with LOD + reduced-motion)
# ==============================================================================

source_project_file("tools/pkg_skeleton/R/sc_pipeline.R")
source_project_file("tools/pkg_skeleton/R/bio_ai_assistant.R")
source_project_file("modules/session/mod_bio_ai.R")

test_that("sc_webgl2_velocity_df maps canonical velocity vectors onto the active embedding", {
  cells <- c("c1", "c2", "c3")
  emb <- matrix(c(0, 1, 2, 0, 2, 1), nrow = 3L, dimnames = list(cells, c("umap_1", "umap_2")))
  obj <- list()
  attr(obj, "embeddings") <- emb
  # 2-column velocity matrix keyed by cell name (canonical velocity_result shape)
  uv <- matrix(c(0.1, 0.2, 0.3, -0.1, 0.4, -0.2), nrow = 3L, dimnames = list(cells, c("v_1", "v_2")))
  df <- sc_webgl2_velocity_df(uv, obj, "umap")
  expect_true(is.data.frame(df))
  expect_equal(names(df), c("x", "y", "vx", "vy"))
  expect_equal(df$x, c(0, 1, 2))
  expect_equal(df$y, c(0, 2, 1))
  expect_equal(df$vx, c(0.1, 0.2, 0.3))
  expect_equal(df$vy, c(-0.1, 0.4, -0.2))
  expect_null(sc_webgl2_velocity_df(NULL, obj, "umap"))
  expect_null(sc_webgl2_velocity_df(uv[c("c1", "c2"), ], obj, "umap"))
})

test_that("sc_build_webgl2_overlay_payload handles empty and invalid inputs gracefully", {
  empty_res <- sc_build_webgl2_overlay_payload(data.frame())
  expect_true(is.list(empty_res))
  expect_length(empty_res$paga_nodes, 0L)
  expect_length(empty_res$paga_edges, 0L)
  expect_null(empty_res$velocity_vectors)
  expect_true(isTRUE(empty_res$sync_with_lod))

  bad_res <- sc_build_webgl2_overlay_payload(list(a = 1))
  expect_length(bad_res$paga_nodes, 0L)
  expect_null(bad_res$velocity_vectors)
})

test_that("sc_build_webgl2_overlay_payload builds PAGA nodes and exploratory kNN edges", {
  df <- data.frame(
    x = c(0, 0.2, 5, 5.1, 10, 10.2),
    y = c(0, 0.1, 0, 0.2, 5, 5.1),
    cl = factor(c("A", "A", "B", "B", "C", "C"))
  )
  ov <- sc_build_webgl2_overlay_payload(df, group_col = "cl")
  expect_length(ov$paga_nodes, 3L)
  labels <- vapply(ov$paga_nodes, function(nd) nd$label, character(1))
  expect_equal(labels, c("A", "B", "C"))
  expect_true(length(ov$paga_edges) >= 2L)
  for (ed in ov$paga_edges) {
    expect_true(ed$weight >= 0.05 && ed$weight <= 1)
    expect_true(ed$source %in% 0:2 && ed$target %in% 0:2)
  }

  # Single cluster -> 1 node, 0 edges
  df1 <- df[df$cl == "A", , drop = FALSE]
  df1$cl <- droplevels(df1$cl)
  ov1 <- sc_build_webgl2_overlay_payload(df1, group_col = "cl")
  expect_length(ov1$paga_nodes, 1L)
  expect_length(ov1$paga_edges, 0L)
})

test_that("sc_build_webgl2_overlay_payload honors explicit paga_matrix", {
  df <- data.frame(
    x = c(0, 1, 2),
    y = c(0, 1, 0),
    cl = factor(c("C1", "C2", "C3"))
  )
  pm <- matrix(
    c(1.0, 0.8, 0.01,
      0.8, 1.0, 0.5,
      0.01, 0.5, 1.0),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("C1", "C2", "C3"), c("C1", "C2", "C3"))
  )
  ov <- sc_build_webgl2_overlay_payload(df, group_col = "cl", paga_matrix = pm, min_edge_weight = 0.05)
  expect_length(ov$paga_edges, 2L)
  weights <- sort(vapply(ov$paga_edges, function(e) e$weight, numeric(1)))
  expect_equal(weights, c(0.5, 0.8))
})

test_that("sc_build_webgl2_overlay_payload subsamples velocity vectors deterministically", {
  coords <- data.frame(x = 1:5, y = 1:5)
  vel_df <- data.frame(
    x = seq_len(200),
    y = seq_len(200) * 0.5,
    vx = rep(0.1, 200),
    vy = rep(-0.1, 200)
  )
  vel_df$vx[3L] <- NA_real_

  ov <- sc_build_webgl2_overlay_payload(coords, velocity_df = vel_df, max_vectors = 50L)
  expect_false(is.null(ov$velocity_vectors))
  expect_equal(ov$velocity_vectors$n_total, 199L)
  expect_length(ov$velocity_vectors$x, 50L)
  expect_true(all(is.finite(ov$velocity_vectors$vx)))

  # Alternate (umap_1, umap_2, v_1, v_2) column schema
  vel_alt <- data.frame(umap_1 = c(0, 1), umap_2 = c(0, 1), v_1 = c(0.2, 0.3), v_2 = c(-0.1, 0.4))
  ov_alt <- sc_build_webgl2_overlay_payload(coords, velocity_df = vel_alt, max_vectors = 10L)
  expect_equal(ov_alt$velocity_vectors$n_total, 2L)
  expect_length(ov_alt$velocity_vectors$vx, 2L)
})

test_that("WebGL2 JS and shortcuts JS expose Wave 5 Multiview, PAGA, and Flow hooks", {
  root <- ts_project_root()
  js_gl <- paste(readLines(file.path(root, "www/js/biomentat_webgl2_scatter.js"), warn = FALSE), collapse = "\n")
  js_sc <- paste(readLines(file.path(root, "www/js/biomentat_shortcuts.js"), warn = FALSE), collapse = "\n")

  expect_match(js_gl, "broadcastCamera")
  expect_match(js_gl, "keepCurrentView")
  expect_match(js_gl, "toggleLinkCameras")
  expect_match(js_gl, "data-bmnt-keep-view")
  expect_match(js_gl, "data-bmnt-link-cam")
  expect_match(js_gl, "data-bmnt-flow-overlay")
  expect_match(js_gl, "data-bmnt-paga")
  expect_match(js_gl, "data-bmnt-flow")
  expect_match(js_gl, "prefers-reduced-motion")
  expect_match(js_gl, "sync_with_lod")
  expect_match(js_gl, "biomentat:keep-view")
  expect_match(js_gl, "biomentat:toggle-link-cameras")

  expect_match(js_sc, "biomentat:keep-view")
  expect_match(js_sc, "biomentat:toggle-link-cameras")
})

test_that("mod_bio_ai_server wires taint check, multi-turn history, undo, methods export, and clear", {
  if (!exists(".tr", mode = "function")) {
    .tr <- function(x) x
  }
  gd <- list(lang = "en")
  fake_ask <- function(user_prompt, provider, model, api_key, context_summary, lang) {
    list(
      ok = TRUE,
      mode = "llm",
      provider = provider,
      model = model %||% "m",
      text = paste("Reply:", user_prompt),
      error = NULL
    )
  }

  shiny::testServer(
    mod_bio_ai_server,
    args = list(global_data = gd, ask_fn = fake_ask),
    {
      session$setInputs(enabled = TRUE, provider = "local_offline", model = "det", prompt = "First Q", ask = 1L)
      expect_equal(length(rv$history$turns), 1L)
      expect_match(rv$methods_md, "First Q")
      expect_match(rv$reply, "Reply: First Q")

      session$setInputs(prompt = "Second Q", ask = 2L)
      expect_equal(length(rv$history$turns), 2L)
      expect_match(rv$methods_md, "Second Q")
      expect_match(rv$reply, "Reply: Second Q")

      # Undo latest turn restores previous reply and removes turn 2 from methods log
      session$setInputs(undo_turn = 1L)
      expect_equal(length(rv$history$turns), 1L)
      expect_match(rv$reply, "Reply: First Q")
      expect_false(grepl("Second Q", rv$methods_md))

      # Clear resets history and methods log
      session$setInputs(clear = 1L)
      expect_equal(length(rv$history$turns), 0L)
      expect_equal(rv$methods_md, "")
      expect_equal(rv$reply, "")
    }
  )
})

test_that("Resolution ladder guard uses an exported Graphs accessor", {
  root <- ts_project_root()
  src <- paste(
    readLines(file.path(root, "modules/sc/mod_sc_pipeline.R"), encoding = "UTF-8", warn = FALSE),
    collapse = "\n"
  )
  expect_false(grepl("Seurat::Graphs\\(", src, fixed = FALSE))
  expect_true(grepl("SeuratObject::Graphs\\(", src, fixed = FALSE))
  expect_true("Graphs" %in% getNamespaceExports("SeuratObject"))
  expect_false("Graphs" %in% getNamespaceExports("Seurat"))
})
