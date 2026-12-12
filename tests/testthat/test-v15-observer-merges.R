# =============================================================================
# test-v15-observer-merges.R — Retroactive D2 regression tests for commit 5bd71ee
# Verifies the 5 merged observeEvent pairs and 2 PiP palette-source switches.
# =============================================================================

.repo_file <- function(...) {
  file.path("..", "..", ...)
}

.count_observe_trigger <- function(path, trigger_rx) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  sum(grepl(trigger_rx, lines, perl = TRUE))
}

test_that("D2: 5 merged observeEvent pairs each have a single observer per trigger", {
  targets <- list(
    list(
      file = .repo_file("modules", "bulk_de", "mod_bulk_de_engine.R"),
      rx = "observeEvent\\(input\\$condition_col\\b",
      expected = 1L,
      guard = "ignoreNULL = TRUE"
    ),
    list(
      file = .repo_file("modules", "sc", "mod_sc_communication_perturbation.R"),
      rx = "observeEvent\\(comm_state\\$result\\b",
      expected = 1L,
      guard = ".pert_inited"
    ),
    list(
      file = .repo_file("modules", "sc", "mod_sc_communication_trajectory.R"),
      rx = "observeEvent\\(input\\$trj_lineage_mode\\b",
      expected = 1L,
      guard = ".trj_publish_view()"
    ),
    list(
      file = .repo_file("modules", "sc", "mod_sc_trajectory.R"),
      rx = "observeEvent\\(global_data\\$sc_obj\\b",
      expected = 1L,
      guard = "ignoreInit = FALSE"
    ),
    list(
      file = .repo_file("modules", "sc", "mod_sc_velocity.R"),
      rx = "observeEvent\\(global_data\\$sc_obj\\b",
      expected = 1L,
      guard = "velocity_state$object_fingerprint"
    )
  )

  checked <- 0L
  for (t in targets) {
    expect_true(file.exists(t$file), info = paste("missing file:", t$file))
    n <- .count_observe_trigger(t$file, t$rx)
    expect_equal(n, t$expected, info = paste("expected single merged observer in", basename(t$file)))
    src <- paste(readLines(t$file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    expect_match(src, t$guard, fixed = TRUE,
                 info = paste("expected merged guard/body", t$guard, "in", basename(t$file)))
    checked <- checked + 1L
  }
  expect_true(checked > 0L, info = "observer merge population must be > 0")
  cat(sprintf("[test-v15-observer-merges] merged observers checked: %d\n", checked))
})

test_that("D2: PiP palette switches in bulk_filter and bulk_de_viz read global_data$global_manual_colors", {
  f_filter <- .repo_file("modules", "bulk", "mod_bulk_filter.R")
  src_filter <- paste(readLines(f_filter, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(src_filter, "global_data$global_manual_colors", fixed = TRUE,
               info = "mod_bulk_filter.R must read global_data$global_manual_colors")
  expect_false(grepl("output$manual_palette_ui <- renderUI", src_filter, fixed = TRUE),
               info = "legacy manual_palette_ui must remain removed in mod_bulk_filter.R")
  expect_false(grepl("output$qc_manual_palette_ui <- renderUI", src_filter, fixed = TRUE),
               info = "legacy qc_manual_palette_ui must remain removed in mod_bulk_filter.R")

  f_viz <- .repo_file("modules", "bulk_de", "mod_bulk_de_viz.R")
  src_viz <- paste(readLines(f_viz, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(src_viz, "global_data$global_manual_colors", fixed = TRUE,
               info = "mod_bulk_de_viz.R must read global_data$global_manual_colors")
  expect_false(grepl("output$heatmap_manual_palette_ui <- renderUI", src_viz, fixed = TRUE),
               info = "legacy heatmap_manual_palette_ui must remain removed in mod_bulk_de_viz.R")

  f_ui <- .repo_file("modules", "bulk_de", "mod_bulk_de_ui.R")
  src_ui <- paste(readLines(f_ui, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_false(grepl("heatmap_manual_palette_ui", src_ui, fixed = TRUE),
               info = "legacy heatmap_manual_palette_ui output must remain removed in mod_bulk_de_ui.R")

  n_palette_files <- 3L
  expect_true(n_palette_files > 0L, info = "palette switch population must be > 0")
  cat(sprintf("[test-v15-observer-merges] palette switch files checked: %d\n", n_palette_files))
})
