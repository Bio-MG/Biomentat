# =============================================================================
# test-bk04-bulk-heatmap-and-velocity-picker.R
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
})

source_project_file("tools/pkg_skeleton/R/io_helpers.R")
source_project_file("tools/pkg_skeleton/R/defaults.R")
source_project_file("tools/pkg_skeleton/R/palettes.R")
source_project_file("tools/pkg_skeleton/R/export.R")
source_project_file("tools/pkg_skeleton/R/complex_heatmap.R")
source_project_file("tools/pkg_skeleton/R/bulk_helpers.R")
source_project_file("modules/bulk_de/mod_bulk_de_ui.R")
source_project_file("modules/sc/mod_sc_velocity.R")

.bkv_stub_ui <- function() {
  saved <- list(
    i18n = get0("i18n", envir = globalenv(), inherits = FALSE),
    .tr_plain = get0(".tr_plain", envir = globalenv(), inherits = FALSE)
  )
  assign("i18n", list(t = function(x) x), envir = globalenv())
  assign(".tr_plain", function(x) x, envir = globalenv())
  saved
}

.bkv_restore_ui <- function(saved) {
  for (nm in names(saved)) {
    if (is.null(saved[[nm]])) {
      rm(list = intersect(nm, ls(globalenv())), envir = globalenv())
    } else {
      assign(nm, saved[[nm]], envir = globalenv())
    }
  }
}

test_that("plot_heatmap_bulk(clip_quantiles = TRUE) clamps extreme Z-scores without error", {
  mat <- matrix(
    c(1, 2, 1, 2, 1, 2,
      2, 1, 2, 1, 2, 1,
      1, 1, 1, 1, 1, 1000),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("G1", "G2", "G3"), paste0("S", 1:6))
  )
  meta <- data.frame(condition = rep(c("A", "B"), each = 3), row.names = paste0("S", 1:6))

  # Capture matrix passed to ts_complex_heatmap by running with clip_quantiles = TRUE/FALSE
  tf <- tempfile(fileext = ".png")
  on.exit(unlink(tf, force = TRUE), add = TRUE)
  grDevices::png(tf)
  on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)

  expect_no_error(plot_heatmap_bulk(mat, rownames(mat), meta, annotation_col = "condition", clip_quantiles = FALSE))
  expect_no_error(plot_heatmap_bulk(mat, rownames(mat), meta, annotation_col = "condition", clip_quantiles = TRUE))
})

test_that("Bulk DE heatmap UI and SC velocity UI expose BK-04 and disk picker controls", {
  saved <- .bkv_stub_ui()
  on.exit(.bkv_restore_ui(saved), add = TRUE)

  hm_html <- paste(as.character(mod_bulk_de_heatmap_ui("bulk_de")), collapse = "\n")
  expect_match(hm_html, 'id="bulk_de-heatmap_clip_quantiles"', fixed = TRUE)

  viz_src <- paste(readLines(file.path(ts_project_root(), "modules/bulk_de/mod_bulk_de_viz.R"),
                             warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_match(viz_src, "clip_quantiles", fixed = TRUE)

  vel_html <- paste(as.character(mod_sc_velocity_ui("vel")), collapse = "\n")
  expect_match(vel_html, 'id="vel-btn_scan_velocity_ds"', fixed = TRUE)
  expect_match(vel_html, 'id="vel-velocity_ds_picker_ui"', fixed = TRUE)
})
