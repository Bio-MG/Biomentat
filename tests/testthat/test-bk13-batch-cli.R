# ==============================================================================
# tests/testthat/test-bk13-batch-cli.R
# BK-13 : Declarative Pipeline Manifest Contracts & Pure-R Batch CLI tests
# ==============================================================================

.bk13_root <- ts_project_root()
source(file.path(.bk13_root, "tools", "pkg_skeleton", "R", "batch_manifest.R"))

test_that("BK-13 schema descriptor exposes required fields and step types", {
  s <- ts_batch_manifest_schema()
  expect_identical(s$schema, "biomentat-batch/v1")
  expect_true(all(c("schema", "run_id", "output_dir", "steps") %in% s$required_top_level))
  expect_true(all(c("preseq_power", "preseq_design_audit", "percentile_autoscale",
                    "blend_summary", "attrition_summary", "repro_capsule") %in% s$step_types))
})

test_that("BK-13 validation accepts valid manifest and rejects bad manifests", {
  valid <- list(
    schema = "biomentat-batch/v1",
    run_id = "run_001",
    output_dir = "out_dir",
    steps = list(
      list(id = "s1", type = "preseq_power", params = list(modality = "bulk_nb"))
    )
  )
  res_ok <- ts_validate_batch_manifest(valid)
  expect_true(res_ok$ok)
  expect_length(res_ok$errors, 0L)

  bad_schema <- valid
  bad_schema$schema <- "wrong/v0"
  expect_false(ts_validate_batch_manifest(bad_schema)$ok)

  bad_trav <- valid
  bad_trav$output_dir <- "../escape"
  expect_false(ts_validate_batch_manifest(bad_trav)$ok)

  bad_type <- valid
  bad_type$steps <- list(list(id = "s1", type = "unknown_step"))
  expect_false(ts_validate_batch_manifest(bad_type)$ok)

  dup_id <- valid
  dup_id$steps <- list(
    list(id = "dup", type = "preseq_power"),
    list(id = "dup", type = "preseq_power")
  )
  expect_false(ts_validate_batch_manifest(dup_id)$ok)
})

test_that("BK-13 template round-trips and validates cleanly", {
  tmp <- tempfile(fileext = ".json")
  on.exit(unlink(tmp), add = TRUE)
  ts_write_batch_manifest_template(tmp, run_id = "tmpl_test", output_dir = "out")
  expect_true(file.exists(tmp))
  v <- ts_read_batch_manifest(tmp)
  expect_true(v$ok)
  expect_identical(v$normalized$run_id, "tmpl_test")
  expect_length(v$normalized$steps, 2L)
})

test_that("BK-13 executes all pure-R batch steps headlessly and writes checksums", {
  work <- tempfile("bk13_work_")
  dir.create(work, recursive = TRUE)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)

  # Fixture CSVs
  design_csv <- file.path(work, "design.csv")
  utils::write.csv(data.frame(
    sample = paste0("S", 1:6),
    condition = rep(c("ctrl", "treat"), each = 3),
    batch = c("B1", "B1", "B2", "B1", "B2", "B2"),
    stringsAsFactors = FALSE
  ), design_csv, row.names = FALSE)

  markers_csv <- file.path(work, "markers.csv")
  utils::write.csv(data.frame(
    CD3 = c(0, 1, 2, 5, 10, 20, 50, 100),
    CD8 = c(0, 0, 1, 3, 4, 8, 12, 40)
  ), markers_csv, row.names = FALSE)

  manifest <- list(
    schema = "biomentat-batch/v1",
    run_id = "bk13_full_pure_r",
    output_dir = "batch_out",
    steps = list(
      list(id = "pwr", type = "preseq_power",
           params = list(modality = "bulk_nb", n_range = 2L:6L)),
      list(id = "aud", type = "preseq_design_audit",
           params = list(input_csv = "design.csv", condition_col = "condition", batch_col = "batch")),
      list(id = "auto", type = "percentile_autoscale",
           params = list(input_csv = "markers.csv", low_q = 0.05, high_q = 0.95)),
      list(id = "blend", type = "blend_summary",
           params = list(channels = list(CD3 = 0.7, CD8 = 0.3), input_csv = "markers.csv", width = 320L, height = 240L)),
      list(id = "attr", type = "attrition_summary",
           params = list(stages = list(
             list(label = "Raw", count = 100L),
             list(label = "QC", count = 80L),
             list(label = "Final", count = 75L)
           ))),
      list(id = "skip_me", type = "preseq_power", enabled = FALSE)
    )
  )

  helper_dir <- file.path(.bk13_root, "tools", "pkg_skeleton", "R")

  # Dry-run creates no output directory or report
  dr <- ts_run_batch_manifest(manifest, dry_run = TRUE, base_dir = work, helper_dir = helper_dir)
  expect_true(dr$ok)
  expect_true(dr$dry_run)
  expect_false(dir.exists(file.path(work, "batch_out")))

  # Real execution
  rep <- ts_run_batch_manifest(manifest, dry_run = FALSE, base_dir = work, helper_dir = helper_dir)
  expect_true(rep$ok)
  expect_true(file.exists(rep$report_path))
  statuses <- vapply(rep$steps, `[[`, character(1L), "status")
  expect_identical(statuses, c("ok", "ok", "ok", "ok", "ok", "skipped"))
  expect_true(file.exists(file.path(work, "batch_out", "pwr", "pwr_power_curve.csv")))
  expect_true(file.exists(file.path(work, "batch_out", "aud", "aud_design_audit.json")))
  expect_true(file.exists(file.path(work, "batch_out", "auto", "auto_autoscale.json")))
  expect_true(file.exists(file.path(work, "batch_out", "blend", "blend_blend.png")))
  expect_true(file.exists(file.path(work, "batch_out", "attr", "attr_attrition.csv")))
  # Check autoscale bounds match R stats::quantile directly
  asc <- jsonlite::fromJSON(file.path(work, "batch_out", "auto", "auto_autoscale.json"))
  expect_equal(asc$markers$CD3$min, unname(stats::quantile(c(0, 1, 2, 5, 10, 20, 50, 100), 0.05)))
  expect_equal(asc$markers$CD3$max, unname(stats::quantile(c(0, 1, 2, 5, 10, 20, 50, 100), 0.95)))
})

test_that("BK-13 CLI subprocess executes valid manifest and rejects invalid manifest", {
  work <- tempfile("bk13_cli_")
  dir.create(work, recursive = TRUE)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)

  mpath <- file.path(work, "manifest.json")
  ts_write_batch_manifest_template(mpath, run_id = "cli_smoke", output_dir = "cli_out")

  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  cli <- file.path(.bk13_root, "tools", "biomentat_batch.R")

  st_val <- system2(rscript, c(shQuote(cli), shQuote(paste0("--manifest=", mpath)), "--validate-only"), stdout = TRUE, stderr = TRUE)
  expect_identical(attr(st_val, "status") %||% 0L, 0L)

  st_run <- system2(rscript, c(shQuote(cli), shQuote(paste0("--manifest=", mpath))), stdout = TRUE, stderr = TRUE)
  expect_identical(attr(st_run, "status") %||% 0L, 0L)
  expect_true(file.exists(file.path(work, "cli_out", "batch_report.json")))

  bad_path <- file.path(work, "bad.json")
  writeLines('{"schema":"bad/v0","run_id":"x","output_dir":"o","steps":[]}', bad_path)
  st_bad <- suppressWarnings(system2(rscript, c(shQuote(cli), shQuote(paste0("--manifest=", bad_path)), "--validate-only"), stdout = TRUE, stderr = TRUE))
  expect_identical(attr(st_bad, "status") %||% 0L, 1L)
})

test_that("BK-13 honors Invariant C2 (zero shiny:: calls, zero set.seed())", {
  for (f in c(
    file.path(.bk13_root, "tools", "pkg_skeleton", "R", "batch_manifest.R"),
    file.path(.bk13_root, "tools", "biomentat_batch.R")
  )) {
    txt <- readLines(f, warn = FALSE)
    code <- txt[!grepl("^\\s*#", txt)]
    expect_false(any(grepl("shiny::", code)), info = basename(f))
    expect_false(any(grepl("\\bset\\.seed\\s*\\(", code)), info = basename(f))
  }
})
