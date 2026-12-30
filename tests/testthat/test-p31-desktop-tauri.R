# ==============================================================================
# tests/testthat/test-p31-desktop-tauri.R
# P3.1: Desktop Tauri v2 + Portable R 4.6.2 + Offline Seed + UX-21 Bulk Scrollbar
# ==============================================================================

test_that("P3.1 desktop/ Tauri v2 scaffold files exist", {
  root <- ts_project_root()
  expected <- c(
    "desktop/package.json",
    "desktop/ui/index.html",
    "desktop/src-tauri/Cargo.toml",
    "desktop/src-tauri/build.rs",
    "desktop/src-tauri/tauri.conf.json",
    "desktop/src-tauri/src/main.rs",
    "desktop/README.md",
    "scripts/build_offline_seed.sh",
    "scripts/build_offline_seed.ps1",
    ".github/workflows/desktop-tauri.yml"
  )
  for (rel in expected) {
    expect_true(file.exists(file.path(root, rel)), info = paste("Missing:", rel))
  }
})

test_that("P3.1 package.json and tauri.conf.json are valid and GPL-3.0 compliant", {
  root <- ts_project_root()
  pkg <- jsonlite::fromJSON(file.path(root, "desktop/package.json"))
  expect_equal(pkg$license, "GPL-3.0")
  expect_equal(pkg$name, "biomentat-desktop")
  expect_true(isTRUE(pkg$private))

  cfg <- jsonlite::fromJSON(file.path(root, "desktop/src-tauri/tauri.conf.json"))
  expect_equal(cfg$identifier, "org.biomentat.desktop")
  expect_equal(cfg$productName, "Biomentat")
  expect_equal(cfg$build$frontendDist, "../ui")
  expect_true(all(c("nsis", "dmg", "appimage") %in% cfg$bundle$targets))

  html <- paste(readLines(file.path(root, "desktop/ui/index.html"), warn = FALSE), collapse = "\n")
  expect_false(grepl("https?://(cdn|unpkg|cdnjs|fonts\\.googleapis)", html, ignore.case = TRUE))
  expect_match(html, "BIOMENTAT_OFFLINE_STRICT=TRUE")
})

test_that("P3.1 main.rs enforces loopback-only, offline strict, and child cleanup", {
  root <- ts_project_root()
  rs <- paste(readLines(file.path(root, "desktop/src-tauri/src/main.rs"), warn = FALSE), collapse = "\n")
  expect_match(rs, "127\\.0\\.0\\.1")
  expect_match(rs, "BIOMENTAT_OFFLINE_STRICT")
  expect_match(rs, "ExitRequested")
  expect_match(rs, "child\\.kill\\(\\)")
  expect_false(grepl("0\\.0\\.0\\.0", rs))
})

test_that("P3.1 offline seed builders pin R 4.6.2 and Windows -DryRun succeeds", {
  root <- ts_project_root()
  sh_txt <- paste(readLines(file.path(root, "scripts/build_offline_seed.sh"), warn = FALSE), collapse = "\n")
  ps_txt <- paste(readLines(file.path(root, "scripts/build_offline_seed.ps1"), warn = FALSE), collapse = "\n")
  wf_txt <- paste(readLines(file.path(root, ".github/workflows/desktop-tauri.yml"), warn = FALSE), collapse = "\n")

  expect_match(sh_txt, 'R_VERSION="4\\.6\\.2"')
  expect_match(ps_txt, '\\$RVersion = "4\\.6\\.2"')
  expect_match(wf_txt, "workflow_dispatch:")
  expect_match(wf_txt, 'r-version: "4\\.6\\.2"')

  if (.Platform$OS.type == "windows") {
    ps_script <- file.path(root, "scripts/build_offline_seed.ps1")
    out <- system2(
      "powershell",
      args = c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", shQuote(ps_script), "-DryRun"),
      stdout = TRUE,
      stderr = TRUE
    )
    status <- attr(out, "status")
    expect_true(is.null(status) || status == 0L, info = paste(out, collapse = "\n"))
    expect_match(paste(out, collapse = "\n"), "DRY-RUN")
  }
})

test_that("UX-21 app.R adds Bulk sticky sidebar scrollbar while preserving fillable SC+Spatial", {
  root <- ts_project_root()
  app_txt <- paste(readLines(file.path(root, "app.R"), warn = FALSE), collapse = "\n")
  css_txt <- paste(readLines(file.path(root, "www", "css", "biomentat_app.css"), warn = FALSE), collapse = "\n")
  expect_match(app_txt, 'fillable = c\\("tab_spatial", "tab_sc"\\)')
  expect_match(app_txt, "css/biomentat_app.css", fixed = TRUE)
  expect_match(css_txt, "UX-21")
  expect_match(css_txt, "data-value='tab_bulk'")
  expect_match(css_txt, "overflow-y: auto")
})
