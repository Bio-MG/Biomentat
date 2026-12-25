# =============================================================================
# test-p03-docker-462.R — Contract test for P0.3 (Docker R 4.6.2 + GHCR)
# =============================================================================

test_that("Dockerfile.bh01 pins R 4.6.2, offline strict mode, and OCI labels", {
  df_path <- file.path(ts_project_root(), "docker/Dockerfile.bh01")
  expect_true(file.exists(df_path))
  txt <- paste(readLines(df_path, warn = FALSE), collapse = "\n")

  expect_match(txt, "ARG R_IMAGE=rocker/r-ver:4\\.6\\.2")
  expect_no_match(txt, "rocker/r-ver:4\\.6\\.0")
  expect_match(txt, "BIOMENTAT_OFFLINE_STRICT=1")
  expect_match(txt, 'org\\.opencontainers\\.image\\.source="https://github\\.com/Bio-MG/Biomentat"')
  expect_match(txt, 'org\\.opencontainers\\.image\\.licenses="GPL-3\\.0-only"')
})

test_that("bh01-docker-offline.yml defaults to R 4.6.2 and gates GHCR push", {
  wf_path <- file.path(ts_project_root(), ".github/workflows/bh01-docker-offline.yml")
  expect_true(file.exists(wf_path))
  txt <- paste(readLines(wf_path, warn = FALSE), collapse = "\n")

  expect_match(txt, 'default: "rocker/r-ver:4\\.6\\.2"')
  expect_no_match(txt, "rocker/r-ver:4\\.6\\.0")
  expect_match(txt, "publish_ghcr:")
  expect_match(txt, "R_IMAGE=")
  expect_match(txt, "ghcr\\.io/bio-mg/biomentat:latest")
  expect_match(txt, "if: \\$\\{\\{ inputs\\.publish_ghcr == true \\}\\}")
})

test_that("verify_bh01_docker.sh passes R_IMAGE build-arg and enforces --network=none", {
  sh_path <- file.path(ts_project_root(), "scripts/verify_bh01_docker.sh")
  expect_true(file.exists(sh_path))
  txt <- paste(readLines(sh_path, warn = FALSE), collapse = "\n")

  expect_match(txt, 'R_IMAGE="\\$\\{R_IMAGE:-rocker/r-ver:4\\.6\\.2\\}"')
  expect_match(txt, '--build-arg R_IMAGE="\\$\\{R_IMAGE\\}"')
  expect_match(txt, "--network=none")
  expect_match(txt, "BIOMENTAT_OFFLINE_STRICT=1")
})

test_that("1-click Docker launchers bind 127.0.0.1 and set BIOMENTAT_OFFLINE_STRICT=1", {
  sh_path <- file.path(ts_project_root(), "docker/run_biomentat_docker.sh")
  ps1_path <- file.path(ts_project_root(), "docker/run_biomentat_docker.ps1")
  expect_true(file.exists(sh_path))
  expect_true(file.exists(ps1_path))

  sh_code <- paste(grep("^\\s*#", readLines(sh_path, warn = FALSE), value = TRUE, invert = TRUE), collapse = "\n")
  ps1_code <- paste(grep("^\\s*#", readLines(ps1_path, warn = FALSE), value = TRUE, invert = TRUE), collapse = "\n")

  expect_match(sh_code, "ghcr\\.io/bio-mg/biomentat:latest")
  expect_match(sh_code, "127\\.0\\.0\\.1:\\$\\{PORT\\}:3838")
  expect_match(sh_code, "BIOMENTAT_OFFLINE_STRICT=1")
  expect_no_match(sh_code, "--network=none")

  expect_match(ps1_code, "ghcr\\.io/bio-mg/biomentat:latest")
  expect_match(ps1_code, "127\\.0\\.0\\.1:\\$\\{Port\\}:3838")
  expect_match(ps1_code, "BIOMENTAT_OFFLINE_STRICT=1")
  expect_no_match(ps1_code, "--network=none")
})
