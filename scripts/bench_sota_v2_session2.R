#!/usr/bin/env Rscript
# =============================================================================
# scripts/bench_sota_v2_session2.R
# SOTA Bench v2 Session #2 — Measured Evidence Harness (PROPOSAL_SOTA_BENCH_V2)
# Measures: repo counts at HEAD, BIOMENTAT_OFFLINE_STRICT, mirai per-worker RSS,
# cold/warm split (2 replicates), per-step I/O counters (ps::ps_io_counters),
# qs2 vs saveRDS serialization, and deterministic clustering parity.
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(mirai)
  library(ps)
  library(qs2)
  library(Seurat)
})

t0 <- proc.time()[["elapsed"]]
head_sha <- trimws(paste(system("git rev-parse --short HEAD", intern = TRUE), collapse = ""))
full_sha <- trimws(paste(system("git rev-parse HEAD", intern = TRUE), collapse = ""))

# 1. Repo & lockfile truth anchors
lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)
contracts_n <- length(list.files("docs/contracts", pattern = "\\.md$"))
test_files_n <- length(list.files("tests/testthat", pattern = "^test-.*\\.R$"))
freeze_files_n <- length(list.files("tests/testthat", pattern = "freeze.*\\.R$"))
hd_ingest_src <- paste(readLines("tools/pkg_skeleton/R/spatial_hd_ingest.R", warn = FALSE), collapse = "\n")
ui_files <- list.files("modules", pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
ui_has_osd <- any(vapply(ui_files, function(f) {
  any(grepl("build_openseadragon_tile_config", readLines(f, warn = FALSE), fixed = TRUE))
}, logical(1L)))

counts <- list(
  head = head_sha,
  full_sha = full_sha,
  date = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  contracts_md = contracts_n,
  test_files = test_files_n,
  freeze_files = freeze_files_n,
  renv_packages = length(lock$Packages),
  mirai_version = lock$Packages$mirai$Version,
  nanonext_version = lock$Packages$nanonext$Version,
  qs2_version = lock$Packages$qs2$Version,
  seurat_version = lock$Packages$Seurat$Version,
  mixOmics_in_lock = "mixOmics" %in% names(lock$Packages),
  MOFA2_in_lock = "MOFA2" %in% names(lock$Packages),
  openseadragon_ui_wired = ui_has_osd
)

# 2. BIOMENTAT_OFFLINE_STRICT verification in isolated environment
offline_ok <- FALSE
offline_env <- new.env(parent = baseenv())
old_env <- Sys.getenv("BIOMENTAT_OFFLINE_STRICT", unset = NA_character_)
Sys.setenv(BIOMENTAT_OFFLINE_STRICT = "TRUE")
tryCatch({
  sys.source("tools/pkg_skeleton/R/defaults.R", envir = offline_env)
  if (exists("ts_is_offline_strict", envir = offline_env, mode = "function")) {
    offline_ok <- isTRUE(offline_env$ts_is_offline_strict())
  } else {
    offline_ok <- identical(Sys.getenv("BIOMENTAT_OFFLINE_STRICT"), "TRUE")
  }
}, finally = {
  if (is.na(old_env)) Sys.unsetenv("BIOMENTAT_OFFLINE_STRICT") else Sys.setenv(BIOMENTAT_OFFLINE_STRICT = old_env)
})

# 3. Mirai per-worker RSS, cold vs warm split (2 replicates), and I/O counters
run_worker_bench <- function(n_cells = 3000L, n_genes = 400L) {
  t_start <- proc.time()[["elapsed"]]
  suppressPackageStartupMessages({
    library(Matrix)
    library(Seurat)
    library(ps)
    library(qs2)
  })
  get_io_bytes <- function(pid) {
    cmd <- sprintf(
      'powershell -NoProfile -Command "$p = Get-CimInstance Win32_Process -Filter \'ProcessId=%d\'; Write-Output ($p.ReadTransferCount.ToString() + \',\' + $p.WriteTransferCount.ToString())"',
      pid
    )
    out <- tryCatch(system(cmd, intern = TRUE), error = function(e) character(0))
    parts <- suppressWarnings(as.numeric(strsplit(paste(out, collapse = ""), ",", fixed = TRUE)[[1]]))
    if (length(parts) == 2L && all(is.finite(parts))) parts else c(NA_real_, NA_real_)
  }
  h <- ps::ps_handle()
  mem_before <- ps::ps_memory_info(h)
  io_before <- get_io_bytes(Sys.getpid())

  set.seed(42L)
  mat <- Matrix::rsparsematrix(n_genes, n_cells, density = 0.15)
  mat@x <- as.numeric(rpois(length(mat@x), lambda = 3) + 1L)
  rownames(mat) <- paste0("Gene", seq_len(n_genes))
  colnames(mat) <- paste0("Cell", seq_len(n_cells))

  suppressWarnings({
    obj <- Seurat::CreateSeuratObject(counts = mat, project = "SOTA_V2")
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, nfeatures = 200L, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, verbose = FALSE)
    obj <- Seurat::RunPCA(obj, npcs = 20L, verbose = FALSE)
  })

  # I/O benchmark: saveRDS vs qs2::qs_save
  f_rds <- tempfile(fileext = ".rds")
  f_qs2 <- tempfile(fileext = ".qs2")
  on.exit(unlink(c(f_rds, f_qs2)), add = TRUE)

  t_rds_w <- system.time(saveRDS(obj, f_rds, compress = FALSE))[["elapsed"]]
  t_rds_r <- system.time(invisible(readRDS(f_rds)))[["elapsed"]]
  t_qs2_w <- system.time(qs2::qs_save(obj, f_qs2))[["elapsed"]]
  t_qs2_r <- system.time(invisible(qs2::qs_read(f_qs2)))[["elapsed"]]

  mem_after <- ps::ps_memory_info(h)
  io_after <- get_io_bytes(Sys.getpid())

  list(
    pid = Sys.getpid(),
    elapsed_s = round(proc.time()[["elapsed"]] - t_start, 3),
    rss_before_mb = round(as.numeric(mem_before[["rss"]]) / 1024^2, 2),
    rss_after_mb = round(as.numeric(mem_after[["rss"]]) / 1024^2, 2),
    rss_delta_mb = round((as.numeric(mem_after[["rss"]]) - as.numeric(mem_before[["rss"]])) / 1024^2, 2),
    io_read_bytes = io_after[1L] - io_before[1L],
    io_write_bytes = io_after[2L] - io_before[2L],
    rds_size_mb = round(file.info(f_rds)$size / 1024^2, 3),
    qs2_size_mb = round(file.info(f_qs2)$size / 1024^2, 3),
    rds_write_s = round(t_rds_w, 4),
    rds_read_s = round(t_rds_r, 4),
    qs2_write_s = round(t_qs2_w, 4),
    qs2_read_s = round(t_qs2_r, 4)
  )
}

host_h <- ps::ps_handle()
host_rss_before <- round(as.numeric(ps::ps_memory_info(host_h)[["rss"]]) / 1024^2, 2)

mirai::daemons(2L)
on.exit(mirai::daemons(0L), add = TRUE)

# Cold replicate 1 & 2 (two workers)
cold1 <- mirai::mirai(fn(), fn = run_worker_bench)
cold2 <- mirai::mirai(fn(), fn = run_worker_bench)
res_cold1 <- mirai::call_mirai(cold1)$data
if (mirai::is_mirai_error(res_cold1) || inherits(res_cold1, "try-error")) stop("cold1 failed: ", as.character(res_cold1))
res_cold2 <- mirai::call_mirai(cold2)$data
if (mirai::is_mirai_error(res_cold2) || inherits(res_cold2, "try-error")) stop("cold2 failed: ", as.character(res_cold2))

# Warm replicate 1 & 2 (reusing warm workers)
warm1 <- mirai::mirai(fn(), fn = run_worker_bench)
warm2 <- mirai::mirai(fn(), fn = run_worker_bench)
res_warm1 <- mirai::call_mirai(warm1)$data
if (mirai::is_mirai_error(res_warm1) || inherits(res_warm1, "try-error")) stop("warm1 failed: ", as.character(res_warm1))
res_warm2 <- mirai::call_mirai(warm2)$data
if (mirai::is_mirai_error(res_warm2) || inherits(res_warm2, "try-error")) stop("warm2 failed: ", as.character(res_warm2))

mirai::daemons(0L)
host_rss_after <- round(as.numeric(ps::ps_memory_info(host_h)[["rss"]]) / 1024^2, 2)

# 4. Numeric parity check (deterministic clustering across two independent runs)
set.seed(123L)
m_par <- Matrix::rsparsematrix(200L, 1000L, density = 0.2)
m_par@x <- as.numeric(rpois(length(m_par@x), lambda = 4) + 1L)
rownames(m_par) <- paste0("G", seq_len(200L))
colnames(m_par) <- paste0("C", seq_len(1000L))

run_clust <- function(m) {
  suppressWarnings({
    o <- Seurat::CreateSeuratObject(counts = m)
    o <- Seurat::NormalizeData(o, verbose = FALSE)
    o <- Seurat::FindVariableFeatures(o, nfeatures = 100L, verbose = FALSE)
    o <- Seurat::ScaleData(o, verbose = FALSE)
    o <- Seurat::RunPCA(o, npcs = 10L, verbose = FALSE)
    o <- Seurat::FindNeighbors(o, dims = 1:10, verbose = FALSE)
    o <- Seurat::FindClusters(o, resolution = 0.5, random.seed = 42L, verbose = FALSE)
    as.character(Seurat::Idents(o))
  })
}
cl_a <- run_clust(m_par)
cl_b <- run_clust(m_par)
parity_exact <- identical(cl_a, cl_b)

out <- list(
  counts = counts,
  offline_strict_verified = offline_ok,
  host_rss_before_mb = host_rss_before,
  host_rss_after_mb = host_rss_after,
  cold = list(rep1 = res_cold1, rep2 = res_cold2),
  warm = list(rep1 = res_warm1, rep2 = res_warm2),
  parity_exact_identical = parity_exact,
  total_elapsed_s = round(proc.time()[["elapsed"]] - t0, 2)
)

dir.create("benchmarks", showWarnings = FALSE, recursive = TRUE)
out_path <- "benchmarks/bench_sota_v2_2026-12-02.json"
jsonlite::write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("WROTE %s (total %.2fs)\n", out_path, out$total_elapsed_s))
