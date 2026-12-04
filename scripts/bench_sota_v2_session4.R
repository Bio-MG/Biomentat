#!/usr/bin/env Rscript
# =============================================================================
# scripts/bench_sota_v2_session4.R
# SOTA Bench v2 Session #4 — Measured Evidence Harness (v1.2.0-alpha, R 4.6.2)
# Measures:
#   1. Repo, renv.lock, CI/THIRD_PARTY, OpenSeadragon JS & BH-03 anchors at HEAD
#   2. BPCells 0.3.1 disk-backed 100k x 2,000 sparse matrix peak-RSS & timing
#   3. Targeted golden parity, MCP security, & BPCells unit tests (6 files)
#   4. MCP 16-tool security & sandboxing static audit
#   5. Explicit NOT RUN ledger
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(ps)
  library(Matrix)
  library(BPCells)
  library(testthat)
})

t0 <- proc.time()[["elapsed"]]
rss_mb <- function() round(ps::ps_memory_info(ps::ps_handle())[["rss"]] / (1024^2), 2)

head_sha <- trimws(paste(system("git rev-parse --short HEAD", intern = TRUE), collapse = ""))
full_sha <- trimws(paste(system("git rev-parse HEAD", intern = TRUE), collapse = ""))
branch   <- trimws(paste(system("git rev-parse --abbrev-ref HEAD", intern = TRUE), collapse = ""))

# -----------------------------------------------------------------------------
# 1. Repo & Environment Anchors
# -----------------------------------------------------------------------------
lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)
contracts_n <- length(list.files("docs/contracts", pattern = "\\.md$"))
test_files_n <- length(list.files("tests/testthat", pattern = "^test-.*\\.R$"))
freeze_files_n <- length(list.files("tests/testthat", pattern = "freeze.*\\.R$"))

mcp_lines <- readLines("scripts/mcp_server.R", warn = FALSE)
mcp_tools_n <- sum(grepl("\\.ts_register_tool\\(", mcp_lines))

has_github_workflows <- dir.exists(".github/workflows") &&
  length(list.files(".github/workflows", pattern = "\\.(ya?ml)$")) > 0L
has_third_party_md <- file.exists("THIRD_PARTY.md") || file.exists("docs/THIRD_PARTY.md")

r_src_files <- unlist(lapply(c("R", "modules", "tools/pkg_skeleton/R", "www"), function(d) {
  if (dir.exists(d)) list.files(d, recursive = TRUE, full.names = TRUE) else character(0)
}))
osd_js_hits <- sum(vapply(r_src_files, function(f) {
  lines <- tryCatch(readLines(f, warn = FALSE), error = function(e) character(0))
  sum(grepl("OpenSeadragon\\(", lines))
}, integer(1)))

cap_files <- list.files(c("R", "tools/pkg_skeleton/R"), pattern = "capability_registry", recursive = TRUE, full.names = TRUE)
bh03_registry_files <- length(cap_files)

bioc_ver <- tryCatch(as.character(BiocManager::version()), error = function(e) NA_character_)

# -----------------------------------------------------------------------------
# 2. BPCells 0.3.1 Disk-Backed 100k x 2,000 Peak-RSS & Timing (SYNTHETIC-100K)
# -----------------------------------------------------------------------------
rss_before_bpcells <- rss_mb()
n_genes <- 2000L
n_chunks <- 10L
chunk_cells <- 10000L
total_cells <- n_genes * 0L + n_chunks * chunk_cells # 100,000

bp_root <- tempfile("bpcells_s4_")
dir.create(bp_root, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(bp_root, recursive = TRUE, force = TRUE), add = TRUE)

set.seed(20261204L)
t_write_start <- proc.time()[["elapsed"]]
chunk_dirs <- character(n_chunks)
rss_peak_build <- rss_before_bpcells

for (i in seq_len(n_chunks)) {
  nnz <- as.integer(n_genes * chunk_cells * 0.02)
  rows <- sample.int(n_genes, nnz, replace = TRUE)
  cols <- sample.int(chunk_cells, nnz, replace = TRUE)
  vals <- stats::rpois(nnz, lambda = 3) + 1L
  sp <- Matrix::sparseMatrix(i = rows, j = cols, x = as.numeric(vals), dims = c(n_genes, chunk_cells))
  rownames(sp) <- paste0("Gene_", seq_len(n_genes))
  colnames(sp) <- paste0("Cell_", ((i - 1L) * chunk_cells + 1L):(i * chunk_cells))
  cdir <- file.path(bp_root, paste0("chunk_", i))
  BPCells::write_matrix_dir(as(sp, "IterableMatrix"), cdir, overwrite = TRUE)
  chunk_dirs[i] <- cdir
  rm(sp, rows, cols, vals)
  gc(FALSE)
  cur_rss <- rss_mb()
  if (cur_rss > rss_peak_build) rss_peak_build <- cur_rss
}

merged_dir <- file.path(bp_root, "merged_100k")
mats <- lapply(chunk_dirs, BPCells::open_matrix_dir)
merged_mat <- Reduce(cbind, mats)
BPCells::write_matrix_dir(merged_mat, merged_dir, overwrite = TRUE)
t_write_s <- round(proc.time()[["elapsed"]] - t_write_start, 3)
rss_after_write <- rss_mb()
if (rss_after_write > rss_peak_build) rss_peak_build <- rss_after_write

rm(mats, merged_mat)
gc(FALSE)

t_open_start <- proc.time()[["elapsed"]]
m_disk <- BPCells::open_matrix_dir(merged_dir)
t_open_s <- round(proc.time()[["elapsed"]] - t_open_start, 3)

t_stats_start <- proc.time()[["elapsed"]]
st <- BPCells::matrix_stats(m_disk, row_stats = "mean", col_stats = "mean")
t_stats_s <- round(proc.time()[["elapsed"]] - t_stats_start, 3)
rss_after_stats <- rss_mb()
if (rss_after_stats > rss_peak_build) rss_peak_build <- rss_after_stats

disk_bytes <- sum(file.info(list.files(merged_dir, recursive = TRUE, full.names = TRUE))$size, na.rm = TRUE)
disk_mb <- round(disk_bytes / (1024^2), 2)
dense_equiv_mb <- round((as.numeric(total_cells) * as.numeric(n_genes) * 8) / (1024^2), 2)

bpcells_bench <- list(
  evidence_class = "FRESH (SYNTHETIC-100K)",
  cells = total_cells,
  genes = n_genes,
  sparsity_nnz_pct = 2.0,
  rss_before_mb = rss_before_bpcells,
  rss_after_write_mb = rss_after_write,
  rss_after_stats_mb = rss_after_stats,
  rss_peak_mb = rss_peak_build,
  rss_delta_mb = round(rss_peak_build - rss_before_bpcells, 2),
  write_s = t_write_s,
  open_s = t_open_s,
  matrix_stats_s = t_stats_s,
  disk_mb = disk_mb,
  dense_ram_equiv_mb = dense_equiv_mb,
  dims_verified = identical(dim(m_disk), c(n_genes, total_cells)),
  row_means_n = length(st$row_stats["mean", ]),
  col_means_n = length(st$col_stats["mean", ])
)
rm(m_disk, st)
gc(FALSE)

# -----------------------------------------------------------------------------
# 3. Targeted Testthat Verification (6 files — Mode Boost compliant)
# -----------------------------------------------------------------------------
target_tests <- c(
  "tests/testthat/test-golden-bulk-de-parity.R",
  "tests/testthat/test-golden-seurat-parity.R",
  "tests/testthat/test-mcp-blind-spots.R",
  "tests/testthat/test-mcp-guard-inflight.R",
  "tests/testthat/test-mcp-semantic-registry.R",
  "tests/testthat/test-sc-bpcells.R"
)

test_results <- lapply(target_tests, function(tf) {
  ts <- proc.time()[["elapsed"]]
  res <- testthat::test_file(tf, load_helpers = TRUE, reporter = "silent")
  el <- round(proc.time()[["elapsed"]] - ts, 2)
  df <- as.data.frame(res)
  list(
    file = basename(tf),
    passed = sum(df$passed, na.rm = TRUE),
    failed = sum(df$failed, na.rm = TRUE),
    skipped = sum(df$skipped, na.rm = TRUE),
    error = sum(as.integer(df$error), na.rm = TRUE),
    elapsed_s = el
  )
})

# -----------------------------------------------------------------------------
# 4. MCP 16-Tool Security & Sandboxing Audit (scripts/mcp_server.R)
# -----------------------------------------------------------------------------
mcp_text <- paste(mcp_lines, collapse = "\n")
reg_idx <- grep("\\.ts_register_tool\\(", mcp_lines)
tools_audit <- lapply(reg_idx, function(idx) {
  block_lines <- mcp_lines[idx:min(length(mcp_lines), idx + 85L)]
  nm_line <- block_lines[grep('name\\s*=\\s*"', block_lines)[1L]]
  nm <- sub('^.*name\\s*=\\s*"([^"]+)".*$', "\\1", nm_line)
  ro_idx <- grep("readOnlyHint\\s*=\\s*(TRUE|FALSE)", block_lines)
  ro <- if (length(ro_idx) > 0L) grepl("TRUE", block_lines[ro_idx[1L]]) else NA
  list(name = nm, read_only = ro)
})
ro_count <- sum(vapply(tools_audit, function(x) isTRUE(x$read_only), logical(1)))
rw_count <- sum(vapply(tools_audit, function(x) identical(x$read_only, FALSE), logical(1)))

allow_lines <- readLines("tools/pkg_skeleton/R/drive_allowlist.R", warn = FALSE)
allow_text <- paste(allow_lines, collapse = "\n")

mcp_audit <- list(
  evidence_class = "SOURCE",
  total_tools = length(tools_audit),
  read_only_tools = ro_count,
  write_tools = rw_count,
  tools = tools_audit,
  guards = list(
    outside_allowlist_refusal = grepl("OUTSIDE_ALLOWLIST", mcp_text, fixed = TRUE),
    path_traversal_regex = grepl("..", allow_text, fixed = TRUE),
    max_input_bytes_1mb = grepl("max_bytes = 1048576L", mcp_text, fixed = TRUE),
    snapshot_max_bytes_8kb = grepl(".ts_snapshot_max_bytes\\s*<-\\s*8192L", mcp_text),
    heartbeat_timeout_guard = grepl("ts_drive_hb_timeout", mcp_text, fixed = TRUE),
    readonly_vs_sideeffects_check = grepl("readOnlyHint vs side_effects mismatch", mcp_text, fixed = TRUE)
  ),
  gaps = list(
    dry_run_mode = grepl("dry_run", mcp_text, fixed = TRUE),
    interactive_write_approval_gate = FALSE,
    dedicated_symlink_toctou_threat_doc = file.exists("docs/security/MCP_THREAT_MODEL.md")
  )
)

# -----------------------------------------------------------------------------
# 5. Assemble & Write JSON
# -----------------------------------------------------------------------------
out <- list(
  session = 4L,
  date = format(Sys.Date(), "%Y-%m-%d"),
  timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  git = list(head_short = head_sha, head_full = full_sha, branch = branch),
  env = list(
    r_version = R.version.string,
    bioconductor = bioc_ver,
    renv_r_version = lock$R$Version,
    renv_pkg_count = length(lock$Packages),
    bpcells_version = as.character(packageVersion("BPCells")),
    seurat_version = as.character(packageVersion("Seurat")),
    qs2_version = as.character(packageVersion("qs2"))
  ),
  repo_counts = list(
    contracts = contracts_n,
    test_files = test_files_n,
    freeze_suites = freeze_files_n,
    mcp_tools = mcp_tools_n,
    has_github_workflows = has_github_workflows,
    has_third_party_md = has_third_party_md,
    openseadragon_js_viewer_hits = osd_js_hits,
    bh03_capability_registry_files = bh03_registry_files
  ),
  bpcells_100k_bench = bpcells_bench,
  targeted_tests = test_results,
  mcp_security_audit = mcp_audit,
  not_run = list(
    isee_runtime = "NOT RUN (iSEE not installed in R 4.6.2 library)",
    python_competitors = "NOT RUN (Vitessce/napari-spatialdata/TissUUmaps/Cellucid/OmicVerse)",
    real_atlas_500k_rss = "NOT RUN (only synthetic 100k BPCells measured)",
    offline_container_test = "NOT RUN (BIOMENTAT_OFFLINE_STRICT verified at R defaults level only)"
  ),
  total_elapsed_s = round(proc.time()[["elapsed"]] - t0, 2)
)

dir.create("benchmarks", showWarnings = FALSE, recursive = TRUE)
out_path <- "benchmarks/bench_sota_v2_2026-12-04_s4.json"
jsonlite::write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("WROTE:", out_path, "in", out$total_elapsed_s, "s\n")
cat("BPCELLS_100K:", sprintf("peak=%.1fMB delta=+%.1fMB write=%.2fs stats=%.2fs disk=%.2fMB (vs dense %.0fMB)\n",
    bpcells_bench$rss_peak_mb, bpcells_bench$rss_delta_mb, bpcells_bench$write_s, bpcells_bench$matrix_stats_s,
    bpcells_bench$disk_mb, bpcells_bench$dense_ram_equiv_mb))
for (tr in test_results) {
  cat(sprintf("TEST %-35s pass=%d fail=%d skip=%d err=%d (%.2fs)\n",
      tr$file, tr$passed, tr$failed, tr$skipped, tr$error, tr$elapsed_s))
}
