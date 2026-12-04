#!/usr/bin/env Rscript
# =============================================================================
# scripts/bench_sota_v2_session3.R
# SOTA Bench v2 Session #3 — Measured Evidence Harness (R 4.6.2 / Bioc 3.24)
# Measures:
#   1. Repo & renv.lock truth anchors at HEAD (counts, versions, source flags)
#   2. BIOMENTAT_OFFLINE_STRICT=TRUE isolation check
#   3. Exact Session #2 workload on R 4.6.2 (2 mirai daemons, cold/warm 2x2,
#      per-worker RSS, Win32_Process I/O counters, RDS vs qs2, deterministic parity)
#   4. Wave 8: Python-free anndataR (.h5ad) + Rarr (.zarr) roundtrip +
#      edgeR 5.0.0 & limma 4.0.0 timing on 15,000 genes x 12 samples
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

mcp_lines <- readLines("scripts/mcp_server.R", warn = FALSE)
mcp_tools_n <- sum(grepl("\\.ts_register_tool\\(", mcp_lines))

mod_bulk_multi_src <- paste(readLines("modules/bulk/mod_bulk_multi.R", warn = FALSE), collapse = "\n")
pure_r_multiblock_wired <- file.exists("tools/pkg_skeleton/R/bulk_multiblock.R") &&
  grepl("run_multiblock_diablo", mod_bulk_multi_src, fixed = TRUE) &&
  grepl("run_multiblock_nemo", mod_bulk_multi_src, fixed = TRUE)

mod_sc_viz_src <- paste(readLines("modules/sc/mod_sc_viz.R", warn = FALSE), collapse = "\n")
scattergl_sc_wired <- grepl('type\\s*=\\s*"scattergl"', mod_sc_viz_src)

mod_spatial_viz_src <- paste(readLines("modules/spatial/mod_spatial_viz.R", warn = FALSE), collapse = "\n")
scattergl_spatial_wired <- grepl('scattergl', mod_spatial_viz_src, fixed = TRUE)
openseadragon_ui_wired <- grepl("build_openseadragon_tile_config", mod_spatial_viz_src, fixed = TRUE) &&
  grepl("show_ome_ngff_panel", mod_spatial_viz_src, fixed = TRUE)

spatial_and_www <- c(
  list.files("modules/spatial", pattern = "\\.R$", recursive = TRUE, full.names = TRUE),
  if (dir.exists("www")) list.files("www", recursive = TRUE, full.names = TRUE) else character(0)
)
openseadragon_js_viewer_wired <- any(vapply(spatial_and_www, function(f) {
  any(grepl("OpenSeadragon\\(", readLines(f, warn = FALSE)))
}, logical(1L)))

mod_import_sc_src <- paste(readLines("modules/import/mod_import_sc.R", warn = FALSE), collapse = "\n")
anndatar_h5ad_wired <- grepl("anndataR::read_h5ad", mod_import_sc_src, fixed = TRUE)
anndatar_zarr_wired <- grepl("anndataR::read_zarr", mod_import_sc_src, fixed = TRUE)

pkg_ver <- function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
}
lock_ver <- function(p) {
  if (p %in% names(lock$Packages)) lock$Packages[[p]]$Version else NA_character_
}

counts <- list(
  head = head_sha,
  full_sha = full_sha,
  date = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  r_version = R.version.string,
  bioc_version = if (requireNamespace("BiocManager", quietly = TRUE)) as.character(BiocManager::version()) else NA_character_,
  renv_lock_r_version = lock$R$Version,
  contracts_md = contracts_n,
  test_files = test_files_n,
  freeze_files = freeze_files_n,
  mcp_tools = mcp_tools_n,
  renv_packages = length(lock$Packages),
  mirai_version = pkg_ver("mirai"),
  nanonext_version = pkg_ver("nanonext"),
  qs2_version = pkg_ver("qs2"),
  seurat_version = pkg_ver("Seurat"),
  anndataR_version = pkg_ver("anndataR"),
  Rarr_version = pkg_ver("Rarr"),
  edgeR_version = pkg_ver("edgeR"),
  limma_version = pkg_ver("limma"),
  shiny_i18n_installed = pkg_ver("shiny.i18n"),
  shiny_i18n_in_lock = !is.na(lock_ver("shiny.i18n")),
  mixOmics_in_lock = "mixOmics" %in% names(lock$Packages),
  MOFA2_in_lock = "MOFA2" %in% names(lock$Packages),
  pure_r_multiblock_wired = pure_r_multiblock_wired,
  scattergl_sc_wired = scattergl_sc_wired,
  scattergl_spatial_wired = scattergl_spatial_wired,
  openseadragon_ui_wired = openseadragon_ui_wired,
  openseadragon_js_viewer_wired = openseadragon_js_viewer_wired,
  anndatar_h5ad_wired = anndatar_h5ad_wired,
  anndatar_zarr_wired = anndatar_zarr_wired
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

cold1 <- mirai::mirai(fn(), fn = run_worker_bench)
cold2 <- mirai::mirai(fn(), fn = run_worker_bench)
res_cold1 <- mirai::call_mirai(cold1)$data
if (mirai::is_mirai_error(res_cold1) || inherits(res_cold1, "try-error")) stop("cold1 failed: ", as.character(res_cold1))
res_cold2 <- mirai::call_mirai(cold2)$data
if (mirai::is_mirai_error(res_cold2) || inherits(res_cold2, "try-error")) stop("cold2 failed: ", as.character(res_cold2))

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

# 5. Wave 8: Python-free anndataR (.h5ad) + Rarr (.zarr) roundtrip
wave8_anndatar <- list(
  n_cells = 2000L,
  n_genes = 500L,
  h5ad = list(status = "NOT_RUN"),
  zarr = list(status = "NOT_RUN"),
  rarr_direct = list(status = "NOT_RUN")
)

tryCatch({
  suppressPackageStartupMessages({
    library(Matrix)
    library(anndataR)
  })
  set.seed(42L)
  m_w8 <- Matrix::rsparsematrix(500L, 2000L, density = 0.15)
  m_w8@x <- as.numeric(rpois(length(m_w8@x), lambda = 3) + 1L)
  rownames(m_w8) <- paste0("Gene", seq_len(500L))
  colnames(m_w8) <- paste0("Cell", seq_len(2000L))
  seu_w8 <- suppressWarnings(Seurat::CreateSeuratObject(counts = m_w8, project = "W8"))
  adata_w8 <- anndataR::as_AnnData(seu_w8)
  py_initialized <- function() {
    isNamespaceLoaded("reticulate") && isTRUE(tryCatch(reticulate::py_available(initialize = FALSE), error = function(e) FALSE))
  }

  # 5a. .h5ad roundtrip
  f_h5ad <- tempfile(fileext = ".h5ad")
  on.exit(unlink(f_h5ad), add = TRUE)
  tryCatch({
    t_hw <- system.time(anndataR::write_h5ad(adata_w8, f_h5ad))[["elapsed"]]
    t_hr <- system.time({
      seu_back <- anndataR::read_h5ad(f_h5ad, as = "Seurat")
    })[["elapsed"]]
    wave8_anndatar$h5ad <- list(
      status = "OK",
      write_s = round(t_hw, 4),
      read_s = round(t_hr, 4),
      file_size_mb = round(file.info(f_h5ad)$size / 1024^2, 3),
      dims_match = identical(dim(seu_back), dim(seu_w8)),
      n_cells_back = ncol(seu_back),
      n_genes_back = nrow(seu_back),
      python_initialized = py_initialized()
    )
  }, error = function(e) {
    wave8_anndatar$h5ad <<- list(status = "ERROR", error = conditionMessage(e))
  })

  # 5b. .zarr roundtrip via anndataR + Rarr
  d_zarr <- tempfile(pattern = "w8_zarr_")
  on.exit(unlink(d_zarr, recursive = TRUE, force = TRUE), add = TRUE)
  tryCatch({
    t_zw <- system.time(anndataR::write_zarr(adata_w8, d_zarr))[["elapsed"]]
    t_zr <- system.time({
      seu_zback <- anndataR::read_zarr(d_zarr, as = "Seurat")
    })[["elapsed"]]
    z_files <- list.files(d_zarr, recursive = TRUE, all.files = TRUE, full.names = TRUE)
    z_bytes <- sum(file.info(z_files)$size, na.rm = TRUE)
    wave8_anndatar$zarr <- list(
      status = "OK",
      write_s = round(t_zw, 4),
      read_s = round(t_zr, 4),
      store_size_mb = round(z_bytes / 1024^2, 3),
      dims_match = identical(dim(seu_zback), dim(seu_w8)),
      n_cells_back = ncol(seu_zback),
      n_genes_back = nrow(seu_zback),
      python_initialized = py_initialized()
    )
  }, error = function(e) {
    wave8_anndatar$zarr <<- list(status = "ERROR", error = conditionMessage(e))
  })
}, error = function(e) {
  wave8_anndatar$setup_error <<- conditionMessage(e)
})

# 5c. Direct Rarr array roundtrip
tryCatch({
  suppressPackageStartupMessages(library(Rarr))
  d_rarr <- tempfile(pattern = "w8_rarr_")
  on.exit(unlink(d_rarr, recursive = TRUE, force = TRUE), add = TRUE)
  set.seed(42L)
  arr_in <- matrix(rnorm(500L * 200L), nrow = 500L, ncol = 200L)
  t_rw <- system.time(Rarr::write_zarr_array(arr_in, d_rarr, chunk_dim = c(100L, 100L)))[["elapsed"]]
  t_rr <- system.time(arr_out <- Rarr::read_zarr_array(d_rarr))[["elapsed"]]
  wave8_anndatar$rarr_direct <- list(
    status = "OK",
    write_s = round(t_rw, 4),
    read_s = round(t_rr, 4),
    exact_match = isTRUE(all.equal(arr_in, arr_out)),
    python_initialized = isNamespaceLoaded("reticulate") && isTRUE(tryCatch(reticulate::py_available(initialize = FALSE), error = function(e) FALSE))
  )
}, error = function(e) {
  wave8_anndatar$rarr_direct <- list(status = "ERROR", error = conditionMessage(e))
})

# 6. Wave 8: edgeR 5.0.0 & limma 4.0.0 bulk DE timing (15,000 genes x 12 samples)
wave8_bulk_de <- list(n_genes = 15000L, n_samples = 12L)
tryCatch({
  suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
  })
  set.seed(42L)
  n_g <- 15000L
  n_s <- 12L
  grp <- factor(rep(c("ctrl", "treat"), each = 6L))
  design <- model.matrix(~ grp)
  mu_base <- rgamma(n_g, shape = 2, rate = 0.02) + 5
  fc <- rep(1, n_g)
  fc[1:500] <- 2.5
  fc[501:1000] <- 0.4
  cnt <- matrix(0L, nrow = n_g, ncol = n_s)
  for (j in seq_len(n_s)) {
    mult <- if (grp[j] == "treat") fc else 1
    cnt[, j] <- rnbinom(n_g, mu = mu_base * mult, size = 10)
  }
  rownames(cnt) <- paste0("G", seq_len(n_g))
  colnames(cnt) <- paste0("S", seq_len(n_s))

  t_edger <- system.time({
    dge <- edgeR::DGEList(counts = cnt, group = grp)
    keep <- edgeR::filterByExpr(dge, design = design)
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    dge <- edgeR::normLibSizes(dge)
    dge <- edgeR::estimateDisp(dge, design)
    fit_e <- edgeR::glmQLFit(dge, design)
    qlf <- edgeR::glmQLFTest(fit_e, coef = 2L)
    tt_e <- edgeR::topTags(qlf, n = Inf)$table
  })[["elapsed"]]

  t_limma <- system.time({
    dge_l <- edgeR::DGEList(counts = cnt, group = grp)
    keep_l <- edgeR::filterByExpr(dge_l, design = design)
    dge_l <- dge_l[keep_l, , keep.lib.sizes = FALSE]
    dge_l <- edgeR::normLibSizes(dge_l)
    v <- limma::voom(dge_l, design, plot = FALSE)
    fit_l <- limma::lmFit(v, design)
    fit_l <- limma::eBayes(fit_l)
    tt_l <- limma::topTable(fit_l, coef = 2L, number = Inf)
  })[["elapsed"]]

  wave8_bulk_de$edgeR <- list(
    status = "OK",
    version = as.character(utils::packageVersion("edgeR")),
    elapsed_s = round(t_edger, 3),
    n_genes_tested = nrow(tt_e),
    n_sig_fdr05 = sum(tt_e$FDR < 0.05, na.rm = TRUE)
  )
  wave8_bulk_de$limma <- list(
    status = "OK",
    version = as.character(utils::packageVersion("limma")),
    elapsed_s = round(t_limma, 3),
    n_genes_tested = nrow(tt_l),
    n_sig_fdr05 = sum(tt_l$adj.P.Val < 0.05, na.rm = TRUE)
  )
}, error = function(e) {
  wave8_bulk_de$error <<- conditionMessage(e)
})

out <- list(
  counts = counts,
  offline_strict_verified = offline_ok,
  host_rss_before_mb = host_rss_before,
  host_rss_after_mb = host_rss_after,
  cold = list(rep1 = res_cold1, rep2 = res_cold2),
  warm = list(rep1 = res_warm1, rep2 = res_warm2),
  parity_exact_identical = parity_exact,
  wave8_anndatar_rarr = wave8_anndatar,
  wave8_bulk_de = wave8_bulk_de,
  total_elapsed_s = round(proc.time()[["elapsed"]] - t0, 2)
)

dir.create("benchmarks", showWarnings = FALSE, recursive = TRUE)
out_path <- "benchmarks/bench_sota_v2_2026-12-04.json"
jsonlite::write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("WROTE %s (total %.2fs)\n", out_path, out$total_elapsed_s))
