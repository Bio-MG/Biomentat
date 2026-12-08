# =============================================================================
# Track 2 (G1/G3/G4) Live RTX 5070 Ti PyTorch CUDA Benchmark & R <-> GPU Roundtrip
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(jsonlite)
})

source("tools/pkg_skeleton/R/sc_gpu_worker.R")

py_bin <- "python_env_sccoda/Scripts/python.exe"
if (!file.exists(py_bin)) py_bin <- Sys.which("python")

det <- ts_detect_gpu_worker(python_bin = py_bin, script_path = "scripts/gpu_worker_rapids.py")
cat(sprintf("GPU Probe: has_nvidia=%s | gpu=%s | vram=%.0f MB | torch_cuda=%s | ready=%s\n",
            det$has_nvidia_gpu, det$gpu_name, det$vram_mb, det$has_torch_cuda, det$ready))
if (!isTRUE(det$ready)) stop("GPU worker not ready on this host.")

# 1. Live R -> GPU -> R Roundtrip on real GSE96583_merged (29,065 cells x 2,000 HVGs)
counts <- Seurat::Read10X("datasets/data_sc/GSE96583_merged", unique.features = TRUE)
if (is.list(counts)) counts <- counts[[1L]]
obj <- SeuratObject::CreateSeuratObject(counts = counts, project = "Biomentat_GPU_G1_G3")
obj <- Seurat::NormalizeData(obj, verbose = FALSE)
obj <- Seurat::FindVariableFeatures(obj, nfeatures = 2000L, verbose = FALSE)

work_dir <- tempfile("gpu_live_")
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)

prep <- ts_prepare_gpu_hvg_payload(obj, out_dir = work_dir, n_hvgs = 2000L)
hvgs <- SeuratObject::VariableFeatures(obj)[seq_len(prep$hvg_count)]
hvg_dense <- t(as.matrix(SeuratObject::LayerData(obj, layer = "counts")[hvgs, , drop = FALSE]))
bin_path <- file.path(work_dir, "hvg_matrix.bin")
con <- file(bin_path, "wb")
writeBin(as.numeric(t(hvg_dense)), con, size = 4L, endian = "little")
close(con)

# Inject binary path into manifest
m <- jsonlite::fromJSON(prep$manifest_path, simplifyVector = FALSE)
m$hvg_bin_path <- normalizePath(bin_path, winslash = "/", mustWork = TRUE)
jsonlite::write_json(m, prep$manifest_path, auto_unbox = TRUE, pretty = TRUE)

out_json <- file.path(work_dir, "result_29k.json")
t0 <- proc.time()[["elapsed"]]
rc <- system2(py_bin, args = c(
  "scripts/gpu_worker_rapids.py",
  "--manifest", shQuote(prep$manifest_path),
  "--out", shQuote(out_json)
))
t_roundtrip_29k <- proc.time()[["elapsed"]] - t0
if (rc != 0L) stop("Live GPU worker failed on 29k dataset.")

res_29k <- ts_import_gpu_worker_result(out_json)
obj_gpu <- ts_import_gpu_worker_result(out_json, obj = obj)
stopifnot("umap" %in% names(obj_gpu@reductions))
stopifnot("gpu_cluster" %in% colnames(obj_gpu@meta.data))

# 2. High-N GPU stress test (250,000 cells x 2,000 HVGs)
m_250k <- list(
  contract = "biomentat-gpu-worker/v1",
  assay = "RNA",
  layer = "counts",
  n_cells = 250000L,
  n_hvgs = 2000L,
  est_vram_float32_mb = round((250000 * 2000 * 4) / (1024^2), 2)
)
m250_path <- file.path(work_dir, "manifest_250k.json")
out_250_json <- file.path(work_dir, "result_250k.json")
jsonlite::write_json(m_250k, m250_path, auto_unbox = TRUE, pretty = TRUE)
t0 <- proc.time()[["elapsed"]]
rc2 <- system2(py_bin, args = c(
  "scripts/gpu_worker_rapids.py",
  "--manifest", shQuote(m250_path),
  "--out", shQuote(out_250_json)
))
t_roundtrip_250k <- proc.time()[["elapsed"]] - t0
if (rc2 != 0L) stop("Live GPU worker failed on 250k stress test.")
res_250k <- jsonlite::fromJSON(out_250_json, simplifyVector = TRUE)

summary_out <- list(
  benchmark = "Track2_G1_G3_Live_GPU_CUDA",
  date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  probe = det,
  live_29k_gse96583 = list(
    n_cells = res_29k$n_cells,
    n_hvgs = res_29k$n_hvgs,
    n_pcs = res_29k$n_pcs,
    n_clusters = res_29k$n_clusters,
    peak_vram_mb = res_29k$peak_vram_mb,
    gpu_timings_s = res_29k$timings_s,
    r_roundtrip_s = round(t_roundtrip_29k, 3),
    seurat_umap_dims = dim(SeuratObject::Embeddings(obj_gpu, "umap")),
    seurat_clusters_levels = nlevels(obj_gpu$gpu_cluster)
  ),
  live_250k_stress = list(
    n_cells = res_250k$n_cells,
    n_hvgs = res_250k$n_hvgs,
    n_pcs = res_250k$n_pcs,
    n_clusters = res_250k$n_clusters,
    peak_vram_mb = res_250k$peak_vram_mb,
    gpu_timings_s = res_250k$timings_s,
    r_roundtrip_s = round(t_roundtrip_250k, 3)
  ),
  verdict = "PASS"
)
dir.create("benchmarks", showWarnings = FALSE)
out_bench <- "benchmarks/bench_gpu_g1_g3_2026-12-08.json"
jsonlite::write_json(summary_out, out_bench, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("Saved %s\n", out_bench))
