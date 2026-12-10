# =============================================================================
# tools/pkg_skeleton/R/sc_gpu_worker.R — Track 2 (G2, G4) R <-> GPU Contract
# =============================================================================
# Pure R functions (zero Shiny dependency) for:
#   - Probing optional GPU worker availability (RTX 5070 Ti / WSL2 rapids-singlecell
#     or CUDA PyTorch) without failing on CPU-only hosts.
#   - G2 + G4: Preparing HVG-only float32 manifest payloads and importing GPU
#     worker outputs (PCA / UMAP / Leiden clusters) back into Seurat.
# =============================================================================

#' Detect optional GPU hardware & Python GPU worker packages (Track 2 G4)
#'
#' @param python_bin Path to Python binary (default `Sys.which("python")`).
#' @return list(has_nvidia_gpu, gpu_name, vram_mb, has_rapids, has_torch_cuda, ready)
ts_resolve_gpu_python <- function(python_bin = NULL) {
  if (!is.null(python_bin) && nzchar(python_bin) && file.exists(python_bin)) return(python_bin)
  candidates <- c(
    file.path("python_env_sccoda", "Scripts", "python.exe"),
    file.path("python_env_sccoda", "bin", "python"),
    file.path("..", "..", "python_env_sccoda", "Scripts", "python.exe")
  )
  for (cand in candidates) {
    if (file.exists(cand)) return(normalizePath(cand, winslash = "/", mustWork = FALSE))
  }
  Sys.which("python")
}

ts_detect_gpu_worker <- function(python_bin = NULL,
                                 script_path = "scripts/gpu_worker_rapids.py") {
  python_bin <- ts_resolve_gpu_python(python_bin)
  smi <- tryCatch(
    suppressWarnings(system2("nvidia-smi",
            args = c("--query-gpu=name,memory.total", "--format=csv,noheader,nounits"),
            stdout = TRUE, stderr = TRUE)),
    error = function(e) character(0)
  )
  has_gpu <- length(smi) > 0L && !grepl("not recognized|not found|failed", smi[1L], ignore.case = TRUE)
  gpu_name <- NA_character_
  vram_mb <- NA_real_
  if (has_gpu) {
    parts <- trimws(strsplit(smi[1L], ",")[[1L]])
    if (length(parts) >= 2L) {
      gpu_name <- parts[1L]
      vram_mb <- suppressWarnings(as.numeric(parts[2L]))
    }
  }

  has_rapids <- FALSE
  has_torch_cuda <- FALSE
  if (!file.exists(script_path) && file.exists(file.path("..", "..", script_path))) {
    script_path <- file.path("..", "..", script_path)
  }
  if (nzchar(python_bin) && file.exists(script_path)) {
    py_out <- tryCatch(
      suppressWarnings(system2(python_bin,
              args = c(shQuote(script_path), "--check"),
              stdout = TRUE, stderr = TRUE)),
      error = function(e) character(0)
    )
    if (length(py_out) > 0L) {
      txt <- paste(py_out, collapse = "\n")
      has_rapids <- grepl('"rapids_singlecell": true', txt, fixed = TRUE)
      has_torch_cuda <- grepl('"torch_cuda": true', txt, fixed = TRUE)
    }
  }

  list(
    has_nvidia_gpu = isTRUE(has_gpu),
    gpu_name = gpu_name,
    vram_mb = vram_mb,
    has_rapids = isTRUE(has_rapids),
    has_torch_cuda = isTRUE(has_torch_cuda),
    ready = isTRUE(has_gpu) && (isTRUE(has_rapids) || isTRUE(has_torch_cuda))
  )
}

#' Prepare HVG-only GPU worker payload manifest (Track 2 G2 + G4)
#'
#' Exports only the top `n_hvgs` variable features (fitting 1M x 2,000 float32
#' inside 16 GB VRAM) and writes `manifest.json` for `scripts/gpu_worker_rapids.py`.
#'
#' @param obj Seurat object.
#' @param out_dir Output staging directory.
#' @param assay Assay name (default `"RNA"`).
#' @param layer Layer name (default `"counts"`).
#' @param n_hvgs Maximum HVGs to export (default `2000L`).
#' @return list(manifest_path, hvg_count, n_cells, est_vram_float32_mb)
ts_prepare_gpu_hvg_payload <- function(obj, out_dir = tempfile("gpu_g4_"),
                                       assay = "RNA", layer = "counts",
                                       n_hvgs = 2000L) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  hvgs <- SeuratObject::VariableFeatures(obj, assay = assay)
  if (length(hvgs) == 0L) {
    hvgs <- head(rownames(obj[[assay]]), as.integer(n_hvgs))
  } else {
    hvgs <- head(hvgs, as.integer(n_hvgs))
  }
  n_cells <- ncol(obj)
  est_vram_mb <- round((as.numeric(n_cells) * as.numeric(length(hvgs)) * 4) / (1024^2), 2)

  manifest <- list(
    contract = "biomentat-gpu-worker/v1",
    assay = assay,
    layer = layer,
    n_cells = n_cells,
    n_hvgs = length(hvgs),
    hvgs = hvgs,
    bpcells_dir = obj@misc$bpcells_dir %||% NULL,
    est_vram_float32_mb = est_vram_mb
  )
  m_path <- file.path(out_dir, "manifest.json")
  jsonlite::write_json(manifest, m_path, auto_unbox = TRUE, pretty = TRUE)

  list(
    manifest_path = m_path,
    hvg_count = length(hvgs),
    n_cells = n_cells,
    est_vram_float32_mb = est_vram_mb
  )
}

#' Import GPU worker embeddings/clusters JSON back into R / Seurat (Track 2 G4)
#'
#' @param result_json_path Path to worker output JSON.
#' @param obj Optional Seurat object to attach `pca`, `umap`, `gpu_cluster`.
#' @return list(embeddings, clusters, backend, timings_s) or updated Seurat object.
ts_import_gpu_worker_result <- function(result_json_path, obj = NULL) {
  if (!file.exists(result_json_path)) {
    stop(errorCondition(sprintf("Resultat GPU introuvable : %s", result_json_path), class = "sc_gpu_error"))
  }
  res <- jsonlite::fromJSON(result_json_path, simplifyVector = TRUE)
  if (!is.null(obj) && inherits(obj, "Seurat")) {
    if (!is.null(res$pca)) {
      pc <- as.matrix(res$pca)
      rownames(pc) <- colnames(obj)
      colnames(pc) <- paste0("PC_", seq_len(ncol(pc)))
      obj[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = pc, key = "PC_", assay = "RNA")
    }
    if (!is.null(res$umap)) {
      um <- as.matrix(res$umap)
      rownames(um) <- colnames(obj)
      colnames(um) <- paste0("UMAP_", seq_len(ncol(um)))
      obj[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = um, key = "UMAP_", assay = "RNA")
    }
    if (!is.null(res$clusters)) {
      obj$gpu_cluster <- as.factor(res$clusters)
      obj$seurat_clusters <- obj$gpu_cluster
      SeuratObject::Idents(obj) <- obj$gpu_cluster
    }
    return(obj)
  }
  res
}

#' Run live PyTorch CUDA GPU worker on a Seurat object (Track 2 G3)
#'
#' @param obj Seurat object with counts/data and optional VariableFeatures.
#' @param n_hvgs Maximum HVGs to upload as float32 (default `2000L`).
#' @param n_pcs Number of PCs (default `30L`).
#' @param python_bin Optional Python executable path.
#' @param script_path Path to `gpu_worker_rapids.py`.
#' @return list(obj, timings_s, peak_vram_mb, backend)
ts_run_gpu_worker_seurat <- function(obj, n_hvgs = 2000L, n_pcs = 30L,
                                     python_bin = NULL,
                                     script_path = "scripts/gpu_worker_rapids.py") {
  py <- ts_resolve_gpu_python(python_bin)
  if (!nzchar(py) || !file.exists(script_path)) {
    stop(errorCondition("Worker GPU Python introuvable.", class = "sc_gpu_error"))
  }
  out_dir <- tempfile("gpu_live_")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  prep <- ts_prepare_gpu_hvg_payload(obj, out_dir = out_dir, n_hvgs = n_hvgs)
  m_list <- jsonlite::fromJSON(prep$manifest_path, simplifyVector = FALSE)
  hvgs <- unlist(m_list$hvgs)
  mat <- tryCatch(
    SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")[hvgs, , drop = FALSE],
    error = function(e) SeuratObject::GetAssayData(obj, assay = "RNA", slot = "counts")[hvgs, , drop = FALSE]
  )
  bin_path <- file.path(out_dir, "hvg_matrix.bin")
  con <- file(bin_path, "wb")
  n_c <- ncol(mat)
  chunk_sz <- 50000L
  for (start_c in seq.int(1L, n_c, by = chunk_sz)) {
    end_c <- min(n_c, start_c + chunk_sz - 1L)
    writeBin(as.numeric(as.matrix(mat[, start_c:end_c, drop = FALSE])),
             con, size = 4L, endian = "little")
  }
  close(con)
  m_list$hvg_bin_path <- normalizePath(bin_path, winslash = "/", mustWork = FALSE)
  jsonlite::write_json(m_list, prep$manifest_path, auto_unbox = TRUE, pretty = TRUE)

  out_json <- file.path(out_dir, "gpu_out.json")
  rc <- system2(py, args = c(shQuote(script_path), "--manifest", shQuote(prep$manifest_path),
                             "--out", shQuote(out_json), "--n-pcs", as.character(as.integer(n_pcs))),
                stdout = TRUE, stderr = TRUE)
  status_code <- attr(rc, "status") %||% 0L
  if (!identical(as.integer(status_code), 0L) || !file.exists(out_json)) {
    stop(errorCondition(paste("Echec worker GPU:", paste(rc, collapse = "\n")), class = "sc_gpu_error"))
  }
  res <- ts_import_gpu_worker_result(out_json)
  obj <- ts_import_gpu_worker_result(out_json, obj = obj)
  list(
    obj = obj,
    timings_s = res$timings_s %||% list(),
    peak_vram_mb = res$peak_vram_mb %||% NA_real_,
    backend = res$backend %||% "torch_cuda"
  )
}
