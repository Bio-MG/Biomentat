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
ts_detect_gpu_worker <- function(python_bin = Sys.which("python"),
                                 script_path = "scripts/gpu_worker_rapids.py") {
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
    if (!is.null(res$umap)) {
      um <- as.matrix(res$umap)
      rownames(um) <- colnames(obj)
      colnames(um) <- paste0("UMAP_", seq_len(ncol(um)))
      obj[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = um, key = "UMAP_", assay = "RNA")
    }
    if (!is.null(res$clusters)) {
      obj$gpu_cluster <- as.factor(res$clusters)
    }
    return(obj)
  }
  res
}
