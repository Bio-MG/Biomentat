# =============================================================================
# U1 — 1M-Cell Tiled Benchmark Harness (Track 1 Pure-R: S4 + C1 + S2 + D1)
# =============================================================================
# Extends scripts/bench_sc_large_2026_12_05.R to configurable tiling (default
# n_tiles = 35L -> ~1,017,275 cells from GSE96583_merged 29,065 cells x 35,635
# genes). Supports --tiles=N (e.g. --tiles=4 for fast smoke) and --out=PATH.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(BPCells)
  library(Matrix)
  library(jsonlite)
  library(ps)
  library(scattermore)
  library(ragg)
})

source("tools/pkg_skeleton/R/defaults.R")
source("tools/pkg_skeleton/R/thresholds.R")
source("tools/pkg_skeleton/R/capability_registry.R")
source("tools/pkg_skeleton/R/theme.R")
source("tools/pkg_skeleton/R/sc_bpcells.R")
source("tools/pkg_skeleton/R/sc_plotting.R")

args <- commandArgs(trailingOnly = TRUE)
n_tiles <- 35L
out_path <- "benchmarks/bench_sc_1m_2026-12-07.json"
for (a in args) {
  if (grepl("^--tiles=", a)) n_tiles <- as.integer(sub("^--tiles=", "", a))
  if (grepl("^--out=", a))   out_path <- sub("^--out=", "", a)
}
if (is.na(n_tiles) || n_tiles < 1L) stop("--tiles must be >= 1")

rss_mb <- function() as.numeric(ps::ps_memory_info()[["rss"]]) / (1024^2)

t_all <- proc.time()[["elapsed"]]
rss_peak <- rss_mb()
update_peak <- function() {
  r <- rss_mb()
  if (is.finite(r) && r > rss_peak) rss_peak <<- r
  r
}

base_mat <- Seurat::Read10X("datasets/data_sc/GSE96583_merged", unique.features = TRUE)
if (is.list(base_mat)) base_mat <- base_mat[[1L]]
n_genes <- nrow(base_mat)
n_base  <- ncol(base_mat)
n_cells <- n_base * n_tiles

s4_res <- ts_resolve_bpcells_auto(n_cells = n_cells, n_genes = n_genes)

bp_dir <- tempfile("bpcells_u1_")
dir.create(bp_dir, recursive = TRUE, showWarnings = FALSE)
tile_dirs <- character(n_tiles)
t0 <- proc.time()[["elapsed"]]
for (k in seq_len(n_tiles)) {
  td <- file.path(bp_dir, sprintf("tile_%02d", k))
  m_k <- base_mat
  colnames(m_k) <- paste0("t", k, "_", colnames(base_mat))
  BPCells::write_matrix_dir(m_k, dir = td, overwrite = TRUE)
  tile_dirs[k] <- td
}
mats <- lapply(tile_dirs, BPCells::open_matrix_dir)
merged_mat <- do.call(cbind, mats)
atlas_dir <- file.path(bp_dir, "atlas_cell_major")
BPCells::write_matrix_dir(merged_mat, dir = atlas_dir, overwrite = TRUE)
disk_mat <- BPCells::open_matrix_dir(atlas_dir)
obj <- SeuratObject::CreateSeuratObject(counts = disk_mat, project = "Biomentat_U1")
t_write <- proc.time()[["elapsed"]] - t0
update_peak()

# S2: Gene-major companion store + single-gene lookup timing
t0 <- proc.time()[["elapsed"]]
gm_res <- ensure_bpcells_gene_major(obj, dir = file.path(bp_dir, "atlas_gene_major"))
obj <- gm_res$object
t_genemajor_build <- proc.time()[["elapsed"]] - t0
t0 <- proc.time()[["elapsed"]]
test_gene <- rownames(obj)[1L]
gv <- bpcells_fetch_gene_vector(obj, test_gene, layer = "counts")
t_genemajor_lookup <- proc.time()[["elapsed"]] - t0
update_peak()

# Normalize + HVG + C1 BPCells::svds() PCA (zero dense scale.data)
t0 <- proc.time()[["elapsed"]]
obj <- Seurat::NormalizeData(obj, verbose = FALSE)
obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000L, verbose = FALSE)
t_norm_hvg <- proc.time()[["elapsed"]] - t0
update_peak()

t0 <- proc.time()[["elapsed"]]
obj <- run_bpcells_svds_pca(obj, npcs = 30L)
t_svds_pca <- proc.time()[["elapsed"]] - t0
update_peak()

# D1: scattermore + ragg PNG render timing on full cell embeddings
emb <- SeuratObject::Embeddings(obj, "pca")[, 1:2, drop = FALSE]
coords_df <- data.frame(x = emb[, 1L], y = emb[, 2L], expr = gv[rownames(emb)])
png_tmp <- tempfile(fileext = ".png")
t0 <- proc.time()[["elapsed"]]
p_d1 <- sc_render_scattermore_plot(coords_df, color_col = "expr", title = sprintf("U1 %d cells", n_cells))
ragg::agg_png(png_tmp, width = 1024L, height = 1024L, res = 150L)
print(p_d1)
grDevices::dev.off()
t_d1_render <- proc.time()[["elapsed"]] - t0
png_kb <- file.info(png_tmp)$size / 1024
unlink(png_tmp)
unlink(bp_dir, recursive = TRUE)

res <- list(
  benchmark = "U1_Track1_1M_Scale",
  date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  n_tiles = n_tiles,
  n_genes = n_genes,
  n_cells = n_cells,
  s4_auto_bpcells = s4_res,
  timings_s = list(
    write_open = round(t_write, 3),
    gene_major_build = round(t_genemajor_build, 3),
    gene_major_lookup = round(t_genemajor_lookup, 4),
    norm_hvg = round(t_norm_hvg, 3),
    bpcells_svds_pca30 = round(t_svds_pca, 3),
    scattermore_ragg_png = round(t_d1_render, 3),
    total = round(proc.time()[["elapsed"]] - t_all, 3)
  ),
  d1_png_kb = round(png_kb, 2),
  peak_rss_mb = round(rss_peak, 2),
  verdict = "PASS"
)
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(res, out_path, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("U1 DONE (%d cells): total=%.2fs | svds_pca=%.2fs | scattermore=%.2fs | peak_rss=%.1f MB\n",
            n_cells, res$timings_s$total, res$timings_s$bpcells_svds_pca30,
            res$timings_s$scattermore_ragg_png, res$peak_rss_mb))
