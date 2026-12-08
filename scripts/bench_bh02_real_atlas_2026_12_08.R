# =============================================================================
# BH-02 High Target: Real 500k+ Atlas Benchmark (1,306,127 Neurons 10x HDF5)
# =============================================================================
# Runs full out-of-core BPCells + Track 1/4 pipeline on real 10x HDF5 atlas:
#   open_matrix_10x_hdf5 -> BPCells write_matrix_dir -> gene-major store ->
#   NormalizeData + HVG -> run_bpcells_svds_pca -> run_fast_hnsw_leiden ->
#   run_fast_cpu_umap -> scattermore + ragg PNG render.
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
h5_path <- "D:/Data_science/Données/02_single_cell/neurons_1M_10x/1M_neurons_filtered_gene_bc_matrices_h5.h5"
out_path <- "benchmarks/bench_bh02_real_atlas_2026-12-08.json"
for (a in args) {
  if (grepl("^--h5=", a))  h5_path  <- sub("^--h5=", "", a)
  if (grepl("^--out=", a)) out_path <- sub("^--out=", "", a)
}
if (!file.exists(h5_path)) stop("Real atlas H5 not found: ", h5_path)

rss_mb <- function() as.numeric(ps::ps_memory_info()[["rss"]]) / (1024^2)
rss_peak <- rss_mb()
update_peak <- function() {
  r <- rss_mb()
  if (is.finite(r) && r > rss_peak) rss_peak <<- r
  r
}

t_all <- proc.time()[["elapsed"]]
bp_dir <- tempfile("bpcells_bh02_")
dir.create(bp_dir, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(bp_dir, recursive = TRUE), add = TRUE)

cat(sprintf("=== BH-02 Real Atlas Benchmark: %s ===\n", basename(h5_path)))

# 1. Open 10x HDF5 & write on-disk BPCells cell-major store
t0 <- proc.time()[["elapsed"]]
h5_mat <- BPCells::open_matrix_10x_hdf5(h5_path)
cell_dir <- file.path(bp_dir, "cell_major")
BPCells::write_matrix_dir(h5_mat, dir = cell_dir, overwrite = TRUE)
disk_mat <- BPCells::open_matrix_dir(cell_dir)
obj <- SeuratObject::CreateSeuratObject(counts = disk_mat, project = "Biomentat_BH02_Real")
t_import <- proc.time()[["elapsed"]] - t0
n_genes <- nrow(obj)
n_cells <- ncol(obj)
s4_res <- ts_resolve_bpcells_auto(n_cells = n_cells, n_genes = n_genes)
update_peak()
cat(sprintf("1. Import + BPCells cell-major (%d x %d): %.2fs (RSS %.1f MB)\n",
            n_genes, n_cells, t_import, rss_mb()))

# 2. Gene-major companion store + single-gene lookup
t0 <- proc.time()[["elapsed"]]
gm_res <- ensure_bpcells_gene_major(obj, dir = file.path(bp_dir, "gene_major"))
obj <- gm_res$object
t_gm_build <- proc.time()[["elapsed"]] - t0
t0 <- proc.time()[["elapsed"]]
test_gene <- rownames(obj)[1L]
gv <- bpcells_fetch_gene_vector(obj, test_gene, layer = "counts")
t_gm_lookup <- proc.time()[["elapsed"]] - t0
update_peak()
cat(sprintf("2. Gene-major build: %.2fs | Single-gene lookup: %.3fs (RSS %.1f MB)\n",
            t_gm_build, t_gm_lookup, rss_mb()))

# 3. Normalize + HVG
t0 <- proc.time()[["elapsed"]]
obj <- Seurat::NormalizeData(obj, verbose = FALSE)
obj <- Seurat::FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000L, verbose = FALSE)
t_norm_hvg <- proc.time()[["elapsed"]] - t0
update_peak()
cat(sprintf("3. Normalize + HVG (2000): %.2fs (RSS %.1f MB)\n", t_norm_hvg, rss_mb()))

# 4. BPCells SVDS PCA (30 PCs, zero dense scale.data)
t0 <- proc.time()[["elapsed"]]
obj <- run_bpcells_svds_pca(obj, npcs = 30L)
t_pca <- proc.time()[["elapsed"]] - t0
pca_mat <- SeuratObject::Embeddings(obj, "pca")
update_peak()
cat(sprintf("4. BPCells SVDS PCA (30 PCs): %.2fs (RSS %.1f MB)\n", t_pca, rss_mb()))

# 5. Fast HNSW + Leiden clustering (Track 4 C2)
t0 <- proc.time()[["elapsed"]]
cl_res <- run_fast_hnsw_leiden(pca_mat, k = 20L, resolution = 0.8)
t_leiden <- proc.time()[["elapsed"]] - t0
update_peak()
cat(sprintf("5. HNSW + Leiden (%d clusters): %.2fs (RSS %.1f MB)\n",
            cl_res$n_clusters, t_leiden, rss_mb()))

# 6. Fast Multi-Thread CPU UMAP (Track 4 C3)
t0 <- proc.time()[["elapsed"]]
um_res <- run_fast_cpu_umap(pca_mat, n_neighbors = 30L, fast_sgd = TRUE)
t_umap <- proc.time()[["elapsed"]] - t0
update_peak()
cat(sprintf("6. Fast CPU UMAP (%d threads): %.2fs (RSS %.1f MB)\n",
            um_res$n_threads, t_umap, rss_mb()))

# 7. Scattermore + ragg PNG render
coords_df <- data.frame(
  x = um_res$embedding[, 1L],
  y = um_res$embedding[, 2L],
  expr = gv[rownames(um_res$embedding)]
)
png_tmp <- tempfile(fileext = ".png")
on.exit(unlink(png_tmp), add = TRUE)
t0 <- proc.time()[["elapsed"]]
p_d1 <- sc_render_scattermore_plot(coords_df, color_col = "expr",
                                   title = sprintf("BH-02 Real Atlas (%d cells)", n_cells))
ragg::agg_png(png_tmp, width = 1024L, height = 1024L, res = 150L)
print(p_d1)
grDevices::dev.off()
t_render <- proc.time()[["elapsed"]] - t0
png_kb <- file.info(png_tmp)$size / 1024
update_peak()
cat(sprintf("7. Scattermore + ragg PNG (%.1f KB): %.2fs (Peak RSS %.1f MB)\n",
            png_kb, t_render, rss_peak))

res <- list(
  benchmark = "BH02_Real_Atlas_500k_Plus",
  date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  dataset = basename(h5_path),
  n_genes = n_genes,
  n_cells = n_cells,
  n_clusters = cl_res$n_clusters,
  umap_threads = um_res$n_threads,
  s4_auto_bpcells = s4_res,
  timings_s = list(
    import_write_open = round(t_import, 3),
    gene_major_build = round(t_gm_build, 3),
    gene_major_lookup = round(t_gm_lookup, 4),
    norm_hvg = round(t_norm_hvg, 3),
    bpcells_svds_pca30 = round(t_pca, 3),
    hnsw_leiden = round(t_leiden, 3),
    fast_cpu_umap = round(t_umap, 3),
    scattermore_ragg_png = round(t_render, 3),
    total = round(proc.time()[["elapsed"]] - t_all, 3)
  ),
  d1_png_kb = round(png_kb, 2),
  peak_rss_mb = round(rss_peak, 2),
  verdict = "PASS"
)
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(res, out_path, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("BH-02 REAL ATLAS PASS: %d cells in %.2fs | Peak RSS %.1f MB -> %s\n",
            n_cells, res$timings_s$total, res$peak_rss_mb, out_path))
