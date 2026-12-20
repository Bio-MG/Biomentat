# Biomentat Onboarding Vignette (EN)

Biomentat (`GPL-3.0`, offline-first via `BIOMENTAT_OFFLINE_STRICT=TRUE`) is a unified R/Shiny workbench for Bulk RNA-seq, Single-Cell, Spatial Omics, and Generic Omics (Proteomics, PTM, Lipidomics, Metabolomics).

## 1. Bulk Counts & Salmon `quant.sf` Input Contract

Use `ts_import_contract_spec()`, `ts_validate_counts_contract()`, `ts_validate_salmon_quant()`, and `ts_validate_salmon_dir()` to validate datasets before import:

- **Counts matrix (`counts_matrix`)**: numeric matrix, unique non-empty gene rownames and sample colnames, no `NA`/non-finite/negative values. Raw integer counts are expected for DESeq2/edgeR; fractional values trigger a warning. Include sample metadata with `sample_id` and `condition` (>= 2 replicates per group).
- **Salmon (`salmon_quant`)**: one subdirectory per sample containing `quant.sf` or `quant.sf.gz` with required columns `Name`, `Length`, `EffectiveLength`, `TPM`, `NumReads` (finite, non-negative, `sum(NumReads) > 0`).
- **Per-sample TSV (`per_sample_tsv`)**: one TSV/CSV (or `.gz`) file per sample with `gene_id` and `count` columns.

```r
spec <- ts_import_contract_spec("salmon_quant")
res  <- ts_validate_salmon_dir("path/to/salmon_outputs")
if (!res$ok) stop(paste(res$errors, collapse = "\n"))
```

## 2. Single-Cell (10x, `.h5ad`, BPCells) + GPU / WebGL2

- Import 10x CellRanger directories, `.h5ad` files (`anndataR`), or on-disk `BPCells` matrices.
- For large datasets (100k–1M+ cells), enable `BPCells` disk backing and WebGL2 embedding rendering.
- Sketch subsampling automatically discloses finite-population 95% bounds, minimum detectable prevalence, and ARI/NMI fidelity metrics via `ts_sketch_fidelity_metrics()` and `ts_sketch_disclosure_badge()`.
- Long-running async jobs (`mirai`) reject stale results via `ts_async_handle_accept()`.

## 3. Spatial Omics (Visium, Xenium, CosMx) & SpatialData Zarr

- Load Visium, Xenium, CosMx, or MERFISH datasets with imaging QC scoring (`SpaceTrooper`-style GLM/MAD metrics).
- Transfer SC annotations to Spatial using rank-based mapping (`RankMap`).
- Export and query **SpatialData OME-NGFF v0.4 Zarr** archives with **DuckDB** spatial bounding-box SQL roundtrips (`ts_export_spatialdata_zarr()`, `ts_duckdb_query_spatialdata()`).

## 4. Generic Omics T9 (Proteomics, PTM, Lipidomics, Metabolomics)

- **Proteomics**: Missingness/MNAR heatmap and imputation shift diagnostics.
- **PTM**: Site-level volcano plot, KSEA kinase-substrate enrichment, and ±7aa sequence motif logo.
- **Lipidomics**: Class × acyl-chain heatmap and offline LION enrichment (`fgsea`).
- **Metabolomics**: MSEA enrichment using open licenses (Reactome / WikiPathways) and `igraph` topology bubble plots. Bring-Your-Own-File GMT/TSV is supported for restricted databases.

## 5. Plugin API (`plugin.json` & `ts_plugin_load_dir()`)

Extend Biomentat without modifying core code by placing a plugin subdirectory containing `plugin.json` and `plugin.R`:

```json
{
  "id": "my_qc_plugin",
  "name": "My QC Plugin",
  "version": "1.0.0",
  "api_version": "1.0.0",
  "domain": "bulk",
  "license": "MIT",
  "network_policy": "offline_strict",
  "entry_file": "plugin.R",
  "entry_fn": "run_my_qc"
}
```

```r
loaded <- ts_plugin_load_dir("path/to/plugins", enforce_offline = TRUE)
ts_plugin_list(loaded$registry)
ts_plugin_capabilities(loaded$registry)
```

All plugins are validated against `TS_CAPABILITY_ENUMS`, isolated inside a child environment of `baseenv()`, and blocked from path traversal (`..`).
