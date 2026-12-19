---
name: biomentat-single-cell
display_name: "Biomentat Single-Cell RNA-seq Workflow"
description: "Guide agents through Biomentat Single-Cell RNA-seq: BPCells disk-backed & CUDA GPU acceleration, QC/doublets/ambient RNA, SingleR/MapQuery annotation, pseudobulk anti-pseudoreplication DE, Milo/scCODA DA, CellChat/LIANA/NicheNet, Slingshot/Velocity, WebGL2 rendering, and Consolidated 4F reporting."
version: "1.0.0"
license: "GPL-3.0-or-later"
---

# Biomentat Single-Cell RNA-seq Workflow

Use this skill for high-scale Single-Cell RNA-seq (up to `1M+` cells) in Biomentat with strict statistical guardrails.

## 1. Architecture & Canonical Entry Points

- **Parent router**: `modules/sc/mod_sc.R`
- **State contract**: `create_sc_shared_state()`, `sc_purge_shared_results()` (`tools/pkg_skeleton/R/state.R`, `sc_state.R`)
- **Pure-R engines** (`tools/pkg_skeleton/R/`):
  - Disk-backed & GPU: `sc_bpcells.R`, `sc_gpu_worker.R`, `sc_zarr_anndata_store.R`, `sc_duckdb_query.R`, `sc_webgl_scatter.R`
  - QC & Preprocessing: `sc_qc_doublets.R` (`TS_SC_QC_DOUBLET_SCORE_CUTOFF = 0.25`, `TS_SC_QC_MAX_CONTAMINATION = 0.20`), `sc_qc_report.R`, `sc_pipeline.R`
  - Annotation & Markers: `modules/sc/mod_sc_annotation.R`, `modules/sc/mod_sc_markers.R`, `sc_population_rarity.R`
  - Pseudobulk & Differential Abundance: `modules/sc/mod_sc_pseudobulk.R`, `sc_abundance_design.R`, `sc_abundance_milo.R`, `sc_abundance_sccoda.R`, `sc_abundance_cross_views.R`
  - Cell-Cell Communication: `sc_communication.R`, `sc_communication_engine.R`, `sc_communication_views.R`, `modules/sc/mod_sc_communication_nichenet.R`
  - Trajectory & Velocity: `sc_trajectory.R`, `sc_velocity.R`, `sc_spatial_regulon.R`
  - Consolidated 4F Report & Export: `modules/sc/mod_sc_report_consolidated.R`, `reports/sc_report_template.Rmd`, `sc_export.R`

## 2. Scale, Disk & GPU Execution

- **BPCells disk-backed storage (`sc_bpcells.R`)**: Keeps 100k–1.3M+ cell matrices out-of-core on disk; use `SketchData` presets (`TS_SKETCH_FAST = 5000L` to `TS_SKETCH_HIGH = 100000L` in `tools/pkg_skeleton/R/defaults.R`).
- **CUDA GPU Worker (`sc_gpu_worker.R`)**: Opt-in Python/CUDA worker (`ts_detect_gpu_worker()`, `ts_prepare_gpu_hvg_payload()`, `ts_run_gpu_worker_seurat()`, `ts_import_gpu_worker_result()`) for fast normalization, PCA30, exact kNN, k-means, and 2D embedding.
- **S3 Chunked Store & DuckDB (`sc_zarr_anndata_store.R`, `sc_duckdb_query.R`)**: Query `.parquet`, `.zarr`, or `.h5ad` observation metadata with SQL pushdown (`transcripto_query_s3_store` MCP tool).
- **WebGL2 Scatter (`sc_webgl_scatter.R`)**: `ts_encode_scatter_binary()` + `ts_build_scatter_quadtree()` + `ts_query_scatter_lod()` for interactive 1M-cell rendering (`sc_select_scatter_renderer()`).

## 3. Core Scientific Modules & Anti-Pseudoreplication Guardrails

1. **QC, Doublets & Ambient RNA (`mod_sc_qc.R`, `sc_qc_doublets.R`)**: Defaults pinned in `defaults.R` (`min_genes = 100`, `max_genes = 8000`, `max_pct_mt = 20`, `pca_dims = 20`). Supports `SoupX` / `celda` ambient decontamination and cell-cycle scoring (`sc_cell_cycle_scores()`).
2. **Annotation (`mod_sc_annotation.R`)**: `SingleR` automated reference annotation and Seurat `MapQuery` (`predicted.*` metadata + score plots).
3. **Pseudobulk DE (`mod_sc_pseudobulk.R`)**: Aggregates counts by `(sample_id, cluster)` before calling Bulk DE engines — **never** runs cell-level Wilcoxon tests across replicates for condition-level inference (anti-pseudoreplication contract).
4. **Differential Abundance (`mod_sc_da_design.R`, `mod_sc_da_milo.R`, `mod_sc_da_sccoda.R`, `mod_sc_da_cross.R`)**: Sample-level design validation followed by `Milo` neighborhood DA, `scCODA` compositional DA, and cross-method concordance.
5. **Cell-Cell Communication (`mod_sc_communication.R`, `mod_sc_communication_nichenet.R`)**: `CellChat`, `LIANA`, and `NicheNet` ligand-receptor signaling, condition comparison, centrality roles, and alluvial/circle/heatmap views.
6. **Trajectory & Velocity (`mod_sc_trajectory.R`, `mod_sc_velocity.R`)**: `Slingshot` pseudotime + trajectory DE (`traj_de_result`) and RNA velocity vector fields.

## 4. Consolidated 4F Report (`sc_report_template.Rmd`)

- `reports/sc_report_template.Rmd` renders **frozen pre-computed state only** (never re-runs `run_milo_da()`, `run_sccoda_da()`, `FindAllMarkers()`, `testNhoods()`, or `run_bulk_de_dispatch()` inside `.Rmd` chunks).
- Always preserve the two French statistical disclaimers and the pinned YAML params (`velocity_result`, `communication_result`, `da_design_result`, `da_milo_result`, `da_sccoda_result`).
