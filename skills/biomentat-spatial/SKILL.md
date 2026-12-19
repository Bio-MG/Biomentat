---
name: biomentat-spatial
display_name: "Biomentat Spatial Transcriptomics Workflow"
description: "Guide agents through Biomentat Spatial Transcriptomics: Visium/Visium HD/Xenium/CosMx/MERSCOPE/Slide-seq ingestion, BANKSY clustering, RCTD/STdeconvolve deconvolution, Voyager Moran's I, hoodscanR niches, VoltRon/ProTIGY registration, OpenSeadragon pyramids, and multi-sample Rmd reporting."
version: "1.0.0"
license: "GPL-3.0-or-later"
---

# Biomentat Spatial Transcriptomics Workflow

Use this skill when working with spatial transcriptomics datasets, multi-slice registration, pyramidal image viewing, and spatial reporting in Biomentat.

## 1. Architecture & Canonical Entry Points

- **Parent router & async caching**: `modules/spatial/mod_spatial.R`
- **Import & HD/pyramidal ingestion**: `modules/import/mod_import_spatial.R`, `tools/pkg_skeleton/R/spatial_io.R`, `tools/pkg_skeleton/R/spatial_hd_ingest.R`
- **Pure-R spatial engines** (`tools/pkg_skeleton/R/`):
  - QC & Getis-Ord Gi* hotspots: `modules/spatial/mod_spatial_qc.R`, `spatial_stats.R`
  - Clustering & BANKSY spatial domains: `modules/spatial/mod_spatial_cluster.R`, `spatial_banksy.R`
  - Deconvolution & reference transfer: `modules/spatial/deconv/mod_spatial_deconv.R`, `spatial_deconv_prep.R`, `spatial_deconv_tasks.R`, `spatial_reference.R`, `spatial_phenotype_transfer.R`
  - Spatial autocorrelation & niches: `modules/spatial/mod_spatial_niche.R`, `spatial_niche.R` (`Voyager` Moran's I, `hoodscanR`, Ripley's L, neighborhood enrichment)
  - Ligand-receptor spatial pairs: `modules/spatial/mod_spatial_lr.R`
  - Multi-slice alignment & layered stacks: `spatial_voltron_protigy.R`, `spatial_multi.R`, `spatial_milo.R`
  - Visualization & ROI lasso: `modules/spatial/mod_spatial_viz.R`, `modules/spatial/mod_spatial_viz_roi.R`, `spatial_plotting.R`, `spatial_bin_lasso.R`
- **Report templates & snapshot**: `reports/spatial_report_template.Rmd`, `reports/spatial_report_dataset_child.Rmd`, `modules/spatial/mod_spatial_report.R`, `tools/pkg_skeleton/R/spatial_report.R`

## 2. Supported Platforms & Pyramidal Imaging

- **Platforms (`spatial_hd_ingest.R`, `spatial_io.R`)**: 10x Visium, Visium HD (`aggregate_visium_hd_bins()`, `apply_visium_hd_bin_pooling()`), 10x Xenium, NanoString CosMx, Vizgen MERSCOPE (`read_merscope_merfish()`, `load_spatial_merscope()`), and Slide-seq.
- **OME-NGFF Zarr & OpenSeadragon (`spatial_hd_ingest.R`)**: `read_ome_ngff_metadata()`, `build_openseadragon_tile_config()`, and `ts_osd_render_tile_png()` power pyramidal histology/fluorescence viewing alongside the interactive A/B curtain (`mod_spatial_viz.R`).

## 3. Core Analytical Pipeline

1. **Spatial QC & Hotspots (`mod_spatial_qc.R`)**: Spot/cell QC distributions, metadata table, and Getis-Ord Gi* spatial hotspot detection (`hotspot_result`).
2. **Spatial Clustering (`mod_spatial_cluster.R`, `spatial_banksy.R`)**: Neighborhood-augmented `BANKSY` domain clustering alongside Seurat spatial clustering and cluster marker detection.
3. **Deconvolution (`modules/spatial/deconv/`)**: `RCTD` (`TS_RCTD_TIMEOUT_MS = 40 min`) and reference-free `STdeconvolve` cell-type proportion inference and co-localization matrices.
4. **Spatial Autocorrelation & Niche Analysis (`mod_spatial_niche.R`, `spatial_niche.R`)**:
   - **Moran's I & `Voyager`**: Global and local spatial autocorrelation (`voyager_result`).
   - **Cell Neighborhoods (`hoodscanR`)**: Co-localization and spatial entropy (`hoodscan_result`).
   - **Ripley & Enrichment**: Point-pattern clustering (`ripley_result`) and cell-type neighborhood enrichment (`enrichment_result`).
5. **Spatial Ligand-Receptor (`mod_spatial_lr.R`)**: Spot-level L-R co-expression scores and permutation z-scores (`lr_result`).
6. **Multi-Sample & VoltRon/ProTIGY (`spatial_voltron_protigy.R`, `mod_spatial_multi.R`)**:
   - Affine slice registration (`ts_spatial_estimate_affine()`, `ts_spatial_apply_affine()`, `ts_spatial_register_slices()`).
   - Multi-layer `ProTIGY` stacks (`ts_protigy_create_stack()`, `ts_protigy_add_layer()`, `ts_protigy_cross_layer_corr()`).
   - Cross-sample embedding integration, `spatial_milo`, and differential composition testing.

## 4. Reporting Contract & Freeze Rules

- `build_spatial_report_dataset()` in `tools/pkg_skeleton/R/spatial_report.R` MUST keep its exact 8 top-level keys (`test-spatial-report.R`).
- All R chunks inside `reports/spatial_report_dataset_child.Rmd` MUST remain **anonymous** (` ```{r, ...} `) so multi-dataset child knitr expansion never collides on chunk labels.
- Long tasks (`RCTD`, `BANKSY`, label transfer) run via `mirai` daemons with timeout ceilings defined in `tools/pkg_skeleton/R/defaults.R`.
