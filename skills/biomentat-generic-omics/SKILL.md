---
name: biomentat-generic-omics
display_name: "Biomentat Generic Omics (T9: Proteomics, Lipidomics, Metabolomics)"
description: "Guide agents through Biomentat T9 generic_omics workflows: biomentat-exchange/v1 UPSTREAM bundle validation, continuous Step-1 NA-preserving preparation, Proteomics MNAR DE and missingness/imputation diagnostics, Lipidomics C x DB heatmaps, PTM-to-protein normalization, and Metabolomics."
version: "1.0.0"
license: "GPL-3.0-or-later"
---

# Biomentat Generic Omics (`T9`) Workflow

Use this skill for non-transcriptomic quantitative omics (Proteomics, PTM/Phosphoproteomics, Lipidomics, Metabolomics) ingested via the `T9 generic_omics` engine.

## 1. Architecture & Canonical Entry Points

- **Pure-R `T9` engine**: `tools/pkg_skeleton/R/generic_omics_t9.R`
- **MNAR classification & DE engine**: `tools/pkg_skeleton/R/bulk_mnar_de.R` (`classify_missingness_regime()`, `run_bulk_mnar_de()`)
- **Handoff & dataset discovery**: `tools/pkg_skeleton/R/biomentat_handoff.R` (`biomentat-exchange/v1`), `tools/pkg_skeleton/R/dataset_directory.R`
- **UI & Import wiring**: `modules/import/mod_import_bulk.R`, `modules/bulk_de/mod_bulk_de_viz.R`, `modules/bulk_de/mod_bulk_de_engine.R`

## 2. Supported UPSTREAM Artifact Profiles (`ts_generic_omics_profiles()`)

- `biomentat-proteomics-v1`
- `biomentat-lipidomics-v1`
- `biomentat-metabolomics-v1`
- `biomentat-generic-omics-v1`

Key validation & ingestion helpers in `tools/pkg_skeleton/R/generic_omics_t9.R`:
- `ts_is_generic_omics_drop(drop_dir)`: Read-only check on `manifest.json` (`data_type == "generic_omics"` or recognized `artifact_profile`).
- `ts_validate_generic_omics_drop(drop_dir)`: Validates `manifest.json`, `intensities.tsv`, metadata, and scale flags (`log_scale`, `value_scale`).
- `ts_read_generic_omics_bundle(drop_dir)`: Loads intensity matrix, sample metadata, and feature metadata into a Bulk-compatible `generic_omics` object.

## 3. Continuous Step-1 Matrix Preparation & Scale Rules

- **Raw/MNAR branch (`shared_rv$filtered_counts`)**: Preserves `NA` missingness structure for downstream MNAR regime classification (`classify_missingness_regime()`) and `run_bulk_mnar_de()`.
- **Visualization-safe branch (`shared_rv$vst_mat`)**: `ts_prepare_generic_viz_matrix(mat, min_present_frac = 0.5)` filters sparse features, applies `log2(x + 1)` if linear intensities (`max > 100`), and produces a finite matrix for PCA/heatmaps.
- **Scale awareness**: When comparing raw linear `filtered_counts` against `log2`-transformed `vst_mat`, align linear values via `log2(x + 1)` before overlay diagnostics.

## 4. Modality-Specific Analytics & Diagnostics

### Proteomics & PTM
- **Missingness Regime (`bulk_mnar_de.R`)**: `classify_missingness_regime(mat, groups, mnar_p_cutoff = 0.05)` partitions features into `complete`, `MAR`, and `MNAR` via group-wise missingness enrichment + intensity shift.
- **MNAR Missingness Scatter**: `ts_plot_mnar_missingness(mat, groups, mnar_p_cutoff = 0.05)` (`generic_omics_t9.R`).
- **Missingness Heatmap & Imputation Diagnostic (`generic_omics_t9.R`)**: `ts_plot_missingness_heatmap()` (`ComplexHeatmap` binary observation/missingness heatmap with regime annotation) and `ts_plot_imputation_diagnostic()` (`ggplot2` pre/post-imputation density & mean-shift diagnostic).
- **MNAR Differential Expression**: `run_bulk_mnar_de()` handles left-censored / Perseus-style missingness in proteomics.
- **PTM-to-Protein Normalization**: `ts_ptm_normalize_to_protein(ptm_mat, protein_mat, ptm_meta, log_scale = TRUE)` subtracts matched total-protein abundance from PTM site log-intensities.

### Lipidomics (`F-16`)
- **Lipid Species Parsing**: `ts_parse_lipid_species(ids)` extracts headgroup class, total acyl carbons (`C`), and total double bonds (`DB`) from shorthand notation (e.g., `PC(34:1)`, `TG 52:2`).
- **Chain Length × Double-Bond Heatmap**: `ts_plot_lipid_chain_heatmap(de_df, feature_meta = NULL, ...)` visualizes `log2FC` / significance patterns across `(C, DB)` structural grids.

### Metabolomics & Subcellular Localization
- **Subcellular Localization (`bulk_mnar_de.R`)**: `assign_subcellular_localization()` and `test_subcellular_translocation()` for spatial proteomics / organelle profiling.
- **Offline Pathway Enrichment**: Use local BYO GMT files (Reactome `CC BY 4.0`, WikiPathways `CC0`) with `fgsea` / `bulk_gene_sets.R`; never bundle restricted KEGG/PhosphoSitePlus dumps.
