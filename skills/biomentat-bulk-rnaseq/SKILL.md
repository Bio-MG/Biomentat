---
name: biomentat-bulk-rnaseq
display_name: "Biomentat Bulk RNA-seq Workflow"
description: "Guide agents through Biomentat Bulk RNA-seq (Steps 0-7): import, gene mapping, filtering/VST/batch QC, DESeq2/edgeR/limma-voom/dream DE, pathways/GSVA, WGCNA, survival, PCSF network, and reproducible Rmd/R-script exports."
version: "1.0.0"
license: "GPL-3.0-or-later"
---

# Biomentat Bulk RNA-seq Workflow

Use this skill when driving, inspecting, or generating reproducible Bulk RNA-seq analyses in Biomentat.

## 1. Architecture & Canonical Entry Points

- **Parent router & step map**: `modules/bulk/mod_bulk.R` (`.BULK_TAB_STEP_MAP`)
- **Import & `biomentat-exchange/v1` validation**: `modules/import/mod_import_bulk.R`, `tools/pkg_skeleton/R/bulk_import_engine.R`, `tools/pkg_skeleton/R/biomentat_handoff.R`
- **Pure-R domain engines** (`tools/pkg_skeleton/R/`):
  - Filtering, normalization, batch QC: `bulk_helpers.R`, `bulk_batch_metrics.R`, `bulk_batch_qc.R`, `batch_correction.R`
  - Differential expression & DTU: `modules/bulk_de/mod_bulk_de.R`, `modules/bulk_de/mod_bulk_de_engine.R`, `bulk_dtu.R`, `bulk_mnar_de.R`
  - Pathways, signatures & GSVA: `pathway_helpers.R`, `bulk_gene_sets.R`, `bulk_gsva.R`, `bulk_signatures.R` (includes 12-perturbagen CMap `score_cmap_connectivity()`)
  - Downstream modules: `bulk_wgcna.R`, `bulk_survival.R`, `bulk_pattern.R`, `dose_response.R`, `bulk_network.R` (PCSF)
  - Multi-dataset merge & comparison: `bulk_merge.R`, `bulk_multi.R`, `bulk_multi_compare.R`, `bulk_meta_analysis.R`
  - Reproducible code & report generation: `bulk_report_engine.R`, `reproducible_code_drawer.R`, `report_bundle.R`
- **Report template**: `reports/bulk_report_template.Rmd` via `modules/bulk/mod_bulk_report.R`

## 2. Step-by-Step Pipeline (`Steps 0–7`)

| Step | UI Panel (`bulk-acc_bulk`) | Purpose & Outputs |
|---|---|---|
| **0. Mapping & Import** | `panel_mapping` | Load counts + metadata (`raw_counts`, integer/95% check), map IDs (`ensembl`/`symbol`/`entrez`), detect organism (`GRCh38`/`GRCm39`). |
| **1. QC & Filtering** | `panel_filter` | Filter low-count genes, compute VST/normalized matrix (`shared_rv$vst_mat`), PCA, sample-distance/batch QC (`plot_bulk_batch_scree`). |
| **2. Design & Contrasts** | `panel_de` | Select `condition_col`, covariates (confounding check), run `DESeq2`, `edgeR`, `limma-voom`, or `dream` (multi-method consensus + Venn/UpSet + DTU). |
| **3. Pathways & CMap** | `panel_pathways` | Run ORA (`clusterProfiler`), GSEA (`fgsea`), GSVA (`bulk_gsva.R`), and CMap connectivity (`score_cmap_connectivity()`). |
| **4a–4e. Signatures & Models** | `panel_signatures`, `panel_wgcna`, `panel_survival`, `panel_pattern`, `panel_dose` | Cell signatures, WGCNA co-expression (in `mirai` daemon), KM/Cox survival, temporal/pattern clustering, dose-response `tPOD`. |
| **5. PCSF Interactome** | `panel_network` | Steiner forest network (`bulk_network.R`) with base-graphics network plot and node/QC tables. |
| **6b–6c. Multi-Dataset** | `panel_merge`, `panel_multi_compare` | Merge or cross-compare independent Bulk studies and run meta-analysis. |
| **7. Deliverables** | `panel_report` | Render HTML/Word/PDF report (`reports/bulk_report_template.Rmd`), export standalone R script `.zip` (`counts_raw.rds` + `metadata.rds`), Methods `.md`, attrition `.csv`, and Quarto audit `.qmd`. |

## 3. `shared_rv` & State Contracts

- Shared reactive containers are defined in `tools/pkg_skeleton/R/state.R` and accessed in pure-R via `state_get()` / `state_set()` (convention `C17`).
- Key Bulk slots: `filtered_counts`, `vst_mat`, `mapping_applied`, `contrasts`, `active_contrast`, `active_condition_col`, `all_contrasts_summary`, `multimethod_de`, `pathway_results`, `pathway_scores`, `signature_scores`, `wgcna_power`, `wgcna_modules`, `survival_km`, `survival_cox`, `pattern_result`, `dose_result`, `network_result`.
- **Anti-staleness rule**: Replacing `global_data$bulk_obj` MUST bump `global_data$bulk_obj_epoch` so downstream `shared_rv` outputs are purged (`bulk_purge_shared_results()`).

## 4. Guardrails

- **Biological replicate floor & confounding**: Enforce replicate checks and warn/block collinear `condition_col` vs `covariate_col` designs (`check_design_confounding()`).
- **WGCNA under Windows**: Never call `WGCNA::enableWGCNAThreads()` (forbidden by `C11`); heavy WGCNA runs use `mirai` daemons.
- **Standalone reproducibility**: `modules/bulk/mod_bulk_report.R` (`dl_r_script`) bundles the exact parameters into an executable script with input `.rds` files; `ts_drive_export_audit_qmd()` exports the MCP/drive execution log to `.qmd`.
