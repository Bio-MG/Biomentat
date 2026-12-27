# Real-Dataset Validation Checklist — SOTA Wave 1 / Wave 1B Views

> **Status:** Ready for real-dataset GUI smoke & biological verification  
> **Baseline:** `main` after Wave 1B UI wiring (follows commit `0406396`)  
> **Location:** `QC/REAL_DATASET_VALIDATION_CHECKLIST.md` (tracked; `docs/` is gitignored under `O5`)

Use this checklist when launching Biomentat (`tools/launch_dev_drive.R --visible`) on **real omics datasets**. For each view, check rendering, interactivity, export, edge-case behavior, and FR/EN `i18n` labels.

---

## 0. Pre-Flight Setup

- [ ] Launch Biomentat on the latest `main` commit (`$env:LC_ALL = "French_France.65001"` on Windows PowerShell 5.1).
- [ ] Confirm `http://127.0.0.1:<port>/` returns `HTTP 200` and `tools/_drive/ready.json` matches the active PID.
- [ ] Toggle language **FR → EN → FR** once after loading each dataset and confirm zero raw/missing labels or console errors.
- [ ] Verify no browser DevTools console errors and no Shiny red error boxes appear on any tab.

---

## 1. Recommended Real-Dataset Matrix

| Modality | Suggested Dataset Shape | Used For |
| --- | --- | --- |
| **Single-Cell RNA-seq** | Seurat object (≥ 500 cells, ≥ 2 samples/donors or perturbation groups, normalized `data` + `counts`, `pca` + `umap`) | `SC-01..11, SC-15..17` |
| **Spatial Transcriptomics** | Visium / Xenium / CosMx object (`x`/`y` coords, ≥ 200 spots/cells, clusters/niches, optional H&E + FOV column) | `SP-01..14`, `AM-SP-06,08,10,13,14,16`, `A-SP-12` |
| **Bulk RNA-seq DE** | Expression matrix + DE table (`log2FC`, `padj`/`FDR`, ≥ 2 conditions, ≥ 2 contrasts, optional enrichment terms) | `BE-01..04`, `AM-BE-04..07,09` |
| **Proteomics / Lipidomics** | Abundance matrix (missing values allowed for imputation QC; sample groups; optional lipid names & MS/MS-like contrast intensities) | `PM-02,03,04,14`, `AM-PM-01..05,08,13..18` |
| **Cross-Omics / Hub** | ≥ 2 omics layers loaded + saved/modified workflow params | `AM-AI-08,09,13`, `A-AI-06` |

---

## 2. Single-Cell Views (`modules/sc/mod_sc_qc.R` & SC helpers)

Source files: `sc_stier_views.R`, `sc_stier_ext.R`, `sc_stier_wave1b.R`

| ID | View / Feature | Expected Input | Render | FR/EN | Notes / Pass Criteria |
| --- | --- | --- | :---: | :---: | --- |
| `SC-01` | Co-expression Blend Plot | 2 numeric genes + 2D UMAP/tSNE | [ ] | [ ] | Dual-color legend legible; empty/missing gene handled gracefully |
| `SC-03` | Top Highest-Expressed Genes QC | `counts` matrix | [ ] | [ ] | Top 20 genes ordered descending; mitochondrial/ribosomal genes visible |
| `SC-04` | HVG Mean–Variance Plot | `data` (or `counts`) ≥ 10 genes | [ ] | [ ] | Top 10 variable features labeled without severe overlap |
| `SC-06` | PCA Elbow Plot | `pca` reduction with `Stdev` | [ ] | [ ] | Monotonic curve; clear message when PCA not yet run |
| `SC-08` | Milo-style Beeswarm Plot | Neighborhood logFC + cell type | [ ] | [ ] | Non-zero spread across cell types; color distinguishes significant DA |
| `SC-02` | Expression Tracks | Comma-separated genes + clusters | [ ] | [ ] | Respects `Max cellules` subsample; dark theme toggle applies |
| `SC-05` | PCA Dim Heatmap | `pca` `Loadings` matrix | [ ] | [ ] | Adjust `Nombre de composantes` & `Top gènes` updates cleanly |
| `SC-07` | Cell-to-Cell Scatter | 2 selected cell IDs + `log1p` toggle | [ ] | [ ] | `log1p` updates axes/correlation immediately |
| `SC-15` | Cluster Label Centroids + Dark Theme | 2D `umap`/`tsne`/`pca` + clusters | [ ] | [ ] | Labels sit near cluster centroids; `Thème sombre` legible |
| `SC-09` | Mixscape Perturbation Density | Metadata group col + control label (e.g. `NT`) | [ ] | [ ] | Plots control / `NP` / `KO` densities + threshold line; falls back cleanly if custom control label absent |
| `SC-10` | Energy Distance Heatmap | Reduction embedding + group column (≥ 2 groups) | [ ] | [ ] | Symmetric matrix with `0.00` diagonal; readable rotated x-labels |
| `SC-11` | PAGA Cluster Connectivity Graph | 2D embedding + cluster labels + `k` slider | [ ] | [ ] | Edge widths scale with normalized connectivity; changing `k` updates graph |
| `SC-16` | Adaptive ColumnDataPlot | Any two `meta.data` columns (`X`, `Y`) | [ ] | [ ] | Auto-switches between **scatter** (num/num), **violin+box** (cat/num), and **proportion tile** (cat/cat) |
| `SC-17` | OncoPrint (Expression z-score Proxy) | Gene list + expression matrix | [ ] | [ ] | Waterfall order (genes & samples); clearly titled as z-score proxy (`AMP > 1.8`, `DEL < -1.8`) |

---

## 3. Spatial Transcriptomics Views (`modules/spatial/mod_spatial_viz.R` & Spatial helpers)

Source files: `spatial_views_ext.R`, `spatial_stier_core.R`, `spatial_stier_ext.R`, `spatial_stier_wave1b.R`

| ID | View / Feature | Expected Input | Render | FR/EN | Export | Notes / Pass Criteria |
| --- | --- | --- | :---: | :---: | :---: | --- |
| `AM-SP-06` | Voronoi Tessellation | `x`/`y` coords + fill col | [ ] | [ ] | — | Polygons clip cleanly; no degenerate overlap errors |
| `AM-SP-08` | Proximity / Neighborhood | `x`/`y` coords + group col | [ ] | [ ] | — | Distance distribution matches expected tissue niches |
| `AM-SP-10` | Hexbin Density | `x`/`y` coords + `bins` numeric | [ ] | [ ] | — | Bin count updates smoothly across 5–100 |
| `AM-SP-13` | Multi-Sample Spatial Grid | Coords + value col + sample col | [ ] | [ ] | — | Facets cleanly for 1 or multiple samples |
| `AM-SP-14` | Composite Signature Score | ≥ 2 numeric cols | [ ] | [ ] | — | Z-score composite displays coherent spatial gradient |
| `AM-SP-16` | `check_spe` Diagnostics | Spatial object metadata | [ ] | [ ] | — | Flags missing coords / zero-count spots accurately |
| `SP-01` | Auto-Density Mode | Coords + threshold (`Points ↔ Densité`) | [ ] | [ ] | — | Switches automatically when `nrow > threshold` |
| `SP-03` | Concentric ROI Infiltration | Coords + selected ROI (or default center) | [ ] | [ ] | — | Shows density decay/peak across radial bins |
| `SP-04` | Obs-Set Treemap | ≥ 1 categorical column | [ ] | [ ] | — | Proportional rectangles labeled legibly |
| `SP-12` | FOV Outlier Strip | Numeric QC cols + optional `fov` + z-thresh | [ ] | [ ] | — | Flags extreme FOVs above robust z-score cutoff |
| `SP-02` | Cell & Nucleus Boundaries | Coords + mode (`both`/`filled`/`outlined`) + radii | [ ] | [ ] | — | Subsamples > 1500 points cleanly; ratio slider works |
| `SP-05` | obsSets Boolean Evaluator | `AND`/`OR`/`NOT` + IDs (or default quadrants) | [ ] | [ ] | — | Counts and `%` match expected set algebra |
| `SP-07` | URL-Safe View Bookmark | Current spatial UI state | [ ] | [ ] | [ ] | Encode → copy/edit → Decode round-trips identically |
| `SP-11` | Intensity Histogram | Numeric values + linear/`log10` + window thresholds | [ ] | [ ] | — | Rejects `wlow > whigh` and `<= 0` in `log10` with clear message |
| `SP-06` | `coordinationSpace` Link Matrix | Checkboxes (`zoom`, `gene`, `selection`, `layer`) | [ ] | [ ] | — | Live summary reflects exact toggled keys |
| `SP-08` | 2D Affine Coordinate System | `raw` / `um_scaled` / `rotated_90` + scale factor | [ ] | [ ] | — | Transformed `x`/`y` ranges update accurately |
| `SP-09` | Typed 4-Layer Stack | Layer selector + `Visible` + `Opacity` | [ ] | [ ] | — | Preserves `images`/`labels`/`points`/`shapes` z-order |
| `SP-10` | Tri-Mode Layout State | `mixed` / `spatial` / `embedding` | [ ] | [ ] | — | Width percentages sum to 100% in every mode |
| `SP-13` | Cell-to-ROI Convex Hulls | ≥ 3 coords + group column | [ ] | [ ] | — | Hull polygons wrap each group cleanly |
| `SP-14` | Vector SVG Export | Active ROI hull plot | [ ] | [ ] | [ ] | Downloaded `.svg` opens crisply in browser/Inkscape, > 0 bytes |

---

## 4. Bulk RNA-seq, Proteomics & Lipidomics (`modules/bulk_de/mod_bulk_de_viz.R` & helpers)

Source files: `bulk_pca_glimma.R`, `bulk_stier_ext.R`, `proteomics_qc_stats.R`, `perseus_gnps_views.R`, `lipidomics_core.R`

| ID | View / Feature | Expected Input | Render | FR/EN | Notes / Pass Criteria |
| --- | --- | --- | :---: | :---: | --- |
| `AM-BE-04..07,09` | MDS scree, contrast switcher, linked DE, PC loadings, covariate heatmap | Bulk matrix + design + ≥ 2 contrasts | [ ] | [ ] | Switching contrast updates DE/plot; covariate heatmap matches metadata |
| `BE-01` | Bulk Parallel Coordinates | Expression matrix + sample groups | [ ] | [ ] | Lines grouped/colored properly without clipping |
| `BE-02` | Bulk Feature-Space PCA | Gene × sample matrix | [ ] | [ ] | Explained variance percentages displayed |
| `BE-03` | Enrichment Word Cloud | Term + score/padj table | [ ] | [ ] | Top enriched terms legible and weighted |
| `BE-04` | Reordered Heatmap Matrix | Numeric matrix | [ ] | [ ] | Row/column ordering stable and deterministic |
| `AM-PM-01..05,08` | Power, CI, residuals, detection rate, overlap, CV QC | Proteomics abundance matrix + groups | [ ] | [ ] | Handles `NA` values without crashing; CV distribution realistic |
| `PM-02` | Perseus-style Volcano | `log2FC` + `-log10(p)` + curve params | [ ] | [ ] | Threshold curve separates hits cleanly |
| `PM-03` | Downshift Imputation Histogram | Intensity matrix with `NA` | [ ] | [ ] | Observed vs imputed distributions clearly distinguished |
| `PM-04` | GNPS2 Mirror Cosine Plot | 2 contrasts (`query` vs `ref`) + `top_n` | [ ] | [ ] | Cosine score matches mirror symmetry; check zero pre-existing warnings regression |
| `PM-14` | Multi-Scatter Matrix | Sample intensities (≥ 3 samples) | [ ] | [ ] | Pairwise correlations displayed cleanly |
| `AM-PM-13..18` | Lipidomics structural LSEA, trend, parser, trait-cor, LION-PCA | Lipid species names (`PC 34:1`, etc.) + abundances | [ ] | [ ] | Parses real lipid nomenclature; trend/PCA plots render |

---

## 5. Cross-Omics & MCP Router (`modules/session/mod_cross_omics_hub.R` & MCP)

Source files: `cross_omics_ai_views.R`, MCP tools 21–23

| ID | View / Feature | Expected Input | Render | FR/EN | Notes / Pass Criteria |
| --- | --- | --- | :---: | :---: | --- |
| `AM-AI-08` | Pathway Node Grid | Cross-omics pathway matrix | [ ] | [ ] | Nodes aligned and readable across layers |
| `AM-AI-09` | Quantile Clipping | Skewed numeric matrix | [ ] | [ ] | Outliers clipped symmetrically without distorting median |
| `AM-AI-13` | Workflow Diff | Two parameter lists/runs | [ ] | [ ] | Reports added / removed / changed / unchanged counts accurately |
| `A-AI-06` | MCP Dynamic Router | Tool call via local MCP server | [ ] | [ ] | Routes tool call cleanly with structured JSON |
| `A-SP-12` | MCP Spatial Viewer State | Spatial view state query/update | [ ] | [ ] | Reflects active layer/coords/bookmark accurately |

---

## 6. Issues & Follow-Ups Log

Record any real-dataset bugs, slow renders (> 5 s), missing translations, or visual polish items below:

| Date | Dataset | View ID | Symptom | Severity (Blocker / Major / Minor) | Fix Commit |
| --- | --- | --- | --- | --- | --- |
| _TBD_ | | | | | |

---

*Signed off by:* ____________________ &nbsp;&nbsp; *Date:* ____________ &nbsp;&nbsp; *Commit tested:* ____________
