# Figure Captions — Biomentat v1.7.0 Preprint

> **Baseline:** `HEAD c7ff166` · `R 4.6.2` · `Bioconductor 3.24` · `Seurat 6.0.1` · **`684`** pinned `renv.lock` packages · **`901`** cataloged outputs (`309` Plots/Tables, `202` Exports, avg maturity `4.18/7`) · **`20`** MCP tools · **`40`** contracts / **`27`** freeze suites.
> **Test note:** Latest `O40 N=6` sharded BILAN (`2026-12-26 17:46`, `elapsed_s=639`) covered **`515/515`** test files (**`27,147 PASS`**, `0` error, `13` skip, `7` `fail=1` isolated: `0` production regressions — `1` shard noise `48/48 PASS`, `5` pin-drifts & `1` missing 3 `.tr_plain()` keys from `589fde8`). Static guards: `check_conventions.R` `0/0`, `check_duplication.R` `0/0`.

---

### Figure 1 (`V1`) — Four-layer offline-strict architecture
**Files:** `paper/figures/fig1_architecture.svg`, `paper/figures/fig1_architecture.png` (also `.github/assets/biomentat_architecture.png`)

Four-layer architecture of **Biomentat v1.7.0**: **(Layer 1)** multi-omics input support spanning Bulk RNA-seq (`DESeq2`, `edgeR`, `limma`), Single-Cell (`10x`, `h5ad`, disk-backed `BPCells`), Spatial (`Visium`, `Visium HD`, `Xenium`), Generic Omics `T9` (proteomics MNAR/MAR, PTM/phosphoproteomics, lipidomics, metabolomics), and BYO-Parquet perturbation signatures (`P2.1`); **(Layer 2)** pure-R computational core (`tools/pkg_skeleton/R/`), disk-backed `BPCells` scaling, opt-in PyTorch CUDA GPU worker, pinned `renv.lock` (`684` packages), `BIOMENTAT_OFFLINE_STRICT=TRUE`, and `40` contracts / `27` freeze suites; **(Layer 3)** 3-persona adaptive Shiny shell (`P1.1`), Cross-Omics Hub (`tab_cross_omics`), Pre-Sequencing Clinic (`P1.2`), WebGL2 (`94.67 fps` at `1M` points), OpenSeadragon pyramidal viewing, and local Bio-AI Co-Pilot (`P2.2`); and **(Layer 4)** reproducible deliverables including self-contained HTML/PDF reports (`reports/*.Rmd`), SHA-256 checkpoints, declarative batch CLI (`BK-13`), confined MCP server (`20` tools), and OME-NGFF Zarr + DuckDB exports. Generated reproducibly by `tools/generate_preprint_figures.R`.

---

### Figure 2 (`V2`) — Live application 4-panel screenshot strip
**Files:** `paper/figures/fig2_live_app_strip.png` (also `.github/assets/biomentat_live_strip.png`; animated README loop: `.github/assets/biomentat_demo.gif`)

2×2 composite of live headless screenshots captured from **Biomentat v1.7.0** running locally (`BIOMENTAT_OFFLINE_STRICT=TRUE`, `1440×900` English desktop viewport) using built-in offline demo datasets: **(a)** Cross-Omics Hub (`tab_cross_omics`, Wave 2 IA reform) showing live session status bar and unified cards for Concordance, Study Cart, Multi-Block/Meta-Analysis, and Drug & Perturb / Guided Decision Tree; **(b)** Bulk RNA-seq interactive Plotly WebGL2 volcano plot (`GSE164073` Human Cornea SARS-CoV-2, `2,000` genes × `6` samples, `196` significant DE genes in `CoV2 vs mock`); **(c)** Single-Cell transcriptomics interactive Plotly UMAP (`GSE96583` Human PBMC IFN-beta, `400` cells × `1,500` genes, `5` Louvain clusters); and **(d)** Spatial transcriptomics interactive Visium tissue map (`stxBrain` Mouse Brain Anterior, `400` spots × `1,500` genes, `7` BANKSY-lite spatial clusters overlaid on tissue background). Composed reproducibly by `tools/compose_live_visuals.py`.

---

### Figure 3 (`V4`) — Scaling, GPU acceleration, and real multi-omics throughput
**Files:** `paper/figures/fig3_scaling_performance.svg`, `paper/figures/fig3_scaling_performance.png`

Reproducible benchmark summary generated directly from `benchmarks/*.json` (`R 4.6.2`, `Seurat 6.0.1`, `BPCells`, RTX 5070 Ti): **(A)** Memory efficiency at million-cell scale on `1,306,127` neurons (`27,998` genes), where disk-backed `BPCells` achieves **4,533.91 MB (4.43 GB)** peak RSS—**61.5×** lower than estimated dense RAM (`279.00 GB` decimal / `272.46 GiB`) and **9.2×** lower than estimated sparse RAM (`41.85 GB` decimal / `40.87 GiB`), alongside `1,017,275` cells at **2,158.79 MB (2.11 GB)** peak RSS; **(B)** 1M-cell compute time comparing pure-R CPU `BPCells` PCA30 (`619.85 s`) against RTX 5070 Ti CUDA GPU full pipelines reading an 8.0 GB NVMe binary (`41.86 s`, **14.8×** full speedup, **886.7×** PCA30 speedup) or resident in VRAM (`36.72 s`), with WebGL2 pan/zoom rendering at **94.67 fps** (`10.2 ms` median frame time) for `1,000,000` points; **(C)** end-to-end multi-omics case studies for Human Skin Multi-Omics (`7,563` SC + `112,551` Xenium + `39,376` Bulk; `16.29 s`, `961.84 MB` RSS) and Mouse Brain Visium HD 16 µm (`98,917` spots + `25,000`-spot GPU + `CellChatDB.mouse`; `16.91 s`, `2,039.69 MB` RSS).

---

### Figure 4 (`V5`) — Cross-language numerical parity and ecosystem capability matrix
**Files:** `paper/figures/fig4_parity_and_sota.svg`, `paper/figures/fig4_parity_and_sota.png`

**(A)** Cross-language numerical verification (`benchmarks/bench_external_parity_2026-12-08.json`) showing exact golden-reference agreement (`54/54`), `DESeq2 1.54.0` vs. `PyDESeq2 0.7.0` (`|r| = 1.0000`, significant-gene Jaccard `0.9915` across `17,780` genes on `GSE52778`), `DESeq2` vs. `edgeR 5.0.0` (`|r| = 0.9994`) and `limma 4.0.0` (`|r| = 0.9859`), `decoupleR 2.17.0` vs. `decoupler-py 2.3.1` (`r = 1.0000` for both ULM and MLM), and `Seurat 6.0.1` vs. `Scanpy 1.12.4` clustering agreement (`ARI = 0.6017` across `961` common PBMC cells, reflecting expected graph/Leiden implementation variance). **(B)** Feature-scope matrix comparing Biomentat against representative multi-omics platforms (`Galaxy`, `iSEE`, `Vitessce`, `NASQAR2`, `CellPilot`, `OmicVerse`) across eight capabilities.

---

### Supplementary Interactive Showcase (`V6`) — Frozen HTML Showcase & Export Type Report
**Files:** `docs_site/index.html`, `docs_site/biomentat_export_type_report.html`

Server-free, static interactive HTML showcase built deterministically by `tools/build_showcase_html.R` from Biomentat's built-in offline demo datasets: **(1)** Overview & Cross-Omics Hub with vector architecture/benchmark figures, **(2)** interactive WebGL2 Single-Cell UMAP and filterable marker table (`GSE96583` PBMC subset), **(3)** interactive WebGL2 Bulk RNA-seq volcano plot and filterable DE table (`GSE164073` cornea subset) plus `T9` generic-omics overview, **(4)** interactive Spatial Visium tissue domain map (`stxBrain` subset), and **(5)** an embedded real reproducible HTML report rendered from `reports/bulk_report_template.Rmd`.
