# Biomentat

A modular, **local-first** R/Shiny platform for guided exploration and analysis of bulk RNA-seq, single-cell RNA-seq, and spatial transcriptomics data.

[![R](https://img.shields.io/badge/language-R-blue.svg)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

**Languages:** [English](#english) · [Français](#français)

**Status:** `v1.8.0 / v2.0-ready` — offline-strict (`BIOMENTAT_OFFLINE_STRICT=TRUE` by default) local multi-omics platform on **`R 4.6.2` / Bioconductor `3.24`** (`684` locked packages in `renv.lock`), covering single-cell RNA-seq, bulk RNA-seq, and spatial transcriptomics, plus the v2.0 pillars: **3-Persona Shell** (`Guided` / `Expert` / `Reviewer`), **Pre-Sequencing Clinic**, **In-Silico Perturbation & Drug Repurposing** (BYO-Parquet + `decoupleR`), **100% Local Bio-AI Co-Pilot** (`Ollama`/`LM Studio` loopback-only + MCP read-only + human approval gate), **Docker `R 4.6.2` / GHCR**, and **Desktop Tauri v2 + Offline Seed**. The application window displays **"Biomentat v1.8.0"**.
> Some advanced analyses rely on optional dependencies, GitHub packages, or a dedicated Python environment. Check the Installation section before running a workflow.

## Visual overview

![Biomentat animated walkthrough](.github/assets/biomentat_demo.gif)

*4-panel live application strip (`Cross-Omics Hub`, `Bulk RNA-seq`, `Single-Cell`, `Spatial Visium`) running offline on built-in demo datasets:*

![Biomentat 4-panel live strip](.github/assets/biomentat_live_strip.png)

*Four-layer offline-strict architecture (`R 4.6.2`, `Bioconductor 3.24`, `Seurat 6.0.1`, `684` pinned packages):*

![Biomentat architecture diagram](.github/assets/biomentat_architecture.png)

> **Interactive HTML Showcase (no R server required):** open [`docs_site/index.html`](docs_site/index.html) (plus the real generated report [`docs_site/biomentat_export_type_report.html`](docs_site/biomentat_export_type_report.html)). Vector & 300-dpi preprint figures live in [`paper/figures/`](paper/figures/), backed by [`paper/preprint_facts.json`](paper/preprint_facts.json).

---

# English

## Table of contents

- [Why Biomentat?](#why-biomentat)
- [Quick start](#quick-start)
- [Supported workflows](#supported-workflows)
- [Application navigation](#application-navigation)
- [Key capabilities](#key-capabilities) — [Single-cell](#single-cell-rna-seq) · [Bulk RNA-seq](#bulk-rna-seq) · [Spatial](#spatial-transcriptomics)
- [Architecture](#architecture)
- [Local MCP server & agent control (optional)](#local-mcp-server-agent-control-optional)
- [Installation](#installation)
- [Typical workflows](#typical-workflows)
- [Experimental metadata (condition / replicate)](#experimental-metadata-condition--replicate)
- [Working with large datasets](#working-with-large-datasets)
- [Reproducibility and scientific use](#reproducibility-and-scientific-use)
- [Software quality](#software-quality)
- [Roadmap](#roadmap)
- [Contributing](#contributing) · [Getting help](#getting-help) · [License](#license)

## Quick start

1. **Clone & restore the environment**: `git clone https://github.com/Bio-MG/Biomentat.git`, then `renv::restore()` from the project root (see [Installation](#installation)).
2. **Launch**: `shiny::runApp()` from the root (or **Run App** on `app.R` in RStudio — open `biomentat.Rproj` to activate renv).
3. **Try without personal data**: each import domain (Single-Cell, Bulk, Spatial) ships an **offline demo dataset** (embedded `.rda`); the structured **dataset discovery** (4-column tables, text/validity filters, folders persisted in `dataset_dirs.json`) helps locate compatible folders.
4. **First pipeline**: domain tab → the **1-click auto pipeline** panel at the top of the accordion (Bulk: 6 opt-in steps; Single-Cell: opt-in optional steps); the step-by-step guided mode remains fully available.
5. **Built-in help**: system sidebar → built-in help; agent control (optional, local) goes through the `biomentat-drive` MCP server (see [Local MCP server](#local-mcp-server-agent-control-optional)).

**Status:** `v1.8.0 / v2.0-ready` — offline-strict (`BIOMENTAT_OFFLINE_STRICT=TRUE` by default) local multi-omics platform on **`R 4.6.2` / Bioconductor `3.24`** (`684` locked packages in `renv.lock`), covering single-cell RNA-seq, bulk RNA-seq, and spatial transcriptomics, plus the v2.0 pillars: **3-Persona Shell** (`Guided` / `Expert` / `Reviewer`), **Pre-Sequencing Clinic**, **In-Silico Perturbation & Drug Repurposing** (BYO-Parquet + `decoupleR`), **100% Local Bio-AI Co-Pilot** (`Ollama`/`LM Studio` loopback-only + MCP read-only + human approval gate), **Docker `R 4.6.2` / GHCR**, and **Desktop Tauri v2 + Offline Seed**. The application window displays **"Biomentat v1.8.0"**.
> Some advanced analyses rely on optional dependencies, GitHub packages, or a dedicated Python environment. Check the Installation section before running a workflow.

## Why Biomentat?

Biomentat is designed for iterative transcriptomic data exploration by biologists and bioinformaticians. It combines guided user interfaces, proactive validation messages, interactive visualizations, and reproducible reporting, all while maintaining strict user control over local data.

The application prioritizes:
- **Local-first execution**: Data remains on your workstation, ensuring privacy and control.
- **Progressive guidance**: Intuitive workflows for non-experts, without hiding critical analytical parameters from advanced users.
- **Scalability**: Memory-aware strategies (e.g., Seurat 6.0.1 sketching, BPCells disk-backed matrices) to handle large single-cell and spatial datasets on standard hardware.
- **Scientific rigor**: Built-in experimental-design safeguards for bulk differential expression and transparent, exportable analytical steps.
- **Traceability**: Provenance produced at each analysis step and compiled at report time (never reconstructed after the fact), with frozen result contracts covered by freeze tests.

*Language*: Fully bilingual French / English interface (sidebar switch). Live switching via shiny.i18n; French strings are the translation keys.

## Supported workflows

Biomentat provides dedicated, modular environments for three primary transcriptomic domains:
1. **Single-cell RNA-seq**: From raw 10x or matrix imports to clustering, annotation, marker discovery, and pathway analysis — plus RNA velocity, cell-cell communication, differential abundance (Milo/scCODA), and the consolidated report.
2. **Bulk RNA-seq**: From raw count matrices and metadata to differential expression, multi-contrast comparison, and functional enrichment — plus per-sample pathway scores, WGCNA, survival, profile clustering, dose-response, PCSF network, and multi-dataset management.
3. **Spatial transcriptomics**: From Visium/Xenium/CosMx/Slide-seq imports to spatial clustering, deconvolution, multi-sample integration, and niche analysis.

## Application navigation

| Tab / area | Role |
| :--- | :--- |
| Import Data | Load Single-Cell, Bulk RNA, or Spatial files, or from the **public source (GEO)** (last entry of the menu). **Structured dataset discovery**: 4-column tables, text/validity filters, persisted folders (`dataset_dirs.json`), **1-click demos** (offline `.rda`) in the SC/Bulk/Spatial imports; KPI cards + log in GEO. ID-mapping reminder + native "Go to ID mapping" jump button in the Single-Cell/Bulk/GEO imports. |
| Analyse Single-Cell | Five parent sections: **Preparation** (mapping, 1-click auto pipeline, guided pipeline, registered SC datasets — multi-dataset), **Analysis** (annotation, population rarity, visualization, markers, correlation, pathways), **Dynamics** (trajectory, RNA velocity, cell–cell communication), **Cell abundance** (pseudobulk; inner tabs: A. design — B. Milo/scCODA — C. cross-views), **Deliverables** (reports/exports). |
| Analyse Bulk RNA | Full-length accordion: **1-click auto pipeline**, 0. ID mapping, 1. Bulk pipeline — QC & filtering (PCA / sample QC / ComBat-seq batch QC tabs), 2. Design & contrasts, 3. Pathway enrichment, advanced panels **4a–4e** (4a cell signatures, 4b WGCNA, 4c survival, 4d profile clustering, 4e dose–response), **5. PCSF network**, **6a–6c multi-dataset** (6a registered datasets, 6b dataset merge, 6c multi-dataset comparison — shortcut in the left sidebar), **7. Deliverables — Report & R Script**; **Previous / Next** navigation bar. |
| Analyse Spatial | Sidebar container: numbered accordion steps on the left (one step open at a time), results on the right; dataset and daemon status always visible in the sidebar. Spatial pipeline, QC, clustering, deconvolution, visualization, multi-sample integration, niches, report/export. |
| Pre-Seq (Pre-Sequencing Clinic) | Pure-R statistical power simulator (Bulk NB, SC pseudobulk, Spatial FOV), pre-experiment design CSV audit (confounding, imbalance), and FR/EN grant justification export (ANR/ERC/NIH). |
| Drug & Perturb | In-silico perturbation & drug repurposing: BYO-Parquet connectivity/inversion scoring (`duckdb` + `nanoparquet`, no bundled proprietary database) and exploratory TF propagation via `decoupleR`. |
| System sidebar | Language switch, **3-Persona switcher** (`Guided` / `Expert` / `Reviewer` read-only lock), memory usage, RAM cleanup, memory/upload limits, loaded objects status, session save/load, built-in help, and **100% Local Bio-AI Co-Pilot** — off by default (`enable_bio_ai_toggle` switch; opt-in `BIOMENTAT_ENABLE_BIO_AI=true`): `Ollama`/`LM Studio` loopback-only, MCP read-only, human `dry_run` approval gate, explicit consent before any external provider and blocked under offline-strict mode (`1b81127`). |

**Mutualized pipeline paradigm:** in all three domains, the **1-click automatic pipeline** is the first accordion panel (0.), announced by a paradigm badge at the top of each sidebar ("auto available" / "guided mode" / "async auto"). The step-by-step guided mode remains fully available; both paradigms share the same computations and the same state.

**Display mode { Full | Specialized }:** a selector (default "Specialized") limits the display to the essential panels of each domain; "Full" restores every panel. Purely presentational (CSS masking): no computation or state change, and no effect on agent control.

> Note: the **"Public source (GEO)"** entry is a data source, not a fourth modality. It accepts compatible `series_matrix.txt` files as local import as well as accession-based fetching; it is not an offline-only viewer.

## Key capabilities

### Single-cell RNA-seq
- **Flexible import**: Supports 10x directories, `.rds`, `.h5`, `.h5ad`, and `.loom` formats, preserving `orig.ident` for multi-sample workflows. **Multi-sample diagnostics**: gene-loss summary at merge time, replicate-aberration detection, robust `.h5ad` fallback (sparse CSC/CSR matrices).
- **Gene identifier mapping**: Optional, robust conversion of Ensembl/Entrez IDs to gene symbols prior to analysis.
> Gene ID mapping depends on species, annotation version, and input ID quality. Unresolved, ambiguous, or duplicated IDs must be checked before biological interpretation; always keep original IDs in your exports.
- **Standard pipeline**: QC, normalization, highly variable feature selection, PCA, neighbor graph construction, clustering, UMAP, and optional t-SNE. Available as a **1-click automatic pipeline** (panel 0: optional ID mapping, QC, normalization/PCA/clustering/UMAP, t-SNE, then optional steps SingleR annotation, markers, gene correlation, ORA on top markers, trajectory, population rarity) or panel-by-panel in guided mode. The auto pipeline runs asynchronously (ExtendedTask/mirai), and so does the guided mode.
> The Single-Cell interface groups its panels into five parent sections (Preparation / Analysis / Dynamics / Cell abundance / Deliverables). RNA velocity, cell–cell communication, and differential abundance require specific prerequisites and remain outside the automatic pipeline.
- **Doublets & ambient RNA (QC)**: doublet detection via `scDblFinder` (calling runs once, the score cutoff only drives filtering with strict exclusion of called doublet cells) and opt-in ambient-RNA decontamination via `SoupX` (with droplet matrix `tod_mat`) or `celda` (`decontX`, classed error `sc_ambient_package_missing` if no usable engine is installed).
- **Batch correction**: integration of choice — `none` (default), Harmony, rPCA, or CCA (`IntegrateLayers`) — **applied only upon explicit user selection**, with a check that at least 2 samples/batches are present before application.

#### Multi-sample single-cell

The Single-Cell workflow is natively multi-sample (e.g. Control vs Treatment, Day 0 vs Day 10 — each sample is handled as a distinct entity, like the Spatial module):

- **Batched import**: multiple 10x folders, `.rds`, or `.h5` files can be imported in one session (Options A and B of the Single-Cell import). Each import becomes a distinct sample (`orig.ident`); as soon as ≥ 2 samples are loaded, a summary overview (sample, cells, genes, condition/batch when detectable) provides immediate visual confirmation that samples are recognized as distinct entities.
- **Batch correction**: **on explicit selection** in the pipeline (default: no integration) — select "Harmony", "rPCA", or "CCA" as the pipeline reduction method; the app then verifies that at least 2 samples/batches are present before applying the integration on sample identity (`orig.ident`). Nothing is applied automatically.
- **Downstream compatibility**: pseudobulk, Milo, and scCODA leverage sample identity to avoid pseudoreplication (the replication unit is the sample, never the cell — see the experimental-design validation in "Cell abundance").
- **Registered SC datasets (multi-dataset)**: multiple named single-cell datasets coexist in the same session (container capacity: 20 datasets, 32 GB RAM budget) — separate analyses with shared (mode 1) or distinct (mode 2) parameters — to run several treatments in parallel without re-importing.

- **Memory-aware scaling**: Seurat 6.0.1 sketch workflows (`SketchData` with LeverageScore, `ProjectData`), BPCells-aware handling, targeted feature scaling, and stratified subsampling for costly exploratory tasks.
- **Annotation & exploration**: Automatic cell-type annotation via SingleR (celldex references), marker discovery (`FindAllMarkers`, accelerated via `presto::wilcoxauc` when available), gene correlation, pathway analysis, and diverse visualizations (embeddings, feature plots, violins, dot plots, heatmaps, ridge/stacked views).
- **Performance & UX**: adaptive stratified UMAP budget (25,000 / 50,000 cells depending on dataset size), WebGL plots (`scattergl`) for large embeddings, Previous/Next navigation bar with 🔒 badges (locked steps), q1–q99 quantile clipping on color views.
- **Population rarity (panel 2b)**: descriptive, single-condition reading of annotated-population rarity (shares and counts per sample) — no cross-condition comparison, which goes through the "Cell abundance" DA gate.
- **RNA velocity**: strict import of pre-prepared velocity data (spliced/unspliced matrices and compatible results/vectors) aligned to the Seurat object. The app performs multi-state consistency checks, provides phase-portrait and vector visualizations, and exports PNG/PDF/CSV. It visualizes validated results without silently re-computing a velocity model. scVelo inference is available as an **explicit opt-in** (dedicated banner) — the only velocity-computation path, never part of the automatic pipeline. Disk-based dataset picker and optional cell barcode-suffix stripping.
- **Cell–cell communication (panel 8b)**: import of external results (CellChat table / object, CellPhoneDB means+p-values, aggregated LIANA ranks) **or native in-app computation** through built-in engines (pinned CellChat engine; LIANA engine on aggregated ranks — no reconstituted scores). Canonical 12-field table, exact identity matching, QC, exploratory views (dotplot, pathway heatmap, circular network), descriptive centrality (sender / receiver / mediator signaling roles), filters with provenance, CCC run management (rename, delete). **Pure-consumer** context views (no recomputation): spatial context, trajectory context, velocity context, in-silico perturbation.
- **Differential abundance (panels 8c–8f)**:
> Prerequisite: differential abundance analyses require metadata identifying the biological replication unit (e.g. sample_id, donor_id, patient_id) and an experimental condition. A cell cluster alone is not a biological replicate.
  - Experimental-design validation that **blocks pseudoreplication** (cells are never treated as biological replicates; hard floors on replicates per condition, cells per sample, etc.).
  - Milo (neighbourhood DA, seed recorded, graphSpatialFDR).
  - scCODA (sample-level compositional DA via explicit Python environment; pure-R convergence diagnostics on ESS / R-hat / divergences).
  - Cross-views (descriptive concordance categories between Milo & scCODA; no composite p-value).
- **Trajectory**: exploratory kNN-graph pseudotime **plus optional Slingshot lineage inference** (when the package is available). Hard cell-count ceiling.
- **Pseudobulk** utilities and a **consolidated Single-Cell report** (compiler of canonical state + provenance only — never re-executes analyses; HTML autonomous, export bundle with manifest, faithful tables, reproducible R script, sessionInfo).
- Provenance is recorded for every analysis step that feeds a report; sections lacking provenance are rejected by the validator.
- *Scientific note*: the default trajectory remains the lightweight graph pseudotime; Slingshot is offered as an optional engine when installed. Doublet detection (`scDblFinder`), opt-in ambient-RNA decontamination (`SoupX` / `celda` `decontX`), and opt-in cell-cycle scoring/regression (`CellCycleScoring` + `ScaleData` on `CC.Difference` or `S.Score`/`G2M.Score`, excluding SCTransform) are integrated into the single-cell workflow.

### Bulk RNA-seq
> For DESeq2, edgeR, and limma-voom, provide raw gene-level counts, ideally integer or integer-like, from a quantification tool compatible with count-based analysis. Do not use TPM, FPKM, CPM, log-counts, or batch-corrected matrices as input for differential expression. The import now detects TPM/FPKM (or non-integer) matrices and raises a warning banner before any analysis.

- **Smart import**: Handles merged raw count matrices or per-sample count files, with automated metadata alignment and gene duplicate resolution; **generic omics mode** (proteomics, metabolomics, lipidomics, methylation) and **pre-computed DE tables** (`log2FC` / `P-value`) as direct input.
- **GEO support**: Offline parsing of GEO `series_matrix.txt` files without requiring network access or `GEOquery`.
- **Exploratory QC**: Filtering, variance-stabilizing transformation (VST), PCA, scree plots, and sample-correlation heatmaps.
- **Differential expression**: Workflows powered by DESeq2, edgeR, and limma-voom, plus a **modern limma** engine for paired or blocked designs (intra-block correlation via `duplicateCorrelation` + sample quality weights via `voomWithQualityWeights`), a fourth **`mnar`** engine (MNAR/MAR-type missing values, inspired by PolySTest), and a **dream** engine (variancePartition) for mixed models with random effects — available only when the required versions are installed (explicit guard: `lme4 < 2.0.0` **or** `variancePartition >= 1.38.0`; the shipped `renv.lock` pins `lme4 2.0-6` / `variancePartition 1.36.3`, so **`dream` remains disabled there**), with automatic pairing-column detection (manual override available); the optional `treat.lfc` threshold applies to limma-voom — the `dream` engine explicitly rejects it.
> DESeq2, edgeR, and limma-voom are provided as distinct engines. Comparing them is useful for exploring robustness, but results must be interpreted with a clearly documented design, filters, normalization factors, and contrasts.
- **Design safeguards**: Proactive checks for confounding covariates, missing covariate values that invalidate the model, and covariates with only one observed level.
- **Contrast management**: Standard, user-defined, and pairwise contrasts, alongside multi-method comparison and rank-consensus exploration.
- **Batch correction**: optional ComBat-seq ("Batch QC" tab of step 1) on the declared batch.
- **Bulk auto pipeline**: the automatic pipeline's pathway enrichment iterates over **all** declared contrasts, with **six opt-in steps** (PCA, ssGSEA scores, WGCNA, profile clustering, PCSF network, report); the **Bulk Pipeline Résumé** displays WGCNA, cell signatures, and the contrast mini-matrix; the **Bulk import Résumé** carries a persistent counts ↔ metadata concordance badge.
- **Per-sample pathway scores (4a. Cell signatures)**: GSVA, ssGSEA, PLAGE, and z-score over Hallmark, PROGENy, DoRothEA, or local RDS gene sets — relative scores, interpreted within-sample.
- **WGCNA co-expression network (4b)**: safe mode over the declared samples, with a dedicated batch-QC view.
- **Survival & clinical association (4c)**: Kaplan-Meier and Cox matched to the available clinical metadata.
- **Profile clustering (4d)**: kmeans on per-gene z-scores, declared k between 2 and 12, seed recorded.
- **Dose-response / time-course (4e)**: per-gene `drm` fitting (`drc` package), EC50, strictly positive doses.
- **PCSF network (5)**: interactome derived from Reactome pathways via a Prize-Collecting Steiner Forest heuristic — a relay is a predicted pathway co-member, **not** a measured PPI interaction.
- **"Packs" ecosystem (local gene & palette libraries)**: read-only scan of local packs (`manifest.json`, directory overridable via `TRANSCRIPTO_PACKS_DIR`); local GMT libraries run through `clusterProfiler::enricher()` (mouse orthology via `babelgene`); an inter-library **Convergence** tab (global BH recomputed over the post-cutoff union of tests + Jaccard grouping, with an explicit methodological caveat); pack hex palettes (`<pack>::<palette>`) injected into the Bulk/SC/Spatial selectors with displayed attribution and license; **opt-in Cloud Enrichr** (disabled by default — banner and explicit consent required).
- **Transcript usage differential (DTU)**: `edgeR::diffSpliceDGE` tests (Simes/F) over a `tx2gene` table, volcano + isoform-switch plots, offline `tx2gene` generator (`org.Hs.eg.db` / `org.Mm.eg.db` / `TxDb` / GTF).
- **Offline CMAP/L1000 connectivity**: comparison of a signature against embedded references, without network access.
- **Multi-block integration (DIABLO/mixOmics, NEMO fallback) & horizontal multi-study meta-analysis** (Stouffer / Fisher / maxP / minP), plus **subcellular localization** of signatures.
- **Coupled ORAs**: enrichment of genes driving PCA axes and k-means clusters, with global BH correction; **numeric design collinearity** detected (`|cor| > 0.90`) before fitting; **q1–q99 clipping** of intensities on Bulk DE heatmaps.
- **Enrichment network**: interactive network view (igraph/plotly) of enriched pathways, available in both bulk **and** single-cell modules.
- **Multi-dataset**: registration of named bulk datasets (import, pseudobulk, merge), multi-dataset comparison (shared-scale volcanos, DEG overlap, direction concordance), and dataset merge (exact gene intersection, optional ComBat-seq with batch = dataset of origin).
- **Visualization & enrichment**: Volcano plots, MA plots, heatmaps, multi-contrast Venn/UpSet comparisons, and ORA/GSEA pathway analysis — plus a **directional ORA** (limma `goana`/`kegga`) testing the Up/Down direction **per pathway** over the full DE table (mandatory declared background, per-pathway limma barcodeplot).
- *Scientific note*: Pathway analysis results should be interpreted in the context of the chosen background universe and identifier mapping. Multi-method rank consensus is an exploratory aid, not a formal meta-analysis.

### Spatial transcriptomics
- **Broad import support**: Visium, Visium HD (supported layouts, optional 2×2 / 4×4 super-bin pooling), Xenium, CosMx, Slide-seq, and **MERSCOPE/MERFISH**, subject to standard file-layout compatibility.
- **Disk-backed architecture**: Large spatial assays utilize BPCells to store count matrices on disk, while lightweight sketch/metadata representations support interactive analysis in RAM.
- **Asynchronous execution**: Heavy operations run via a `mirai` daemon pool (timeouts, health checks, per-dataset cache, daemon reset button, **cancel buttons** for Bulk DE and spatial deconvolution/clustering), with task logs; imports and some fallbacks nevertheless remain synchronous (blocking).
> Asynchronous tasks remain attached to the local R session. Do not close RStudio or R while they are running. Computations are intentionally capped to limit RAM saturation and excessive process creation on workstations.
- **Spatial analysis**: Spatial QC, Moran-style spatially variable feature analysis, lightweight neighborhood-aware spatial clustering, a **BANKSY (AGF)** option, and **MRF** Bayesian niche clustering. The neighborhood approach is inspired by BANKSY principles but is not a full or interchangeable implementation of the original BANKSY package.
- **Deconvolution**: RCTD, reference label transfer, and LDA-style approaches (`STdeconvolve`, in the lock). The reference is **shared** (prepared once in Import > Spatial, reused by RCTD and Label Transfer — or taken from the session's **active Single-Cell object**), with validation safeguards.
- **Multi-sample & niches**: Memory-aware sketch integration (with optional batch correction), **spatial differential abundance (Spatial Milo)**, and niche analysis based on local neighborhood composition.
- **Disk backend**: BPCells is the on-disk backend; only the RAM sketch is guaranteed portable in a saved session.
- **Advanced visualization**: Histology overlays, linked spatial/embedding views, lasso ROI selection, ROI marker exploration (Wilcoxon DE on the BPCells backend), and subset export.
- *Scientific note*: Deconvolution accuracy depends heavily on reference quality, platform compatibility, and tissue context. These methods are for research exploration and are not validated for clinical decision-making.

## Architecture

Biomentat uses a modular Shiny architecture. Reusable analytical logic is separated from the interface, modules orchestrate workflows, and exportable results retain the provenance needed for interpretation.
Development follows a tested, reproducibility-oriented approach: key analytical results are validated by automated tests before being exposed in the UI.

```text
Biomentat/
├── app.R / global.R
├── i18n/            # translation.json (fr/en)
├── tools/
│   └── pkg_skeleton/  # package tree (DESCRIPTION, NAMESPACE)
│       └── R/         # ALL domain logic: defaults/thresholds, state, validation, provenance, jobs, memory, io, error_state, rdata_io, drive (watcher/allowlist), biomentat_handoff, plotting/theme, sc_* (pipeline, doublets, communication, abundance, velocity, …), bulk_* (import, batch, signatures, wgcna, survival, PCSF, multi, merge, …), spatial_*, report_*
├── R/               # frozen source-list manifest (R/.sources_manifest.txt)
├── modules/         # import/ (sc, bulk, spatial, geo, rdata picker), sc/, bulk/, bulk_de/, spatial/ (+ deconv sub-modules)
├── tests/           # testthat + 4-tier opaque-box e2e (tests/e2e/)
├── reports/         # Rmd templates (sc, bulk, spatial + child)
├── desktop/         # Tauri v2 wrapper + portable R 4.6.2 + offline splash
├── docker/          # Dockerfile.bh01 (R 4.6.2, non-root user biomentat) + 1-click launchers; root .dockerignore keeps .git, docs, data and drive IPC files out of the image
├── scripts/         # renv bootstrap, MCP server, release gates, offline seed builders, sources manifest
└── renv/            # lock + activate
```

Cross-module state flows through the shared `reactiveValues` (`global_data`); heavy work (spatial, bulk DE, SC auto pipeline) runs via ExtendedTask and the `mirai` daemon pool. Modules read their parameters from the package tree's `defaults.R`/`thresholds.R` — no hard-coded magic numbers. The `source()` list of `app.R` is frozen by a machine-verified manifest (`R/.sources_manifest.txt`, generated by `tools/sources_manifest.R`).

## Local MCP server & agent control (optional)

For development and audit purposes, Biomentat ships a **local MCP server** (Model Context Protocol) over stdio — `scripts/mcp_server.R` — that lets an AI agent (ZCode, Claude Desktop, VS Code…) observe and, under strict control, drive a **live** session of the app:

- **Transport**: native JSON-RPC 2.0 over stdio (`jsonlite` only), launched from the repository root with `Rscript --no-init-file scripts/mcp_server.R` — the flag is mandatory (the project `.Rprofile` would otherwise write to stdout and corrupt the transport). Diagnostic: `Rscript --no-init-file scripts/mcp_server.R --check`.
- **23 registered tools** (server identity `biomentat-drive`; recount with the `--check` diagnostic): 15 `transcripto_drive_*` tools and 8 hub tools (`transcripto_capabilities`, `transcripto_sc_summary`, `transcripto_cross_omics_summary`, `transcripto_query_s3_store`, `transcripto_analyze_cmap`, router ×2, spatial viewer state). Strictly read-only, no side effects (`readOnlyHint = TRUE`): `transcripto_drive_status`, `transcripto_drive_read_result`, `transcripto_drive_state` — passive `state.json` digest, `transcripto_drive_snapshot` — instant snapshot, `transcripto_drive_datasets` — dataset-directory listing, `transcripto_drive_read_audit` — digest of the session `agent_audit.jsonl` log, and the hub tools `transcripto_capabilities`, `transcripto_sc_summary`, `transcripto_cross_omics_summary`, `transcripto_query_s3_store`, `transcripto_analyze_cmap`, `transcripto_router_search_tools`, `transcripto_spatial_viewer_state`. Controlled arming (`transcripto_drive_set_armed`), Controlled writes (`transcripto_drive_read` — bounded read of the current exported artefact **and scenario-JSON write under an armed session**, hence not strictly read-only; `transcripto_drive_set_inputs`, `transcripto_drive_run`, `transcripto_drive_wait` with observation, `transcripto_drive_export`, `transcripto_drive_import` — data import into an importer module; `transcripto_drive_abort_inflight` — deadlock recovery, clears `scenario.json`; `transcripto_drive_export_audit` — writes the audit notebook; `transcripto_router_call_tool` — dynamic dispatch to an allowlisted registered tool, hence not strictly read-only either).
- **Every write goes through `tools/_drive/*.json` file drops** under a frozen allowlist of modules, buttons, and inputs — the server never starts the app and never runs analysis code itself. Agent-readable exports are limited to the **13 declared routes** (`TS_DRIVE_EXPORT_ROUTES`).
- **Hardened router/viewer (`d1b9a18`)**: audit readers confined to allowlisted file extensions, fail-closed path confinement (M2), and L1–L3 typed validation before any dynamic router dispatch (`ts_mcp_router_validate_call`); covered by `tests/testthat/test-mcp-router-viewer.R`.
- **Two visibility modes, one protocol**: `headless` or `visible` (a real browser tab) — only the client changes, the IPC contract stays identical.
- Client templates in `mcp.examples/` (formats verified for the active launchers; local directory, not tracked by git); plan and detailed documentation in `docs/` (local, not tracked).

- **`biomentat-exchange/v1` ingestion contract**: the headless CLI `tools/biomentat_handoff.R` validates an upstream drop (manifest, counts matrix, samplesheet) and writes a `validation.json` — usable with no app instance running.
- **Operator control**: the app displays the agent-control state, lets the operator toggle it, shows the derived session id, and lets them reclaim a session armed by a dead one.

> Agent control is a local-first development/validation tool: it bypasses no application validation and sends no data off the machine.

## Installation

### 1. Clone the repository
```bash
git clone https://github.com/Bio-MG/Biomentat.git
cd Biomentat
```

> `docs/` (status, contracts, audits, analyses) and `tools/_drive/` are **local-only** (gitignored; only a few forced `docs/` files are tracked) and `config/` contains only `.gitkeep`. A fresh clone therefore ships neither `docs/STATUS.md`, nor `docs/contracts/`, nor `docs/release/`, nor the `mcp.examples/` templates.

### 2. Install dependencies (recommended: renv)
The project uses **renv** to restore a reproducible R environment. Work from the cloned repository root so that `.Rprofile` can activate `renv`.
In R or RStudio:
```r
setwd("path/to/Biomentat")
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::restore()
```
If restore fails or on a new machine, run the bootstrap script from the repository root:
```r
source("scripts/renv_bootstrap.R")
```
> Important: always launch the app from the project root. `app.R` explicitly checks that the project `renv` library is active and fails with a clear error otherwise.

*Manual install (discouraged, developers only): this is not the supported way to reproduce the reference environment — prefer `renv::restore()`.*

```r
# CRAN core (mirror of required_packages in global.R)
install.packages(c("shiny", "bslib", "ggplot2", "dplyr", "DT", "patchwork",
                   "viridis", "ggrepel", "plotly", "bsicons", "future",
                   "shinyFiles", "fs", "igraph", "Matrix", "reshape2",
                   "shinyjs", "circlize", "rmarkdown", "zip", "mirai",
                   "leaflet", "scattermore", "ape", "RANN", "irlba", "png",
                   "RColorBrewer", "shinyWidgets", "shinycssloaders", "svglite"))

# Bioconductor (analysis engines + optional ComBat-seq)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Seurat", "SeuratObject", "SingleR", "celldex",
                       "SingleCellExperiment", "DESeq2", "edgeR", "limma",
                       "ComplexHeatmap", "slingshot", "sva"))

# Deferred loading (Harmony integration, destiny pseudotime, sf)
install.packages(c("harmony", "destiny", "sf"))
```

*Note: spatial dependencies (BPCells, spacexr, schard), AnnData, and RCTD must be installed separately; `renv::restore()` remains the supported full install. `renv.lock` also pins `presto` (markers), `STdeconvolve` (LDA deconvolution), `babelgene` (pack orthology), `lme4`/`variancePartition` (dream engine), and `mixOmics` (multi-block, NEMO fallback).*

### Optional dependencies by feature

| Feature | Main dependency | Consequence if missing |
| :--- | :--- | :--- |
| Disk-backed spatial matrices | BPCells | No on-disk backend (everything in RAM) |
| RCTD deconvolution | spacexr | RCTD unavailable |
| Robust `.h5ad` reading | schard | Fallback to SeuratDisk or failure |
| Visium HD (parquet) | arrow | Incomplete HD import (lightweight alternative: nanoparquet) |
| Lineage inference | slingshot | Trajectory limited to graph pseudotime |
| scCODA | Python env + scCODA deps | scCODA unavailable (guided error) |
| Doublets (SC) | scDblFinder | Without `scDblFinder`: doublet QC unavailable |
| Opt-in ambient RNA (SC) | celda (`decontX`) or SoupX | Without `celda`/`SoupX`: ambient decontamination unavailable (classed error) |
*Note: Spatial workflows may require additional packages such as `BPCells`, `mirai`, `RANN`, and `spacexr`. scCODA requires a dedicated **Python 3.13** environment (`python_env_sccoda/` or the `TS_SCCODA_PYTHON` variable) — without it, a classed error with guidance is raised, with no silent fallback. CellChat (pinned), LIANA, `drc`, `GSVA`, and `WGCNA` are included in `renv.lock` — no separate install; if absent (manual install), the native communication engines remain unavailable with a guided error while external result import stays available. Per-domain PDF requires TinyTeX; the consolidated 4F report produces standalone HTML without pandoc.*

### 3. Launch the application
```r
shiny::runApp()
```
Alternatively, open `app.R` in RStudio and click **Run App**.

### Recommended environment
| Component | Recommendation |
| :--- | :--- |
| **R Version** | 4.6.2 (Bioconductor 3.24, `684` locked packages in `renv.lock`) |
| **IDE** | RStudio (recommended for development and debugging) — open `biomentat.Rproj` to activate renv |
| **RAM (Routine)** | 16 GB minimum |
| **RAM (Large Data)** | 32 GB recommended for large single-cell or spatial datasets |
| **Compute** | CPU-only execution is fully supported; GPU is not required |
| **Storage** | Sufficient fast local disk space is critical for temporary files, reports, and BPCells-backed spatial data |

### Alternative distributions (Docker & Desktop Tauri v2)
- **Docker / GHCR (`docker/Dockerfile.bh01`)**: `R 4.6.2` image verified offline (`--network=none`), running as the non-root user `biomentat` (uid 10001); a root `.dockerignore` keeps `.git`, docs, host caches, local data and drive IPC files out of the image; 1-click launchers (`docker/run_biomentat_docker.sh` / `.ps1`) and opt-in `workflow_dispatch` GHCR build. Mount host folders read-only (the launchers' `:ro` default) or make them writable by uid 10001.
- **Desktop Tauri v2 (`desktop/`)**: lightweight Windows/macOS wrapper bundling portable `R 4.6.2` with loopback-only CSP and clean child-process teardown; see `desktop/README.md` and `scripts/build_offline_seed.{sh,ps1}` for building `biomentat-offline-seed-r4.6.2-<os>-<arch>.tar.zst`.
- **Daemon cleanup**: run `Rscript tools/kill_zombies.R` (supports `--json` and Unix fallback) to inspect or clean orphaned `mirai`/`Rscript` worker processes.

## Typical workflows

### Single-cell RNA-seq
1. Import compatible data (10x directories, `.rds`, `.h5`, `.h5ad`, or `.loom`).
2. (Optional) Map gene identifiers to standard symbols.
3. Run the pipeline (1-click automatic or guided): QC, normalization, PCA, clustering, and UMAP/t-SNE.
4. Annotate cell types using SingleR.
5. Explore markers, gene correlations, and pathway enrichments.
6. Export a parameterized report or a reproducible R script.

### Bulk RNA-seq
1. Import raw integer-like count matrices and corresponding metadata. *(Note: Do not use pre-normalized TPM/FPKM values for differential expression).*
2. (Optional) Map gene identifiers.
3. Apply filtering and variance-stabilizing transformation (VST); review PCA and sample-correlation QC.
4. Define the experimental design, checking for covariate warnings, and specify contrasts.
5. Run differential expression (DESeq2, edgeR, or limma-voom).
6. Explore results via volcano/MA plots, heatmaps, and multi-contrast Venn/UpSet comparisons.
7. Perform pathway analysis and export the multi-contrast HTML/PDF report or R script.

### Spatial transcriptomics
1. Import spatial data (Visium, Visium HD, Xenium, CosMx, or Slide-seq).
2. Review spatial QC metrics and apply spot/cell filters.
3. Run spatial clustering (neighborhood-aware) and/or Moran-style spatially variable feature analysis.
4. (Optional) Prepare and validate a single-cell reference dataset.
5. Run deconvolution (RCTD, label transfer, or LDA).
6. Visualize results with histology overlays, linked views, and lasso ROI selection.
7. (Optional) Perform multi-sample sketch integration or niche composition analysis.

## Experimental metadata (condition / replicate)

The A-vs-B analyses of the Single-Cell domain — pseudobulk DE, Milo, scCODA, and all per-condition plots — require that **every sample carries a CONDITION and a REPLICATE**. A CONDITION is a property of the *sample* (e.g. "control" vs "treated"), never of the cell; the REPLICATE distinguishes biological samples within a group and makes the sample the unit of replication.

The **"0.5 Metadata — condition / replicate"** panel of the Single-Cell tab fills this contract:

1. **Editable design table** — one sample per row (detected from `orig.ident`); the condition / replicate columns are edited directly in the table.
2. **"Deduce from names"** — automatic parsing of the `A_1` / `A-1` / `A.1` / `B2` conventions (condition as prefix) or `1a` / `2b` (condition as suffix). Glued splitting applies only to **single-letter** condition codes: a name like `patient1` is declared non-deducible (condition = name, replicate left empty to complete) rather than fabricating a replicate.
3. **CSV join** — "…or join a design CSV": a `sample,condition[,replicate]` file fills the table; any missing sample is flagged (no fabricated values).
4. **Summary + single application** — the summary lists blockers (constant condition, single replicate = pseudoreplication…); the "✅ Apply design to SC object" button commits everything at once, purges dependent results, and feeds the pseudobulk summary (pseudo-sample counts per condition, saturated-design alert) as well as the Volcano banner.

Without an applied design, conditional analyses remain intentionally inaccessible (the app never guesses an experimental plan). With biological replicates (e.g. 3 vs 3), prefer **Pseudobulk** over cell-level comparison to avoid pseudoreplication.

## Working with large datasets

Biomentat includes specific safeguards to manage memory and compute limits on workstation-scale hardware:
- **Use sketch workflows**: For large single-cell or spatial datasets, enable the Seurat 6.0.1 sketching options or spatial sketch integration to avoid loading full-resolution matrices into RAM.
- **Respect disk-backed boundaries**: Do not attempt to force full-resolution spatial count matrices into memory; rely on the provided BPCells-backed asynchronous tasks.
- **Leverage previews**: Utilize preview/subsampled visualizations where offered in the UI, reserving full-fidelity exports for final reporting.
- **Manage temporary storage**: Ensure that your R `tempdir()` or configured cache location has adequate free disk space, especially for large `.h5` or `.h5ad` uploads and BPCells artifacts.
- **Pace heavy operations**: On a 32 GB workstation, run one heavy asynchronous analysis (e.g., spatial deconvolution or large-scale marker discovery) at a time.
- **Use fast local storage**: Keep raw input data, generated reports, and BPCells directories on fast local drives (e.g., NVMe SSD) rather than network-mounted volumes.

### System sidebar

- Display memory usage and loaded object status.
- Trigger explicit memory cleanup.
- Adjust memory limit per parallel task.
- Adjust maximum upload size.
- Check whether SC/Bulk/Spatial objects are loaded and whether the main pipeline has run.
- Save/restore a working session.
- Switch interface language between French and English.

> On a 32 GB machine, do not allocate all physical RAM to a single task.

### Session save and restore

The sidebar allows saving/loading a `.rds` session. SC, Bulk, and the spatial sketch are serialized, along with extended Bulk results, SC DA/rarity outputs, multi-sample spatial datasets, Velocity, and Communication; a calibrated estimator shows the `.rds` size before writing. **Opt-in automatic checkpoints** (disabled by default — retention of 3 files, 4 GiB cap) back up the session asynchronously. For BPCells-backed spatial data, full matrices remain linked to on-disk artifacts. After restoring on another machine or after moving/cleaning files, the spatial sketch may remain viewable but clustering/deconvolution may require re-import. The shared scRNA-seq reference (RCTD/label transfer) may also need re-import if its local artifact is missing. A `.rds` session is neither a universal archive of raw data nor a substitute for organized source file storage.

## Reproducibility and scientific use

Biomentat supports reproducible research by exporting parameterized HTML/PDF reports and domain-specific R scripts that recapitulate the analytical steps performed in the UI.

The **consolidated report (4F)** goes further: reports are **compilers of state + provenance**, never re-runners of analyses. The compiler aggregates cross-domain results **without re-execution**, producing standalone HTML and an export bundle (manifest, faithful result tables, reproducible R script, sessionInfo). It also generates a deterministic **Materials & Methods draft** (FR/EN) derived from the recorded provenance. No raw data is embedded by default. Provenance is mandatory for any section that appears in a consolidated report — the validator rejects incomplete provenance. The consolidated contract covers **14 result domains** (markers, pseudobulk, gene correlation, pathways, trajectory, velocity, communication, differential abundance — design, Milo, scCODA and cross-views —, bulk multi-dataset comparison, bulk, spatial); the Single-Cell domain report optionally renders the canonical RNA velocity, cell–cell communication, and differential abundance tables (pure tables, no recomputation).

**Advanced exports**: a standalone **Biomentat-Lite** export (self-contained mini-app embedding the results); a cohort **attrition diagram + CSV**; a **Quarto (`.qmd`)** audit notebook; and a headless **batch CLI** (`tools/biomentat_cli.R`: `bulk_de`, `meta_de` — multi-study meta-analysis, `attrition`) to run analyses without the interface.

**Statistical disclosure layer** (`tools/pkg_skeleton/R/stat_disclosure.R`): inferential outputs carry an explicit disclosure record rendered as a UI banner — Cox/glmnet survival models state whether validation used nested cross-validation or same-data cross-validation (`c3f963b`), and cell–cell communication (LIANA) results flag NA adjusted p-values (`38f975c`).

**Frozen environment:** `renv` is the supported way to freeze the environment (see `docs/RENV_SETUP.md` + `scripts/renv_bootstrap.R`). GitHub-only packages (BPCells, spacexr, schard, …) must be installed via `renv::install()`.

However, true reproducibility and scientific validity also depend on:
- The exact input files and their formatting.
- The specific versions of R, Bioconductor, and dependent packages used.
- The version of annotation databases (e.g., `org.Hs.eg.db`) at the time of analysis.
- The parameters explicitly chosen by the user.

**Best practices**:
- Record your `sessionInfo()` when sharing or publishing results.
- Keep and share the provided `renv.lock` file together with your source files, metadata, parameters, and provenance exports to reconstruct the analytical environment.
- Treat the application as an analytical aid. All results require independent biological and statistical review; Biomentat does not replace rigorous study design, quality control judgment, or domain expertise.

### Export types

| Export | Purpose |
| :--- | :--- |
| Domain report | Summarize Bulk/Single-Cell/Spatial analysis performed in that module. |
| Consolidated Single-Cell report | Compile available results and provenance without re-running computations. |
| Reproducible R script | Document parameters and steps executed in the UI. |
| Result tables | Export filtered or complete results per module. |
| Export bundle | Group manifest, tables, script, and session info where offered. |

> An exported report documents the state and results at generation time; it does not replace conservation of source data, `renv.lock`, metadata, and on-disk artifacts needed for large spatial datasets.

## Software quality

- **Tests**: `testthat` suite + e2e (**542 `test-*.R` files**, 553 `.R` files in `tests/testthat/` at `55d5bb7`). Latest 100 % green consolidated run (sharded N=6): **2026-12-25** (`ac57b4e` + closure `91cb980`) — **500 files, 26,606 PASS / 0 FAIL / 0 ERROR / 13 SKIP**. Latest on-disk report (`QC/full_suite_results_sharded.txt`, 2026-12-26): **515 files, 27,147 PASS / 7 FAIL / 0 ERROR / 13 SKIP** (failures triaged as test-pin drift). Not re-run since (MODE BOOST): targeted tests + gates only. **Isolated test sandbox**: `TRANSCRIPTO_DRIVE_ROOT` / `TRANSCRIPTO_CHECKPOINT_DIR` default to per-run temporary roots (`d627caa`; opt-out `BIOMENTAT_TEST_NO_SANDBOX=1`). **N=6 sharded runner**: `tools/launch_shards.R` (per-spawn RAM guard, `--plan` mode) + `tools/run_full_suite.R` (deterministic LPT partition, per-shard isolated drive roots), merge validated by `tools/compare_shard_equiv.R` (per-file equivalence against the monolithic run); C6–C10 compliance register via `tools/status_ledger.py` (`--check`). During development: targeted tests for the changed scope + gates; full suite at version end.
- **4-tier opaque-box e2e**: `tests/e2e/` — 18 files run via `tests/e2e/runner.R` (headless, capability detection); 614 assertions, 0 FAIL / 0 SKIP (double green run 2026-10-27). E2E boots are gated behind `TS_E2E=1`, with automatic cleanup of child processes from a failed boot.
- **Duplication gate**: `tools/check_duplication.R` (2026-11-13 record: 1 cat.4 error `mod_spatial_deconv.R:168-182` ↔ `refviz:91-105`; 2026-11-22: monolithic PASS but sharded fail=1 on this test; re-measured 2026-11-28 at `b4844d0`: **0 errors**, cat.4 block resolved since, 7 pre-existing soft warnings — `docs/STATUS.md` §0).
- **Conventions gate**: `tools/check_conventions.R` (rules C1–C17 + C9b, 0 errors mandatory) + **reachability gate**: `tools/check_reachability.R --strict` (every domain file reachable from `app.R`, `global.R`, `modules/`, `scripts/` or an explicit allow-list entry; `6d42350`).
- **Frozen contracts**: **40 result contracts** (`docs/contracts/`), covered by **28** `*contract*freeze*` tests — any change = code + test + doc simultaneously.
- **Release gates**: `scripts/verify_release_gates.R` (valid lockfile, duplicate-free i18n, no local paths in tracked files).
- **Release docs**: `docs/release/` (14-category hardening matrix, known limitations, compatibility, performance baseline) — **local only**, not tracked by git (absent from a fresh clone).

## Roadmap

- [x] English UI localization and internationalization support (live fr/en bilingual).
- [x] RNA velocity, cell-cell communication (CellChat/CellPhoneDB import), differential abundance (Milo + scCODA + cross-views), consolidated SC report + provenance.
- [x] Slingshot option for lineage inference (when the package is installed).
- [x] Release gates, test suite, renv, V1.0.0 packaging.
- [x] V1.1 UX/UI overhaul: mutualized 1-click auto pipeline (panel 0 in all three domains), SC grouped into 5 parent sections with nested DA, Spatial container (step accordion + results on the right), numbered Bulk steps, "Go to ID mapping" jump, GEO as "Public source (GEO)" — zero scientific behavior change.
- [x] Bulk V2 wave: ComBat-seq, pathway scores & cell signatures (GSVA/ssGSEA/PLAGE/z-score), WGCNA, KM/Cox survival, profile clustering, dose-response, PCSF network, interactive enrichment network.
- [x] Multi-dataset: registration, comparison, and merge of bulk datasets, pseudobulk bridge, SC dual dataset.
- [x] Cell–cell communication: native CellChat & LIANA engines (in-app computation) + context views (spatial, trajectory, velocity, in-silico perturbation).
- [x] Signaling roles (sender / receiver / mediator) via native CellChat centrality, with a dedicated view and CSV export.
- [x] Population rarity (descriptive single-condition analysis).
- [x] Local MCP server (23 tools) + drive protocol for controlled agent-driven live-session control; `biomentat-exchange/v1` ingestion contract (headless validation CLI).
- [x] Doublet detection (`scDblFinder`) & opt-in ambient-RNA decontamination (`SoupX` / `celda` `decontX`) in the single-cell pipeline.
- [x] Asynchronous execution (ExtendedTask/mirai) for bulk DE and the single-cell auto pipeline.
- [x] Modern limma engine for paired/blocked bulk designs (`duplicateCorrelation` + `voomWithQualityWeights`, optional `treat.lfc` threshold).
- [x] Directional ORA goana/kegga (full DE table, Up/Down per pathway) + per-pathway barcodeplot.
- [x] Native v5 single-cell integrations beyond Harmony: rPCA and CCA (`IntegrateLayers`).
- [x] CCC W2.2 wave: 3-tier alluvial view, single-cell L-R verification, differential condition comparison, multi-target/pathway/population in-silico perturbation.
- [x] Directional velocity (T_ij alignment, receptor–velocity correlation) + hardened async scVelo opt-in (NUL/UTF-8, sparse CSC input) + velocity bundle persisted across sessions.
- [x] N=6 sharded suite (orchestrator + equivalence comparator + C6–C10 register `status_ledger.py`), {Full|Specialized} display mode, Materials & Methods drafter from provenance, dream engine (mixed models).
- [x] "Packs" ecosystem: local GMT libraries (ORA via `enricher()`), inter-library Convergence tab (global BH + Jaccard), pack palettes (Bulk/SC/Spatial), opt-in Cloud Enrichr with consent.
- [x] Extended Bulk: DTU + offline `tx2gene` generator, MNAR/MAR engine, offline CMAP/L1000 connectivity, generic omics mode & pre-computed DE tables, DIABLO/NEMO multi-block, horizontal multi-study meta-analysis, subcellular localization, coupled PCA/k-means ORAs, numeric design collinearity, q1–q99 clipping.
- [x] Structured dataset discovery: 4-column tables, text/validity filters, persisted folders (`dataset_dirs.json`), 1-click `.rda` demos (SC/Bulk/Spatial), GEO KPI cards + log.
- [x] Advanced spatial: MERSCOPE/MERFISH ingestion, Visium HD 2×2/4×4 super-bin pooling, BANKSY (AGF), MRF Bayesian niches, Spatial Milo, Wilcoxon ROI DE on BPCells, shared reference from the active SC object.
- [x] Asynchronous cancellation (`mirai::stop_mirai()`) for Bulk DE, spatial deconvolution and clustering; daemon cleanup on app exit.
- [x] Opt-in session checkpoints (asynchronous, disabled by default) + extended `.rds` save/restore (Bulk, SC DA/rarity, multi-sample spatial, Velocity, Communication).
- [x] Advanced exports: standalone Biomentat-Lite, cohort attrition (diagram + CSV), Quarto `.qmd` audit notebook, headless batch CLI `tools/biomentat_cli.R`.
- [x] Single-Cell performance & UX: `presto` markers, adaptive stratified UMAP budget, WebGL plots, Previous/Next bar, q1–q99 clipping, multi-sample diagnostics (merge gene loss, replicate aberrations).
- [x] Lossless code optimizations (`OPT-4a/b/c`): `L0`/`L1`/`L2` proof-gated surgical batches (`0` numerical drift, `0` broken contracts).
- [x] Docker `R 4.6.2` / GHCR (`P0.3`): `docker/Dockerfile.bh01` aligned on `R 4.6.2`, offline `--network=none` verifier, 1-click launchers, and opt-in CI workflow, non-root user + root `.dockerignore` (H1 hygiene).
- [x] 3-Persona Shell (`P1.1`): `Guided` / `Expert` / `Reviewer` (server-side `is_reviewer_readonly()` lock) switcher in the System sidebar.
- [x] Pre-Sequencing Clinic (`P1.2`): pure-R power simulator (Bulk NB, SC pseudobulk, Spatial FOV), design CSV audit, and FR/EN grant justification export.
- [x] Orphan daemon lifecycle CLI (`P1.3`): `tools/kill_zombies.R --json` with Unix fallback and `app.R` teardown hooks.
- [x] In-Silico Perturbation & Drug Repurposing (`P2.1`): BYO-Parquet connectivity/inversion scoring (`duckdb` + `nanoparquet`) and exploratory TF propagation (`decoupleR`).
- [x] 100% Local Bio-AI Co-Pilot (`P2.2`): native `Ollama` / `LM Studio` loopback-only integration, read-only MCP access, human `dry_run` approval gate, and `agent_audit.jsonl`; E3 hardening (`1b81127`): egress gate, explicit provider consent, XSS escape, taint redaction.
- [x] Desktop Tauri v2 + Offline Seed (`P3.1`) & `UX-21`: Tauri v2 launcher scaffold, offline seed builders (`.sh`/`.ps1`), `workflow_dispatch` CI matrix, and independent sticky Bulk sidebar scrollbar.
- [x] Hardening wave (2026-12-30/31): Bio-AI E3 (`1b81127`), MCP router/viewer M1/M2 + L1–L3 (`d1b9a18`), reachability gate E4 (`6d42350`), shared statistical disclosure layer E5 (`7774709`, `c3f963b`, `38f975c`), isolated test sandbox E6 (`d627caa`).
- [ ] Expanded single-cell integration choices (beyond Harmony / rPCA / CCA — `mnn` not exposed).
- [ ] Continued expansion of spatial workflows and reference-based analyses (spatial regulons and OME-NGFF pyramid backend-only, not yet wired in the UI).

## Contributing

Contributions are welcome. If you wish to contribute:
1. Please open an issue first to discuss the biological or technical motivation for the change.
2. For bug reports, provide a minimal reproducible example, your OS, R version, and the complete error message.
3. Avoid committing large data files to Git; use synthetic or heavily subsampled data for testing.
4. Submit a pull request with clear, focused commits.

## Getting help

If you encounter issues, please open a GitHub Issue and include:
- Your operating system and R version.
- The versions of key packages (e.g., Seurat, DESeq2, BPCells).
- The input data format and a minimal reproducible example (if data sharing permits).
- The complete console error message or a screenshot of the UI error.


## License

This project is distributed under the **GNU GPL-3** license (Q2 resolution of the PRE_ROADMAP §3a, 2026-11-13 — coherent with `tools/pkg_skeleton/DESCRIPTION` and the analysis-dependency family; the permissive linked packages remain untouched). See the root `LICENSE` file for the full text.

---

# Français

## Sommaire

- [Pourquoi Biomentat ?](#pourquoi-biomentat-)
- [Démarrage rapide](#démarrage-rapide)
- [Workflows pris en charge](#workflows-pris-en-charge)
- [Navigation dans l'application](#navigation-dans-lapplication)
- [Capacités principales](#capacités-principales) — [Single-cell](#single-cell-rna-seq-1) · [Bulk RNA-seq](#bulk-rna-seq-1) · [Spatial](#transcriptomique-spatiale)
- [Architecture](#architecture-1)
- [Serveur MCP local et pilotage par agent (optionnel)](#serveur-mcp-local-et-pilotage-par-agent-optionnel)
- [Installation](#installation-1)
- [Workflows typiques](#workflows-typiques)
- [Métadonnées expérimentales (condition / réplicat)](#métadonnées-expérimentales-condition--réplicat)
- [Travailler avec de grands jeux de données](#travailler-avec-de-grands-jeux-de-données)
- [Reproductibilité et utilisation scientifique](#reproductibilité-et-utilisation-scientifique)
- [Qualité logicielle](#qualité-logicielle)
- [Feuille de route](#feuille-de-route)
- [Contribuer](#contribuer) · [Obtenir de l'aide](#obtenir-de-laide) · [Licence](#licence)

## Démarrage rapide

1. **Cloner & restaurer l'environnement** : `git clone https://github.com/Bio-MG/Biomentat.git`, puis `renv::restore()` depuis la racine du projet (voir [Installation](#installation-1)).
2. **Lancer** : `shiny::runApp()` depuis la racine (ou **Run App** sur `app.R` dans RStudio — ouvrez `biomentat.Rproj` pour activer renv).
3. **Essayer sans données personnelles** : chaque domaine d'import (Single-Cell, Bulk, Spatial) propose un **jeu de démonstration hors-ligne** (`.rda` embarqué) ; la **Découverte de jeux** (tables à 4 colonnes, filtres texte/validité, dossiers persistés dans `dataset_dirs.json`) aide à repérer les dossiers compatibles.
4. **Premier pipeline** : onglet du domaine → panneau **Pipeline auto (1 clic)** en tête d'accordéon (Bulk : 6 étapes opt-in ; Single-Cell : étapes optionnelles opt-in) ; le mode guidé pas-à-pas reste intégralement disponible.
5. **Aide intégrée** : barre latérale système → aide intégrée ; le pilotage par agent (optionnel, local) passe par le serveur MCP `biomentat-drive` (voir [Serveur MCP local](#serveur-mcp-local-et-pilotage-par-agent-optionnel)).

## Pourquoi Biomentat ?

Biomentat est conçu pour l’exploration itérative de données transcriptomiques par des biologistes et des bioinformaticiens. L’application combine des interfaces guidées, des messages de validation proactifs, des visualisations interactives et des rapports reproductibles, tout en maintenant un contrôle strict des données locales par l’utilisateur.

L’application privilégie :

- **Une exécution local-first** : les données restent sur votre station de travail, afin de préserver confidentialité et contrôle.
- **Un accompagnement progressif** : des workflows intuitifs pour les non-experts, sans masquer les paramètres analytiques critiques aux utilisateurs avancés.
- **La scalabilité** : des stratégies conscientes de la mémoire, par exemple le sketching de Seurat 6.0.1 et les matrices sur disque BPCells, pour traiter de grands jeux single-cell et spatiaux sur du matériel standard.
- **La rigueur scientifique** : des garde-fous intégrés pour le design expérimental en expression différentielle bulk, ainsi que des étapes analytiques transparentes et exportables.
- **La traçabilité** : provenance produite à chaque étape d'analyse et compilée au moment du rapport (jamais reconstruite après coup), avec contrats de résultats figés et couverts par des tests de gel.

*Langue : interface bilingue français / anglais (commutateur en barre latérale). Les clés de traduction sont les chaînes françaises ; le basculement est live (shiny.i18n + traducteur de session).*

## Workflows pris en charge

Biomentat fournit des environnements modulaires dédiés à trois domaines transcriptomiques principaux :

1. **Single-cell RNA-seq** : de l'import de données 10x ou de matrices jusqu'au clustering, à l'annotation, à la recherche de marqueurs et à l'analyse de voies — plus vitesse ARN, communication cellulaire, abondance différentielle (Milo/scCODA) et rapport consolidé.
2. **Bulk RNA-seq** : des matrices de comptages bruts et métadonnées jusqu’à l’expression différentielle, à la comparaison multi-contrastes et à l’enrichissement fonctionnel — plus scores de voies, WGCNA, survie, clustering de profils, dose-réponse, réseau PCSF et gestion multi-jeux.
3. **Transcriptomique spatiale** : des imports Visium/Xenium/CosMx/Slide-seq jusqu’au clustering spatial, à la déconvolution, à l’intégration multi-échantillons et à l’analyse de niches.

## Navigation dans l'application

| Onglet / zone | Rôle |
| :--- | :--- |
| Import Données | Charger des fichiers Single-Cell, Bulk RNA ou Spatial, ou depuis la **Source publique (GEO)** (dernière entrée du menu). **Découverte structurée de jeux** : tables à 4 colonnes, filtres texte/validité, dossiers persistés (`dataset_dirs.json`), **démos 1 clic** (`.rda` hors-ligne) dans les imports SC/Bulk/Spatial ; cartes KPI + journal dans GEO. Rappel « mapping des IDs » + bouton natif « Aller au mapping des IDs » dans les imports Single-Cell/Bulk/GEO. |
| Analyse Single-Cell | Cinq sections parent : **Préparation** (mapping, pipeline auto 1 clic, pipeline guidé, datasets SC enregistrés — multi-jeux), **Analyse** (annotation, rareté par population, visualisation, marqueurs, corrélation, voies), **Dynamique** (trajectoire, vitesse ARN, communication cellule-cellule), **Abondance cellulaire** (pseudobulk ; onglets internes : A. design — B. Milo/scCODA — C. vues croisées), **Livrables** (rapports/exports). |
| Analyse Bulk RNA | Accordéon de bout en bout : **Pipeline auto (1 clic)**, 0. Mapping IDs, 1. Pipeline Bulk — QC & filtrage (onglets PCA / QC Échantillons / QC Batch ComBat-seq), 2. Design & Contrastes, 3. Pathway Enrichment, panneaux avancés **4a–4e** (4a Signatures cellulaires, 4b WGCNA, 4c Survie, 4d Clustering de profils, 4e Dose–réponse), **5. Réseau PCSF**, **6a–6c Multi-jeux** (6a Datasets enregistrés, 6b Fusion de jeux, 6c Comparaison multi-jeux — raccourci en sidebar gauche), **7. Livrables — Rapport & Script R** ; barre de navigation **Précédent / Suivant**. |
| Analyse Spatiale | Conteneur à sidebar : étapes numérotées en accordéon à gauche (une étape ouverte à la fois), résultats à droite ; dataset et statut des démons toujours visibles dans la sidebar. Pipeline spatial, QC, clustering, déconvolution, visualisation, intégration multi-échantillons, niches, rapport/export. |
| Pre-Seq (Pre-Sequencing Clinic) | Simulateur de puissance statistique en R pur (Bulk NB, SC pseudobulk, Spatial FOV), audit CSV pré-manip (confounding, déséquilibre) et export FR/EN de justification (ANR/ERC/NIH). |
| Drug & Perturb | Perturbation in silico & repositionnement de médicaments : scoring d'inversion/connectivité **BYO-Parquet** (`duckdb` + `nanoparquet`, aucune base propriétaire bundlée) et propagation TF exploratoire via `decoupleR`. |
| Barre latérale système | Changement de langue, **sélecteur 3-Personas** (`Guided` / `Expert` / `Reviewer` lecture seule), usage mémoire, nettoyage RAM, limites mémoire/upload, état des objets chargés, sauvegarde/chargement de session, aide intégrée et **Co-Pilote Bio-AI 100 % local** — désactivé par défaut (interrupteur `enable_bio_ai_toggle` ; opt-in `BIOMENTAT_ENABLE_BIO_AI=true`) : `Ollama`/`LM Studio` en loopback strict, MCP en lecture seule, approbation humaine `dry_run`, consentement explicite avant tout fournisseur externe et blocage en mode hors-ligne strict (`1b81127`). |

**Paradigme pipeline mutualisé :** dans les trois domaines, le **pipeline automatique 1 clic** est le premier panneau de l'accordéon (0.), annoncé par un badge de paradigme en tête de sidebar (« auto dispo » / « mode guidé » / « auto async »). Le mode guidé pas-à-pas reste intégralement disponible ; les deux paradigmes partagent les mêmes calculs et le même état.

**Mode d'affichage { Complet | Spécialisé } :** un sélecteur (défaut « Spécialisé ») borne l'affichage aux panneaux essentiels de chaque domaine ; « Complet » restaure la totalité des panneaux. Purement présentationnel (masquage CSS) : aucun changement de calcul ni d'état, et sans effet sur le pilotage par agent.

> Note : l'entrée **« Source publique (GEO) »** est une source de données, pas une quatrième modalité. Elle accepte les fichiers `series_matrix.txt` compatibles en import local, ainsi que le chargement par accession ; ce n'est pas un simple visualiseur hors-ligne.

## Capacités principales

### Single-cell RNA-seq

- **Import flexible** : prise en charge des dossiers 10x, ainsi que des formats `.rds`, `.h5`, `.h5ad` et `.loom`, avec conservation de `orig.ident` dans les workflows multi-échantillons. **Diagnostics multi-échantillons** : bilan de perte de gènes à la fusion, détection d'aberrations entre réplicats, repli robuste pour `.h5ad` (matrices sparse CSC/CSR).
- **Mapping des identifiants géniques** : conversion optionnelle et robuste des identifiants Ensembl/Entrez en symboles géniques avant l’analyse.
> Le mapping d'identifiants dépend de l'espèce, de la version d'annotation et de la qualité des identifiants d'entrée. Les identifiants non résolus, ambigus ou dupliqués doivent être vérifiés avant toute interprétation biologique ; conservez toujours les identifiants originaux dans vos exports.
- **Pipeline standard** : contrôle qualité, normalisation, sélection de gènes hautement variables, PCA, construction du graphe de voisins, clustering, UMAP et t-SNE optionnel. Disponible en **pipeline automatique 1 clic** (panneau 0 : mapping d'IDs optionnel, QC, normalisation/PCA/clustering/UMAP, t-SNE, puis étapes optionnelles annotation SingleR, marqueurs, corrélation génique, ORA sur top marqueurs, trajectoire, rareté des populations) ou en mode guidé panneau par panneau — le pipeline auto s'exécute de façon asynchrone (ExtendedTask/mirai), le mode guidé aussi.
> L'interface Single-Cell regroupe ses panneaux en cinq sections parent (Préparation / Analyse / Dynamique / Abondance cellulaire / Livrables). Vitesse ARN, communication cellule-cellule et abondance différentielle exigent des prérequis spécifiques et restent hors du pipeline automatique.
- **Doublets & ARN ambiant (QC)** : détection des doublets via `scDblFinder` (l'appel tourne une fois, le seuil de score ne pilote que le filtrage par exclusion stricte des cellules appelées doublets) et décontamination ARN ambiante opt-in via `SoupX` (avec matrice de droplets `tod_mat`) ou `celda` (`decontX`, erreur classée `sc_ambient_package_missing` si aucun moteur utilisable n'est installé).
- **Correction de batch** : intégration au choix — `none` (défaut), Harmony, rPCA ou CCA (`IntegrateLayers`) — **appliquée uniquement sur sélection explicite** de l'utilisateur, avec vérification qu'au moins 2 échantillons/batchs sont présents avant application.

#### Multi-échantillons single-cell

Le workflow Single-Cell est nativement multi-échantillons (ex: Contrôle vs Traitement, Jour 0 vs Jour 10 — chaque échantillon est analysé comme une entité distincte, comme dans le module Spatial) :

- **Import groupé** : plusieurs dossiers 10x, `.rds` ou `.h5` peuvent être importés dans une même session (Options A et B de l'import Single-Cell). Chaque import devient un échantillon distinct (`orig.ident`) ; dès que ≥ 2 échantillons sont chargés, un aperçu récapitulatif (échantillon, cellules, gènes, condition/batch si détectables) confirme visuellement la reconnaissance des entités.
- **Correction de batch** : **sur sélection explicite** dans le pipeline (défaut : aucune intégration) — choisir « Harmony », « rPCA » ou « CCA » comme méthode de réduction ; l'application vérifie alors qu'au moins 2 échantillons/batchs sont présents avant d'appliquer l'intégration sur l'identité d'échantillon (`orig.ident`). Rien n'est appliqué automatiquement.
- **Compatibilité aval** : pseudobulk, Milo et scCODA exploitent l'identité d'échantillon pour éviter la pseudo-réplication (l'unité de réplication est l'échantillon, jamais la cellule — voir la validation du plan expérimental dans « Abondance cellulaire »).
- **Datasets SC enregistrés (multi-jeux)** : plusieurs jeux single-cell nommés coexistent dans la même session (capacité du conteneur : 20 jeux, budget RAM 32 Go) — analyses séparées, paramètres partagés (mode 1) ou distincts (mode 2) — pour enchaîner plusieurs traitements sans ré-importer.

- **Scalabilité consciente de la mémoire** : workflows de sketch Seurat 6.0.1 (`SketchData` avec LeverageScore, `ProjectData`), gestion compatible BPCells, mise à l’échelle ciblée des variables et sous-échantillonnage stratifié pour les explorations coûteuses.
- **Annotation et exploration** : annotation automatique des types cellulaires via SingleR (références celldex), recherche de marqueurs (`FindAllMarkers`, accélérée via `presto::wilcoxauc` quand disponible), corrélation génique, analyse de voies et visualisations variées (embeddings, FeaturePlots, violons, DotPlots, heatmaps, vues ridge/empilées).
- **Performances & UX** : budget UMAP adaptatif stratifié (25 000 / 50 000 cellules selon la taille du jeu), tracés WebGL (`scattergl`) pour les grands embeddings, barre de navigation Précédent/Suivant avec badges 🔒 (étapes verrouillées), écrêtage par quantiles q1–q99 sur les vues couleur.
- **Rareté par population (panneau 2b)** : lecture descriptive, mono-condition, de la rareté des populations annotées (parts et effectifs par échantillon) — aucune comparaison inter-conditions, qui passerait par la porte « Abondance différentielle ».
- **Vitesse ARN** : import strict de données de vélocité pré-préparées (matrices spliced/unspliced et résultats/vecteurs compatibles) alignées sur l'objet Seurat. L'application effectue des contrôles de cohérence multi-états, fournit des visualisations phase-portrait et vectorielles, et exporte PNG/PDF/CSV. Elle visualise des résultats validés sans recalculer silencieusement un modèle de vélocité. L'inférence `scVelo` est disponible en **opt-in explicite** (bannière dédiée) comme seule voie de calcul de vitesse — jamais dans le pipeline automatique. Sélecteur de dataset depuis le disque et retrait optionnel du suffixe code-barres des cellules.
- **Communication cellule-cellule (panneau 8b)** : import de résultats externes (table/objet CellChat, means+p-values CellPhoneDB, rangs agrégés LIANA) **ou calcul natif dans l'application** via les moteurs intégrés (moteur CellChat épinglé ; moteur LIANA en rangs agrégés — aucun score reconstitué). Table canonique à 12 champs, appariement exact des identités, QC, vues exploratoires (dotplot, heatmap de pathways, réseau circulaire), centralité descriptive (rôles de signalisation émetteur / récepteur / médiateur), filtres avec provenance, gestion des runs CCC (renommage, suppression). Vues de contexte **consommatrices pures** (aucun recalcul) : contexte spatial, contexte trajectoire, contexte vélocité, perturbation in silico.
- **Abondance différentielle (panneaux 8c–8f)** :
> Prérequis : les analyses d'abondance différentielle exigent des métadonnées identifiant l'unité de réplication biologique (ex. sample_id, donor_id, patient_id) et une condition expérimentale. Un cluster de cellules seul n'est pas un réplica biologique.
  - Validation du design expérimental qui **bloque la pseudo-réplication** (les cellules ne sont jamais traitées comme des réplicas biologiques ; planchers sur réplicas par condition, cellules par échantillon, etc.).
  - Milo (DA par voisinages, seed enregistrée, graphSpatialFDR).
  - scCODA (DA compositionnelle au niveau échantillon via environnement Python explicite ; diagnostics de convergence en pur R sur ESS / R-hat / divergences).
  - Vues croisées (catégories de concordance descriptives entre Milo et scCODA ; aucune p-value composite).
- **Trajectoire** : pseudotemps exploratoire sur graphe kNN **plus inférence de lignées Slingshot en option** (quand le paquet est installé). Plafond strict sur le nombre de cellules.
- **Pseudobulk** et **rapport Single-Cell consolidé** (compilateur d'état canonique + provenance uniquement — ne ré-exécute jamais les analyses ; HTML autonome, bundle d'export avec manifeste, tables fidèles, script R reproductible, sessionInfo).
- La provenance est enregistrée pour chaque étape d'analyse alimentant un rapport ; les sections sans provenance sont rejetées par le validateur.
- *Note scientifique* : la trajectoire par défaut reste le pseudotemps léger sur graphe ; Slingshot est proposé comme moteur optionnel quand il est installé. La détection de doublets (`scDblFinder`), la décontamination ARN ambiante opt-in (`SoupX` / `celda` `decontX`) et le scoring/régression du cycle cellulaire opt-in (`CellCycleScoring` + `ScaleData` sur `CC.Difference` ou `S.Score`/`G2M.Score`, hors SCTransform) sont intégrés au workflow single-cell.

### Bulk RNA-seq

> Pour DESeq2, edgeR et limma-voom, fournissez des comptages bruts au niveau gène, idéalement entiers ou de type entier, issus d'un outil de quantification compatible avec l'analyse sur comptages. N'utilisez pas de TPM, FPKM, CPM, log-counts ni de matrices corrigées du batch en entrée de l'expression différentielle. L'import détecte désormais les matrices TPM/FPKM (ou non entières) et affiche une bannière d'avertissement avant toute analyse.

- **Import intelligent** : prise en charge de matrices de comptages bruts fusionnées ou de fichiers de comptages par échantillon, avec alignement automatique des métadonnées et résolution des doublons de gènes ; **mode omique générique** (protéomique, métabolomique, lipidomique, méthylation) et **tables de DE pré-calculées** (`log2FC` / `P-value`) en entrée directe.
- **Prise en charge de GEO** : parsing hors-ligne de fichiers GEO `series_matrix.txt`, sans accès réseau ni dépendance à `GEOquery`.
- **QC exploratoire** : filtrage, transformation stabilisant la variance (VST), PCA, scree plots et heatmaps de corrélation entre échantillons.
- **Expression différentielle** : workflows propulsés par DESeq2, edgeR et limma-voom, plus un moteur **limma moderne** pour les plans appariés ou bloqués (corrélation intra-bloc via `duplicateCorrelation` + pondération de qualité des échantillons via `voomWithQualityWeights`), un quatrième moteur **`mnar`** (valeurs manquantes de type MNAR/MAR, inspiré de PolySTest), et un moteur **dream** (variancePartition) pour les plans mixtes à effets aléatoires — disponible uniquement quand les versions requises sont installées (garde explicite : `lme4 < 2.0.0` **ou** `variancePartition >= 1.38.0` ; l'environnement `renv.lock` livré fige `lme4 2.0-6` / `variancePartition 1.36.3`, donc **`dream` y reste désactivé**), avec détection automatique de la colonne d'appariement (override manuel possible) ; le seuil optionnel `treat.lfc` s'applique à limma-voom — le moteur `dream` le refuse explicitement.
> DESeq2, edgeR et limma-voom sont fournis comme moteurs distincts. Les comparer aide à explorer la robustesse, mais les résultats doivent être interprétés avec un design, des filtres, des facteurs de normalisation et des contrastes clairement documentés.
- **Garde-fous de design** : contrôles proactifs des covariables confondues, des valeurs manquantes invalidant le modèle et des covariables ne présentant qu’un seul niveau observé.
- **Gestion des contrastes** : contrastes standards, définis par l’utilisateur et pairwise, avec comparaison multi-méthodes et exploration par consensus de rangs.
- **Correction de batch** : ComBat-seq optionnel (onglet « QC Batch » de l'étape 1) sur le batch déclaré.
- **Pipeline auto Bulk** : l'enrichissement de voies du pipeline automatique itère sur **tous** les contrastes définis, avec **six cases opt-in** (PCA, scores ssGSEA, WGCNA, clustering de profils, réseau PCSF, rapport) ; le **Résumé Pipeline Bulk** affiche WGCNA, signatures cellulaires et la mini-matrice des contrastes ; le **Résumé d'import Bulk** porte un badge persistant de concordance counts ↔ métadonnées.
- **Scores de voies par échantillon (4a. Signatures cellulaires)** : GSVA, ssGSEA, PLAGE et z-score sur jeux de gènes Hallmark, PROGENy, DoRothEA ou RDS local — scores relatifs, interprétés intra-échantillon.
- **Réseau de co-expression WGCNA (4b)** : mode « safe » sur les échantillons déclarés, avec QC de batch dédié.
- **Survie & association clinique (4c)** : Kaplan-Meier et Cox appariés aux métadonnées cliniques disponibles.
- **Clustering de profils (4d)** : kmeans sur z-scores par gène, k déclaré entre 2 et 12, seed enregistrée.
- **Dose-réponse / time-course (4e)** : ajustement `drm` par gène (paquet `drc`), EC50, doses strictement positives.
- **Réseau PCSF (5)** : interactome dérivé des voies Reactome par une heuristique Prize-Collecting Steiner Forest — un relais est un co-membre de voie prédit, **pas** une interaction PPI mesurée.
- **Écosystème « Packs » (bibliothèques locales de gènes & palettes)** : scan en lecture seule des packs locaux (`manifest.json`, répertoire surchargeable via `TRANSCRIPTO_PACKS_DIR`) ; librairies GMT locales exécutées via `clusterProfiler::enricher()` (orthologie souris via `babelgene`) ; onglet **Convergence** inter-librairies (BH globale recalculée sur l'union des tests post-seuil + regroupement Jaccard, avec note de réserve méthodologique) ; palettes hex des packs (`<pack>::<palette>`) injectées dans les sélecteurs Bulk/SC/Spatial avec attribution et licence affichées ; **Cloud Enrichr opt-in** (désactivé par défaut — bannière et consentement explicite requis).
- **Usage différentiel des transcrits (DTU)** : tests `edgeR::diffSpliceDGE` (Simes/F) sur une table `tx2gene`, volcano + tracés de switch d'isoformes, générateur `tx2gene` hors-ligne (`org.Hs.eg.db` / `org.Mm.eg.db` / `TxDb` / GTF).
- **Connectivité CMAP/L1000 hors-ligne** : comparaison d'une signature aux références embarquées, sans accès réseau.
- **Intégration multi-blocs (DIABLO/mixOmics, repli NEMO) & méta-analyse horizontale multi-études** (Stouffer / Fisher / maxP / minP), plus **localisation subcellulaire** des signatures.
- **ORA couplées** : enrichissement des gènes portant les axes PCA et des clusters k-means, avec correction BH globale ; **colinéarité numérique du design** détectée (`|cor| > 0.90`) avant l'ajustement ; **écrêtage q1–q99** des intensités sur les heatmaps Bulk DE.
- **Réseau d'enrichissement** : vue réseau interactive (igraph/plotly) des voies enrichies, disponible dans les modules bulk **et** single-cell.
- **Multi-jeux** : enregistrement de jeux bulk nommés (import, pseudobulk, fusion), comparaison multi-jeux (volcanos à échelle partagée, recouvrement de DEGs, concordance de direction) et fusion de jeux (intersection exacte des gènes, ComBat-seq optionnel avec batch = jeu d'origine).
- **Visualisation et enrichissement** : volcano plots, MA plots, heatmaps, comparaisons Venn/UpSet multi-contrastes et analyse de voies ORA/GSEA — plus une **ORA directionnelle** (limma `goana`/`kegga`) qui teste la direction Up/Down **par voie** sur la table DE complète (fond obligatoire déclaré, barcodeplot limma par voie).
- *Note scientifique* : les résultats d’analyse de voies doivent être interprétés au regard de l’univers de fond choisi et du mapping des identifiants. Le consensus de rangs multi-méthodes est une aide exploratoire, pas une méta-analyse formelle.

### Transcriptomique spatiale

- **Import étendu** : Visium, Visium HD (layouts pris en charge, pooling optionnel en super-bins 2×2 / 4×4), Xenium, CosMx, Slide-seq et **MERSCOPE/MERFISH**, sous réserve de compatibilité avec les layouts de fichiers standards.
- **Architecture sur disque** : les grands jeux spatiaux utilisent BPCells pour conserver les matrices de comptages sur disque, tandis que des représentations légères de type sketch/métadonnées permettent une analyse interactive en RAM.
- **Exécution asynchrone** : les opérations lourdes passent par un pool de démons `mirai` (timeouts, vérifications de santé, cache par jeu de données, bouton de réinitialisation des démons, **boutons d'annulation** sur la DE Bulk, la déconvolution et le clustering spatiaux), avec journaux de tâches ; les imports et certains replis restent toutefois synchrones (bloquants).
> Les tâches asynchrones restent attachées à la session R locale. Ne fermez pas RStudio ni R pendant leur exécution. Les calculs sont volontairement plafonnés pour limiter la saturation RAM et la création excessive de processus sur stations de travail.
- **Analyse spatiale** : QC spatial, analyse de gènes spatialement variables de type Moran, clustering spatial léger tenant compte du voisinage, option **BANKSY (AGF)** et clustering bayésien de niches **MRF**. L'approche de voisinage s'inspire des principes de BANKSY mais n'est pas une implémentation complète ni interchangeable du paquet BANKSY original.
- **Déconvolution** : RCTD, transfert de labels depuis une référence et approches de type LDA (`STdeconvolve`, au lock). La référence est **partagée** (préparée une fois dans Import > Spatial, réutilisée par RCTD et Label Transfer — ou prise depuis l'**objet Single-Cell actif** de la session), avec garde-fous de validation.
- **Multi-échantillons et niches** : intégration par sketch respectueuse de la mémoire, avec correction de batch optionnelle, **abondance différentielle spatiale (Spatial Milo)**, et analyse de niches fondée sur la composition des voisinages locaux.
- **Backend disque** : BPCells est le backend sur disque ; seul le sketch RAM est garanti portable dans une session sauvegardée.
- **Visualisations avancées** : superpositions histologiques, vues spatiales/embeddings liées, sélection ROI au lasso, exploration de marqueurs de ROI (DE Wilcoxon sur backend BPCells) et export de sous-ensembles.
- *Note scientifique* : la précision de la déconvolution dépend fortement de la qualité de la référence, de la compatibilité entre plateformes et du contexte tissulaire. Ces méthodes sont destinées à l’exploration scientifique et ne sont pas validées pour la décision clinique.

## Architecture

Biomentat repose sur une architecture Shiny modulaire. La logique analytique réutilisable est séparée de l'interface, les modules orchestrent les workflows, et les résultats exportables conservent la provenance nécessaire à leur interprétation.
Le développement suit une approche testée et orientée reproductibilité : les résultats analytiques clés sont validés par des tests automatisés avant d'être exposés dans l'interface.

```text
Biomentat/
├── app.R / global.R
├── i18n/            # translation.json (fr/en)
├── tools/
│   └── pkg_skeleton/  # package tree (DESCRIPTION, NAMESPACE)
│       └── R/         # ALL domain logic: defaults/thresholds, state, validation, provenance, jobs, memory, io, error_state, rdata_io, drive (watcher/allowlist), biomentat_handoff, plotting/theme, sc_* (pipeline, doublets, communication, abundance, velocity, …), bulk_* (import, batch, signatures, wgcna, survival, PCSF, multi, merge, …), spatial_*, report_*
├── R/               # frozen source-list manifest (R/.sources_manifest.txt)
├── modules/         # import/ (sc, bulk, spatial, geo, rdata picker), sc/, bulk/, bulk_de/, spatial/ (+ deconv sub-modules)
├── tests/           # testthat + 4-tier opaque-box e2e (tests/e2e/)
├── reports/         # Rmd templates (sc, bulk, spatial + child)
├── desktop/         # Wrapper Tauri v2 + R 4.6.2 portable + splash hors-ligne
├── docker/          # Dockerfile.bh01 (R 4.6.2, utilisateur non root biomentat) + lanceurs 1 clic ; .dockerignore racine (ni .git, ni docs, ni données, ni fichiers IPC drive dans l'image)
├── scripts/         # renv bootstrap, MCP server, release gates, scripts offline seed, sources manifest
└── renv/            # lock + activate
```

L'état inter-modules passe par le `reactiveValues` partagé (`global_data`) ; les calculs lourds (spatial, DE bulk, pipeline auto SC) passent par ExtendedTask et le pool de démons `mirai`. Les modules lisent leurs paramètres dans `defaults.R`/`thresholds.R` de l'arbre du paquet — aucune valeur magique en dur. La liste des `source()` de `app.R` est figée par un manifeste vérifié machine (`R/.sources_manifest.txt`, généré par `tools/sources_manifest.R`).

## Serveur MCP local et pilotage par agent (optionnel)

Pour le développement et l'audit, Biomentat embarque un **serveur MCP local** (Model Context Protocol) sur stdio — `scripts/mcp_server.R` — qui permet à un agent IA (ZCode, Claude Desktop, VS Code…) d'observer et, de façon strictement contrôlée, de piloter une session **vivante** de l'application :

- **Transport** : JSON-RPC 2.0 natif sur stdio (`jsonlite` uniquement), lancé depuis la racine du projet avec `Rscript --no-init-file scripts/mcp_server.R` — le drapeau est obligatoire (le `.Rprofile` du projet écrirait sinon sur stdout et corromprait le transport). Diagnostic : `Rscript --no-init-file scripts/mcp_server.R --check`.
- **23 outils inscrits** (identité serveur `biomentat-drive` ; recomptage avec le diagnostic `--check`) : 15 outils `transcripto_drive_*` et 8 outils hub (`transcripto_capabilities`, `transcripto_sc_summary`, `transcripto_cross_omics_summary`, `transcripto_query_s3_store`, `transcripto_analyze_cmap`, routeur ×2, état du viewer spatial). Strictement en lecture seule, sans effet de bord (`readOnlyHint = TRUE`) : `transcripto_drive_status`, `transcripto_drive_read_result`, `transcripto_drive_state` — digest passif de `state.json`, `transcripto_drive_snapshot` — photo instantanée, `transcripto_drive_datasets` — listing du répertoire de datasets, `transcripto_drive_read_audit` — digest du journal `agent_audit.jsonl` de session, et les outils hub `transcripto_capabilities`, `transcripto_sc_summary`, `transcripto_cross_omics_summary`, `transcripto_query_s3_store`, `transcripto_analyze_cmap`, `transcripto_router_search_tools`, `transcripto_spatial_viewer_state`. Armement contrôlé (`transcripto_drive_set_armed`), Écritures contrôlées (`transcripto_drive_read` — lecture bornée de l'artefact exporté courant **et écriture du scénario JSON sous session armée**, donc pas strictement en lecture seule ; `transcripto_drive_set_inputs`, `transcripto_drive_run`, `transcripto_drive_wait` avec observation, `transcripto_drive_export`, `transcripto_drive_import` — import de données vers un module d'import ; `transcripto_drive_abort_inflight` — déblocage d'urgence, purge de `scenario.json` ; `transcripto_drive_export_audit` — écriture du notebook d'audit ; `transcripto_router_call_tool` — dispatch dynamique vers un outil inscrit en allowlist, donc pas strictement en lecture seule non plus).
- **Toute écriture passe par un dépôt de fichiers `tools/_drive/*.json`** (file-drop) sous une allowlist gelée de modules, boutons et entrées — le serveur ne démarre jamais l'application et n'exécute jamais d'analyse lui-même. Les exports lisibles par l'agent sont limités aux **13 routes déclarées** (`TS_DRIVE_EXPORT_ROUTES`).
- **Routeur/viewer durcis (`d1b9a18`)** : lecteurs d'audit confinés à une allowlist d'extensions, confinement de chemin en refus fermé (M2), validation typée L1–L3 avant tout dispatch dynamique du routeur (`ts_mcp_router_validate_call`) ; couvert par `tests/testthat/test-mcp-router-viewer.R`.
- **Deux modes de visibilité, un seul protocole** : `headless` ou `visible` (vrai onglet navigateur) — seul le client change, le contrat IPC reste identique.
- Gabarits clients dans `mcp.examples/` (formats vérifiés pour les lanceurs actifs ; répertoire local, non suivi par git) ; plan et documentation détaillée dans `docs/` (local, non suivi).

- **Contrat d'ingestion `biomentat-exchange/v1`** : la CLI headless `tools/biomentat_handoff.R` valide un drop amont (manifeste, matrice de counts, samplesheet) et écrit un `validation.json` — utilisable sans application lancée.
- **Maîtrise opérateur** : l'application affiche l'état du contrôle par agent, permet de le basculer, montre l'identifiant de session dérivé et permet de reprendre une session armée par une session morte.

> Le pilotage par agent est un outil de développement/validation, local-first : il ne contourne aucune validation de l'application et n'envoie aucune donnée hors de la machine.

## Installation

### 1. Cloner le dépôt

```bash
git clone https://github.com/Bio-MG/Biomentat.git
cd Biomentat
```

> `docs/` (statuts, contrats, audits, analyses) et `tools/_drive/` sont **locaux uniquement** (gitignorés ; seuls quelques fichiers `docs/` forcés sont suivis) et `config/` ne contient que `.gitkeep`. Un clone frais n'embarque donc ni `docs/STATUS.md`, ni `docs/contracts/`, ni `docs/release/`, ni les gabarits `mcp.examples/`.

### 2. Installer les dépendances (recommandé : renv)

Le projet utilise **renv** pour restaurer un environnement R reproductible. Travaillez depuis la racine du dépôt cloné afin que `.Rprofile` puisse activer `renv`.
Dans R ou RStudio :
```r
setwd("path/to/Biomentat")
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::restore()
```
Si la restauration échoue ou sur une nouvelle machine, lancez le script bootstrap depuis la racine du dépôt :
```r
source("scripts/renv_bootstrap.R")
```
> Important : lancez toujours l'application depuis la racine du projet. `app.R` vérifie explicitement que la librairie `renv` du projet est active et échoue avec une erreur claire sinon.

*Installation manuelle (déconseillée, développeurs uniquement) : ce n'est pas la voie supportée pour reproduire l'environnement de référence — préférez `renv::restore()`.*

```r
# Noyau CRAN (miroir de required_packages dans global.R)
install.packages(c("shiny", "bslib", "ggplot2", "dplyr", "DT", "patchwork",
                   "viridis", "ggrepel", "plotly", "bsicons", "future",
                   "shinyFiles", "fs", "igraph", "Matrix", "reshape2",
                   "shinyjs", "circlize", "rmarkdown", "zip", "mirai",
                   "leaflet", "scattermore", "ape", "RANN", "irlba", "png",
                   "RColorBrewer", "shinyWidgets", "shinycssloaders", "svglite"))

# Bioconductor (moteurs d'analyse + ComBat-seq optionnel)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Seurat", "SeuratObject", "SingleR", "celldex",
                       "SingleCellExperiment", "DESeq2", "edgeR", "limma",
                       "ComplexHeatmap", "slingshot", "sva"))

# Chargés en différé (intégration Harmony, pseudotemps destiny, sf)
install.packages(c("harmony", "destiny", "sf"))
```

*Note : les dépendances spatiales (BPCells, spacexr, schard), AnnData et RCTD s'installent séparément ; `renv::restore()` reste l'installation complète supportée. `renv.lock` fige aussi `presto` (marqueurs), `STdeconvolve` (déconvolution LDA), `babelgene` (orthologie des packs), `lme4`/`variancePartition` (moteur dream) et `mixOmics` (multi-blocs, repli NEMO).*

### Dépendances optionnelles par fonctionnalité

| Fonctionnalité | Dépendance principale | Si absente |
| :--- | :--- | :--- |
| Matrices spatiales sur disque | BPCells | Pas de backend disque (tout en RAM) |
| Déconvolution RCTD | spacexr | RCTD indisponible |
| Lecture `.h5ad` robuste | schard | Repli vers SeuratDisk ou échec |
| Visium HD (parquet) | arrow | Import HD incomplet (alternative légère : nanoparquet) |
| Inférence de lignées | slingshot | Trajectoire limitée au pseudotemps graphe |
| scCODA | Environnement Python + dépendances scCODA | scCODA indisponible (erreur guidée) |
| Doublets (SC) | scDblFinder | Sans `scDblFinder` : QC doublets indisponible |
| ARN ambiant opt-in (SC) | celda (`decontX`) ou SoupX | Sans `celda`/`SoupX` : décontamination ambiante indisponible (erreur classée `sc_ambient_package_missing`) |

*Note : les workflows spatiaux peuvent exiger des packages supplémentaires tels que `BPCells`, `mirai`, `RANN` et `spacexr`. scCODA requiert un environnement **Python 3.13** dédié (`python_env_sccoda/` ou variable `TS_SCCODA_PYTHON`) — sans lui, une erreur classée avec guidance est levée, sans repli silencieux. CellChat (épinglé), LIANA, `drc`, `GSVA` et `WGCNA` sont inclus dans `renv.lock` — aucune installation séparée ; en leur absence (installation manuelle), les moteurs de communication natifs restent indisponibles avec une erreur guidée, l'import de résultats externes restant disponible. Le PDF par domaine requiert TinyTeX ; le rapport consolidé 4F génère un HTML autonome sans pandoc.*

### 3. Lancer l’application

```r
shiny::runApp()
```

Vous pouvez aussi ouvrir `app.R` dans RStudio puis cliquer sur **Run App**.

### Environnement recommandé

| Composant | Recommandation |
| :--- | :--- |
| **Version de R** | 4.6.2 (Bioconductor 3.24, `684` paquets gelés dans `renv.lock`) |
| **IDE** | RStudio (recommandé pour le développement et le débogage) — ouvrir `biomentat.Rproj` pour activer renv |
| **RAM (usage courant)** | 16 Go minimum |
| **RAM (grands jeux de données)** | 32 Go recommandés pour les grands jeux single-cell ou spatiaux |
| **Calcul** | L’exécution CPU-only est entièrement prise en charge ; aucun GPU n’est requis |
| **Stockage** | Un espace disque local rapide et suffisant est essentiel pour les fichiers temporaires, les rapports et les données spatiales BPCells |

### Distributions alternatives (Docker & Desktop Tauri v2)

- **Docker / GHCR (`docker/Dockerfile.bh01`)** : image `R 4.6.2` vérifiée hors-ligne (`--network=none`), exécutée sous l'utilisateur non root `biomentat` (uid 10001) ; un `.dockerignore` racine garde `.git`, docs, caches hôtes, données locales et fichiers IPC drive hors de l'image ; lanceurs 1 clic (`docker/run_biomentat_docker.sh` / `.ps1`) et workflow GHCR opt-in (`workflow_dispatch`). Montez les dossiers hôtes en lecture seule (`:ro`, défaut des lanceurs) ou rendez-les accessibles en écriture à l'uid 10001.
- **Desktop Tauri v2 (`desktop/`)** : wrapper léger Windows/macOS embarquant `R 4.6.2` portable (CSP loopback strict, arrêt propre des processus enfants) ; voir `desktop/README.md` et `scripts/build_offline_seed.{sh,ps1}` pour générer `biomentat-offline-seed-r4.6.2-<os>-<arch>.tar.zst`.
- **Nettoyage des démons** : `Rscript tools/kill_zombies.R` (support `--json` et repli Unix) inspecte et nettoie les processus `mirai`/`Rscript` orphelins.

## Workflows typiques

### Single-cell RNA-seq

1. Importez des données compatibles (dossiers 10x, `.rds`, `.h5`, `.h5ad` ou `.loom`).
2. Mappez facultativement les identifiants géniques vers des symboles standards.
3. Lancez le pipeline (automatique 1 clic ou guidé) : QC, normalisation, PCA, clustering et UMAP/t-SNE.
4. Annotez les types cellulaires avec SingleR.
5. Explorez les marqueurs, les corrélations géniques et les enrichissements de voies.
6. Exportez un rapport paramétré ou un script R reproductible.

### Bulk RNA-seq

1. Importez des matrices de comptages bruts de type entier et les métadonnées correspondantes. *(N’utilisez pas de valeurs TPM/FPKM pré-normalisées pour l’expression différentielle.)*
2. Mappez facultativement les identifiants géniques.
3. Appliquez filtrage et VST, puis examinez la PCA et le QC de corrélation entre échantillons.
4. Définissez le design expérimental, examinez les alertes relatives aux covariables et spécifiez les contrastes.
5. Lancez l’expression différentielle (DESeq2, edgeR ou limma-voom).
6. Explorez les résultats avec volcano/MA plots, heatmaps et comparaisons Venn/UpSet multi-contrastes.
7. Réalisez l’analyse de voies et exportez le rapport HTML/PDF multi-contrastes ou le script R.

### Transcriptomique spatiale

1. Importez des données spatiales (Visium, Visium HD, Xenium, CosMx ou Slide-seq).
2. Examinez les métriques de QC spatial et appliquez les filtres de spots/cellules.
3. Lancez le clustering spatial tenant compte du voisinage et/ou l’analyse de gènes spatialement variables de type Moran.
4. Préparez et validez facultativement un jeu de données single-cell de référence.
5. Lancez la déconvolution (RCTD, transfert de labels ou LDA).
6. Visualisez les résultats avec superpositions histologiques, vues liées et sélection de ROI au lasso.
7. Réalisez facultativement une intégration multi-échantillons par sketch ou une analyse de composition des niches.

## Métadonnées expérimentales (condition / réplicat)

Les analyses A-vs-B du domaine Single-Cell — pseudobulk DE, Milo, scCODA, et tous
les plots par condition — exigent que **chaque échantillon porte une CONDITION et
un RÉPLICAT**. Une CONDITION est une propriété de l'*échantillon* (ex. « contrôle »
vs « traité »), jamais de la cellule ; le RÉPLICAT distingue les échantillons
biologiques d'un même groupe et fait de l'échantillon l'unité de réplication.

Le panneau **« 0.5 Métadonnées — condition / réplicat »** de l'onglet Single-Cell
remplit ce contrat :

1. **Table design éditable** — un échantillon par ligne (détecté depuis
   `orig.ident`) ; les colonnes condition / replicate sont éditables directement
   dans la table.
2. **« Déduire depuis les noms »** — parse automatique des conventions
   `A_1` / `A-1` / `A.1` / `B2` (condition en préfixe) ou `1a` / `2b`
   (condition en suffixe). Le découpage « collé » ne s'applique qu'aux codes de
   condition d'**une seule lettre** : un nom comme `patient1` est déclaré
   indéductible (condition = nom, réplicat vide à compléter) plutôt que de
   fabriquer un réplicat.
3. **Jointure CSV** — « …ou joindre un CSV de design » : un fichier
   `sample,condition[,replicate]` rempli la table ; tout échantillon manquant
   est signalé (aucune valeur fabriquée).
4. **Récapitulatif + application unique** — le récap liste les bloqueurs
   (condition constante, réplicat unique = pseudo-réplication…) ; le bouton
   « ✅ Appliquer le design à l'objet SC » commit l'ensemble en une fois, purge
   les résultats dépendants et alimente le récap pseudobulk (comptes
   pseudo-échantillons par condition, alerte plan saturé) ainsi que la bannière
   du Volcano.

Sans design appliqué, les analyses conditionnelles restent volontairement
inaccessibles (l'application ne devine jamais un plan expérimental). Avec des
réplicats biologiques (ex. 3 vs 3), préférez le **Pseudobulk** à la comparaison
au niveau cellule pour éviter la pseudo-réplication.

## Travailler avec de grands jeux de données

Biomentat intègre des garde-fous spécifiques pour gérer les limites de mémoire et de calcul sur des stations de travail :

- **Utilisez les workflows de sketch** : pour les grands jeux single-cell ou spatiaux, activez les options de sketch Seurat 6.0.1 ou l’intégration spatiale par sketch afin d’éviter le chargement des matrices complètes en RAM.
- **Respectez les limites du stockage sur disque** : ne forcez pas les matrices de comptages spatiales complètes en mémoire ; utilisez les tâches asynchrones fournies et adossées à BPCells.
- **Exploitez les aperçus** : utilisez les visualisations d’aperçu/sous-échantillonnées proposées par l’interface et réservez les exports pleine fidélité au rapport final.
- **Gérez le stockage temporaire** : assurez-vous que le `tempdir()` de R ou l’emplacement de cache configuré dispose d’un espace libre suffisant, en particulier pour les imports volumineux `.h5` ou `.h5ad` et les artefacts BPCells.
- **Échelonnez les opérations lourdes** : sur une station avec 32 Go de RAM, exécutez une seule analyse lourde à la fois, par exemple une déconvolution spatiale ou une recherche de marqueurs à grande échelle.
- **Utilisez un stockage local rapide** : conservez les données brutes, les rapports générés et les répertoires BPCells sur des disques locaux rapides, par exemple NVMe SSD, plutôt que sur des volumes réseau.

### Barre latérale système

- Afficher l'usage mémoire et l'état des objets chargés.
- Déclencher un nettoyage mémoire explicite.
- Ajuster la limite mémoire par tâche parallèle.
- Ajuster la taille maximale d'upload.
- Vérifier si les objets SC/Bulk/Spatial sont chargés et si le pipeline principal a tourné.
- Sauvegarder/restaurer une session de travail.
- Changer la langue de l'interface entre français et anglais.

> Sur une machine 32 Go, n'allouez pas toute la RAM physique à une seule tâche.

### Sauvegarde et restauration de session

La barre latérale permet de sauvegarder/charger une session `.rds`. Les objets SC, Bulk et le sketch spatial sont sérialisés, ainsi que les résultats Bulk étendus, les sorties DA/rareté SC, les jeux Spatial multi-échantillons, la Vélocité et la Communication ; un estimateur calibré affiche la taille `.rds` avant écriture. Des **checkpoints automatiques opt-in** (désactivés par défaut — rétention 3 fichiers, plafond 4 Gio) sauvegardent la session en arrière-plan de façon asynchrone. Pour les données spatiales adossées à BPCells, les matrices complètes restent liées aux artefacts sur disque. Après restauration sur une autre machine ou après déplacement/nettoyage des fichiers, le sketch spatial peut rester visualisable mais le clustering/la déconvolution peuvent exiger une ré-importation. La référence scRNA-seq partagée (RCTD/transfert de labels) peut aussi nécessiter une ré-importation si son artefact local est manquant. Une session `.rds` n'est ni une archive universelle des données brutes ni un substitut à un stockage organisé des fichiers sources.

## Reproductibilité et utilisation scientifique

Biomentat favorise la recherche reproductible grâce à l’export de rapports HTML/PDF paramétrés et de scripts R spécifiques à chaque domaine, qui récapitulent les étapes analytiques effectuées dans l’interface.

Le **rapport consolidé (4F)** va plus loin : les rapports sont des **compilateurs d'état + provenance**, jamais des ré-exécuteurs d'analyses. Le compilateur agrège les résultats des domaines **sans ré-exécution**, produit un HTML autonome et un bundle d'export (manifeste, tables de résultats fidèles, script R reproductible, sessionInfo). Il génère aussi un **brouillon de « Matériel & Méthodes »** déterministe (FR/EN) dérivé de la provenance enregistrée. Aucune donnée brute n'est embarquée par défaut. La provenance est obligatoire pour toute section du rapport consolidé — le validateur rejette la provenance incomplète. Le contrat consolidé couvre **14 domaines de résultats** (markers, pseudobulk, corrélation génique, voies, trajectoire, vélocité, communication, abondance différentielle — design, Milo, scCODA et vues croisées —, comparaison multi-jeux bulk, bulk, spatial) ; le rapport de domaine Single-Cell restitue en option les tables canoniques vitesse ARN, communication cellulaire et abondance différentielle (tables pures, aucun recalcul).

**Exports avancés** : export d'un **Biomentat-Lite** autonome (mini-application de consultation embarquant les résultats) ; diagramme + CSV d'**attrition de cohorte** ; notebook d'audit **Quarto (`.qmd`)** ; et une **CLI batch headless** (`tools/biomentat_cli.R` : `bulk_de`, `meta_de` — méta-analyse multi-études, `attrition`) pour enchaîner les traitements sans interface.

**Couche de divulgation statistique** (`tools/pkg_skeleton/R/stat_disclosure.R`) : les résultats inférentiels portent un enregistrement de divulgation explicite, affiché en bannière — les modèles de survie Cox/glmnet indiquent si la validation repose sur une validation croisée imbriquée ou sur les mêmes données (`c3f963b`), et les résultats de communication cellule-cellule (LIANA) signalent les p ajustés NA (`38f975c`).

**Environnement gelé :** `renv` est la voie supportée pour figer l'environnement (voir `docs/RENV_SETUP.md` + `scripts/renv_bootstrap.R`). Les paquets GitHub-only (BPCells, spacexr, schard, …) s'installent via `renv::install()`.

La reproductibilité et la validité scientifique dépendent également :

- Des fichiers d’entrée exacts et de leur formatage.
- Des versions précises de R, Bioconductor et des packages dépendants.
- De la version des bases d’annotation, par exemple `org.Hs.eg.db`, utilisée lors de l’analyse.
- Des paramètres explicitement choisis par l’utilisateur.

**Bonnes pratiques :**

- Enregistrez votre `sessionInfo()` lors du partage ou de la publication de résultats.
- Conservez et partagez le fichier `renv.lock` fourni avec vos fichiers sources, métadonnées, paramètres et exports de provenance pour reconstruire l'environnement d'analyse.
- Considérez l’application comme une aide analytique. Tous les résultats nécessitent une revue biologique et statistique indépendante ; Biomentat ne remplace ni un design d’étude rigoureux, ni le jugement en contrôle qualité, ni l’expertise du domaine.

### Types d'exports

| Export | Finalité |
| :--- | :--- |
| Rapport de domaine | Résumer l'analyse Bulk/Single-Cell/Spatial effectuée dans ce module. |
| Rapport Single-Cell consolidé | Compiler les résultats et la provenance disponibles sans relancer les calculs. |
| Script R reproductible | Documenter les paramètres et les étapes exécutées dans l'interface. |
| Tables de résultats | Exporter les résultats filtrés ou complets par module. |
| Bundle d'export | Regrouper manifeste, tables, script et session info là où proposé. |

> Un rapport exporté documente l'état et les résultats au moment de sa génération ; il ne remplace ni la conservation des données sources, de `renv.lock`, des métadonnées et des artefacts sur disque nécessaires aux grands jeux spatiaux.

## Qualité logicielle

- **Tests** : suite `testthat` + e2e (**542 fichiers `test-*.R`**, 553 fichiers `.R` dans `tests/testthat/` à `55d5bb7`). Dernier run consolidé 100 % vert (shardé N=6) : **2026-12-25** (`ac57b4e` + clôture `91cb980`) — **500 fichiers, 26 606 PASS / 0 FAIL / 0 ERROR / 13 SKIP**. Dernier relevé sur disque (`QC/full_suite_results_sharded.txt`, 2026-12-26) : **515 fichiers, 27 147 PASS / 7 FAIL / 0 ERROR / 13 SKIP** (échecs triés comme dérive d'épingles de test). Non relancée depuis (MODE BOOST) : tests ciblés + gardes. **Bac à sable de test isolé** : `TRANSCRIPTO_DRIVE_ROOT` / `TRANSCRIPTO_CHECKPOINT_DIR` pointent par défaut sur des racines temporaires propres à chaque run (`d627caa` ; retrait `BIOMENTAT_TEST_NO_SANDBOX=1`). **Runner shardé N=6** : `tools/launch_shards.R` (garde RAM par spawn, mode `--plan`) + `tools/run_full_suite.R` (partition LPT déterministe, racines drive isolées par shard), fusion validée par `tools/compare_shard_equiv.R` (équivalence par fichier avec le run monolithique) ; registre de conformité C6–C10 via `tools/status_ledger.py` (`--check`). Pendant le développement : tests ciblés du périmètre modifié + gardes ; suite complète en fin de version.
- **E2E opaque-box (4 tiers)** : `tests/e2e/` — 18 fichiers exécutés via `tests/e2e/runner.R` (headless, détection de capacités) ; 614 assertions, 0 FAIL / 0 SKIP (double run vert 2026-10-27). Les boots e2e sont conditionnés par `TS_E2E=1`, avec nettoyage automatique des processus enfants d'un boot échoué.
- **Garde anti-duplication** : `tools/check_duplication.R` (relevé 2026-11-13 : 1 erreur cat.4 `mod_spatial_deconv.R:168-182` ↔ `refviz:91-105` ; 2026-11-22 : PASS monolithique mais fail=1 shardé sur ce test ; re-mesuré 2026-11-28 à `b4844d0` : **0 erreur**, bloc cat.4 résolu entre-temps, 7 avertissements mous préexistants — `docs/STATUS.md` §0).
- **Garde de conventions** : `tools/check_conventions.R` (règles C1–C17 + C9b, 0 erreur obligatoire) + **garde d'atteignabilité** : `tools/check_reachability.R --strict` (tout fichier de domaine atteignable depuis `app.R`, `global.R`, `modules/`, `scripts/` ou une entrée d'allowlist explicite ; `6d42350`).
- **Contrats figés** : **40 contrats de résultats** (`docs/contracts/`), couverts par **28 tests** `*contract*freeze*` — toute modification = code + test + doc simultanément.
- **Gates release** : `scripts/verify_release_gates.R` (lock valide, i18n sans doublon, aucun chemin local dans les fichiers suivis).
- **Docs release** : `docs/release/` (matrice de durcissement 14 catégories, limitations connues, compatibilité, baseline de performance) — **local uniquement**, non suivi par git (absent d'un clone frais).

## Feuille de route

- [x] Localisation de l'interface en anglais et support de l'internationalisation (bilingue fr/en live).
- [x] RNA Velocity, communication cellule-cellule (import CellChat/CellPhoneDB), abondance différentielle (Milo + scCODA + vues croisées), rapport consolidé SC + provenance.
- [x] Option Slingshot pour l'inférence de lignées (quand le paquet est installé).
- [x] Gates de release, suite de tests, renv, packaging V1.0.0.
- [x] Refonte UX/UI V1.1 : pipeline auto 1 clic mutualisé (panneau 0 dans les trois domaines), SC en 5 sections parent avec DA nidifiée, conteneur Spatial (accordéon d'étapes + résultats à droite), étapes Bulk numérotées, saut « Aller au mapping des IDs », GEO « Source publique (GEO) » — zéro changement de comportement scientifique.
- [x] Vague Bulk V2 : ComBat-seq, scores de voies & signatures cellulaires (GSVA/ssGSEA/PLAGE/z-score), WGCNA, survie KM/Cox, clustering de profils, dose-réponse, réseau PCSF, réseau d'enrichissement interactif.
- [x] Multi-jeux : enregistrement, comparaison et fusion de jeux bulk, pont pseudobulk, double jeu SC.
- [x] Communication cellule-cellule : moteurs natifs CellChat & LIANA (calcul dans l'app) + vues de contexte (spatial, trajectoire, vélocité, perturbation in silico).
- [x] Rôles de signalisation (émetteur / récepteur / médiateur) par centralité CellChat native, avec vue dédiée et export CSV.
- [x] Rareté par population (analyse descriptive mono-condition).
- [x] Serveur MCP local (23 outils) + protocole drive de pilotage contrôlé d'une session vivante par un agent ; contrat d'ingestion `biomentat-exchange/v1` (CLI de validation headless).
- [x] Détection des doublets (`scDblFinder`) & décontamination ARN ambiante opt-in (`SoupX` / `celda` `decontX`) dans le pipeline single-cell.
- [x] Exécution asynchrone (ExtendedTask/mirai) pour la DE bulk et le pipeline auto single-cell.
- [x] Moteur limma moderne pour les plans bulk appariés/bloqués (`duplicateCorrelation` + `voomWithQualityWeights`, seuil `treat.lfc` optionnel).
- [x] ORA directionnelle goana/kegga (table DE complète, Up/Down par voie) + barcodeplot par voie.
- [x] Intégrations single-cell natives v5 au-delà d'Harmony : rPCA et CCA (`IntegrateLayers`).
- [x] Vague CCC W2.2 : vue alluviale 3 tiers, vérification L-R single-cell, comparaison différentielle de conditions, perturbation in silico multi-cibles/voie/population.
- [x] Vitesse directionnelle (alignement T_ij, corrélation récepteur–vélocité) + scVelo opt-in asynchrone durci (NUL/UTF-8, entrée sparse CSC) + bundle de vélocité persistant entre sessions.
- [x] Suite shardée N=6 (orchestrateur + comparateur d'équivalence + registre C6–C10 `status_ledger.py`), mode d'affichage {Complet|Spécialisé}, brouillon Matériel & Méthodes depuis la provenance, moteur dream (plans mixtes).
- [x] Écosystème « Packs » : bibliothèques GMT locales (ORA `enricher()`), onglet Convergence inter-librairies (BH globale + Jaccard), palettes des packs (Bulk/SC/Spatial), Cloud Enrichr opt-in avec consentement.
- [x] Bulk étendu : DTU + générateur `tx2gene` hors-ligne, moteur MNAR/MAR, connectivité CMAP/L1000 hors-ligne, mode omique générique & tables DE pré-calculées, DIABLO/NEMO multi-blocs, méta-analyse horizontale multi-études, localisation subcellulaire, ORA couplées PCA/k-means, colinéarité numérique du design, écrêtage q1–q99.
- [x] Découverte de jeux structurée : tables à 4 colonnes, filtres texte/validité, dossiers persistés (`dataset_dirs.json`), démos `.rda` 1 clic (SC/Bulk/Spatial), cartes KPI + journal GEO.
- [x] Spatial avancé : ingestion MERSCOPE/MERFISH, pooling super-bins Visium HD 2×2/4×4, BANKSY (AGF), niches bayésiennes MRF, Spatial Milo, DE Wilcoxon ROI sur BPCells, référence partagée depuis l'objet SC actif.
- [x] Annulation asynchrone (`mirai::stop_mirai()`) sur DE Bulk, déconvolution et clustering spatiaux ; nettoyage des démons à l'arrêt de l'application.
- [x] Checkpoints de session opt-in (asynchrones, désactivés par défaut) + sauvegarde/restauration `.rds` étendue (Bulk, DA/rareté SC, Spatial multi-échantillons, Vélocité, Communication).
- [x] Exports avancés : Biomentat-Lite autonome, attrition de cohorte (diagramme + CSV), notebook d'audit Quarto `.qmd`, CLI batch headless `tools/biomentat_cli.R`.
- [x] Single-Cell performances & UX : marqueurs `presto`, budget UMAP adaptatif stratifié, tracés WebGL, barre Précédent/Suivant, écrêtage q1–q99, diagnostics multi-échantillons (perte de gènes à la fusion, aberrations réplicats).
- [x] Optimisations *lossless* (`OPT-4a/b/c`) : lots chirurgicaux `L0`/`L1`/`L2` prouvés (`0` dérive numérique, `0` contrat cassé).
- [x] Docker `R 4.6.2` / GHCR (`P0.3`) : `docker/Dockerfile.bh01` aligné sur `R 4.6.2`, vérificateur hors-ligne `--network=none`, lanceurs 1 clic et workflow CI opt-in, utilisateur non root + `.dockerignore` racine (hygiène H1).
- [x] Shell 3-Personas (`P1.1`) : sélecteur `Guided` / `Expert` / `Reviewer` (verrou serveur `is_reviewer_readonly()`) dans la barre latérale système.
- [x] Pre-Sequencing Clinic (`P1.2`) : simulateur de puissance R pur (Bulk NB, SC pseudobulk, Spatial FOV), audit CSV de design et export FR/EN de justification.
- [x] CLI cycle de vie des démons (`P1.3`) : `tools/kill_zombies.R --json` avec repli Unix et hooks de fermeture `app.R`.
- [x] Perturbation in silico & repositionnement (`P2.1`) : scoring d'inversion/connectivité BYO-Parquet (`duckdb` + `nanoparquet`) et propagation TF exploratoire (`decoupleR`).
- [x] Co-Pilote Bio-AI 100 % local (`P2.2`) : intégration native `Ollama` / `LM Studio` loopback strict, accès MCP en lecture seule, approbation humaine `dry_run` et `agent_audit.jsonl` ; durcissement E3 (`1b81127`) : garde egress, consentement explicite au fournisseur, échappement XSS, rédaction des données teintées.
- [x] Desktop Tauri v2 + Offline Seed (`P3.1`) & `UX-21` : scaffold Tauri v2, scripts offline seed (`.sh`/`.ps1`), matrice CI `workflow_dispatch` et scrollbar sticky indépendante sur la sidebar Bulk.
- [x] Vague de durcissement (2026-12-30/31) : Bio-AI E3 (`1b81127`), MCP routeur/viewer M1/M2 + L1–L3 (`d1b9a18`), garde d'atteignabilité E4 (`6d42350`), couche de divulgation statistique partagée E5 (`7774709`, `c3f963b`, `38f975c`), bac à sable de test isolé E6 (`d627caa`).
- [ ] Choix élargis d'intégration single-cell (au-delà de Harmony / rPCA / CCA — `mnn` non exposé).
- [ ] Extension continue des workflows spatiaux et des analyses fondées sur des références (régulons spatiaux et pyramide OME-NGFF côté backend uniquement, sans câblage UI).

## Contribuer

Les contributions sont les bienvenues. Si vous souhaitez contribuer :

1. Ouvrez d’abord une issue afin de discuter de la motivation biologique ou technique du changement.
2. Pour les rapports de bug, fournissez un exemple minimal reproductible, votre système d’exploitation, votre version de R et le message d’erreur complet.
3. Évitez d’ajouter de grands fichiers de données à Git ; utilisez des données synthétiques ou fortement sous-échantillonnées pour les tests.
4. Soumettez une pull request avec des commits clairs et ciblés.

## Obtenir de l’aide

En cas de problème, ouvrez une GitHub Issue en incluant :

- Votre système d’exploitation et votre version de R.
- Les versions des packages clés, par exemple Seurat, DESeq2 et BPCells.
- Le format des données d’entrée et un exemple minimal reproductible, si le partage des données le permet.
- Le message d’erreur complet de la console ou une capture d’écran de l’erreur dans l’interface.


## Licence

Ce projet est distribué sous licence **GNU GPL-3** (résolution Q2 du PRE_ROADMAP §3a, 2026-11-13 — cohérent avec `tools/pkg_skeleton/DESCRIPTION` et la famille des dépendances d'analyse ; les packages permissifs liés restent intacts). Consultez le fichier `LICENSE` à la racine du dépôt pour le texte complet.

---
