---
title: 'Biomentat: An Offline-Strict, Multi-Omics R/Shiny Workbench with Million-Cell Scaling'
tags:
  - R
  - Shiny
  - bioinformatics
  - multi-omics
  - single-cell
  - spatial transcriptomics
  - proteomics
  - reproducibility
authors:
  - name: Bio-MG
    affiliation: 1
    # Replace with full author name(s), ORCID(s), and institutional affiliation(s) prior to JOSS submission.
affiliations:
  - name: Independent / Replace with Institutional Affiliation
    index: 1
date: 20 December 2026
bibliography: paper.bib
---

# Summary

Modern biological studies routinely combine Bulk RNA-seq, single-cell transcriptomics, spatial omics, and mass-spectrometry-based proteomics, post-translational modifications (PTM), lipidomics, and metabolomics. Researchers seeking interactive, code-free exploration alongside reproducible statistical pipelines often have to stitch together separate ecosystems—such as `Seurat` [@hao2024dictionary] and `BPCells` [@parks2024bpcells] in R, `Scanpy` [@wolf2018scanpy] and `PyDESeq2` [@muzellec2023pydeseq2] in Python, or domain-specific web servers that upload sensitive datasets to external cloud infrastructure.

**Biomentat** is an open-source (`GPL-3.0`), bilingual (French/English), **offline-strict** R/Shiny workbench that unifies these modalities in a single local application. Built on R `4.6.2` and Bioconductor `3.24` with pinned `renv` dependencies, Biomentat emphasizes memory safety at million-cell scale, cross-language numerical verification, deterministic provenance export, and zero mandatory outbound network access (`BIOMENTAT_OFFLINE_STRICT=TRUE`).

# Statement of Need

Interactive multi-omics software faces four recurring trade-offs in laboratory and clinical settings:

1. **Fragmented workflows across modalities.** Bulk RNA-seq (`DESeq2` [@love2014deseq2], `edgeR` [@robinson2010edger], `limma` [@ritchie2015limma]), single-cell (`Seurat`), spatial transcriptomics, and non-transcriptomic omics (proteomics/MNAR, PTM site enrichment, lipidomics LION-style ontology, metabolomics MSEA) are typically served by disconnected tools with incompatible export formats and inconsistent statistical defaults.
2. **Memory exhaustion on large atlases.** Interactive Shiny applications often load full dense or sparse matrices into RAM, becoming unusable on modern single-cell or high-definition spatial datasets exceeding hundreds of thousands of observations.
3. **Opaque, non-reproducible interactive state.** Graphical analyses frequently omit the exact differential-expression engine, reference factor level, filtering thresholds, or random seeds needed to reproduce results outside the UI.
4. **Network and privacy constraints.** Air-gapped hospital, biotech, and core-facility workstations cannot rely on cloud-hosted analysis portals or silent runtime downloads.

Biomentat addresses all four constraints simultaneously within a single clean-room `GPL-3.0` codebase backed by automated regression testing and verified offline container execution.

# Architecture and Key Features

## Unified Multi-Omics Pipeline

Biomentat separates pure computational logic (`tools/pkg_skeleton/R/`) from reactive Shiny modules (`modules/`), enforced continuously by static convention and duplication guards (`tools/check_conventions.R` and `tools/check_duplication.R`). Across its modules, the platform exposes **781 cataloged output capabilities**, covering:

- **Bulk RNA-seq:** `DESeq2`, `edgeR`, and `limma-voom` differential expression with explicit reference-level releveling, WebGL2-accelerated volcano plots (`plotly` `scattergl` with real `log2FoldChange` and `-log10(padj)` axes, Up/Down/NS coloring, and threshold lines), pathway/network enrichment, survival, dose-response, and multi-dataset comparison.
- **Generic Omics (`T9`):** Modality-aware ingestion and health checks (suppressing transcriptomic-only warnings such as mitochondrial gene checks on proteomics/lipidomics), MNAR/MAR missingness diagnostics, offline LION-style lipid ontology enrichment, multi-field PTM phosphosite parsing and site-level volcano plots, and metabolomics MSEA.
- **Single-Cell Transcriptomics:** Automatic disk-backed `BPCells` conversion for large datasets, fast C++ marker scoring (`scrapper`) alongside Wilcoxon/t-test/LRT, quantitative Sketch-versus-Full fidelity metrics with 95% error disclosure, trajectory differential expression, and hybrid/vector SVG and PDF export for large WebGL2 embeddings.
- **Spatial Transcriptomics:** Visium and high-definition binned data support, interactive lasso/ROI selection with spatial-UMAP linking, probabilistic co-localization (`hoodscanR`), spatial autocorrelation (`Voyager`), imaging QC engine disclosure, pyramidal image viewing (`OpenSeadragon`), and SpatialData OME-NGFF Zarr + DuckDB export.

## Extensibility, Automation, and Offline Reproducibility

Biomentat includes an isolated, manifest-validated plugin loader (`plugin.json` via `ts_plugin_load_dir()`), a confined Model Context Protocol (MCP) automation server with explicit path sandboxing and write-approval gates, and reproducible report templates (`reports/*.Rmd`) that render explicit *Not run* placeholders rather than silently dropping unchecked sections. Session checkpoints preserve `BPCells` matrix directory links with SHA-256 checksum relinking across restores.

# Performance and Numerical Validation

All claims in the Biomentat benchmark suite are backed by reproducible artifacts stored in the repository:

- **Million-cell memory efficiency:** Single-cell processing scales to **1.306M neurons** at **4,533.91 MB RSS** and **1.01M cells** at **2,158.79 MB RSS** using disk-backed `BPCells` workflows.
- **GPU and WebGL2 acceleration:** On a local RTX 5070 Ti benchmark over **1M cells** stored on NVMe, GPU-accelerated computation completed in **41.86 s** while WebGL2 rendering sustained **94.67 fps**.
- **Cross-language numerical verification:** Golden-reference tests confirm **54/54** exact R reference checks, perfect correlation against `PyDESeq2 0.7.0` (`r = 1.0`) and `decoupler-py 2.3.1` [@badia2022decoupler] (`r = 1.0`), and concordant clustering against `Scanpy` (`ARI = 0.6017`).
- **Automated test coverage and CI:** The full sharded test suite (`O40`, `N = 6`) covers **473/473 test files** (**25,038 passing expectations**). End-to-end offline reproducibility is verified via a zero-cache Linux Docker build with `renv::restore()` and `--network=none` HTTP `200` serving (GitHub Actions workflow `bh01-docker-offline.yml`, run `50546568819`, `48m14s` green).

# Availability and Community

Biomentat is freely available under the GNU General Public License v3.0 at https://github.com/Bio-MG/Biomentat. Contributor onboarding, code of conduct, security disclosure, governance, and issue/PR templates are included in the repository to support external review and co-maintainer onboarding.

# Acknowledgements

We thank the maintainers of the open-source R, Bioconductor, Python, and WebGL ecosystems—including Seurat, BPCells, DESeq2, edgeR, limma, Scanpy, PyDESeq2, decoupler, and Plotly—whose foundational methods make reproducible multi-omics integration possible.

# References
