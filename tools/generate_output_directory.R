#!/usr/bin/env Rscript
# tools/generate_output_directory.R
# Code-scanned generator for the Biomentat Output Directory (Skeleton Tree).
# Scans modules/, app.R, and reports/ to produce:
#   - docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.md
#   - docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.html
#   - docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.json
# Usage: Rscript tools/generate_output_directory.R

suppressPackageStartupMessages({
  library(jsonlite)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# Read UTF-8 text file safely.
.read_lines_utf8 <- function(path) {
  readLines(path, warn = FALSE, encoding = "UTF-8")
}

# Write UTF-8 text file with pure LF line endings.
.write_lines_lf <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  txt <- paste0(paste(lines, collapse = "\n"), "\n")
  writeBin(charToRaw(enc2utf8(txt)), con)
}

# Escape HTML special characters.
.html_esc <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

# Classify Shiny output render call into Plot / Table / Export / UI/Metric.
.classify_render <- function(expr_text) {
  if (grepl("downloadHandler", expr_text, fixed = TRUE)) {
    return("Export")
  }
  if (grepl("renderPlot|renderPlotly|renderGirafe|renderImage|biomentatWebGL|sc_webgl_scatter", expr_text)) {
    return("Plot")
  }
  if (grepl("renderDT|renderDataTable|renderTable", expr_text)) {
    return("Table")
  }
  if (grepl("renderUI|renderPrint|renderText|renderValueBox", expr_text)) {
    return("UI/Metric")
  }
  "Other"
}

# Detect primary R/Python packages or computational engines referenced in a file.
.detect_engines <- function(lines, path) {
  txt <- paste(lines, collapse = "\n")
  candidates <- c(
    "DESeq2", "edgeR", "limma", "PolySTest", "Seurat", "BPCells", "SingleR",
    "Nebulosa", "MiloR", "scCODA", "CellChat", "LIANA", "NicheNet",
    "Slingshot", "Monocle3", "Voyager", "hoodscanR", "RCTD", "WGCNA",
    "clusterProfiler", "fgsea", "DEGreport", "survival", "drc", "WebGL2",
    "ggiraph", "plotly", "ComplexHeatmap", "UpSetR", "ggplot2", "DT",
    "scattermore", "ragg", "mirai", "duckdb"
  )
  patterns <- c(
    DESeq2 = "DESeq2|DESeqDataSet",
    edgeR = "edgeR|DGEList|glmQLFit",
    limma = "limma|lmFit|eBayes|voom",
    PolySTest = "PolySTest|polystest",
    Seurat = "Seurat|DimPlot|FeaturePlot|FindAllMarkers|RunUMAP",
    BPCells = "BPCells|bpcells",
    SingleR = "SingleR",
    Nebulosa = "Nebulosa|plot_density|nebulosa",
    MiloR = "miloR|Milo|testNhoods",
    scCODA = "sccoda|scCODA",
    CellChat = "CellChat|cellchat",
    LIANA = "liana|LIANA",
    NicheNet = "nichenetr|NicheNet",
    Slingshot = "slingshot|Slingshot",
    Monocle3 = "monocle3|Monocle3",
    Voyager = "Voyager|SpatialFeatureExperiment|runMoransI",
    hoodscanR = "hoodscanR|scanHoods",
    RCTD = "spacexr|RCTD",
    WGCNA = "WGCNA|blockwiseModules",
    clusterProfiler = "clusterProfiler|enrichGO|enrichKEGG|GSEA",
    fgsea = "fgsea",
    DEGreport = "DEGreport|degPatterns",
    survival = "survival|survfit|coxph",
    drc = "\\bdrc\\b|drm\\(",
    WebGL2 = "webgl2|biomentat_webgl2|sc_webgl_scatter",
    ggiraph = "ggiraph|renderGirafe|girafe",
    plotly = "plotly|renderPlotly|ggplotly|plot_ly",
    ComplexHeatmap = "ComplexHeatmap|Heatmap\\(",
    UpSetR = "UpSetR|upset\\(|ggupset",
    ggplot2 = "ggplot\\(",
    DT = "DT::|renderDT|datatable\\(",
    scattermore = "scattermore",
    ragg = "ragg",
    mirai = "mirai",
    duckdb = "duckdb"
  )
  hits <- character(0)
  for (nm in candidates) {
    if (grepl(patterns[[nm]], txt, ignore.case = FALSE)) {
      hits <- c(hits, nm)
    }
  }
  if (length(hits) == 0L) {
    return("Shiny / Base R")
  }
  paste(head(hits, 4L), collapse = ", ")
}

# Map a module file path to its top-level Branch and human-readable Step.
.map_branch_step <- function(rel_path) {
  bn <- basename(rel_path)
  if (grepl("^modules/import/", rel_path)) {
    step_map <- c(
      "mod_import_sc.R" = "0. Import Single-Cell",
      "mod_import_bulk.R" = "0. Import Bulk / Generic Omics",
      "mod_import_spatial.R" = "0. Import Spatial",
      "mod_geo.R" = "0. NCBI GEO Fetch",
      "mod_rdata_picker.R" = "0. RData / RDS Picker",
      "mod_dataset_dirs_options.R" = "0. Saved Directories"
    )
    return(list(branch = "Import & Data Staging", step = step_map[[bn]] %||% bn))
  }
  if (grepl("^modules/bulk", rel_path)) {
    step_map <- c(
      "mod_bulk.R" = "0. Bulk Shell & Auto-Pipeline",
      "mod_bulk_datasets.R" = "0. Multi-Dataset Manager",
      "mod_bulk_mapping.R" = "0. ID Mapping",
      "mod_bulk_filter.R" = "1. Filter & QC / PCA",
      "mod_bulk_filter_export.R" = "1. Filter & QC Export",
      "mod_bulk_de.R" = "2. Differential Expression Shell",
      "mod_bulk_de_ui.R" = "2. DE Controls",
      "mod_bulk_de_engine.R" = "2. DE Engine",
      "mod_bulk_de_run.R" = "2. DE Execution",
      "mod_bulk_de_pairwise.R" = "2a. DE Pairwise Contrasts",
      "mod_bulk_de_viz.R" = "2b. DE Volcano / MA / Heatmap",
      "mod_bulk_de_multimethod.R" = "2c. DE Multi-Method Concordance",
      "mod_bulk_de_venn.R" = "2d. DE Venn / UpSet Overlap",
      "mod_bulk_de_summary.R" = "2e. DE Summary & Rank Stability",
      "mod_bulk_de_export.R" = "2. DE Exports",
      "mod_bulk_pathways.R" = "3a. Pathways (ORA / GSEA)",
      "mod_bulk_pathways_export.R" = "3a. Pathways Export",
      "mod_bulk_pattern.R" = "3b. Pattern Clustering",
      "mod_bulk_pattern_export.R" = "3b. Pattern Export",
      "mod_bulk_wgcna.R" = "3c. WGCNA Co-Expression",
      "mod_bulk_wgcna_export.R" = "3c. WGCNA Export",
      "mod_bulk_network.R" = "3d. Gene Network",
      "mod_bulk_network_export.R" = "3d. Network Export",
      "mod_bulk_signatures.R" = "3e. Signature Scoring",
      "mod_bulk_signatures_export.R" = "3e. Signatures Export",
      "mod_bulk_survival.R" = "4a. Survival (KM / Cox)",
      "mod_bulk_dose_response.R" = "4b. Dose-Response (IC50/EC50)",
      "mod_bulk_merge.R" = "4c. Merge Datasets",
      "mod_bulk_multi.R" = "4d. Multi-Dataset Integration",
      "mod_bulk_report.R" = "5. Bulk Complete Report",
      "mod_biostat_tree.R" = "Unmounted — Biostat Tree"
    )
    return(list(branch = "Bulk RNA-seq", step = step_map[[bn]] %||% bn))
  }
  if (grepl("^modules/sc/", rel_path)) {
    step_map <- c(
      "mod_sc.R" = "0. SC Shell & Auto-Pipeline",
      "mod_sc_mapping.R" = "0. ID Mapping",
      "mod_sc_metadata.R" = "0. Design Metadata",
      "mod_sc_datasets.R" = "0. Multi-Dataset Manager",
      "mod_sc_qc.R" = "0b. Multi-Sample SCTK-QC",
      "mod_sc_pipeline.R" = "1. Preprocessing / Integration / GPU",
      "mod_sc_annotation.R" = "1a. Annotation (SingleR / MapQuery)",
      "mod_sc_annotation_export.R" = "1a. Annotation Export",
      "mod_sc_rarity.R" = "1b. Population Rarity",
      "mod_sc_viz.R" = "1c. Exploration & Visualization",
      "mod_sc_viz_export.R" = "1c. Visualization Export",
      "mod_sc_markers.R" = "1d. Cluster Markers",
      "mod_sc_markers_export.R" = "1d. Markers Export",
      "mod_sc_pseudobulk.R" = "2a. Pseudobulk DE",
      "mod_sc_da_design.R" = "2b-A. DA Design Audit",
      "mod_sc_da_milo.R" = "2b-B1. Milo Differential Abundance",
      "mod_sc_da_sccoda.R" = "2b-B2. scCODA Compositional DA",
      "mod_sc_da_cross.R" = "2b-C. DA Cross-Method View",
      "mod_sc_corr.R" = "3a. Gene Correlation Network",
      "mod_sc_pathways.R" = "3b. Pathways (ORA / GSEA)",
      "mod_sc_pathways_export.R" = "3b. Pathways Export",
      "mod_sc_communication.R" = "3c. Cell-Cell Comm (CellChat/LIANA)",
      "mod_sc_communication_nichenet.R" = "3c. NicheNet Ligand Activity",
      "mod_sc_communication_spatial.R" = "3c. Comm Spatial Context",
      "mod_sc_communication_trajectory.R" = "3c. Comm Trajectory Context",
      "mod_sc_communication_velocity.R" = "3c. Comm Velocity Context",
      "mod_sc_communication_perturbation.R" = "3c. Comm Perturbation",
      "mod_sc_trajectory.R" = "4a. Trajectory (Slingshot / Monocle3)",
      "mod_sc_trajectory_export.R" = "4a. Trajectory Export",
      "mod_sc_velocity.R" = "4b. RNA Velocity",
      "mod_sc_report_consolidated.R" = "5. SC Control & Consolidated Report"
    )
    return(list(branch = "Single-Cell RNA-seq", step = step_map[[bn]] %||% bn))
  }
  if (grepl("^modules/spatial/", rel_path)) {
    step_map <- c(
      "mod_spatial.R" = "0. Spatial Shell & Auto-Pipeline",
      "mod_spatial_qc.R" = "1. Spatial QC",
      "mod_spatial_pipeline.R" = "2. Clustering & Spatial Stats",
      "mod_spatial_cluster.R" = "2b. Spatial Clustering",
      "mod_spatial_viz.R" = "3. Spatial Visualization",
      "mod_spatial_viz_roi.R" = "3b. ROI Lasso & DE",
      "mod_spatial_deconv.R" = "4. Deconvolution",
      "mod_spatial_deconv_ui.R" = "4. Deconvolution UI",
      "mod_spatial_deconv_reference.R" = "4. Deconvolution SC Ref",
      "mod_spatial_deconv_refviz.R" = "4. Deconvolution Ref Viz",
      "mod_spatial_deconv_outputs.R" = "4. Deconvolution Plots & Tables",
      "mod_spatial_niche.R" = "5. Spatial Niches (hoodscanR)",
      "mod_spatial_transfer.R" = "6a. Label Transfer",
      "mod_spatial_lr.R" = "6b. Spatial Ligand-Receptor",
      "mod_spatial_multi.R" = "7. Multi-Sample Integration",
      "mod_spatial_export.R" = "8. Spatial Exports",
      "mod_spatial_report.R" = "9. Spatial Complete Report"
    )
    return(list(branch = "Spatial Transcriptomics", step = step_map[[bn]] %||% bn))
  }
  list(branch = "Global, Session & Cross-Omics", step = sub("\\.R$", "", bn))
}

# Scan report templates and report engines for supported sections & keywords.
.scan_report_coverage <- function() {
  bulk_rmd <- paste(.read_lines_utf8("reports/bulk_report_template.Rmd"), collapse = "\n")
  sc_rmd <- paste(.read_lines_utf8("reports/sc_report_template.Rmd"), collapse = "\n")
  sp_rmd <- paste(c(
    .read_lines_utf8("reports/spatial_report_template.Rmd"),
    .read_lines_utf8("reports/spatial_report_dataset_child.Rmd")
  ), collapse = "\n")

  .extract_sections <- function(txt) {
    m <- gregexpr('"([a-z0-9_]+)"\\s*%in%\\s*(?:params\\$)?sections', txt, perl = TRUE)
    raw <- regmatches(txt, m)[[1]]
    unique(sub('^"([a-z0-9_]+)".*$', "\\1", raw, perl = TRUE))
  }

  list(
    bulk_sections = .extract_sections(bulk_rmd),
    bulk_text = bulk_rmd,
    sc_sections = .extract_sections(sc_rmd),
    sc_text = sc_rmd,
    spatial_sections = .extract_sections(sp_rmd),
    spatial_text = sp_rmd
  )
}

# Determine Report Status for an extracted Shiny output row.
.determine_report_status <- function(branch, rel_path, output_id, out_type, rpt) {
  bn <- basename(rel_path)

  if (bn %in% c("mod_biostat_tree.R", "mod_bio_ai.R")) {
    return("Unmounted")
  }
  if (out_type == "Export") {
    return("Standalone Export")
  }
  if (branch == "Import & Data Staging") {
    return("UI-only (Staging)")
  }
  if (branch == "Global, Session & Cross-Omics") {
    if (grepl("mod_study_cart|mod_cross_omics_hub", rel_path)) {
      return("In Consolidated")
    }
    return("UI-only (Shell)")
  }

  if (branch == "Bulk RNA-seq") {
    if (bn == "mod_bulk_filter.R" && grepl("pca|qc|sample_cor|boxplot|density", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn %in% c("mod_bulk_de_viz.R", "mod_bulk_de_pairwise.R") &&
        grepl("volcano|ma_plot|heatmap", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn %in% c("mod_bulk_de_venn.R") && grepl("upset", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn %in% c("mod_bulk_de.R", "mod_bulk_de_run.R", "mod_bulk_de_pairwise.R", "mod_bulk_de_summary.R") &&
        grepl("de_table|results_table|contrast_summary|summary_table", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn == "mod_bulk_pathways.R" && grepl("plot|barplot|dotplot|table", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    return("UI-only")
  }

  if (branch == "Single-Cell RNA-seq") {
    if (bn == "mod_sc_pipeline.R" && grepl("qc|umap|dim", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn == "mod_sc_annotation.R" && grepl("^annot_", output_id)) {
      return("In Report")
    }
    if (bn == "mod_sc_rarity.R" && grepl("rarity_plot|rarity_table|rarity_summary", output_id)) {
      return("In Report")
    }
    if (bn == "mod_sc_markers.R" && grepl("table_markers", output_id)) {
      return("In Report")
    }
    if (bn == "mod_sc_corr.R" && grepl("correlation_network|correlation_table", output_id)) {
      return("In Report")
    }
    if (bn == "mod_sc_pathways.R" && grepl("pathway|enrichment", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn == "mod_sc_trajectory.R" && grepl("traj_plot|trajectory_plot|pseudotime_dist", output_id)) {
      return("In Report")
    }
    if (bn == "mod_sc_communication.R" && grepl("comm_table|canonical_table", output_id)) {
      return("In Report")
    }
    if (bn %in% c("mod_sc_da_milo.R", "mod_sc_da_sccoda.R") && grepl("_table$", output_id)) {
      return("In Report")
    }
    if (bn == "mod_sc_viz.R") {
      return("In Consolidated")
    }
    if (bn == "mod_sc_report_consolidated.R") {
      return("In Report")
    }
    return("UI-only")
  }

  if (branch == "Spatial Transcriptomics") {
    if (bn == "mod_spatial_qc.R" && grepl("qc|violin|spatial", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn %in% c("mod_spatial_pipeline.R", "mod_spatial_cluster.R") &&
        grepl("cluster|moran|umap", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn %in% c("mod_spatial_deconv.R", "mod_spatial_deconv_outputs.R") &&
        grepl("deconv|prop|scatterpie|spatial|table", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn == "mod_spatial_niche.R" && grepl("niche_map|niche_table", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn == "mod_spatial_multi.R" && grepl("umap|sizes|table", output_id, ignore.case = TRUE)) {
      return("In Report")
    }
    if (bn == "mod_spatial_viz.R") {
      return("In Consolidated")
    }
    return("UI-only")
  }

  "UI-only"
}

# Scan all R files under modules/ and app.R for Shiny output$ definitions.
.scan_module_outputs <- function(rpt) {
  files <- c("app.R", sort(list.files("modules", pattern = "\\.R$", recursive = TRUE, full.names = TRUE)))
  rows <- list()

  for (f in files) {
    rel <- gsub("\\\\", "/", f)
    lines <- .read_lines_utf8(f)
    if (length(lines) == 0L) next
    engines <- .detect_engines(lines, rel)
    bs <- .map_branch_step(rel)

    n <- length(lines)
    idx <- grep("output\\$([A-Za-z0-9_]+)\\s*<-", lines, perl = TRUE)
    for (i in idx) {
      ln <- lines[i]
      if (grepl("^\\s*#", ln)) next
      m <- regexec("output\\$([A-Za-z0-9_]+)\\s*<-\\s*(.*)$", ln, perl = TRUE)
      parts <- regmatches(ln, m)[[1]]
      if (length(parts) < 3L) next
      out_id <- parts[2]
      rhs <- paste(lines[i:min(n, i + 4L)], collapse = " ")
      out_type <- .classify_render(rhs)
      if (out_type == "Other") next

      rpt_status <- .determine_report_status(bs$branch, rel, out_id, out_type, rpt)
      rows[[length(rows) + 1L]] <- data.frame(
        branch = bs$branch,
        step = bs$step,
        output_id = out_id,
        type = out_type,
        report_status = rpt_status,
        engine = engines,
        source = paste0(rel, "#L", i),
        notes = "",
        stringsAsFactors = FALSE
      )
    }
  }

  do.call(rbind, rows)
}

# Expand multi-mode visualizations (mod_sc_viz.R viz_type) as explicit leaf nodes.
.expand_sc_viz_modes <- function() {
  modes <- list(
    c("viz_mode:dim", "Plot", "1c. Exploration & Visualization", "In Report", "Seurat, ggplot2 / WebGL2", "DimPlot (UMAP / PCA / t-SNE / DM)"),
    c("viz_mode:feature", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Seurat, ggplot2 / WebGL2", "FeaturePlot (synced with PiP gradient)"),
    c("viz_mode:violin", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Seurat, ggplot2", "Violin Plot"),
    c("viz_mode:stacked_violin", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Seurat, ggplot2", "Stacked Violin"),
    c("viz_mode:ridge", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ggridges, ggplot2", "Ridge Plot"),
    c("viz_mode:raincloud", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ggridges, ggplot2", "Raincloud + Wilcoxon BH brackets (v1.5 H-02)"),
    c("viz_mode:scatter", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ggplot2", "Gene-Gene Scatter"),
    c("viz_mode:correlation_matrix", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ggplot2 / ComplexHeatmap", "Gene Correlation Matrix"),
    c("viz_mode:multi_sample", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Seurat, ggplot2", "Multi-Sample Split Comparison"),
    c("viz_mode:volcano", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ggplot2, ggrepel", "Cell-Level Volcano"),
    c("viz_mode:heatmap", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Seurat", "DoHeatmap"),
    c("viz_mode:heatmap_hier", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ComplexHeatmap", "Hierarchical ComplexHeatmap"),
    c("viz_mode:heatmap_annotated", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Seurat, ComplexHeatmap", "Annotated Heatmap (v1.5 H-05)"),
    c("viz_mode:density_2d", "Plot", "1c. Exploration & Visualization", "In Consolidated", "ggplot2", "2D Kernel Density"),
    c("viz_mode:nebulosa_kde", "Plot", "1c. Exploration & Visualization", "In Consolidated", "Nebulosa, ggplot2", "Weighted KDE & Joint Co-Expression (v1.5 H-04)"),
    c("viz_mode:reduction_3d", "Plot", "1c. Exploration & Visualization", "UI-only", "plotly", "3D Interactive Reduction"),
    c("viz_mode:webgl2_1m", "Plot", "1c. Exploration & Visualization", "UI-only", "WebGL2, JavaScript", "1M+ Cell GPU Scatter (60 FPS)")
  )
  do.call(rbind, lapply(modes, function(m) {
    data.frame(
      branch = "Single-Cell RNA-seq",
      step = m[3],
      output_id = m[1],
      type = m[2],
      report_status = m[4],
      engine = m[5],
      source = "modules/sc/mod_sc_viz.R#L59",
      notes = m[6],
      stringsAsFactors = FALSE
    )
  }))
}

# Build Generic Omics capability rows (Proteomics/PTM, Lipidomics, Metabolomics)
# grounded in UPSTREAM bundles and Bulk/DE/Pathways adapters.
.build_generic_omics_rows <- function() {
  specs <- list(
    # Proteomics & PTM
    c("Generic Omics — Proteomics & PTM", "0. Import & MNAR Detection", "proteo_mnar_audit", "UI/Metric", "In Report", "UPSTREAM / mod_import_bulk", "modules/import/mod_import_bulk.R", "Detects MAR vs MNAR missingness (e.g. 76.4% NA in PTM)"),
    c("Generic Omics — Proteomics & PTM", "1. QC & Imputation", "proteo_pca_qc", "Plot", "In Report", "limma / ggplot2", "modules/bulk/mod_bulk_filter.R", "Adapted Bulk PCA & sample correlation"),
    c("Generic Omics — Proteomics & PTM", "1. QC & Imputation", "proteo_missingness_heatmap", "Plot", "Missing (Blind Spot)", "ComplexHeatmap / ggplot2", "—", "Sample-wise missingness & MNAR/MAR pattern plot"),
    c("Generic Omics — Proteomics & PTM", "1. QC & Imputation", "proteo_imputation_diag", "Plot", "Missing (Blind Spot)", "ggplot2", "—", "Pre/post-imputation intensity distribution shift"),
    c("Generic Omics — Proteomics & PTM", "2. Differential Abundance", "proteo_polystest_de", "Table", "In Report", "PolySTest / limma", "modules/bulk_de/mod_bulk_de_engine.R", "Ranked protein/PTM DE table"),
    c("Generic Omics — Proteomics & PTM", "2. Differential Abundance", "proteo_volcano_ma", "Plot", "In Report", "ggplot2 / plotly", "modules/bulk_de/mod_bulk_de_viz.R", "Volcano & MA plots"),
    c("Generic Omics — Proteomics & PTM", "2b. PTM Site-Level", "ptm_site_table_volcano", "Plot", "Missing (Blind Spot)", "ptm_sites.tsv", "—", "Dedicated PTM site motif / kinase-substrate enrichment (KSEA) & protein-normalized site view"),
    c("Generic Omics — Proteomics & PTM", "3. Pathways", "proteo_ora_gsea", "Plot", "In Report", "clusterProfiler / fgsea", "modules/bulk/mod_bulk_pathways.R", "Gene-mapped pathway enrichment"),

    # Lipidomics
    c("Generic Omics — Lipidomics", "0. Import & Lipid Parser", "lipid_class_import", "Table", "UI-only (Staging)", "UPSTREAM / mod_import_bulk", "modules/import/mod_import_bulk.R", "Lipid species matrix + class/chain metadata"),
    c("Generic Omics — Lipidomics", "1. QC & PCA", "lipid_pca_qc", "Plot", "In Report", "limma / ggplot2", "modules/bulk/mod_bulk_filter.R", "Adapted Bulk PCA & sample correlation"),
    c("Generic Omics — Lipidomics", "2. Differential Abundance", "lipid_de_volcano_table", "Plot", "In Report", "limma / ggplot2", "modules/bulk_de/mod_bulk_de_viz.R", "Lipid species DE volcano, MA, heatmap & table"),
    c("Generic Omics — Lipidomics", "2b. Lipid Class & Chain", "lipid_class_bar_bubble", "Plot", "Missing (Blind Spot)", "ggplot2", "—", "Lipid class enrichment & acyl-chain length vs unsaturation heatmap"),
    c("Generic Omics — Lipidomics", "3. Lipid Pathways", "lipid_pathway_reactome", "Plot", "Missing (Blind Spot)", "Reactome / LION", "—", "Lipid ontology (LION) / headgroup-specific enrichment"),

    # Metabolomics
    c("Generic Omics — Metabolomics", "0. Import & Validation", "metab_import_preview", "Table", "UI-only (Staging)", "UPSTREAM / mod_import_bulk", "modules/import/mod_import_bulk.R", "biomentat-metabolomics-v1 (HMDB/KEGG IDs)"),
    c("Generic Omics — Metabolomics", "1. QC & PCA", "metab_pca_qc", "Plot", "In Report", "limma / ggplot2", "modules/bulk/mod_bulk_filter.R", "Adapted Bulk PCA & sample correlation"),
    c("Generic Omics — Metabolomics", "2. Differential Abundance", "metab_de_volcano_table", "Plot", "In Report", "limma / ggplot2", "modules/bulk_de/mod_bulk_de_viz.R", "Metabolite DE volcano, MA, heatmap & table"),
    c("Generic Omics — Metabolomics", "3. Metabolite Pathways", "metab_kegg_msea", "Plot", "Missing (Blind Spot)", "KEGG / MSEA", "—", "Metabolite Set Enrichment Analysis (MSEA) & HMDB/KEGG topology map (RNA-only GMTs miss small molecules)")
  )
  do.call(rbind, lapply(specs, function(s) {
    data.frame(
      branch = s[1],
      step = s[2],
      output_id = s[3],
      type = s[4],
      report_status = s[5],
      engine = s[6],
      source = s[7],
      notes = s[8],
      stringsAsFactors = FALSE
    )
  }))
}

# Compute per-branch summary counts (Plots, Tables, Exports, Report coverage).
.summarize_branches <- function(df) {
  branches <- unique(df$branch)
  rows <- lapply(branches, function(b) {
    sub_df <- df[df$branch == b, , drop = FALSE]
    analyt <- sub_df[sub_df$type %in% c("Plot", "Table"), , drop = FALSE]
    n_plots <- sum(sub_df$type == "Plot")
    n_tables <- sum(sub_df$type == "Table")
    n_exports <- sum(sub_df$type == "Export")
    n_in_rpt <- sum(analyt$report_status %in% c("In Report", "In Consolidated"))
    n_ui_only <- sum(grepl("^UI-only", analyt$report_status))
    n_missing <- sum(analyt$report_status == "Missing (Blind Spot)")
    denom <- n_in_rpt + n_ui_only + n_missing
    cov_pct <- if (denom > 0L) round(100 * n_in_rpt / denom, 1) else 0
    data.frame(
      branch = b,
      plots = n_plots,
      tables = n_tables,
      exports = n_exports,
      in_report = n_in_rpt,
      ui_only = n_ui_only,
      blind_spots = n_missing,
      coverage_pct = cov_pct,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Build docs/OUTPUT_DIRECTORY.md lines.
.render_markdown <- function(df, summary_df, rpt) {
  now_str <- format(Sys.time(), "%Y-%m-%d %H:%M")
  lines <- c(
    "# Biomentat — Output Directory & Full-Report Skeleton Tree",
    "",
    paste0("> **Auto-generated** by `tools/generate_output_directory.R` on ", now_str, "."),
    "> Maps every UI Plot, Table, Export, and Generic Omics capability against Full Report coverage (`reports/*.Rmd`).",
    "",
    "## 1. Executive Coverage Summary",
    "",
    "| Branch | Plots | Tables | Exports | In Report / Consol. | UI-only | Blind Spots | Report Coverage |",
    "|---|---:|---:|---:|---:|---:|---:|---:|"
  )
  for (i in seq_len(nrow(summary_df))) {
    r <- summary_df[i, ]
    lines <- c(lines, sprintf(
      "| %s | %d | %d | %d | %d | %d | %d | **%.1f%%** |",
      r$branch, r$plots, r$tables, r$exports, r$in_report, r$ui_only, r$blind_spots, r$coverage_pct
    ))
  }
  lines <- c(
    lines,
    "",
    paste0("- **Bulk Report sections (`reports/bulk_report_template.Rmd`)**: `", paste(rpt$bulk_sections, collapse = "`, `"), "`"),
    paste0("- **SC Report sections (`reports/sc_report_template.Rmd`)**: `", paste(rpt$sc_sections, collapse = "`, `"), "`"),
    paste0("- **Spatial Report sections (`reports/spatial_report_template.Rmd`)**: `", paste(rpt$spatial_sections, collapse = "`, `"), "`"),
    "",
    "## 2. Report-Gap Matrix (Analytical Plots & Tables Currently `UI-only`)",
    "",
    "| Branch | Step | Output ID | Type | Engine | Source |",
    "|---|---|---|---|---|---|"
  )

  gaps <- df[df$type %in% c("Plot", "Table") & df$report_status == "UI-only", , drop = FALSE]
  if (nrow(gaps) > 0L) {
    for (i in seq_len(nrow(gaps))) {
      g <- gaps[i, ]
      lines <- c(lines, sprintf("| %s | %s | `%s` | %s | %s | `%s` |",
                                g$branch, g$step, g$output_id, g$type, g$engine, g$source))
    }
  }

  lines <- c(
    lines,
    "",
    "## 3. Generic Omics Modality Blind Spots",
    "",
    "| Modality | Step | Missing Capability | Type | Target Engine |",
    "|---|---|---|---|---|"
  )
  blind <- df[df$report_status == "Missing (Blind Spot)", , drop = FALSE]
  for (i in seq_len(nrow(blind))) {
    b <- blind[i, ]
    lines <- c(lines, sprintf("| %s | %s | `%s` (%s) | %s | %s |",
                              b$branch, b$step, b$output_id, b$notes, b$type, b$engine))
  }

  lines <- c(lines, "", "## 4. Complete Skeleton Tree by Branch", "")
  for (br in unique(df$branch)) {
    lines <- c(lines, paste0("### ", br), "")
    sub_df <- df[df$branch == br & df$type != "UI/Metric", , drop = FALSE]
    if (nrow(sub_df) == 0L) {
      lines <- c(lines, "_No analytical plots/tables/exports._", "")
      next
    }
    lines <- c(
      lines,
      "| Step | Output ID | Type | Report Status | Engine / Package | Source / Notes |",
      "|---|---|---|---|---|---|"
    )
    for (i in seq_len(nrow(sub_df))) {
      r <- sub_df[i, ]
      src_note <- if (nzchar(r$notes)) paste0("`", r$source, "` — ", r$notes) else paste0("`", r$source, "`")
      lines <- c(lines, sprintf("| %s | `%s` | %s | **%s** | %s | %s |",
                                r$step, r$output_id, r$type, r$report_status, r$engine, src_note))
    }
    lines <- c(lines, "")
  }
  lines
}

# Build self-contained interactive HTML tree in docs/OUTPUT_DIRECTORY.html.
.render_html <- function(df, summary_df) {
  analyt_df <- df[df$type != "UI/Metric", , drop = FALSE]
  payload_json <- toJSON(analyt_df, auto_unbox = TRUE)
  summary_json <- toJSON(summary_df, auto_unbox = TRUE)

  html <- paste0(
'<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Biomentat — Output Directory & Report-Gap Tree</title>
<style>
  :root {
    --bg: #f8fafc; --card: #ffffff; --text: #0f172a; --muted: #64748b;
    --border: #e2e8f0; --accent: #0ea5e9; --ok: #10b981; --warn: #f59e0b;
    --bad: #ef4444; --consol: #8b5cf6; --export: #64748b;
  }
  body.dark {
    --bg: #0b1120; --card: #111827; --text: #f1f5f9; --muted: #94a3b8;
    --border: #1f2937;
  }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: system-ui, -apple-system, Segoe UI, sans-serif; background: var(--bg); color: var(--text); padding: 24px; }
  .wrap { max-width: 1320px; margin: 0 auto; }
  header { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 12px; margin-bottom: 20px; }
  h1 { margin: 0; font-size: 1.5rem; }
  .sub { color: var(--muted); font-size: 0.9rem; margin-top: 4px; }
  .toolbar { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 18px; align-items: center; }
  input[type="search"] { padding: 8px 12px; border: 1px solid var(--border); border-radius: 8px; background: var(--card); color: var(--text); min-width: 260px; }
  .pill { padding: 6px 12px; border-radius: 999px; border: 1px solid var(--border); background: var(--card); color: var(--text); cursor: pointer; font-size: 0.84rem; }
  .pill.active { background: var(--accent); color: #fff; border-color: var(--accent); }
  .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 12px; margin-bottom: 22px; }
  .kpi { background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 14px; }
  .kpi-title { font-weight: 600; font-size: 0.92rem; margin-bottom: 6px; }
  .kpi-meta { font-size: 0.8rem; color: var(--muted); margin-bottom: 8px; }
  .bar { height: 7px; background: var(--border); border-radius: 999px; overflow: hidden; }
  .bar > span { display: block; height: 100%; background: var(--ok); }
  details.branch { background: var(--card); border: 1px solid var(--border); border-radius: 10px; margin-bottom: 12px; overflow: hidden; }
  summary.branch-hdr { padding: 12px 16px; cursor: pointer; font-weight: 600; display: flex; justify-content: space-between; align-items: center; }
  table { width: 100%; border-collapse: collapse; font-size: 0.84rem; }
  th, td { text-align: left; padding: 8px 12px; border-top: 1px solid var(--border); }
  th { color: var(--muted); font-weight: 600; font-size: 0.78rem; text-transform: uppercase; }
  code { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 0.8rem; }
  .badge { display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 0.74rem; font-weight: 600; color: #fff; }
  .b-in { background: var(--ok); }
  .b-con { background: var(--consol); }
  .b-ui { background: var(--warn); color: #111; }
  .b-miss { background: var(--bad); }
  .b-exp { background: var(--export); }
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div>
      <h1>Biomentat — Output Directory &amp; Full-Report Skeleton</h1>
      <div class="sub">Code-scanned inventory of all Plots, Tables, Exports &amp; Generic Omics capabilities vs Full Report coverage</div>
    </div>
    <button class="pill" onclick="document.body.classList.toggle(\'dark\')">Toggle Dark</button>
  </header>
  <div class="grid" id="kpis"></div>
  <div class="toolbar">
    <input type="search" id="search" placeholder="Search output_id, step, engine, note...">
    <button class="pill active" data-filter="ALL">All</button>
    <button class="pill" data-filter="Plot">Plots</button>
    <button class="pill" data-filter="Table">Tables</button>
    <button class="pill" data-filter="Export">Exports</button>
    <button class="pill" data-filter="UI-only">UI-only (Report Gaps)</button>
    <button class="pill" data-filter="In Report">In Report</button>
    <button class="pill" data-filter="Blind Spot">Blind Spots</button>
  </div>
  <div id="tree"></div>
</div>
<script>
const ROWS = ', payload_json, ';
const SUMMARY = ', summary_json, ';
let activeFilter = "ALL";

function badgeClass(status) {
  if (status === "In Report") return "b-in";
  if (status === "In Consolidated") return "b-con";
  if (status.startsWith("UI-only")) return "b-ui";
  if (status.includes("Blind Spot")) return "b-miss";
  return "b-exp";
}

function renderKPIs() {
  const el = document.getElementById("kpis");
  el.innerHTML = SUMMARY.map(s => `
    <div class="kpi">
      <div class="kpi-title">${s.branch}</div>
      <div class="kpi-meta">${s.plots} Plots · ${s.tables} Tables · ${s.exports} Exports · <b>${s.coverage_pct}%</b> in Report (${s.ui_only} UI-only, ${s.blind_spots} blind spots)</div>
      <div class="bar"><span style="width:${s.coverage_pct}%"></span></div>
    </div>
  `).join("");
}

function renderTree() {
  const q = document.getElementById("search").value.toLowerCase();
  const filtered = ROWS.filter(r => {
    const matchText = !q || [r.branch, r.step, r.output_id, r.engine, r.source, r.notes].join(" ").toLowerCase().includes(q);
    if (!matchText) return false;
    if (activeFilter === "ALL") return true;
    if (["Plot", "Table", "Export"].includes(activeFilter)) return r.type === activeFilter;
    if (activeFilter === "UI-only") return r.report_status === "UI-only";
    if (activeFilter === "In Report") return r.report_status === "In Report" || r.report_status === "In Consolidated";
    if (activeFilter === "Blind Spot") return r.report_status.includes("Blind Spot");
    return true;
  });

  const branches = [...new Set(filtered.map(r => r.branch))];
  const tree = document.getElementById("tree");
  tree.innerHTML = branches.map(b => {
    const items = filtered.filter(r => r.branch === b);
    return `
      <details class="branch" open>
        <summary class="branch-hdr">
          <span>${b}</span>
          <span class="sub">${items.length} outputs</span>
        </summary>
        <table>
          <thead><tr><th>Step</th><th>Output ID</th><th>Type</th><th>Report Status</th><th>Engine</th><th>Source / Notes</th></tr></thead>
          <tbody>
            ${items.map(r => `
              <tr>
                <td>${r.step}</td>
                <td><code>${r.output_id}</code></td>
                <td>${r.type}</td>
                <td><span class="badge ${badgeClass(r.report_status)}">${r.report_status}</span></td>
                <td>${r.engine}</td>
                <td><code>${r.source}</code>${r.notes ? " — " + r.notes : ""}</td>
              </tr>
            `).join("")}
          </tbody>
        </table>
      </details>
    `;
  }).join("");
}

document.querySelectorAll(".pill[data-filter]").forEach(btn => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".pill[data-filter]").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
    activeFilter = btn.dataset.filter;
    renderTree();
  });
});
document.getElementById("search").addEventListener("input", renderTree);
renderKPIs();
renderTree();
</script>
</body>
</html>'
  )
  strsplit(html, "\n", fixed = TRUE)[[1]]
}

# Main entrypoint: scan codebase and write MD, HTML, and JSON directory files.
generate_output_directory <- function() {
  rpt <- .scan_report_coverage()
  scanned <- .scan_module_outputs(rpt)
  viz_modes <- .expand_sc_viz_modes()
  gen_omics <- .build_generic_omics_rows()
  all_rows <- rbind(scanned, viz_modes, gen_omics)
  summary_df <- .summarize_branches(all_rows)

  md_lines <- .render_markdown(all_rows, summary_df, rpt)
  html_lines <- .render_html(all_rows, summary_df)
  json_txt <- toJSON(list(
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    summary = summary_df,
    report_sections = list(
      bulk = rpt$bulk_sections,
      sc = rpt$sc_sections,
      spatial = rpt$spatial_sections
    ),
    outputs = all_rows
  ), auto_unbox = TRUE, pretty = TRUE)

  .write_lines_lf(md_lines, "docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.md")
  .write_lines_lf(html_lines, "docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.html")
  .write_lines_lf(strsplit(json_txt, "\n", fixed = TRUE)[[1]], "docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.json")

  message(sprintf(
    "Generated Output Directory: %d total entries (%d analytical Plots/Tables, %d Exports).",
    nrow(all_rows),
    sum(all_rows$type %in% c("Plot", "Table")),
    sum(all_rows$type == "Export")
  ))
}

if (sys.nframe() == 0L) {
  generate_output_directory()
}
