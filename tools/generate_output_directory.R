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

# Write UTF-8 text file with pure LF line endings and anti-truncation guard.
.write_lines_lf <- function(lines, path) {
  txt <- paste0(paste(lines, collapse = "\n"), "\n")
  raw_bytes <- charToRaw(enc2utf8(txt))
  expected_bytes <- nchar(txt, type = "bytes")
  if (length(raw_bytes) < expected_bytes) {
    stop(sprintf(
      ".write_lines_lf(): UTF-8 encoding truncation detected for '%s' (%d/%d bytes; check LC_CTYPE locale, e.g. fr_FR.UTF-8).",
      path, length(raw_bytes), expected_bytes
    ), call. = FALSE)
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(raw_bytes, con)
  invisible(length(raw_bytes))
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

# Verify section presence and verbatim template token(s) in scanned report content.
.has_rpt_tokens <- function(rpt_sections, rpt_text, section_key = NULL, tokens = character(0)) {
  if (!is.null(section_key) && !section_key %in% rpt_sections) {
    return(FALSE)
  }
  if (length(tokens) == 0L) {
    return(TRUE)
  }
  all(vapply(tokens, function(tok) grepl(tok, rpt_text, fixed = TRUE), logical(1)))
}

# Match an output_id against a named specification list(id = list(section, tokens)).
.match_rpt_spec <- function(output_id, specs, rpt_sections, rpt_text, ok_status = "In Report") {
  sp <- specs[[output_id]]
  if (is.null(sp)) {
    return("UI-only")
  }
  if (.has_rpt_tokens(rpt_sections, rpt_text, sp$section, sp$tokens)) {
    return(ok_status)
  }
  "UI-only"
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
    bulk_specs <- list(
      mod_bulk_filter.R = list(
        plot_pca         = list(section = "pca", tokens = c("plot_bulk_pca")),
        plot_pca_ly      = list(section = "pca", tokens = c("plot_bulk_pca", "render_plot(")),
        plot_batch_scree = list(section = "qc",  tokens = c("plot_bulk_batch_scree"))
      ),
      mod_bulk_de_viz.R = list(
        plot_volcano           = list(section = "volcano",       tokens = c("plot_volcano_bulk")),
        plot_volcano_ly        = list(section = "volcano",       tokens = c("plot_volcano_bulk", "render_plot(")),
        plot_volcano_drilldown = list(section = "volcano",       tokens = c("plot_volcano_replicate_drilldown")),
        plot_ma                = list(section = "volcano",       tokens = c("plot_ma_bulk")),
        plot_ma_ly             = list(section = "volcano",       tokens = c("plot_ma_bulk", "render_plot(")),
        table_de                   = list(section = "table",         tokens = c("build_de_results_dt")),
        proteo_missingness_heatmap = list(section = "generic_omics", tokens = c("ts_plot_missingness_heatmap")),
        proteo_imputation_diag     = list(section = "generic_omics", tokens = c("ts_plot_imputation_diagnostic")),
        mnar_missingness_plot      = list(section = "generic_omics", tokens = c("ts_plot_mnar_missingness")),
        lipid_chain_heatmap        = list(section = "generic_omics", tokens = c("ts_plot_lipid_chain_heatmap")),
        lipid_lion_enrichment_plot = list(section = "generic_omics", tokens = c("ts_plot_lipid_lion_enrichment")),
        lipid_lion_table           = list(section = "generic_omics", tokens = c("ts_lipid_lion_enrichment", "Lipid LION Enrichment")),
        ptm_volcano_plot           = list(section = "generic_omics", tokens = c("ts_plot_ptm_volcano")),
        ptm_ksea_plot              = list(section = "generic_omics", tokens = c("ts_plot_ptm_ksea")),
        ptm_ksea_table             = list(section = "generic_omics", tokens = c("ts_ptm_ksea", "PTM KSEA")),
        ptm_motif_logo_plot        = list(section = "generic_omics", tokens = c("ts_plot_ptm_motif_logo")),
        metab_msea_bubble_plot     = list(section = "generic_omics", tokens = c("ts_plot_metabolomics_msea_bubble")),
        metab_msea_table           = list(section = "generic_omics", tokens = c("ts_metabolomics_msea", "Metabolomics MSEA"))
      ),
      mod_bulk_de_summary.R = list(
        plot_updown  = list(section = NULL, tokens = c("plot_updown_barchart")),
        table_updown = list(section = NULL, tokens = c("params$all_contrasts_summary"))
      ),
      mod_bulk_de_venn.R = list(
        venn_plot               = list(section = NULL, tokens = c("plot_venn_contrasts")),
        venn_intersection_table = list(section = NULL, tokens = c("build_contrast_intersection_dt"))
      ),
      mod_bulk_de_multimethod.R = list(
        mm_venn_plot       = list(section = NULL, tokens = c("plot_venn_contrasts(mm_sets")),
        mm_consensus_table = list(section = NULL, tokens = c("params$multimethod_consensus"))
      ),
      mod_bulk_pathways.R = list(
        pathway_barplot = list(section = "pathway", tokens = c("plot_pathway_barplot")),
        pathway_dotplot = list(section = "pathway", tokens = c("plot_pathway_dotplot")),
        pathway_table   = list(section = "pathway", tokens = c("build_pathway_dt")),
        network_plot    = list(section = "pathway", tokens = c("plot_pathway_network")),
        network_plot_ly = list(section = "pathway", tokens = c("plot_pathway_network", "render_plot(")),
        scores_table    = list(section = "pathway", tokens = c("build_pathway_scores_export")),
        scores_heatmap  = list(section = "pathway", tokens = c("plot_pathway_scores_heatmap")),
        scores_pca      = list(section = "pathway", tokens = c("plot_pathway_scores_pca")),
        dir_table       = list(section = "pathway", tokens = c("params$pathway_dir_results")),
        comp_table      = list(section = "pathway", tokens = c("params$pathway_comp_results"))
      ),
      mod_bulk_signatures.R = list(
        sig_heatmap = list(section = "signatures", tokens = c("plot_pathway_scores_heatmap(params$signature_scores")),
        sig_pca     = list(section = "signatures", tokens = c("plot_pathway_scores_pca(params$signature_scores")),
        sig_table   = list(section = "signatures", tokens = c("build_signature_scores_export"))
      ),
      mod_bulk_pattern.R = list(
        pattern_plot  = list(section = "pattern", tokens = c("plot_pattern_profiles")),
        pattern_table = list(section = "pattern", tokens = c("build_pattern_table_export"))
      ),
      mod_bulk_wgcna.R = list(
        wgcna_power_fit    = list(section = "wgcna", tokens = c("plot_wgcna_soft_threshold", "$fit")),
        wgcna_power_conn   = list(section = "wgcna", tokens = c("plot_wgcna_soft_threshold", "$connectivity")),
        wgcna_module_table = list(section = "wgcna", tokens = c("build_wgcna_export")),
        wgcna_trait_plot   = list(section = "wgcna", tokens = c("plot_wgcna_trait_heatmap"))
      ),
      mod_bulk_network.R = list(
        network_plot  = list(section = "network", tokens = c("plot_bulk_network")),
        network_table = list(section = "network", tokens = c("build_bulk_network_table_export")),
        network_qc    = list(section = "network", tokens = c("params$network_result$qc"))
      ),
      mod_bulk_survival.R = list(
        surv_km_plot     = list(section = "survival", tokens = c("plot_survival_km")),
        surv_cox_table   = list(section = "survival", tokens = c("build_survival_export")),
        surv_forest_plot = list(section = "survival", tokens = c("params$survival_cox", "geom_errorbarh"))
      ),
      mod_bulk_dose_response.R = list(
        dose_plot  = list(section = "dose", tokens = c("plot_dose_response_curve")),
        dose_table = list(section = "dose", tokens = c("build_dose_table_export"))
      ),
      mod_bulk_datasets.R = list(
        ds_summary = list(section = "multi", tokens = c("bulk_multi_summary"))
      ),
      mod_bulk_multi.R = list(
        per_dataset_table  = list(section = "multi", tokens = c("params$bulk_multi_comparison$per_dataset")),
        concordance_table  = list(section = "multi", tokens = c("params$bulk_multi_comparison$concordance")),
        intersection_table = list(section = "multi", tokens = c("params$bulk_multi_comparison$intersection_dt")),
        upset              = list(section = "multi", tokens = c("plot_upset_contrasts(sets_mc"))
      )
    )
    mod_specs <- bulk_specs[[bn]]
    if (is.null(mod_specs)) return("UI-only")
    return(.match_rpt_spec(output_id, mod_specs, rpt$bulk_sections, rpt$bulk_text))
  }

  if (branch == "Single-Cell RNA-seq") {
    if (bn == "mod_sc_viz.R") {
      return("In Consolidated")
    }
    if (bn == "mod_sc_report_consolidated.R") {
      return("In Consolidated")
    }
    sc_specs <- list(
      mod_sc.R = list(
        plot_qc                 = list(section = "qc",         tokens = c("VlnPlot(")),
        ms_plot_cells_sample    = list(section = "qc",         tokens = c("orig.ident", "barplot(")),
        ms_plot_cells_condition = list(section = "qc",         tokens = c("condition", "barplot(")),
        ms_plot_dim_sample      = list(section = "dim",        tokens = c("DimPlot(", 'group.by = "orig.ident"')),
        ms_plot_dim_condition   = list(section = "dim",        tokens = c("DimPlot(", 'group.by = "condition"')),
        trajectory_plot         = list(section = "trajectory", tokens = c("plot_trajectory")),
        pseudotime_distribution = list(section = "trajectory", tokens = c("plot_pseudotime_distribution")),
        plot_pseudotime_dist    = list(section = "trajectory", tokens = c("plot_pseudotime_distribution"))
      ),
      mod_sc_qc.R = list(
        qc_table = list(section = "qc", tokens = c("sc_qc_compute_sample_metrics"))
      ),
      mod_sc_annotation.R = list(
        annot_umap_plot = list(section = "annotation", tokens = c("SingleR_", "DimPlot(")),
        annot_table     = list(section = "annotation", tokens = c("SingleR_", "CellType")),
        mq_umap_plot    = list(section = "annotation", tokens = c("MapQuery:", "DimPlot(")),
        mq_score_plot   = list(section = "annotation", tokens = c("MapQuery", "VlnPlot("))
      ),
      mod_sc_rarity.R = list(
        rarity_summary = list(section = "rarity", tokens = c("build_population_rarity_summary")),
        rarity_table   = list(section = "rarity", tokens = c("build_population_rarity_table_export")),
        rarity_plot    = list(section = "rarity", tokens = c("population_rarity_result$population_table", "geom_col("))
      ),
      mod_sc_markers.R = list(
        table_markers = list(section = "markers", tokens = c("build_markers_dt"))
      ),
      mod_sc_corr.R = list(
        correlation_network = list(section = "correlation", tokens = c("plot_gene_correlation_network")),
        correlation_table   = list(section = "correlation", tokens = c("build_corr_dt"))
      ),
      mod_sc_pathways.R = list(
        pathway_barplot = list(section = "pathway", tokens = c("plot_pathway_barplot")),
        pathway_dotplot = list(section = "pathway", tokens = c("plot_pathway_dotplot")),
        pathway_table   = list(section = "pathway", tokens = c("build_pathway_dt")),
        network_plot    = list(section = "pathway", tokens = c("plot_pathway_network")),
        network_plot_ly = list(section = "pathway", tokens = c("plot_pathway_network", "render_plot("))
      ),
      mod_sc_trajectory.R = list(
        trajectory_plot         = list(section = "trajectory", tokens = c("plot_trajectory")),
        pseudotime_distribution = list(section = "trajectory", tokens = c("plot_pseudotime_distribution")),
        plot_pseudotime_dist    = list(section = "trajectory", tokens = c("plot_pseudotime_distribution")),
        gene_pseudotime_plot    = list(section = "trajectory", tokens = c("plot_genes_vs_pseudotime")),
        traj_de_plot            = list(section = "trajectory", tokens = c("sc_plot_traj_de_volcano")),
        traj_de_table           = list(section = "trajectory", tokens = c("params$traj_de_result$table"))
      ),
      mod_sc_communication.R = list(
        comm_table                   = list(section = "communication", tokens = c("params$communication_result$canonical_table")),
        comm_dotplot                 = list(section = "communication", tokens = c("plot_communication_dotplot")),
        comm_heatmap                 = list(section = "communication", tokens = c("plot_communication_pathway_heatmap")),
        comm_circle                  = list(section = "communication", tokens = c("plot_communication_circle")),
        comm_alluvial_plot           = list(section = "communication", tokens = c("plot_communication_alluvial")),
        comm_centrality              = list(section = "communication", tokens = c("build_communication_centrality")),
        comm_centrality_plot         = list(section = "communication", tokens = c("plot_communication_roles_dot")),
        comm_centrality_quadrant_plot = list(section = "communication", tokens = c("plot_communication_centrality_quadrant")),
        comm_schema                  = list(section = "communication", tokens = c("build_communication_import_summary")),
        comm_mapping                 = list(section = "communication", tokens = c("build_communication_identity_mapping_export")),
        comm_lr_verify_plot          = list(section = "communication", tokens = c("build_communication_lr_expression", "plot_communication_lr_expression")),
        ccc_comp_ranknet             = list(section = "communication", tokens = c("build_communication_consensus")),
        ccc_cond_diff_plot           = list(section = "communication", tokens = c("plot_communication_condition_diff")),
        ccc_cond_diff_table          = list(section = "communication", tokens = c("build_communication_condition_diff"))
      ),
      mod_sc_da_design.R = list(
        da_conditions = list(section = "da", tokens = c("build_da_design_summary")),
        da_samples    = list(section = "da", tokens = c("build_da_design_sample_export"))
      ),
      mod_sc_da_milo.R = list(
        milo_table = list(section = "da", tokens = c("params$da_milo_result$DA_table")),
        milo_embed = list(section = "da", tokens = c("plot_milo_da_embedding")),
        milo_dist  = list(section = "da", tokens = c("plot_milo_da_distribution")),
        milo_compo = list(section = "da", tokens = c("plot_milo_sample_composition"))
      ),
      mod_sc_da_sccoda.R = list(
        sccoda_table   = list(section = "da", tokens = c("params$da_sccoda_result$effect_table")),
        sccoda_effects = list(section = "da", tokens = c("plot_sccoda_effects")),
        sccoda_compo   = list(section = "da", tokens = c("plot_sccoda_composition")),
        sccoda_uncert  = list(section = "da", tokens = c("plot_sccoda_uncertainty"))
      ),
      mod_sc_da_cross.R = list(
        cross_concordance = list(section = "da", tokens = c("plot_da_cross_concordance")),
        cross_nhood_map   = list(section = "da", tokens = c("plot_da_cross_nhood_mapping")),
        cross_compo       = list(section = "da", tokens = c("plot_da_cross_sample_composition")),
        cross_table       = list(section = "da", tokens = c("build_da_cross_concordance_export"))
      ),
      mod_sc_pseudobulk.R = list(
        pb_summary_table = list(section = "pseudobulk", tokens = c("params$pseudobulk_agg_meta")),
        pb_volcano       = list(section = "pseudobulk", tokens = c("plot_volcano_bulk")),
        pb_ma            = list(section = "pseudobulk", tokens = c("plot_ma_bulk")),
        pb_de_table      = list(section = "pseudobulk", tokens = c("build_de_results_dt")),
        prop_plot        = list(section = "pseudobulk", tokens = c("sc_prop_de_plot")),
        prop_table       = list(section = "pseudobulk", tokens = c("params$prop_de_result$table"))
      ),
      mod_sc_datasets.R = list(
        ds_summary = list(section = "datasets", tokens = c("sc_multi_summary"))
      )
    )
    mod_specs <- sc_specs[[bn]]
    if (is.null(mod_specs)) return("UI-only")
    return(.match_rpt_spec(output_id, mod_specs, rpt$sc_sections, rpt$sc_text))
  }

  if (branch == "Spatial Transcriptomics") {
    if (bn == "mod_spatial_viz.R") {
      return("In Consolidated")
    }
    sp_specs <- list(
      mod_spatial_qc.R = list(
        qc_hist_plot    = list(section = "qc",      tokens = c("res$qc_metrics", "geom_histogram(")),
        qc_scatter_plot = list(section = "qc",      tokens = c("res$qc_metrics", "render_plot_spatial(")),
        metadata_table  = list(section = "qc",      tokens = c("ds$sketch@meta.data")),
        moran_table     = list(section = "moran",   tokens = c("res$moran_results")),
        svg_grid_plot   = list(section = "moran",   tokens = c("res$moran_results", "facet_wrap(~gene")),
        hotspot_map     = list(section = "hotspot", tokens = c("res$hotspot_result", "ds$coords")),
        hotspot_hist    = list(section = "hotspot", tokens = c("res$hotspot_result", "gi_star")),
        hotspot_table   = list(section = "hotspot", tokens = c("res$hotspot_result", ".render_sp_tbl(res$hotspot_result"))
      ),
      mod_spatial_cluster.R = list(
        cluster_sizes_table = list(section = "cluster", tokens = c("res$cluster_labels", "table(Cluster =")),
        markers_table       = list(section = "cluster", tokens = c("res$cluster_markers"))
      ),
      mod_spatial_deconv_outputs.R = list(
        deconv_bar_plot = list(section = "deconv", tokens = c("res$deconv_props", "geom_col(")),
        deconv_table    = list(section = "deconv", tokens = c("res$deconv_props", "DT::datatable(res$deconv_props"))
      ),
      mod_spatial_niche.R = list(
        niche_composition_plot  = list(section = "niche", tokens = c("res$niche_composition", "geom_tile(")),
        niche_composition_table = list(section = "niche", tokens = c(".render_sp_tbl(res$niche_composition")),
        niche_sizes_table       = list(section = "niche", tokens = c("table(Niche = res$niche_labels)")),
        enrichment_heatmap      = list(section = "niche", tokens = c("res$enrichment_result$enrichment", "geom_tile(")),
        enrichment_table        = list(section = "niche", tokens = c("res$enrichment_result$enrichment", ".render_sp_tbl(df_enr_t")),
        ripley_plot             = list(section = "niche", tokens = c("res$ripley_result", "geom_ribbon(")),
        hoodscan_colocal_plot   = list(section = "niche", tokens = c("plot_spatial_hoodscan_colocal")),
        hoodscan_entropy_plot   = list(section = "niche", tokens = c("plot_spatial_hoodscan_entropy")),
        hoodscan_table          = list(section = "niche", tokens = c("res$hoodscan_result$cluster_summary")),
        voyager_plot            = list(section = "niche", tokens = c("plot_spatial_voyager_local", "plot_spatial_voyager_global")),
        voyager_table           = list(section = "niche", tokens = c("res$voyager_result"))
      ),
      mod_spatial_lr.R = list(
        lr_pairs_table = list(section = "lr", tokens = c("res$lr_result$pair_scores", ".render_sp_tbl(")),
        lr_spot_map    = list(section = "lr", tokens = c("res$lr_result$spot_scores", "ds$coords")),
        lr_signif_hist = list(section = "lr", tokens = c("res$lr_result$pair_scores", "z_score"))
      ),
      mod_spatial_multi.R = list(
        umap_by_dataset            = list(section = "multi", tokens = c("params$multi_integration", "color = dataset")),
        umap_by_cluster            = list(section = "multi", tokens = c("params$multi_integration", "color = cluster")),
        n_per_dataset_table        = list(section = "multi", tokens = c("params$multi_integration$embeddings$dataset")),
        diffcomp_resid_plot        = list(section = "multi", tokens = c("compute_composition_differential", "diff_comp$residuals")),
        diffcomp_prop_plot         = list(section = "multi", tokens = c("compute_composition_differential", "diff_comp$proportions")),
        diffcomp_contingency_table = list(section = "multi", tokens = c("compute_composition_differential", "diff_comp_t$contingency"))
      )
    )
    mod_specs <- sp_specs[[bn]]
    if (is.null(mod_specs)) return("UI-only")
    return(.match_rpt_spec(output_id, mod_specs, rpt$spatial_sections, rpt$spatial_text))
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
      rhs_lines <- parts[3]
      if (i < n) {
        for (j in seq.int(i + 1L, min(n, i + 4L))) {
          if (grepl("^\\s*output\\$[A-Za-z0-9_]+\\s*<-", lines[j], perl = TRUE)) break
          rhs_lines <- c(rhs_lines, lines[j])
        }
      }
      rhs <- paste(rhs_lines, collapse = " ")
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
        provenance = "scanned",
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
      provenance = "spec",
      stringsAsFactors = FALSE
    )
  }))
}

# Build Generic Omics capability rows (Proteomics/PTM, Lipidomics, Metabolomics)
# grounded in UPSTREAM bundles and Bulk/DE/Pathways adapters.
.build_generic_omics_rows <- function(rpt) {
  pca_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "pca", c("plot_bulk_pca"))
  de_tbl_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "table", c("build_de_results_dt"))
  vol_ma_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "volcano", c("plot_volcano_bulk", "plot_ma_bulk"))
  pw_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "pathway", c("plot_pathway_barplot"))
  miss_hm_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "generic_omics", c("ts_plot_missingness_heatmap"))
  imp_diag_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "generic_omics", c("ts_plot_imputation_diagnostic"))

  viz_path <- "modules/bulk_de/mod_bulk_de_viz.R"
  viz_txt <- if (file.exists(viz_path)) paste(readLines(viz_path, warn = FALSE), collapse = "\n") else ""

  ptm_ui_ok <- grepl("output\\$ptm_(volcano_plot|ksea_plot|motif_logo_plot)", viz_txt)
  ptm_rpt_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "generic_omics", c("ptm_volcano_plot", "ptm_ksea_plot", "ptm_motif_logo_plot"))
  ptm_status <- if (ptm_rpt_ok) "In Report" else if (ptm_ui_ok) "UI-only" else "Missing (Blind Spot)"
  ptm_src <- if (ptm_rpt_ok || ptm_ui_ok) viz_path else "—"

  lipid_chain_ui_ok <- grepl("output\\$lipid_chain_heatmap", viz_txt)
  lipid_chain_rpt_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "generic_omics", c("lipid_chain_heatmap"))
  lipid_chain_status <- if (lipid_chain_rpt_ok) "In Report" else if (lipid_chain_ui_ok) "UI-only" else "Missing (Blind Spot)"
  lipid_chain_src <- if (lipid_chain_rpt_ok || lipid_chain_ui_ok) viz_path else "—"

  lipid_lion_ui_ok <- grepl("output\\$lipid_lion_enrichment_plot", viz_txt)
  lipid_lion_rpt_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "generic_omics", c("lipid_lion_enrichment_plot"))
  lipid_lion_status <- if (lipid_lion_rpt_ok) "In Report" else if (lipid_lion_ui_ok) "UI-only" else "Missing (Blind Spot)"
  lipid_lion_src <- if (lipid_lion_rpt_ok || lipid_lion_ui_ok) viz_path else "—"

  metab_msea_ui_ok <- grepl("output\\$metab_msea_bubble_plot", viz_txt)
  metab_msea_rpt_ok <- .has_rpt_tokens(rpt$bulk_sections, rpt$bulk_text, "generic_omics", c("metab_msea_bubble_plot"))
  metab_msea_status <- if (metab_msea_rpt_ok) "In Report" else if (metab_msea_ui_ok) "UI-only" else "Missing (Blind Spot)"
  metab_msea_src <- if (metab_msea_rpt_ok || metab_msea_ui_ok) viz_path else "—"

  specs <- list(
    # Proteomics & PTM
    c("Generic Omics — Proteomics & PTM", "0. Import & MNAR Detection", "proteo_mnar_audit", "UI/Metric", "In Report", "UPSTREAM / mod_import_bulk", "modules/import/mod_import_bulk.R", "Detects MAR vs MNAR missingness (e.g. 76.4% NA in PTM)"),
    c("Generic Omics — Proteomics & PTM", "1. QC & Imputation", "proteo_pca_qc", "Plot", if (pca_ok) "In Report" else "UI-only", "limma / ggplot2", "modules/bulk/mod_bulk_filter.R", "Adapted Bulk PCA & sample correlation"),
    c("Generic Omics — Proteomics & PTM", "1. QC & Imputation", "proteo_missingness_heatmap", "Plot", if (miss_hm_ok) "In Report" else "Missing (Blind Spot)", "ComplexHeatmap / ggplot2", if (miss_hm_ok) "modules/bulk_de/mod_bulk_de_viz.R" else "—", "Sample-wise missingness & MNAR/MAR pattern plot"),
    c("Generic Omics — Proteomics & PTM", "1. QC & Imputation", "proteo_imputation_diag", "Plot", if (imp_diag_ok) "In Report" else "Missing (Blind Spot)", "ggplot2", if (imp_diag_ok) "modules/bulk_de/mod_bulk_de_viz.R" else "—", "Pre/post-imputation intensity distribution shift"),
    c("Generic Omics — Proteomics & PTM", "2. Differential Abundance", "proteo_polystest_de", "Table", if (de_tbl_ok) "In Report" else "UI-only", "PolySTest / limma", "modules/bulk_de/mod_bulk_de_engine.R", "Ranked protein/PTM DE table"),
    c("Generic Omics — Proteomics & PTM", "2. Differential Abundance", "proteo_volcano_ma", "Plot", if (vol_ma_ok) "In Report" else "UI-only", "ggplot2 / plotly", "modules/bulk_de/mod_bulk_de_viz.R", "Volcano & MA plots"),
    c("Generic Omics — Proteomics & PTM", "2b. PTM Site-Level", "ptm_site_table_volcano", "Plot", ptm_status, "ggplot2 / KSEA", ptm_src, "PTM site volcano, KSEA enrichment & motif logo (ptm_volcano_plot, ptm_ksea_plot, ptm_motif_logo_plot)"),
    c("Generic Omics — Proteomics & PTM", "3. Pathways", "proteo_ora_gsea", "Plot", if (pw_ok) "In Report" else "UI-only", "clusterProfiler / fgsea", "modules/bulk/mod_bulk_pathways.R", "Gene-mapped pathway enrichment"),

    # Lipidomics
    c("Generic Omics — Lipidomics", "0. Import & Lipid Parser", "lipid_class_import", "Table", "UI-only (Staging)", "UPSTREAM / mod_import_bulk", "modules/import/mod_import_bulk.R", "Lipid species matrix + class/chain metadata"),
    c("Generic Omics — Lipidomics", "1. QC & PCA", "lipid_pca_qc", "Plot", if (pca_ok) "In Report" else "UI-only", "limma / ggplot2", "modules/bulk/mod_bulk_filter.R", "Adapted Bulk PCA & sample correlation"),
    c("Generic Omics — Lipidomics", "2. Differential Abundance", "lipid_de_volcano_table", "Plot", if (vol_ma_ok) "In Report" else "UI-only", "limma / ggplot2", "modules/bulk_de/mod_bulk_de_viz.R", "Lipid species DE volcano, MA, heatmap & table"),
    c("Generic Omics — Lipidomics", "2b. Lipid Class & Chain", "lipid_class_bar_bubble", "Plot", lipid_chain_status, "ggplot2", lipid_chain_src, "Lipid acyl-chain length vs unsaturation heatmap (lipid_chain_heatmap)"),
    c("Generic Omics — Lipidomics", "3. Lipid Pathways", "lipid_pathway_reactome", "Plot", lipid_lion_status, "Reactome / LION", lipid_lion_src, "Lipid ontology (LION) enrichment bubble & table (lipid_lion_enrichment_plot)"),

    # Metabolomics
    c("Generic Omics — Metabolomics", "0. Import & Validation", "metab_import_preview", "Table", "UI-only (Staging)", "UPSTREAM / mod_import_bulk", "modules/import/mod_import_bulk.R", "biomentat-metabolomics-v1 (HMDB/KEGG IDs)"),
    c("Generic Omics — Metabolomics", "1. QC & PCA", "metab_pca_qc", "Plot", if (pca_ok) "In Report" else "UI-only", "limma / ggplot2", "modules/bulk/mod_bulk_filter.R", "Adapted Bulk PCA & sample correlation"),
    c("Generic Omics — Metabolomics", "2. Differential Abundance", "metab_de_volcano_table", "Plot", if (vol_ma_ok) "In Report" else "UI-only", "limma / ggplot2", "modules/bulk_de/mod_bulk_de_viz.R", "Metabolite DE volcano, MA, heatmap & table"),
    c("Generic Omics — Metabolomics", "3. Metabolite Pathways", "metab_kegg_msea", "Plot", metab_msea_status, "KEGG / MSEA", metab_msea_src, "Metabolite Set Enrichment Analysis (MSEA) bubble & table (metab_msea_bubble_plot)")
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
      provenance = "spec",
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
.render_html <- function(df, summary_df, scorecard) {
  analyt_df <- df[df$type != "UI/Metric", , drop = FALSE]
  payload_json <- toJSON(analyt_df, auto_unbox = TRUE)
  summary_json <- toJSON(summary_df, auto_unbox = TRUE)
  sc_rows_json <- toJSON(scorecard$rows, auto_unbox = TRUE)
  sc_branch_json <- toJSON(scorecard$by_branch, auto_unbox = TRUE)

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
    --surface: #f1f5f9;
  }
  body.dark {
    --bg: #0b1120; --card: #111827; --text: #f1f5f9; --muted: #94a3b8;
    --border: #1f2937; --surface: #1e293b;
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
  .grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 12px; margin-bottom: 18px; }
  .kpi { background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 14px; }
  .kpi-title { font-weight: 600; font-size: 0.92rem; margin-bottom: 6px; }
  .kpi-meta { font-size: 0.8rem; color: var(--muted); margin-bottom: 8px; }
  .bar { height: 7px; background: var(--border); border-radius: 999px; overflow: hidden; }
  .bar > span { display: block; height: 100%; background: var(--ok); }
  .charts-grid { display: grid; grid-template-columns: minmax(340px, 1.4fr) minmax(260px, 0.9fr) minmax(280px, 1fr); gap: 12px; margin-bottom: 20px; }
  @media (max-width: 1080px) { .charts-grid { grid-template-columns: 1fr; } }
  .chart-card { background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 14px; overflow: hidden; }
  .chart-title { font-weight: 600; font-size: 0.9rem; margin: 0 0 2px 0; }
  .chart-sub { font-size: 0.76rem; color: var(--muted); margin-bottom: 10px; }
  .hm-table { width: 100%; border-collapse: collapse; font-size: 0.75rem; }
  .hm-table th, .hm-table td { padding: 4px 6px; border: 1px solid var(--border); text-align: center; }
  .hm-table th { background: var(--surface); color: var(--muted); font-weight: 600; font-size: 0.7rem; text-transform: uppercase; }
  .hm-table td.hm-br { text-align: left; font-weight: 500; white-space: nowrap; }
  .hm-spec { font-size: 0.66rem; color: var(--muted); margin-left: 4px; }
  .hm-cell { font-weight: 600; border-radius: 2px; color: #0f172a; }
  body.dark .hm-cell { color: #0f172a; }
  .treemap-svg text { pointer-events: none; font-family: system-ui, -apple-system, Segoe UI, sans-serif; }
  .tm-tile { cursor: pointer; transition: opacity 0.15s; }
  .tm-tile:hover { opacity: 0.85; stroke-width: 2; }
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
  .b-prov { background: var(--surface); color: var(--muted); border: 1px solid var(--border); font-size: 0.7rem; padding: 1px 6px; border-radius: 6px; }
  .b-score-hi { background: #10b981; }
  .b-score-mid { background: #f59e0b; color: #111; }
  .b-score-lo { background: #ef4444; }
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
  <section class="charts-grid">
    <div class="chart-card" id="chart-heatmap"></div>
    <div class="chart-card" id="chart-histogram"></div>
    <div class="chart-card" id="chart-treemap"></div>
  </section>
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
const SCORECARD_ROWS = ', sc_rows_json, ';
const SCORECARD_BRANCH = ', sc_branch_json, ';
const SCORECARD_MAP = Object.create(null);
SCORECARD_ROWS.forEach(s => { SCORECARD_MAP[s.output_key] = s; });
let activeFilter = "ALL";

function badgeClass(status) {
  if (status === "In Report") return "b-in";
  if (status === "In Consolidated") return "b-con";
  if (status.startsWith("UI-only")) return "b-ui";
  if (status.includes("Blind Spot")) return "b-miss";
  return "b-exp";
}

function pctColor(pct) {
  const p = Math.max(0, Math.min(100, Number(pct) || 0));
  if (p < 50) {
    const t = p / 50;
    const r = Math.round(254 - (254 - 253) * t);
    const g = Math.round(202 + (230 - 202) * t);
    const b = Math.round(202 - (202 - 138) * t);
    return `rgb(${r},${g},${b})`;
  }
  const t = (p - 50) / 50;
  const r = Math.round(253 - (253 - 167) * t);
  const g = Math.round(230 + (243 - 230) * t);
  const b = Math.round(138 + (208 - 138) * t);
  return `rgb(${r},${g},${b})`;
}

function scoreColor(score) {
  return pctColor((Number(score) / 7) * 100);
}

function scoreBadgeClass(score) {
  if (score >= 6) return "b-score-hi";
  if (score >= 4) return "b-score-mid";
  return "b-score-lo";
}

function escHtml(x) {
  return String(x == null ? "" : x)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function shortBranch(b) {
  return String(b).replace("Generic Omics — ", "GO: ").replace(" Transcriptomics", "").replace(" RNA-seq", "");
}

function renderKPIs() {
  const el = document.getElementById("kpis");
  el.innerHTML = SUMMARY.map(s => `
    <div class="kpi">
      <div class="kpi-title">${escHtml(s.branch)}</div>
      <div class="kpi-meta">${s.plots} Plots · ${s.tables} Tables · ${s.exports} Exports · <b>${s.coverage_pct}%</b> in Report (${s.ui_only} UI-only, ${s.blind_spots} blind spots)</div>
      <div class="bar"><span style="width:${s.coverage_pct}%"></span></div>
    </div>
  `).join("");
}

function renderHeatmap() {
  const el = document.getElementById("chart-heatmap");
  const rowsHtml = SCORECARD_BRANCH.map(b => {
    const specBadge = b.n_spec > 0 ? `<span class="hm-spec">(${b.n_spec} spec)</span>` : "";
    return `<tr>
      <td class="hm-br" title="${escHtml(b.branch)}">${escHtml(shortBranch(b.branch))} <span class="hm-spec">n=${b.n_outputs}</span>${specBadge}</td>
      <td class="hm-cell" style="background:${pctColor(b.fig_export_pct)}">${b.fig_export_pct.toFixed(0)}%</td>
      <td class="hm-cell" style="background:${pctColor(b.data_export_pct)}">${b.data_export_pct.toFixed(0)}%</td>
      <td class="hm-cell" style="background:${pctColor(b.report_pct)}">${b.report_pct.toFixed(0)}%</td>
      <td class="hm-cell" style="background:${pctColor(b.mcp_pct)}">${b.mcp_pct.toFixed(0)}%</td>
      <td class="hm-cell" style="background:${pctColor(b.test_pct)}">${b.test_pct.toFixed(0)}%</td>
      <td class="hm-cell" style="background:${scoreColor(b.mean_score_7)}">${b.mean_score_7.toFixed(2)}</td>
    </tr>`;
  }).join("");
  el.innerHTML = `
    <div class="chart-title">Branch × Criteria Maturity Heatmap</div>
    <div class="chart-sub">7-criteria audit matrix · red &lt; 50% · amber 50% · green &gt; 80%</div>
    <div style="overflow-x:auto">
      <table class="hm-table">
        <thead><tr><th style="text-align:left">Branch</th><th>Fig Exp</th><th>Data Exp</th><th>Report</th><th>MCP/Drv</th><th>Tested</th><th>Avg /7</th></tr></thead>
        <tbody>${rowsHtml}</tbody>
      </table>
    </div>
  `;
}

function renderHistogram() {
  const el = document.getElementById("chart-histogram");
  const counts = Array(8).fill(0);
  SCORECARD_ROWS.forEach(r => {
    const s = Math.max(0, Math.min(7, Number(r.score_7) || 0));
    counts[s]++;
  });
  const total = SCORECARD_ROWS.length || 1;
  const maxC = Math.max(...counts, 1);
  const avg = (SCORECARD_ROWS.reduce((acc, r) => acc + (Number(r.score_7) || 0), 0) / total).toFixed(2);
  const lowCount = counts[0] + counts[1] + counts[2] + counts[3];
  const W = 320, H = 175, padL = 18, padR = 12, padT = 22, padB = 26;
  const innerW = W - padL - padR, innerH = H - padT - padB;
  const step = innerW / 8, barW = step * 0.68;
  const bars = counts.map((c, s) => {
    const bh = (c / maxC) * innerH;
    const x = padL + s * step + (step - barW) / 2;
    const y = padT + innerH - bh;
    const fill = s <= 3 ? "#ef4444" : (s <= 5 ? "#f59e0b" : "#10b981");
    return `
      <rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${barW.toFixed(1)}" height="${bh.toFixed(1)}" rx="3" fill="${fill}"></rect>
      <text x="${(x + barW / 2).toFixed(1)}" y="${(y - 5).toFixed(1)}" text-anchor="middle" font-size="10" fill="currentColor">${c}</text>
      <text x="${(x + barW / 2).toFixed(1)}" y="${(H - 8).toFixed(1)}" text-anchor="middle" font-size="10" fill="var(--muted)">${s}/7</text>
    `;
  }).join("");
  el.innerHTML = `
    <div class="chart-title">Maturity Score Distribution</div>
    <div class="chart-sub">${SCORECARD_ROWS.length} analytical outputs · avg ${avg}/7 · ${lowCount} at ≤3/7</div>
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="180" role="img" aria-label="Maturity score histogram">
      <line x1="${padL}" y1="${padT + innerH}" x2="${W - padR}" y2="${padT + innerH}" stroke="var(--border)" stroke-width="1"></line>
      ${bars}
    </svg>
  `;
}

function renderTreemap() {
  const el = document.getElementById("chart-treemap");
  const sorted = [...SCORECARD_BRANCH].sort((a, b) => b.n_outputs - a.n_outputs);
  const total = sorted.reduce((acc, b) => acc + b.n_outputs, 0) || 1;
  const W = 340, H = 180;
  const row1 = [], row2 = [];
  let sum1 = 0;
  sorted.forEach(b => {
    if (sum1 < total * 0.58 || row1.length === 0) { row1.push(b); sum1 += b.n_outputs; }
    else { row2.push(b); }
  });
  const rows = row2.length ? [row1, row2] : [row1];
  let y = 0;
  const tiles = [];
  rows.forEach(rw => {
    const rwSum = rw.reduce((acc, b) => acc + b.n_outputs, 0) || 1;
    const rh = (rwSum / total) * H;
    let x = 0;
    rw.forEach(b => {
      const tw = (b.n_outputs / rwSum) * W;
      const fill = scoreColor(b.mean_score_7);
      const label = tw > 58 && rh > 34 ? escHtml(shortBranch(b.branch)) : "";
      const sub = tw > 42 && rh > 46 ? `${b.n_outputs} · ${b.mean_score_7.toFixed(1)}/7` : (tw > 30 && rh > 22 ? `${b.n_outputs}` : "");
      tiles.push(`
        <g class="tm-tile" data-branch="${escHtml(b.branch)}">
          <rect x="${(x + 1).toFixed(1)}" y="${(y + 1).toFixed(1)}" width="${Math.max(1, tw - 2).toFixed(1)}" height="${Math.max(1, rh - 2).toFixed(1)}" rx="5" fill="${fill}" stroke="var(--card)" stroke-width="1.5">
            <title>${escHtml(b.branch)}: ${b.n_outputs} outputs, avg ${b.mean_score_7.toFixed(2)}/7</title>
          </rect>
          ${label ? `<text x="${(x + 6).toFixed(1)}" y="${(y + 16).toFixed(1)}" font-size="10" font-weight="600" fill="#0f172a">${label}</text>` : ""}
          ${sub ? `<text x="${(x + 6).toFixed(1)}" y="${(y + (label ? 30 : 16)).toFixed(1)}" font-size="9" fill="#0f172a">${sub}</text>` : ""}
        </g>
      `);
      x += tw;
    });
    y += rh;
  });
  el.innerHTML = `
    <div class="chart-title">Branch Output Treemap</div>
    <div class="chart-sub">Area = output count · color = mean score /7 · click to filter</div>
    <svg class="treemap-svg" viewBox="0 0 ${W} ${H}" width="100%" height="180" role="img" aria-label="Branch output treemap">${tiles.join("")}</svg>
  `;
  el.querySelectorAll(".tm-tile").forEach(tile => {
    tile.addEventListener("click", () => {
      const inp = document.getElementById("search");
      inp.value = tile.dataset.branch || "";
      renderTree();
      inp.scrollIntoView({ behavior: "smooth", block: "nearest" });
    });
  });
}

function renderTree() {
  const q = document.getElementById("search").value.toLowerCase();
  const filtered = ROWS.filter(r => {
    const matchText = !q || [r.branch, r.step, r.output_id, r.engine, r.source, r.notes, r.provenance].join(" ").toLowerCase().includes(q);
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
          <span>${escHtml(b)}</span>
          <span class="sub">${items.length} outputs</span>
        </summary>
        <table>
          <thead><tr><th>Step</th><th>Output ID</th><th>Type</th><th>Report Status</th><th>Score /7</th><th>Provenance</th><th>Engine</th><th>Source / Notes</th></tr></thead>
          <tbody>
            ${items.map(r => {
              const sc = SCORECARD_MAP[r.output_key];
              const scCell = sc ? `<span class="badge ${scoreBadgeClass(sc.score_7)}">${sc.score_7}/7</span>` : `<span class="sub">—</span>`;
              const provCell = `<span class="b-prov">${escHtml(r.provenance || "scanned")}</span>`;
              return `
              <tr>
                <td>${escHtml(r.step)}</td>
                <td><code>${escHtml(r.output_id)}</code></td>
                <td>${escHtml(r.type)}</td>
                <td><span class="badge ${badgeClass(r.report_status)}">${escHtml(r.report_status)}</span></td>
                <td>${scCell}</td>
                <td>${provCell}</td>
                <td>${escHtml(r.engine)}</td>
                <td><code>${escHtml(r.source)}</code>${r.notes ? " — " + escHtml(r.notes) : ""}</td>
              </tr>
            `;
            }).join("")}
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
renderHeatmap();
renderHistogram();
renderTreemap();
renderTree();
</script>
</body>
</html>'
  )
  strsplit(html, "\n", fixed = TRUE)[[1]]
}

# Compute 7-criteria automated quality scorecard for every analytical output.
.build_output_scorecard <- function(all_rows) {
  analyt <- all_rows[all_rows$type %in% c("Plot", "Table"), , drop = FALSE]
  exports <- all_rows[all_rows$type == "Export", , drop = FALSE]

  mcp_files <- c("scripts/mcp_server.R", list.files("R", pattern = "mcp.*\\.R$", full.names = TRUE))
  mcp_files <- mcp_files[file.exists(mcp_files)]
  mcp_txt <- paste(unlist(lapply(mcp_files, .read_lines_utf8), use.names = FALSE), collapse = "\n")

  test_files <- if (dir.exists("tests/testthat")) {
    list.files("tests/testthat", pattern = "\\.R$", full.names = TRUE)
  } else character(0)
  test_texts <- vapply(test_files, function(tf) {
    paste(.read_lines_utf8(tf), collapse = "\n")
  }, character(1))
  names(test_texts) <- basename(test_files)

  # Precompute per-(branch, step) and stem export flags.
  key_all <- paste(all_rows$branch, all_rows$step, sep = " || ")
  key_exp <- paste(exports$branch, exports$step, sep = " || ")
  exp_stems <- sub("#L[0-9]+$", "", exports$source)
  is_fig_exp <- grepl("png|svg|pdf|plot|fig|img|html", exports$output_id, ignore.case = TRUE)
  is_dat_exp <- grepl("csv|tsv|xlsx|parquet|rds|table|data|gmt|json|zip|bundle", exports$output_id, ignore.case = TRUE) | !is_fig_exp

  oid_counts <- table(analyt$output_id)

  n_a <- nrow(analyt)
  has_plot <- logical(n_a)
  has_table <- logical(n_a)
  has_fig_export <- logical(n_a)
  has_data_export <- logical(n_a)
  in_report <- logical(n_a)
  has_mcp_tool <- logical(n_a)
  has_test <- logical(n_a)

  for (i in seq_len(n_a)) {
    k <- paste(analyt$branch[i], analyt$step[i], sep = " || ")
    step_types <- all_rows$type[key_all == k]
    has_plot[i] <- (analyt$type[i] == "Plot") || ("Plot" %in% step_types)
    has_table[i] <- (analyt$type[i] == "Table") || ("Table" %in% step_types)
    exp_idx <- which(key_exp == k)
    stem <- sub("#L[0-9]+$", "", analyt$source[i])
    if (length(exp_idx) == 0L && identical(analyt$provenance[i], "spec") &&
        nzchar(stem) && stem != "\u2014") {
      bs_map <- .map_branch_step(stem)
      map_k <- paste(bs_map$branch, bs_map$step, sep = " || ")
      alt_stem <- sub("\\.R$", "_export.R", stem)
      exp_idx <- which(exp_stems == stem | exp_stems == alt_stem | key_exp == map_k)
    }
    has_fig_export[i] <- any(is_fig_exp[exp_idx])
    has_data_export[i] <- any(is_dat_exp[exp_idx])
    in_report[i] <- analyt$report_status[i] %in% c("In Report", "In Consolidated")
    oid <- analyt$output_id[i]
    mod_base <- sub("\\.R$", "", basename(stem))
    has_mcp_tool[i] <- nzchar(mcp_txt) && (
      grepl(oid, mcp_txt, fixed = TRUE) ||
      (nzchar(mod_base) && mod_base != "\u2014" && grepl(mod_base, mcp_txt, fixed = TRUE))
    )
    if (length(test_texts) > 0L) {
      if (grepl("^viz_mode:", oid)) {
        tok <- sub("^viz_mode:", "", oid)
        pat_tok <- paste0("\\b", tok, "\\b")
        has_test[i] <- nzchar(mod_base) && mod_base != "\u2014" && any(
          grepl(mod_base, test_texts, fixed = TRUE) &
          grepl(pat_tok, test_texts, perl = TRUE)
        )
      } else {
        pat_oid <- paste0("\\b", oid, "\\b")
        if (as.integer(oid_counts[[oid]]) == 1L) {
          has_test[i] <- any(grepl(pat_oid, test_texts, perl = TRUE))
        } else {
          has_test[i] <- nzchar(mod_base) && mod_base != "\u2014" && any(
            grepl(pat_oid, test_texts, perl = TRUE) &
            grepl(mod_base, test_texts, fixed = TRUE)
          )
        }
      }
    }
  }

  score <- as.integer(has_plot) + as.integer(has_table) + as.integer(has_fig_export) +
    as.integer(has_data_export) + as.integer(in_report) + as.integer(has_mcp_tool) + as.integer(has_test)

  out_keys <- if ("output_key" %in% names(analyt)) {
    analyt$output_key
  } else {
    paste(analyt$branch, analyt$step, analyt$output_id, analyt$source, sep = " || ")
  }

  sc_df <- data.frame(
    output_key = out_keys,
    branch = analyt$branch,
    step = analyt$step,
    output_id = analyt$output_id,
    source = analyt$source,
    provenance = analyt$provenance,
    type = analyt$type,
    report_status = analyt$report_status,
    has_plot = has_plot,
    has_table = has_table,
    has_fig_export = has_fig_export,
    has_data_export = has_data_export,
    in_report = in_report,
    has_mcp_tool = has_mcp_tool,
    has_test = has_test,
    score_7 = score,
    stringsAsFactors = FALSE
  )

  branches <- unique(sc_df$branch)
  branch_sc <- do.call(rbind, lapply(branches, function(b) {
    sub_b <- sc_df[sc_df$branch == b, , drop = FALSE]
    data.frame(
      branch = b,
      n_outputs = nrow(sub_b),
      n_spec = sum(sub_b$provenance == "spec"),
      mean_score_7 = round(mean(sub_b$score_7), 2),
      fig_export_pct = round(100 * mean(sub_b$has_fig_export), 1),
      data_export_pct = round(100 * mean(sub_b$has_data_export), 1),
      report_pct = round(100 * mean(sub_b$in_report), 1),
      mcp_pct = round(100 * mean(sub_b$has_mcp_tool), 1),
      test_pct = round(100 * mean(sub_b$has_test), 1),
      stringsAsFactors = FALSE
    )
  }))

  # Detect static + _ly plotly duplicate pairs strictly within the same module file.
  mod_file <- sub("#L[0-9]+$", "", analyt$source)
  ly_idx <- which(grepl("_ly$", analyt$output_id))
  dual_pairs <- character(0)
  for (i in ly_idx) {
    ly <- analyt$output_id[i]
    base_id <- sub("_ly$", "", ly)
    mf <- mod_file[i]
    if (any(analyt$output_id == base_id & mod_file == mf)) {
      dual_pairs <- c(dual_pairs, paste0(basename(mf), ": ", base_id, " <-> ", ly))
    }
  }

  list(rows = sc_df, by_branch = branch_sc, dual_pairs = unique(dual_pairs))
}

# Render docs/OUTPUT DIRECTORY/OUTPUT_SCORECARD.md with run-to-run delta.
.render_scorecard_md <- function(scorecard, prev_summary, summary_df) {
  now_str <- format(Sys.time(), "%Y-%m-%d %H:%M")
  by_b <- scorecard$by_branch
  rows <- scorecard$rows

  lines <- c(
    "# Biomentat — Output Directory Quality Scorecard (`AUDIT-OUT`)",
    "",
    paste0("> **Auto-generated** by `tools/generate_output_directory.R` on ", now_str, "."),
    "> Scores every analytical Plot/Table across **7 maturity criteria**: `has_plot`, `has_table`, `has_fig_export`, `has_data_export`, `in_report`, `has_mcp_tool`, `has_test`.",
    "",
    "## 1. Branch Maturity Scorecard (0–7)",
    "",
    "| Branch | Outputs | Spec | Avg Score /7 | Fig Export | Data Export | In Report | MCP / Drive Ref | Tested | Report Delta |",
    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
  )

  for (i in seq_len(nrow(by_b))) {
    r <- by_b[i, ]
    delta_str <- "—"
    if (!is.null(prev_summary) && r$branch %in% prev_summary$branch) {
      old_cov <- prev_summary$coverage_pct[prev_summary$branch == r$branch][1]
      new_cov <- summary_df$coverage_pct[summary_df$branch == r$branch][1]
      dval <- round(new_cov - old_cov, 1)
      delta_str <- if (dval == 0) "0.0%" else sprintf("%+.1f%%", dval)
    }
    lines <- c(lines, sprintf(
      "| %s | %d | %d | **%.2f** | %.1f%% | %.1f%% | %.1f%% | %.1f%% | %.1f%% | %s |",
      r$branch, r$n_outputs, r$n_spec, r$mean_score_7, r$fig_export_pct, r$data_export_pct,
      r$report_pct, r$mcp_pct, r$test_pct, delta_str
    ))
  }

  low_sc <- rows[rows$score_7 <= 3L, , drop = FALSE]
  low_sc <- low_sc[order(low_sc$score_7, low_sc$branch, low_sc$step), , drop = FALSE]
  lines <- c(
    lines,
    "",
    paste0("## 2. Lowest-Maturity Analytical Outputs (`score <= 3/7`, total = `", nrow(low_sc), "`)"),
    "",
    "| Branch | Step | Output ID | Type | Status | Score /7 | Missing Signals |",
    "|---|---|---|---|---|---:|---|"
  )
  show_n <- min(40L, nrow(low_sc))
  if (show_n > 0L) {
    for (i in seq_len(show_n)) {
      r <- low_sc[i, ]
      miss <- character(0)
      if (!r$has_fig_export) miss <- c(miss, "fig_export")
      if (!r$has_data_export) miss <- c(miss, "data_export")
      if (!r$in_report) miss <- c(miss, "report")
      if (!r$has_mcp_tool) miss <- c(miss, "mcp")
      if (!r$has_test) miss <- c(miss, "test")
      lines <- c(lines, sprintf(
        "| %s | %s | `%s` | %s | %s | **%d/7** | %s |",
        r$branch, r$step, r$output_id, r$type, r$report_status, r$score_7, paste(miss, collapse = ", ")
      ))
    }
  } else {
    lines <- c(lines, "| — | — | _All outputs score >= 4/7._ | — | — | — | — |")
  }

  lines <- c(
    lines,
    "",
    paste0("## 3. Static + Interactive `_ly` Pairs (Rationalization Candidates: `", length(scorecard$dual_pairs), "`)"),
    ""
  )
  if (length(scorecard$dual_pairs) > 0L) {
    for (p in scorecard$dual_pairs) {
      lines <- c(lines, paste0("- `", p, "`"))
    }
  } else {
    lines <- c(lines, "_No static/_ly pairs detected._")
  }
  lines
}

# Main entrypoint: scan codebase and write MD, HTML, JSON, and Scorecard files.
generate_output_directory <- function() {
  json_path <- "docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.json"
  prev_summary <- NULL
  if (file.exists(json_path)) {
    prev_obj <- tryCatch(fromJSON(json_path), error = function(e) NULL)
    if (!is.null(prev_obj) && !is.null(prev_obj$summary)) {
      prev_summary <- as.data.frame(prev_obj$summary, stringsAsFactors = FALSE)
    }
  }

  rpt <- .scan_report_coverage()
  scanned <- .scan_module_outputs(rpt)
  viz_modes <- .expand_sc_viz_modes()
  gen_omics <- .build_generic_omics_rows(rpt)
  all_rows <- rbind(scanned, viz_modes, gen_omics)
  all_rows$output_key <- paste(all_rows$branch, all_rows$step, all_rows$output_id, all_rows$source, sep = " || ")
  if (anyDuplicated(all_rows$output_key)) {
    dups <- unique(all_rows$output_key[duplicated(all_rows$output_key)])
    stop(sprintf("Duplicate output_key detected in generate_output_directory(): %s",
                 paste(head(dups, 5L), collapse = "; ")), call. = FALSE)
  }
  summary_df <- .summarize_branches(all_rows)
  scorecard <- .build_output_scorecard(all_rows)

  md_lines <- .render_markdown(all_rows, summary_df, rpt)
  html_lines <- .render_html(all_rows, summary_df, scorecard)
  sc_lines <- .render_scorecard_md(scorecard, prev_summary, summary_df)
  json_txt <- toJSON(list(
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    summary = summary_df,
    scorecard_by_branch = scorecard$by_branch,
    scorecard_rows = scorecard$rows,
    dual_static_plotly_pairs = scorecard$dual_pairs,
    report_sections = list(
      bulk = rpt$bulk_sections,
      sc = rpt$sc_sections,
      spatial = rpt$spatial_sections
    ),
    outputs = all_rows
  ), auto_unbox = TRUE, pretty = TRUE)

  .write_lines_lf(md_lines, "docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.md")
  .write_lines_lf(html_lines, "docs/OUTPUT DIRECTORY/OUTPUT_DIRECTORY.html")
  .write_lines_lf(sc_lines, "docs/OUTPUT DIRECTORY/OUTPUT_SCORECARD.md")
  .write_lines_lf(strsplit(json_txt, "\n", fixed = TRUE)[[1]], json_path)

  message(sprintf(
    "Generated Output Directory + Scorecard: %d total entries (%d analytical Plots/Tables, %d Exports, avg maturity %.2f/7).",
    nrow(all_rows),
    sum(all_rows$type %in% c("Plot", "Table")),
    sum(all_rows$type == "Export"),
    mean(scorecard$rows$score_7)
  ))
}

if (sys.nframe() == 0L) {
  generate_output_directory()
}
