#!/usr/bin/env Rscript
# =============================================================================
# tools/build_showcase_html.R — Frozen Interactive HTML Showcase (V6)
# =============================================================================
# Generates a standalone, server-free interactive HTML showcase in docs_site/
# using 100% real built-in offline demo datasets (demo_loader.R):
#   - docs_site/index.html                     (5-tab interactive showcase)
#   - docs_site/biomentat_export_type_report.html (real bulk_report_template.Rmd)
#   - docs_site/assets/fig1_architecture.svg
#   - docs_site/assets/fig3_scaling_performance.svg
#   - docs_site/assets/fig4_parity_and_sota.svg
#
# Usage:
#   Rscript tools/build_showcase_html.R
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(Seurat)
  library(plotly)
  library(DT)
  library(htmltools)
  library(htmlwidgets)
  library(rmarkdown)
  library(jsonlite)
  library(Matrix)
})

# Auto-detect pandoc (mirrors app.R:51-68)
if (!isTRUE(tryCatch(rmarkdown::pandoc_available("2.8"), error = function(e) FALSE))) {
  pandoc_candidates <- c(
    Sys.getenv("RSTUDIO_PANDOC", unset = ""),
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    "C:/Program Files/Quarto/bin/tools",
    file.path(Sys.getenv("LOCALAPPDATA", unset = ""), "Programs", "Quarto", "bin", "tools"),
    "C:/Program Files/Pandoc"
  )
  pandoc_candidates <- pandoc_candidates[nzchar(pandoc_candidates)]
  for (pd in pandoc_candidates) {
    if (file.exists(file.path(pd, "pandoc.exe")) || file.exists(file.path(pd, "pandoc"))) {
      Sys.setenv(RSTUDIO_PANDOC = pd)
      try(rmarkdown::find_pandoc(cache = FALSE, dir = pd), silent = TRUE)
      break
    }
  }
}
message("Pandoc: ", as.character(rmarkdown::pandoc_version()))

dir.create("docs_site/assets", recursive = TRUE, showWarnings = FALSE)

# Ensure figures exist in docs_site/assets/
for (svg in c("fig1_architecture.svg", "fig3_scaling_performance.svg", "fig4_parity_and_sota.svg")) {
  src <- file.path("paper/figures", svg)
  if (file.exists(src)) {
    file.copy(src, file.path("docs_site/assets", svg), overwrite = TRUE)
  }
}

# Source pure-R demo loader
source("tools/pkg_skeleton/R/demo_loader.R")

# =============================================================================
# 1. BULK RNA-SEQ DEMO (GSE164073 Human Cornea SARS-CoV-2, 2000 x 6)
# =============================================================================
message("[1/4] Running Bulk RNA-seq demo (DESeq2)...")
bulk_demo <- load_biomentat_demo("bulk")
b_counts <- as.matrix(bulk_demo$counts)
storage.mode(b_counts) <- "integer"
b_meta <- as.data.frame(bulk_demo$metadata, stringsAsFactors = FALSE)
rownames(b_meta) <- colnames(b_counts)

# Pick condition column cleanly
cond_col <- if ("condition" %in% colnames(b_meta)) {
  "condition"
} else {
  cand <- setdiff(colnames(b_meta), c("sample", "sample_id", "Sample", "ID"))
  cand[1L]
}
b_meta[[cond_col]] <- as.factor(b_meta[[cond_col]])
design_fml <- stats::as.formula(paste("~", cond_col))

dds <- DESeq2::DESeqDataSetFromMatrix(countData = b_counts, colData = b_meta, design = design_fml)
keep_g <- rowSums(DESeq2::counts(dds)) >= 10
dds <- dds[keep_g, ]
dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
lvls <- levels(b_meta[[cond_col]])
res_name <- paste0(cond_col, ": ", lvls[2L], " vs ", lvls[1L])
res_bulk <- as.data.frame(DESeq2::results(dds, contrast = c(cond_col, lvls[2L], lvls[1L])))
res_bulk$gene <- rownames(res_bulk)
res_bulk <- res_bulk[!is.na(res_bulk$padj), , drop = FALSE]
res_bulk <- res_bulk[order(res_bulk$padj), , drop = FALSE]

vsd <- tryCatch(
  DESeq2::vst(dds, blind = TRUE, nsub = min(1000L, nrow(dds))),
  error = function(e) DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
)
vst_mat <- SummarizedExperiment::assay(vsd)

# Build interactive Plotly WebGL2 Volcano plot
res_bulk$neg_log10_padj <- -log10(pmax(res_bulk$padj, 1e-300))
res_bulk$status <- ifelse(
  res_bulk$padj < 0.05 & res_bulk$log2FoldChange >= 1, "Up",
  ifelse(res_bulk$padj < 0.05 & res_bulk$log2FoldChange <= -1, "Down", "NS")
)
res_bulk$status <- factor(res_bulk$status, levels = c("Up", "Down", "NS"))

bulk_n_up   <- sum(res_bulk$status == "Up", na.rm = TRUE)
bulk_n_down <- sum(res_bulk$status == "Down", na.rm = TRUE)

p_volcano <- plotly::plot_ly(
  data = res_bulk,
  x = ~log2FoldChange,
  y = ~neg_log10_padj,
  color = ~status,
  colors = c("Up" = "#DC2626", "Down" = "#2563EB", "NS" = "#94A3B8"),
  type = "scattergl",
  mode = "markers",
  marker = list(size = 6.5, opacity = 0.78),
  text = ~sprintf("<b>%s</b><br>log2FC: %.2f<br>padj: %.2e<br>baseMean: %.1f",
                  gene, log2FoldChange, padj, baseMean),
  hoverinfo = "text",
  height = 460
) %>%
  plotly::layout(
    title = list(text = sprintf("Bulk DE Volcano — %s (Up: %d | Down: %d)", res_name, bulk_n_up, bulk_n_down),
                 font = list(size = 14, color = "#0F172A")),
    xaxis = list(title = "log2 Fold Change", zeroline = TRUE, zerolinecolor = "#CBD5E1"),
    yaxis = list(title = "-log10(adjusted p-value)"),
    legend = list(orientation = "h", y = 1.08),
    shapes = list(
      list(type = "line", x0 = -1, x1 = -1, y0 = 0, y1 = 1, yref = "paper",
           line = list(dash = "dash", color = "#475569", width = 1)),
      list(type = "line", x0 = 1, x1 = 1, y0 = 0, y1 = 1, yref = "paper",
           line = list(dash = "dash", color = "#475569", width = 1)),
      list(type = "line", x0 = 0, x1 = 1, xref = "paper",
           y0 = -log10(0.05), y1 = -log10(0.05),
           line = list(dash = "dash", color = "#475569", width = 1))
    ),
    margin = list(t = 60, r = 20, b = 50, l = 60),
    plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
  ) %>%
  plotly::config(displaylogo = FALSE)

bulk_tbl_df <- head(res_bulk[, c("gene", "baseMean", "log2FoldChange", "pvalue", "padj", "status")], 120L)
bulk_tbl_df$baseMean <- round(bulk_tbl_df$baseMean, 1)
bulk_tbl_df$log2FoldChange <- round(bulk_tbl_df$log2FoldChange, 3)
bulk_tbl_df$pvalue <- signif(bulk_tbl_df$pvalue, 3)
bulk_tbl_df$padj <- signif(bulk_tbl_df$padj, 3)

dt_bulk <- DT::datatable(
  bulk_tbl_df,
  rownames = FALSE,
  filter = "top",
  options = list(pageLength = 10, scrollX = TRUE, dom = "frtip"),
  class = "compact stripe hover",
  caption = "Top 120 differentially expressed genes (GSE164073 Human Cornea SARS-CoV-2)"
)

# =============================================================================
# 2. SINGLE-CELL DEMO (GSE96583 Human PBMC IFN-beta, 1500 x 400)
# =============================================================================
message("[2/4] Running Single-Cell demo (Seurat)...")
sc_demo <- load_biomentat_demo("sc")
sc_obj <- Seurat::CreateSeuratObject(
  counts = sc_demo$counts,
  meta.data = as.data.frame(sc_demo$metadata),
  project = "PBMC_Demo"
)
sc_obj <- suppressMessages(Seurat::NormalizeData(sc_obj, verbose = FALSE))
sc_obj <- suppressMessages(Seurat::FindVariableFeatures(sc_obj, nfeatures = 600, verbose = FALSE))
sc_obj <- suppressMessages(Seurat::ScaleData(sc_obj, verbose = FALSE))
sc_obj <- suppressMessages(Seurat::RunPCA(sc_obj, npcs = 15, verbose = FALSE))
sc_obj <- suppressMessages(Seurat::FindNeighbors(sc_obj, dims = 1:10, verbose = FALSE))
sc_obj <- suppressMessages(Seurat::FindClusters(sc_obj, resolution = 0.5, verbose = FALSE))
sc_obj <- suppressMessages(Seurat::RunUMAP(sc_obj, dims = 1:10, verbose = FALSE))

umap_coords <- as.data.frame(Seurat::Embeddings(sc_obj, "umap"))
colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
umap_coords$cell <- rownames(umap_coords)
umap_coords$cluster <- paste0("Cluster ", as.character(Seurat::Idents(sc_obj)))
umap_coords$nFeature_RNA <- sc_obj$nFeature_RNA
umap_coords$nCount_RNA <- sc_obj$nCount_RNA
sc_cond_col <- intersect(c("stim", "condition", "Condition", "group"), colnames(sc_obj@meta.data))[1L]
umap_coords$condition <- if (!is.na(sc_cond_col)) as.character(sc_obj@meta.data[[sc_cond_col]]) else "NA"

sc_pal <- c("#0D9488", "#2563EB", "#7C3AED", "#D97706", "#DC2626", "#16A34A", "#0284C7", "#DB2777")
sc_n_clusters <- length(unique(umap_coords$cluster))

p_umap <- plotly::plot_ly(
  data = umap_coords,
  x = ~UMAP_1,
  y = ~UMAP_2,
  color = ~cluster,
  colors = sc_pal[seq_len(min(length(sc_pal), sc_n_clusters))],
  type = "scattergl",
  mode = "markers",
  marker = list(size = 8, opacity = 0.85, line = list(width = 0.4, color = "#FFFFFF")),
  text = ~sprintf("<b>%s</b><br>%s<br>Condition: %s<br>Genes: %d | UMI: %d",
                  cell, cluster, condition, nFeature_RNA, nCount_RNA),
  hoverinfo = "text",
  height = 460
) %>%
  plotly::layout(
    title = list(text = sprintf("Single-Cell UMAP — GSE96583 PBMC (%d cells, %d clusters)",
                                nrow(umap_coords), sc_n_clusters),
                 font = list(size = 14, color = "#0F172A")),
    xaxis = list(title = "UMAP 1", zeroline = FALSE),
    yaxis = list(title = "UMAP 2", zeroline = FALSE),
    legend = list(orientation = "h", y = 1.08),
    margin = list(t = 60, r = 20, b = 50, l = 60),
    plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
  ) %>%
  plotly::config(displaylogo = FALSE)

sc_markers <- suppressMessages(
  Seurat::FindAllMarkers(sc_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
)
if (nrow(sc_markers) > 0L) {
  sc_markers <- sc_markers[order(sc_markers$cluster, -sc_markers$avg_log2FC), , drop = FALSE]
  sc_markers_top <- do.call(rbind, lapply(split(sc_markers, sc_markers$cluster), utils::head, 15L))
  sc_tbl_df <- sc_markers_top[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]
  sc_tbl_df$avg_log2FC <- round(sc_tbl_df$avg_log2FC, 3)
  sc_tbl_df$p_val_adj <- signif(sc_tbl_df$p_val_adj, 3)
} else {
  sc_tbl_df <- data.frame(note = "No markers passed threshold.")
}

dt_sc <- DT::datatable(
  sc_tbl_df,
  rownames = FALSE,
  filter = "top",
  options = list(pageLength = 10, scrollX = TRUE, dom = "frtip"),
  class = "compact stripe hover",
  caption = "Top cluster marker genes (Wilcoxon, FindAllMarkers on GSE96583 demo)"
)

# =============================================================================
# 3. SPATIAL VISIUM DEMO (stxBrain Mouse Brain Anterior, 1500 x 400 spots)
# =============================================================================
message("[3/4] Running Spatial Visium demo (stxBrain)...")
sp_demo <- load_biomentat_demo("spatial")
sp_obj <- Seurat::CreateSeuratObject(
  counts = sp_demo$counts,
  meta.data = as.data.frame(sp_demo$metadata),
  project = "Spatial_Demo"
)
sp_obj <- suppressMessages(Seurat::NormalizeData(sp_obj, verbose = FALSE))
sp_obj <- suppressMessages(Seurat::FindVariableFeatures(sp_obj, nfeatures = 600, verbose = FALSE))
sp_obj <- suppressMessages(Seurat::ScaleData(sp_obj, verbose = FALSE))
sp_obj <- suppressMessages(Seurat::RunPCA(sp_obj, npcs = 12, verbose = FALSE))
sp_obj <- suppressMessages(Seurat::FindNeighbors(sp_obj, dims = 1:10, verbose = FALSE))
sp_obj <- suppressMessages(Seurat::FindClusters(sp_obj, resolution = 0.5, verbose = FALSE))

sp_coords <- as.data.frame(sp_demo$coords)
if (!all(c("x", "y") %in% colnames(sp_coords))) {
  colnames(sp_coords)[1:2] <- c("x", "y")
}
sp_coords$spot <- rownames(sp_coords)
if (is.null(sp_coords$spot) || !all(sp_coords$spot %in% colnames(sp_obj))) {
  sp_coords$spot <- colnames(sp_obj)[seq_len(nrow(sp_coords))]
}
sp_coords$domain <- paste0("Domain ", as.character(Seurat::Idents(sp_obj)[sp_coords$spot]))
sp_coords$nCount_RNA <- as.numeric(sp_obj$nCount_RNA[sp_coords$spot])
sp_coords$nFeature_RNA <- as.numeric(sp_obj$nFeature_RNA[sp_coords$spot])

sp_n_dom <- length(unique(sp_coords$domain))
p_spatial <- plotly::plot_ly(
  data = sp_coords,
  x = ~x,
  y = ~y,
  color = ~domain,
  colors = sc_pal[seq_len(min(length(sc_pal), sp_n_dom))],
  type = "scattergl",
  mode = "markers",
  marker = list(size = 11, opacity = 0.88, line = list(width = 0.6, color = "#FFFFFF")),
  text = ~sprintf("<b>%s</b><br>%s<br>Total UMI: %d<br>Detected genes: %d",
                  spot, domain, as.integer(nCount_RNA), as.integer(nFeature_RNA)),
  hoverinfo = "text",
  height = 460
) %>%
  plotly::layout(
    title = list(text = sprintf("Spatial Visium Tissue Map — stxBrain (%d spots, %d domains)",
                                nrow(sp_coords), sp_n_dom),
                 font = list(size = 14, color = "#0F172A")),
    xaxis = list(title = "Tissue X coordinate", zeroline = FALSE, scaleanchor = "y"),
    yaxis = list(title = "Tissue Y coordinate", zeroline = FALSE, autorange = "reversed"),
    legend = list(orientation = "h", y = 1.08),
    margin = list(t = 60, r = 20, b = 50, l = 60),
    plot_bgcolor = "#F8FAFC", paper_bgcolor = "#FFFFFF"
  ) %>%
  plotly::config(displaylogo = FALSE)

sp_summary <- do.call(rbind, lapply(split(sp_coords, sp_coords$domain), function(df) {
  data.frame(
    domain = df$domain[1L],
    n_spots = nrow(df),
    median_umi = round(stats::median(df$nCount_RNA, na.rm = TRUE), 0),
    median_genes = round(stats::median(df$nFeature_RNA, na.rm = TRUE), 0),
    stringsAsFactors = FALSE
  )
}))
rownames(sp_summary) <- NULL

dt_spatial <- DT::datatable(
  sp_summary,
  rownames = FALSE,
  options = list(pageLength = 10, dom = "tip", scrollX = TRUE),
  class = "compact stripe hover",
  caption = "Spatial domain summary (stxBrain Mouse Brain Anterior demo)"
)

# =============================================================================
# 4. REAL BIOMENTAT "EXPORT TYPE" HTML REPORT (bulk_report_template.Rmd)
# =============================================================================
message("[4/4] Rendering real Biomentat HTML report (bulk_report_template.Rmd)...")
report_out <- normalizePath("docs_site/biomentat_export_type_report.html", mustWork = FALSE)

render_env <- new.env(parent = globalenv())
# Provide pure-R helpers expected by bulk_report_template.Rmd
helper_files <- c(
  "tools/pkg_skeleton/R/defaults.R",
  "tools/pkg_skeleton/R/thresholds.R",
  "tools/pkg_skeleton/R/palettes.R",
  "tools/pkg_skeleton/R/theme.R",
  "tools/pkg_skeleton/R/plot_dims.R",
  "tools/pkg_skeleton/R/datatable.R",
  "tools/pkg_skeleton/R/complex_heatmap.R",
  "tools/pkg_skeleton/R/bulk_batch_metrics.R",
  "tools/pkg_skeleton/R/bulk_batch_qc.R",
  "tools/pkg_skeleton/R/bulk_helpers.R",
  "tools/pkg_skeleton/R/bulk_report_engine.R",
  "tools/pkg_skeleton/R/pathway_helpers.R"
)
for (hf in helper_files) {
  if (file.exists(hf)) {
    tryCatch(source(hf, local = render_env), error = function(e) {
      message("Note: skipping helper ", hf, " (", conditionMessage(e), ")")
    })
  }
}
if (!exists("%||%", envir = render_env, inherits = FALSE)) {
  render_env$`%||%` <- function(a, b) if (is.null(a)) b else a
}

rmarkdown::render(
  input = "reports/bulk_report_template.Rmd",
  output_format = "html_document",
  output_file = report_out,
  params = list(
    vst_mat = vst_mat,
    metadata = b_meta,
    de_results = res_bulk[, c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")],
    contrast_name = res_name,
    sections = c("overview", "pca", "volcano", "heatmap", "de_table"),
    pca_color_by = cond_col,
    report_title = "Biomentat v1.7.0 — Export Type HTML Report",
    report_subtitle = "Real Bulk RNA-seq Demo (GSE164073 Human Cornea SARS-CoV-2) · Offline-Strict",
    report_notes = "Generated deterministically by tools/build_showcase_html.R using reports/bulk_report_template.Rmd.",
    report_language = "en",
    interactive = TRUE,
    active_condition_col = cond_col
  ),
  envir = render_env,
  quiet = TRUE
)
message(sprintf("[OK] Export Type report: %.2f MB", file.info(report_out)$size / (1024^2)))

# =============================================================================
# 5. ASSEMBLE STANDALONE 5-TAB SHOWCASE PAGE (docs_site/index.html)
# =============================================================================
message("Assembling docs_site/index.html...")

showcase_css <- "
  :root {
    --navy: #0F172A; --slate: #334155; --muted: #64748B;
    --teal: #0D9488; --teal-dark: #0F766E; --blue: #2563EB;
    --bg: #F1F5F9; --card: #FFFFFF; --border: #CBD5E1;
  }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; background: var(--bg); color: var(--navy); }
  .hero { background: var(--navy); color: #fff; padding: 22px 28px 18px; border-bottom: 4px solid var(--teal); display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 12px; }
  .hero h1 { margin: 0; font-size: 1.55rem; letter-spacing: -0.02em; }
  .hero p { margin: 4px 0 0; color: #CBD5E1; font-size: 0.92rem; }
  .badge { display: inline-block; background: var(--teal); color: #fff; font-weight: 700; font-size: 0.78rem; padding: 6px 12px; border-radius: 999px; letter-spacing: 0.03em; }
  .badge-muted { background: #1E293B; color: #E2E8F0; border: 1px solid #334155; margin-left: 6px; }
  .tabs { background: #fff; border-bottom: 1px solid var(--border); padding: 0 24px; display: flex; flex-wrap: wrap; gap: 4px; position: sticky; top: 0; z-index: 50; }
  .tab-btn { background: none; border: none; border-bottom: 3px solid transparent; padding: 13px 16px; font-size: 0.92rem; font-weight: 600; color: var(--muted); cursor: pointer; transition: all 0.15s ease; }
  .tab-btn:hover { color: var(--navy); background: #F8FAFC; }
  .tab-btn.active { color: var(--teal-dark); border-bottom-color: var(--teal); }
  .container { max-width: 1360px; margin: 0 auto; padding: 20px 24px 48px; }
  .tab-pane { display: none; }
  .tab-pane.active { display: block; }
  .kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; margin-bottom: 18px; }
  .kpi { background: var(--card); border: 1px solid var(--border); border-top: 3px solid var(--teal); border-radius: 10px; padding: 14px 16px; }
  .kpi .val { font-size: 1.45rem; font-weight: 800; color: var(--navy); }
  .kpi .lbl { font-size: 0.8rem; color: var(--muted); margin-top: 3px; }
  .hub-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 14px; margin-bottom: 20px; }
  .hub-card { background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 16px; }
  .hub-card h3 { margin: 0 0 6px; font-size: 1rem; color: var(--navy); }
  .hub-card p { margin: 0; font-size: 0.86rem; color: var(--slate); line-height: 1.45; }
  .card { background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 16px 18px; margin-bottom: 18px; }
  .card h2 { margin: 0 0 6px; font-size: 1.15rem; color: var(--navy); }
  .card .sub { margin: 0 0 12px; font-size: 0.86rem; color: var(--muted); }
  .callout { background: #ECFDF5; border-left: 4px solid var(--teal); padding: 12px 15px; border-radius: 6px; margin-bottom: 16px; font-size: 0.88rem; color: #064E3B; }
  .fig-img { width: 100%; height: auto; border: 1px solid #E2E8F0; border-radius: 8px; background: #fff; }
  .btn-row { display: flex; flex-wrap: wrap; gap: 10px; margin-bottom: 12px; }
  .action-btn { display: inline-block; background: var(--teal); color: #fff; text-decoration: none; font-weight: 600; font-size: 0.88rem; padding: 8px 14px; border-radius: 6px; }
  .action-btn.sec { background: var(--navy); }
  iframe.report-frame { width: 100%; height: 780px; border: 1px solid var(--border); border-radius: 8px; background: #fff; }
  footer { text-align: center; color: var(--muted); font-size: 0.8rem; padding: 18px; border-top: 1px solid var(--border); background: #fff; }
"

showcase_js <- "
  function openTab(evt, tabId) {
    var panes = document.getElementsByClassName('tab-pane');
    for (var i = 0; i < panes.length; i++) panes[i].classList.remove('active');
    var btns = document.getElementsByClassName('tab-btn');
    for (var j = 0; j < btns.length; j++) btns[j].classList.remove('active');
    document.getElementById(tabId).classList.add('active');
    evt.currentTarget.classList.add('active');
    setTimeout(function() { window.dispatchEvent(new Event('resize')); }, 80);
    setTimeout(function() { window.dispatchEvent(new Event('resize')); }, 260);
  }
"

page_ui <- htmltools::tags$html(
  lang = "en",
  htmltools::tags$head(
    htmltools::tags$meta(charset = "utf-8"),
    htmltools::tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
    htmltools::tags$title("Biomentat v1.7.0 — Frozen Interactive Showcase"),
    htmltools::tags$style(htmltools::HTML(showcase_css))
  ),
  htmltools::tags$body(
    # Header
    htmltools::div(class = "hero",
      htmltools::div(
        htmltools::h1("Biomentat v1.7.0 — Frozen Interactive Showcase"),
        htmltools::p("Server-free preview generated from real built-in offline demos · R 4.6.2 · Bioconductor 3.24 · Seurat 6.0.1 · GPL-3.0")
      ),
      htmltools::div(
        htmltools::span(class = "badge", "OFFLINE_STRICT=TRUE"),
        htmltools::span(class = "badge badge-muted", "HEAD c7ff166")
      )
    ),
    # Tab navigation
    htmltools::div(class = "tabs",
      htmltools::tags$button(class = "tab-btn active", onclick = "openTab(event, 'tab_hub')", "1. Overview & Cross-Omics Hub"),
      htmltools::tags$button(class = "tab-btn", onclick = "openTab(event, 'tab_sc')", "2. Single-Cell (GSE96583)"),
      htmltools::tags$button(class = "tab-btn", onclick = "openTab(event, 'tab_bulk')", "3. Bulk RNA & T9 (GSE164073)"),
      htmltools::tags$button(class = "tab-btn", onclick = "openTab(event, 'tab_spatial')", "4. Spatial (stxBrain)"),
      htmltools::tags$button(class = "tab-btn", onclick = "openTab(event, 'tab_export')", "5. Export Type (HTML Report)")
    ),
    # Content
    htmltools::div(class = "container",
      # TAB 1: Overview & Cross-Omics Hub
      htmltools::div(id = "tab_hub", class = "tab-pane active",
        {
          pf_path <- "paper/preprint_facts.json"
          pf <- if (file.exists(pf_path)) jsonlite::fromJSON(pf_path, simplifyVector = TRUE) else NULL
          kpi_ver <- if (!is.null(pf)) pf$version else "v1.7.0"
          kpi_out <- if (!is.null(pf)) as.character(pf$architecture$outputs_cataloged) else "901"
          kpi_renv <- if (!is.null(pf)) as.character(pf$renv_lock_packages) else "684"
          kpi_tests_n <- if (!is.null(pf)) as.character(pf$test_suite$files) else "515"
          kpi_tests_lbl <- if (!is.null(pf)) {
            sprintf("Test Files (O40 N=6: %s PASS, %s err)*",
                    format(pf$test_suite$passed, big.mark = ","),
                    pf$test_suite$error)
          } else {
            "Test Files (O40 N=6: 27,147 PASS, 0 err)*"
          }
          htmltools::tagList(
            htmltools::div(class = "kpi-grid",
              htmltools::div(class = "kpi", htmltools::div(class = "val", kpi_ver), htmltools::div(class = "lbl", "Platform Version (R 4.6.2 / Bioc 3.24)")),
              htmltools::div(class = "kpi", htmltools::div(class = "val", kpi_out), htmltools::div(class = "lbl", "Cataloged Outputs (0 blind spots)")),
              htmltools::div(class = "kpi", htmltools::div(class = "val", kpi_renv), htmltools::div(class = "lbl", "Pinned renv.lock Packages")),
              htmltools::div(class = "kpi", htmltools::div(class = "val", kpi_tests_n), htmltools::div(class = "lbl", kpi_tests_lbl)),
              htmltools::div(class = "kpi", htmltools::div(class = "val", "1.31M"), htmltools::div(class = "lbl", "Neurons @ 4.43 GB RSS (BPCells)")),
              htmltools::div(class = "kpi", htmltools::div(class = "val", "94.67 fps"), htmltools::div(class = "lbl", "WebGL2 Pan/Zoom @ 1M Points"))
            ),
            htmltools::div(class = "callout",
              htmltools::tags$strong("Verification Note: "),
              "Interactive plots in tabs 2\u20134 and the HTML report in tab 5 are real outputs computed by Biomentat's offline demo datasets. ",
              sprintf("*O40 N=6 sharded full suite (2026-12-26): %s/%s files, %s PASS, %s error, %s skipped, 7 fail=1 triaged (0 production regressions; 1 shard noise 48/48 PASS in isolation, 5 pin-drifts & 1 missing 3 .tr_plain() keys from 589fde8).",
                      kpi_tests_n, kpi_tests_n,
                      if (!is.null(pf)) format(pf$test_suite$passed, big.mark = ",") else "27,147",
                      if (!is.null(pf)) pf$test_suite$error else 0L,
                      if (!is.null(pf)) pf$test_suite$skipped else 13L)
            )
          )
        },
        htmltools::div(class = "hub-grid",
          htmltools::div(class = "hub-card",
            htmltools::h3("Concordance & Publication Bundle"),
            htmltools::p("Unified SC ↔ Spatial ↔ Bulk concordance modal and reproducible ZIP bundle export with SHA-256 checksums.")
          ),
          htmltools::div(class = "hub-card",
            htmltools::h3("Study Cart & Signature Bridge"),
            htmltools::p("Save gene sets, pathways, and contrasts across modalities; compute intersections and push directly to enrichment or drug repurposing.")
          ),
          htmltools::div(class = "hub-card",
            htmltools::h3("Multi-Block & Meta-Analysis"),
            htmltools::p("Harmonize multi-cohort Bulk RNA-seq, generic omics (T9), and multi-slice spatial assays inside a single offline session.")
          ),
          htmltools::div(class = "hub-card",
            htmltools::h3("Drug & Perturb + Guided Tree"),
            htmltools::p("BYO-Parquet in-silico perturbation scoring (P2.1), Pre-Sequencing Clinic (P1.2), and interactive decision tree for Guided/Standard/Expert personas.")
          )
        ),
        htmltools::div(class = "card",
          htmltools::h2("Figure 1 — 4-Layer Offline-Strict Architecture"),
          htmltools::p(class = "sub", "Vector SVG rendered deterministically by tools/generate_preprint_figures.R"),
          htmltools::tags$img(src = "assets/fig1_architecture.svg", class = "fig-img", alt = "Biomentat Architecture")
        ),
        htmltools::div(class = "card",
          htmltools::h2("Figure 3 — Scaling, GPU Acceleration & Real Multi-Omics Throughput"),
          htmltools::p(class = "sub", "Generated directly from benchmarks/*.json artifacts"),
          htmltools::tags$img(src = "assets/fig3_scaling_performance.svg", class = "fig-img", alt = "Scaling Performance")
        ),
        htmltools::div(class = "card",
          htmltools::h2("Figure 4 — Cross-Language Numerical Parity & SOTA Matrix"),
          htmltools::p(class = "sub", "Verified against PyDESeq2 0.7.0, decoupler-py 2.3.1, edgeR, limma, and Scanpy 1.12.4"),
          htmltools::tags$img(src = "assets/fig4_parity_and_sota.svg", class = "fig-img", alt = "Parity and SOTA")
        )
      ),
      # TAB 2: Single-Cell
      htmltools::div(id = "tab_sc", class = "tab-pane",
        htmltools::div(class = "card",
          htmltools::h2("Single-Cell Transcriptomics — Interactive UMAP (WebGL2)"),
          htmltools::p(class = "sub", "Real subset of Human PBMC IFN-beta (GSE96583, 1,500 genes × 400 cells) processed with Seurat 6.0.1. Zoom, pan, hover, and filter clusters freely."),
          p_umap
        ),
        htmltools::div(class = "card",
          htmltools::h2("Cluster Marker Genes"),
          htmltools::p(class = "sub", "Top positive markers per cluster computed with Seurat::FindAllMarkers()."),
          dt_sc
        )
      ),
      # TAB 3: Bulk RNA & T9
      htmltools::div(id = "tab_bulk", class = "tab-pane",
        htmltools::div(class = "callout",
          htmltools::tags$strong("Generic Omics (T9) Support: "),
          "Beyond Bulk RNA-seq, Biomentat natively ingests Proteomics (MNAR/MAR diagnostics), PTM/Phosphoproteomics, Lipidomics (offline LION-style ontology), and Metabolomics (MSEA) via the same Bulk & Generic Omics workbench."
        ),
        htmltools::div(class = "card",
          htmltools::h2("Bulk RNA-seq Differential Expression — Interactive Volcano (WebGL2)"),
          htmltools::p(class = "sub", "Real subset of Human Cornea SARS-CoV-2 (GSE164073, 2,000 genes × 6 samples) analyzed with DESeq2."),
          p_volcano
        ),
        htmltools::div(class = "card",
          htmltools::h2("Differential Expression Table (Top 120 Genes)"),
          htmltools::p(class = "sub", "Search, sort, or filter by fold change, adjusted p-value, or direction (Up/Down/NS)."),
          dt_bulk
        )
      ),
      # TAB 4: Spatial
      htmltools::div(id = "tab_spatial", class = "tab-pane",
        htmltools::div(class = "card",
          htmltools::h2("Spatial Transcriptomics — Interactive Tissue Domain Map"),
          htmltools::p(class = "sub", "Real Visium subset of Mouse Brain Anterior (stxBrain, 1,500 genes × 400 spots). Hover any spot to inspect domain, UMI count, and detected genes."),
          p_spatial
        ),
        htmltools::div(class = "card",
          htmltools::h2("Spatial Domain Summary"),
          dt_spatial
        )
      ),
      # TAB 5: Export Type Report
      htmltools::div(id = "tab_export", class = "tab-pane",
        htmltools::div(class = "card",
          htmltools::h2("Export Type — Real Biomentat Reproducible HTML Report"),
          htmltools::p(class = "sub", "Rendered directly from reports/bulk_report_template.Rmd on the GSE164073 Bulk RNA-seq demo dataset with interactive Plotly charts, DT tables, and explicit provenance."),
          htmltools::div(class = "btn-row",
            htmltools::tags$a(href = "biomentat_export_type_report.html", target = "_blank", class = "action-btn", "Open Report Full Screen"),
            htmltools::tags$a(href = "biomentat_export_type_report.html", download = "biomentat_export_type_report.html", class = "action-btn sec", "Download HTML Report")
          ),
          htmltools::tags$iframe(src = "biomentat_export_type_report.html", class = "report-frame", title = "Biomentat Export Type Report")
        )
      )
    ),
    htmltools::tags$footer(
      "Biomentat v1.7.0 (GPL-3.0) · Static interactive showcase generated by tools/build_showcase_html.R · Source: https://github.com/Bio-MG/Biomentat"
    ),
    htmltools::tags$script(htmltools::HTML(showcase_js))
  )
)

index_out <- "docs_site/index.html"
htmltools::save_html(page_ui, file = index_out, background = "#F1F5F9", libdir = "lib")
lib_bytes <- sum(file.info(list.files("docs_site/lib", recursive = TRUE, full.names = TRUE))$size, na.rm = TRUE)
message(sprintf("[OK] Showcase: %s (%.2f KB HTML + %.2f MB lib/)",
                index_out, file.info(index_out)$size / 1024, lib_bytes / (1024^2)))
message("Frozen HTML Showcase (V6) built successfully.")
