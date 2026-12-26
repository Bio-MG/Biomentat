#!/usr/bin/env Rscript
# =============================================================================
# tools/generate_preprint_figures.R — Deterministic Preprint Figures (V1/V4/V5)
# =============================================================================
# Reads real benchmark JSON files from benchmarks/ and produces vector SVG
# (svglite) + 300-dpi PNG (ragg) assets in paper/figures/ and .github/assets/.
#
# Usage:
#   Rscript tools/generate_preprint_figures.R
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
  library(svglite)
  library(ragg)
})

dir.create("paper/figures", recursive = TRUE, showWarnings = FALSE)
dir.create(".github/assets", recursive = TRUE, showWarnings = FALSE)

# Common palette
COL_NAVY   <- "#0F172A"
COL_SLATE  <- "#334155"
COL_MUTED  <- "#64748B"
COL_LIGHT  <- "#F8FAFC"
COL_BORDER <- "#CBD5E1"
COL_TEAL   <- "#0D9488"
COL_BLUE   <- "#2563EB"
COL_VIOLET <- "#7C3AED"
COL_AMBER  <- "#D97706"
COL_RED    <- "#DC2626"
COL_GREEN  <- "#16A34A"

save_fig <- function(plot, stem, width, height, copy_to_github = NULL) {
  svg_path <- file.path("paper/figures", paste0(stem, ".svg"))
  png_path <- file.path("paper/figures", paste0(stem, ".png"))
  svglite::svglite(svg_path, width = width, height = height, bg = "white")
  print(plot)
  dev.off()
  ragg::agg_png(png_path, width = width, height = height, units = "in",
                res = 300, background = "white")
  print(plot)
  dev.off()
  if (!is.null(copy_to_github)) {
    file.copy(png_path, file.path(".github/assets", copy_to_github), overwrite = TRUE)
  }
  message(sprintf("[OK] %s  (%.1f KB SVG, %.1f KB PNG)",
                  stem,
                  file.info(svg_path)$size / 1024,
                  file.info(png_path)$size / 1024))
}

# =============================================================================
# V1 — Figure 1: 4-Layer Architecture Diagram
# =============================================================================
build_fig1_architecture <- function() {
  layers <- data.frame(
    id = 1:4,
    ymin = c(0.60, 0.42, 0.24, 0.06),
    ymax = c(0.75, 0.57, 0.39, 0.21),
    fill = c("#EFF6FF", "#F0FDFA", "#F5F3FF", "#FFFBEB"),
    accent = c(COL_BLUE, COL_TEAL, COL_VIOLET, COL_AMBER),
    label = c(
      "LAYER 1\nMulti-Omics\nInputs",
      "LAYER 2\nPure-R Core &\nAcceleration",
      "LAYER 3\n3-Persona UI &\nInteractive Engines",
      "LAYER 4\nReproducible\nDeliverables"
    ),
    stringsAsFactors = FALSE
  )

  # Each layer has 5 boxes spanning x in [0.19, 0.97]
  bx_w <- 0.146
  bx_gap <- 0.011
  xs <- 0.19 + (0:4) * (bx_w + bx_gap)

  box_data <- list(
    # Layer 1
    list(
      c("Bulk RNA-seq", "DESeq2 / edgeR / limma\nPaired, multi-condition"),
      c("Single-Cell", "10x / h5ad / RDS\nAuto disk-backed BPCells"),
      c("Spatial Omics", "Visium / HD 8–16 µm\nXenium / Multi-slice"),
      c("Generic Omics (T9)", "Proteomics (MNAR/MAR)\nPTM, Lipido, Metabo"),
      c("BYO-Parquet (P2.1)", "In-silico perturbation\nDrug repurposing signatures")
    ),
    # Layer 2
    list(
      c("Pure-R Core", "tools/pkg_skeleton/R/\nStrict UI/logic split"),
      c("BPCells Scaling", "1.306M cells @ 4.43 GB*\nGene-major + SVDS PCA"),
      c("GPU CUDA Worker", "PyTorch cu128 (opt-in)\n1M NVMe in 41.86 s"),
      c("Offline-Strict Lock", "renv.lock (684 pkgs)\nR 4.6.2 · Bioc 3.24"),
      c("Quality Guards", "40 contracts · 27 freeze\nConventions & dedup 0/0")
    ),
    # Layer 3
    list(
      c("3-Persona Shell", "Guided / Standard / Expert\nAdaptive navbar (P1.1)"),
      c("Cross-Omics Hub", "tab_cross_omics + Cart\nConcordance & Meta"),
      c("Pre-Seq Clinic", "Power & grant sizing\nMulti-group DOE (P1.2)"),
      c("WebGL2 & Pyramidal", "94.67 fps @ 1M points\nOpenSeadragon H&E"),
      c("Local Bio-AI (P2.2)", "Ollama / LM Studio\nRead-only MCP + dry-run")
    ),
    # Layer 4
    list(
      c("HTML/PDF Reports", "reports/*.Rmd templates\nExplicit 'Not run' flags"),
      c("Repro Capsules", "SHA-256 checkpoints\nBPCells path relinking"),
      c("Batch CLI (BK-13)", "Declarative YAML/JSON\nbatch_report.json"),
      c("Confined MCP", "20 sandboxed tools\nWrite-approval gates"),
      c("Open Formats", "OME-NGFF Zarr + DuckDB\nCSV / SVG / PDF exports")
    )
  )

  boxes <- do.call(rbind, lapply(seq_len(4), function(li) {
    do.call(rbind, lapply(seq_len(5), function(bi) {
      data.frame(
        xmin = xs[bi],
        xmax = xs[bi] + bx_w,
        ymin = layers$ymin[li] + 0.014,
        ymax = layers$ymax[li] - 0.014,
        xmid = xs[bi] + bx_w / 2,
        ymid = (layers$ymin[li] + layers$ymax[li]) / 2,
        accent = layers$accent[li],
        title = box_data[[li]][[bi]][1],
        desc  = box_data[[li]][[bi]][2],
        stringsAsFactors = FALSE
      )
    }))
  }))

  arrows_df <- data.frame(
    x = rep(0.58, 3),
    xend = rep(0.58, 3),
    y = c(0.60, 0.42, 0.24),
    yend = c(0.573, 0.393, 0.213)
  )

  p <- ggplot() +
    # Outer background canvas
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = "#FFFFFF", color = NA) +
    # Title banner
    annotate("rect", xmin = 0.02, xmax = 0.98, ymin = 0.80, ymax = 0.96,
             fill = COL_NAVY, color = NA) +
    annotate("rect", xmin = 0.02, xmax = 0.98, ymin = 0.793, ymax = 0.802,
             fill = COL_TEAL, color = NA) +
    annotate("text", x = 0.045, y = 0.902, hjust = 0, vjust = 0.5,
             label = "Biomentat v1.7.0  —  Offline-Strict Multi-Omics Architecture",
             color = "white", size = 6.2, fontface = "bold") +
    annotate("text", x = 0.045, y = 0.842, hjust = 0, vjust = 0.5,
             label = "R 4.6.2  ·  Bioconductor 3.24  ·  Seurat 6.0.1  ·  684 pinned packages  ·  864 cataloged outputs  ·  GPL-3.0  ·  Zero mandatory cloud calls",
             color = "#CBD5E1", size = 3.55) +
    # Right badge inside header
    annotate("rect", xmin = 0.805, xmax = 0.958, ymin = 0.845, ymax = 0.915,
             fill = COL_TEAL, color = NA) +
    annotate("text", x = 0.8815, y = 0.88, hjust = 0.5, vjust = 0.5,
             label = "OFFLINE_STRICT=TRUE", color = "white",
             size = 3.1, fontface = "bold") +
    # Layer bands
    geom_rect(data = layers,
              aes(xmin = 0.02, xmax = 0.98, ymin = ymin, ymax = ymax),
              fill = layers$fill, color = COL_BORDER, linewidth = 0.45) +
    # Layer left accent strip
    geom_rect(data = layers,
              aes(xmin = 0.02, xmax = 0.175, ymin = ymin, ymax = ymax),
              fill = layers$accent, color = NA) +
    geom_text(data = layers,
              aes(x = 0.0975, y = (ymin + ymax) / 2, label = label),
              color = "white", size = 3.25, fontface = "bold", lineheight = 1.05) +
    # Inner capability cards
    geom_rect(data = boxes,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "white", color = boxes$accent, linewidth = 0.5) +
    geom_rect(data = boxes,
              aes(xmin = xmin, xmax = xmax, ymin = ymax - 0.012, ymax = ymax),
              fill = boxes$accent, color = NA) +
    geom_text(data = boxes,
              aes(x = xmid, y = ymid + 0.022, label = title),
              color = COL_NAVY, size = 3.15, fontface = "bold") +
    geom_text(data = boxes,
              aes(x = xmid, y = ymid - 0.018, label = desc),
              color = COL_SLATE, size = 2.45, lineheight = 1.15) +
    # Inter-layer arrows
    geom_segment(data = arrows_df,
                 aes(x = x, xend = xend, y = y, yend = yend),
                 color = COL_NAVY, linewidth = 0.9,
                 arrow = arrow(length = unit(0.14, "inches"), type = "closed")) +
    # Footer note
    annotate("text", x = 0.02, y = 0.025, hjust = 0, vjust = 0.5,
             label = "Architecture generated reproducibly by tools/generate_preprint_figures.R  ·  HEAD c7ff166  ·  *1024 MiB/GB (4,533.91 MB RSS)  ·  github.com/Bio-MG/Biomentat",
             color = COL_MUTED, size = 2.55) +
    annotate("text", x = 0.98, y = 0.025, hjust = 1, vjust = 0.5,
             label = "Bilingual EN / FR  ·  Docker R 4.6.2 (BH-01)  ·  Desktop Tauri v2",
             color = COL_MUTED, size = 2.7) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))

  save_fig(p, "fig1_architecture", width = 12, height = 6.75,
           copy_to_github = "biomentat_architecture.png")
}

# =============================================================================
# V4 — Figure 3: Scaling & Performance (from benchmarks/*.json)
# =============================================================================
build_fig3_scaling <- function() {
  b_atlas <- fromJSON("benchmarks/bench_bh02_real_atlas_2026-12-08.json")
  b_gpu   <- fromJSON("benchmarks/bench_sc_1m_gpu_vs_cpu_2026-12-18.json")
  b_gl    <- fromJSON("benchmarks/bench_gate13_webgl2_1m_2026-12-13.json")
  b_v14   <- fromJSON("benchmarks/bench_v14_real_multiomics_2026-12-10.json")

  # Panel A: Memory efficiency (GB)
  mem_df <- data.frame(
    label = factor(
      c(
        sprintf("1.306M neurons\nEst. Dense RAM"),
        sprintf("1.306M neurons\nEst. Sparse RAM"),
        sprintf("1.306M neurons\nBPCells Peak RSS"),
        sprintf("1.017M cells\nBPCells Peak RSS")
      ),
      levels = rev(c(
        "1.306M neurons\nEst. Dense RAM",
        "1.306M neurons\nEst. Sparse RAM",
        "1.306M neurons\nBPCells Peak RSS",
        "1.017M cells\nBPCells Peak RSS"
      ))
    ),
    gb = c(
      b_atlas$s4_auto_bpcells$est_dense_mb / 1024,
      b_atlas$s4_auto_bpcells$est_sparse_mb / 1024,
      b_atlas$peak_rss_mb / 1024,
      b_gpu$cpu_bpcells_baseline$peak_rss_mb / 1024
    ),
    grp = c("In-memory estimate", "In-memory estimate", "Biomentat BPCells", "Biomentat BPCells")
  )
  dense_vs_bp <- (b_atlas$s4_auto_bpcells$est_dense_mb / b_atlas$peak_rss_mb)
  sparse_vs_bp <- (b_atlas$s4_auto_bpcells$est_sparse_mb / b_atlas$peak_rss_mb)

  pA <- ggplot(mem_df, aes(x = gb, y = label, fill = grp)) +
    geom_col(width = 0.62) +
    geom_text(aes(label = sprintf("%.2f GB", gb)),
              hjust = -0.1, size = 3.3, fontface = "bold", color = COL_NAVY) +
    scale_fill_manual(values = c("In-memory estimate" = "#94A3B8",
                                 "Biomentat BPCells" = COL_TEAL),
                      name = NULL) +
    scale_x_continuous(limits = c(0, 340), expand = c(0, 0)) +
    labs(
      title = "A. Memory Efficiency at Million-Cell Scale",
      subtitle = sprintf("1.306M neurons: %.1f× lower than dense · %.1f× lower than sparse",
                         dense_vs_bp, sparse_vs_bp),
      x = "Memory / Peak RSS (GB)", y = NULL
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", color = COL_NAVY, size = 11.5),
      plot.subtitle = element_text(color = COL_MUTED, size = 9)
    )

  # Panel B: 1M-cell compute CPU BPCells vs RTX 5070 Ti GPU
  comp_df <- data.frame(
    label = factor(
      c(
        "CPU BPCells\nPCA30 pipeline",
        "GPU RTX 5070 Ti\nNVMe full (read+PCA+kNN+2D)",
        "GPU RTX 5070 Ti\nVRAM full (PCA+kNN+2D)"
      ),
      levels = rev(c(
        "CPU BPCells\nPCA30 pipeline",
        "GPU RTX 5070 Ti\nNVMe full (read+PCA+kNN+2D)",
        "GPU RTX 5070 Ti\nVRAM full (PCA+kNN+2D)"
      ))
    ),
    sec = c(
      b_gpu$cpu_bpcells_baseline$timings_s$total,
      b_gpu$gpu_rtx5070ti_cuda_real_nvme$timings_s$total,
      b_gpu$gpu_rtx5070ti_cuda$timings_s$total
    ),
    grp = c("CPU (pure R)", "GPU CUDA (NVMe)", "GPU CUDA (VRAM)")
  )

  pB <- ggplot(comp_df, aes(x = sec, y = label, fill = grp)) +
    geom_col(width = 0.56) +
    geom_text(aes(label = sprintf("%.2f s", sec)),
              hjust = -0.1, size = 3.3, fontface = "bold", color = COL_NAVY) +
    annotate("label",
             x = 420, y = 1.5,
             label = sprintf("PCA30 speedup: %.1f×\nFull speedup: %.1f× (NVMe)\n\nWebGL2 @ 1M pts:\n%.2f fps (%.1f ms med.)",
                             b_gpu$speedup$real_nvme_bin_to_gpu$pca30_gpu_vs_bpcells_svds,
                             b_gpu$speedup$real_nvme_bin_to_gpu$total_gpu_full_vs_cpu_pca,
                             b_gl$pan_zoom_fps,
                             b_gl$median_frame_ms),
             fill = "#F0FDFA", color = COL_NAVY, size = 3.0,
             linewidth = 0.4, label.padding = unit(0.45, "lines")) +
    scale_fill_manual(values = c("CPU (pure R)" = COL_BLUE,
                                 "GPU CUDA (NVMe)" = COL_VIOLET,
                                 "GPU CUDA (VRAM)" = "#A78BFA"),
                      name = NULL) +
    scale_x_continuous(limits = c(0, 740), expand = c(0, 0)) +
    labs(
      title = "B. 1M-Cell Compute: CPU BPCells vs. CUDA GPU",
      subtitle = "Includes 8.0 GB NVMe float32 read + PCIe H2D upload on RTX 5070 Ti",
      x = "Wall-Clock Time (seconds)", y = NULL
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", color = COL_NAVY, size = 11.5),
      plot.subtitle = element_text(color = COL_MUTED, size = 9)
    )

  # Panel C: Real Multi-Omics End-to-End Case Studies
  cs1 <- b_v14$case_study_1_human_skin_multiomics
  cs2 <- b_v14$case_study_2_visium_hd_mouse_brain

  cs_df <- data.frame(
    study = factor(
      c(
        rep("Human Skin Multi-Omics\n(7.6k SC + 112.6k Xenium + 39.4k Bulk)", 5),
        rep("Mouse Brain Visium HD 16µm\n(98.9k spots + 25k GPU + CellChatDB)", 3)
      ),
      levels = c(
        "Human Skin Multi-Omics\n(7.6k SC + 112.6k Xenium + 39.4k Bulk)",
        "Mouse Brain Visium HD 16µm\n(98.9k spots + 25k GPU + CellChatDB)"
      )
    ),
    step = c(
      "SC Load", "GPU Roundtrip", "Xenium/HD BPCells", "Bulk Load", "Concordance & Bundle",
      "Xenium/HD BPCells", "GPU Roundtrip", "Spatial L-R"
    ),
    sec = c(
      cs1$timings_s$sc_load,
      cs1$timings_s$sc_gpu_cuda_roundtrip,
      cs1$timings_s$xenium_bpcells,
      cs1$timings_s$bulk_load_fc,
      cs1$timings_s$concordance_and_pub_bundle,
      cs2$timings_s$visium_hd_bpcells,
      cs2$timings_s$visium_hd_25k_gpu_cuda_roundtrip,
      cs2$timings_s$cellchatdb_spatial_lr
    )
  )
  cs_totals <- data.frame(
    study = levels(cs_df$study),
    total = c(cs1$timings_s$total, cs2$timings_s$total),
    rss = c(sprintf("%.2f GB RSS", cs1$rss_mb / 1024),
            sprintf("%.2f GB RSS", cs2$rss_mb / 1024))
  )

  pC <- ggplot(cs_df, aes(x = study, y = sec, fill = step)) +
    geom_col(width = 0.52) +
    geom_text(data = cs_totals,
              aes(x = study, y = total,
                  label = sprintf("Total: %.2f s\n(%s)", total, rss)),
              inherit.aes = FALSE, vjust = -0.25,
              size = 3.2, fontface = "bold", color = COL_NAVY) +
    scale_fill_manual(
      values = c(
        "SC Load" = "#0EA5E9",
        "GPU Roundtrip" = COL_VIOLET,
        "Xenium/HD BPCells" = COL_TEAL,
        "Bulk Load" = COL_BLUE,
        "Concordance & Bundle" = COL_AMBER,
        "Spatial L-R" = COL_GREEN
      ),
      name = "Stage"
    ) +
    scale_y_continuous(limits = c(0, 22), expand = c(0, 0)) +
    labs(
      title = "C. Real Multi-Omics End-to-End Case Studies (v1.4 / v1.7)",
      subtitle = "Wall-clock breakdown and peak RSS from benchmarks/bench_v14_real_multiomics_2026-12-10.json",
      x = NULL, y = "Elapsed Time (seconds)"
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      legend.position = "right",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", color = COL_NAVY, size = 11.5),
      plot.subtitle = element_text(color = COL_MUTED, size = 9)
    )

  fig3 <- (pA | pB) / pC +
    plot_layout(heights = c(1.0, 1.05)) +
    plot_annotation(
      title = "Biomentat Scaling, GPU Acceleration & Real Multi-Omics Throughput",
      subtitle = "Reproducible benchmark artifacts in benchmarks/ (R 4.6.2 · Seurat 6.0.1 · BPCells · RTX 5070 Ti)",
      caption = "Generated by tools/generate_preprint_figures.R  ·  Sources: bench_bh02_real_atlas_2026-12-08.json, bench_sc_1m_gpu_vs_cpu_2026-12-18.json, bench_gate13_webgl2_1m_2026-12-13.json, bench_v14_real_multiomics_2026-12-10.json",
      theme = theme(
        plot.title = element_text(face = "bold", size = 15, color = COL_NAVY),
        plot.subtitle = element_text(size = 10.5, color = COL_MUTED),
        plot.caption = element_text(size = 7.8, color = COL_MUTED, hjust = 0)
      )
    )

  save_fig(fig3, "fig3_scaling_performance", width = 13, height = 8.2)
}

# =============================================================================
# V5 — Figure 4: Cross-Language Numerical Parity & SOTA Capability Matrix
# =============================================================================
build_fig4_parity_sota <- function() {
  b_par <- fromJSON("benchmarks/bench_external_parity_2026-12-08.json")

  # Panel A: Numerical parity metrics
  par_df <- data.frame(
    metric = c(
      "Golden R reference (54/54)",
      "DESeq2 vs PyDESeq2 0.7.0 (|r| LFC)",
      "DESeq2 vs PyDESeq2 (Sig Jaccard)",
      "DESeq2 vs edgeR 5.0.0 (|r| LFC)",
      "DESeq2 vs limma 4.0.0 (|r| LFC)",
      "decoupleR vs decoupler-py ULM (r)",
      "decoupleR vs decoupler-py MLM (r)",
      "Seurat 6.0.1 vs Scanpy 1.12.4 (ARI)*"
    ),
    value = c(
      1.0000,
      b_par$bulk_de_parity$r_lfc_deseq2_vs_pydeseq2,
      b_par$bulk_de_parity$sig_jaccard_deseq2_vs_pydeseq2,
      b_par$bulk_de_parity$r_lfc_deseq2_vs_edger,
      b_par$bulk_de_parity$r_lfc_deseq2_vs_limma,
      b_par$pathway_tf_parity$r_ulm_r_vs_py,
      b_par$pathway_tf_parity$r_mlm_r_vs_py,
      b_par$sc_parity$ari
    ),
    status = c(
      "Exact / High", "Exact / High", "Exact / High", "Exact / High",
      "Exact / High", "Exact / High", "Exact / High", "Graph variance"
    ),
    stringsAsFactors = FALSE
  )
  par_df$metric <- factor(par_df$metric, levels = rev(par_df$metric))

  pA <- ggplot(par_df, aes(x = value, y = metric, color = status)) +
    geom_segment(aes(x = 0, xend = value, y = metric, yend = metric),
                 linewidth = 1.6, alpha = 0.85) +
    geom_point(size = 4.2) +
    geom_text(aes(label = sprintf("%.4f", value)),
              hjust = -0.22, size = 3.2, fontface = "bold", color = COL_NAVY) +
    scale_color_manual(values = c("Exact / High" = COL_TEAL,
                                  "Graph variance" = COL_AMBER),
                       name = NULL) +
    scale_x_continuous(limits = c(0, 1.16), breaks = seq(0, 1, 0.25),
                       expand = c(0, 0)) +
    labs(
      title = "A. Cross-Language Numerical Verification",
      subtitle = "GSE52778 (17,780 genes) · synthetic TF network (12 reg.) · PBMC 1k (961 common cells)",
      x = "Score (r / Jaccard / ARI)", y = NULL,
      caption = "*Expected cross-implementation Leiden/graph-construction variance between Seurat & Scanpy."
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", color = COL_NAVY, size = 11.5),
      plot.subtitle = element_text(color = COL_MUTED, size = 8.6),
      plot.caption = element_text(color = COL_MUTED, size = 7.6, hjust = 0)
    )

  # Panel B: SOTA capability matrix
  tools <- c("Biomentat", "Galaxy", "iSEE", "Vitessce", "NASQAR2", "CellPilot", "OmicVerse")
  caps <- c(
    "Offline-strict local",
    "Bulk + T9 Generic Omics",
    "Single-cell 1M disk-backed",
    "Spatial Visium / HD",
    "Cross-omics hub",
    "Zero-code interactive GUI",
    "Reproducible HTML/PDF",
    "Local MCP / Bio-AI"
  )

  # Matrix rows = caps, cols = tools (conservative factual assessment)
  mat <- rbind(
    c("Full",    "Partial", "Full",    "Partial", "Partial", "Partial", "Partial"), # Offline-strict local
    c("Full",    "Full",    "No",      "No",      "Partial", "No",      "Partial"), # Bulk + T9 Generic Omics
    c("Full",    "Partial", "Partial", "Partial", "No",      "Partial", "Full"),    # Single-cell 1M disk-backed
    c("Full",    "Partial", "No",      "Full",    "No",      "No",      "Partial"), # Spatial Visium / HD
    c("Full",    "Partial", "No",      "Partial", "No",      "No",      "Partial"), # Cross-omics hub
    c("Full",    "Full",    "Full",    "Full",    "Full",    "Full",    "No"),      # Zero-code interactive GUI
    c("Full",    "Full",    "Partial", "No",      "Partial", "Partial", "Partial"), # Reproducible HTML/PDF
    c("Full",    "No",      "No",      "No",      "No",      "Partial", "Partial")  # Local MCP / Bio-AI
  )

  sota_df <- expand.grid(
    cap = factor(caps, levels = rev(caps)),
    tool = factor(tools, levels = tools),
    stringsAsFactors = FALSE
  )
  sota_df$level <- as.vector(mat)
  sota_df$level <- factor(sota_df$level, levels = c("Full", "Partial", "No"))
  sota_df$sym <- ifelse(sota_df$level == "Full", "●",
                        ifelse(sota_df$level == "Partial", "◐", "○"))

  pB <- ggplot(sota_df, aes(x = tool, y = cap, fill = level)) +
    geom_tile(color = "white", linewidth = 0.9) +
    geom_text(aes(label = sym), size = 5,
              color = ifelse(sota_df$level == "Full", "white",
                             ifelse(sota_df$level == "Partial", COL_NAVY, "#94A3B8"))) +
    scale_fill_manual(
      values = c("Full" = COL_TEAL, "Partial" = "#FDE68A", "No" = "#F1F5F9"),
      name = "Support"
    ) +
    scale_x_discrete(position = "top") +
    labs(
      title = "B. Feature Scope Matrix vs. Representative Platforms",
      subtitle = "● Full native support   ◐ Partial / plugin / code required   ○ Not a primary target",
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      legend.position = "bottom",
      panel.grid = element_blank(),
      axis.text.x.top = element_text(face = "bold", color = COL_NAVY, angle = 0,
                                     hjust = 0.5, vjust = 0.5, size = 9.0,
                                     margin = margin(b = 4, t = 4)),
      axis.text.y = element_text(color = COL_SLATE),
      plot.title = element_text(face = "bold", color = COL_NAVY, size = 11.5),
      plot.subtitle = element_text(color = COL_MUTED, size = 8.6,
                                   margin = margin(b = 10))
    )

  fig4 <- (pA | pB) +
    plot_layout(widths = c(1.0, 1.15)) +
    plot_annotation(
      title = "Cross-Language Numerical Parity & Ecosystem Comparison",
      subtitle = "Verified against Python/R reference engines (R8 protocol) and representative multi-omics platforms",
      caption = "Generated by tools/generate_preprint_figures.R  ·  Source: benchmarks/bench_external_parity_2026-12-08.json",
      theme = theme(
        plot.title = element_text(face = "bold", size = 15, color = COL_NAVY),
        plot.subtitle = element_text(size = 10.5, color = COL_MUTED),
        plot.caption = element_text(size = 7.8, color = COL_MUTED, hjust = 0)
      )
    )

  save_fig(fig4, "fig4_parity_and_sota", width = 13.5, height = 6.8)
}

build_fig1_architecture()
build_fig3_scaling()
build_fig4_parity_sota()
message("All preprint figures generated successfully.")
