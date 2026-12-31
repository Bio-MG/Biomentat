# =============================================================================
# R/sc/sc_export.R — Reproducible R-script generator for Single-Cell
# =============================================================================
# Extracted from R/sc/sc_pipeline.R (Phase 11a, RF-2 completion).
# Original location was modules/sc/mod_sc.R (.sc_r_script_text) then
# R/sc/sc_pipeline.R (sc_r_script_text) — now standalone pure function.
# Pure function: paste0()/sprintf() text assembly only.
# Called by: mod_sc_server() output$dl_sc_r_script downloadHandler.
# Sourced in app.R BEFORE modules/sc/mod_sc.R.
# =============================================================================

# =============================================================================
# .sc_r_script_text — reproducible SC analysis script (introspects Seurat obj)
# =============================================================================
sc_r_script_text <- function(obj, shared_rv = NULL) {
  meta         <- obj@meta.data
  n_cells      <- ncol(obj)
  n_genes      <- nrow(obj)
  date         <- format(Sys.Date(), "%Y-%m-%d")
  has_umap     <- "umap"            %in% names(obj@reductions)
  has_pca      <- "pca"             %in% names(obj@reductions)
  has_mt       <- "percent.mt"      %in% colnames(meta)
  has_clusters <- "seurat_clusters" %in% colnames(meta)
  singler_cols <- grep("^SingleR_", colnames(meta), value=TRUE)
  has_singler  <- length(singler_cols) > 0
  has_markers  <- !is.null(shared_rv) && !is.null(state_get(shared_rv, "markers_data")) &&
                  nrow(state_get(shared_rv, "markers_data")) > 0
  has_corr     <- !is.null(shared_rv) && !is.null(state_get(shared_rv, "corr_target_gene"))
  has_traj     <- "pseudotime" %in% colnames(meta)
  # ⚠️ PREFIXE OBLIGATOIRE : `Embeddings()` est re-exporte par Seurat ET
  # SeuratObject, mais AUCUN `library(Seurat)` inconditionnel n'existe au boot
  # de l'app (spatial_async.R:222 ne l'attache que dans une garde paresseuse).
  # Un appel nu echoue sur `could not find function "Embeddings"` (§2dd, §2dg).
  pca_dims     <- if (has_pca) min(ncol(Seurat::Embeddings(obj,"pca")), 50) else 20
  n_clusters   <- if (has_clusters) length(levels(factor(meta$seurat_clusters))) else "?"

  paste0(
'# =============================================================================
# Script R Reproductible \u2014 Biomentat (Single-Cell)
# Généré le : ', date, '
# Dataset    : ', n_genes, ' gènes \u00d7 ', n_cells, ' cellules
# Pipeline   : PCA=', if(has_pca)"oui" else "non",
  ', UMAP=', if(has_umap)"oui" else "non",
  ', clusters=', if(has_clusters) n_clusters else "non",
  ', SingleR=', if(has_singler) paste(singler_cols,collapse=",") else "non",
  ', Corr=', if(has_corr) state_get(shared_rv, "corr_target_gene") else "non",
  ', Traj=', if(has_traj) "oui" else "non", '
# =============================================================================

library(Seurat); library(ggplot2); library(patchwork)

# \u2500\u2500 0. Charger l\'objet ────────────────────────────────────────────────────────
obj <- readRDS("sc_obj.rds")
cat(sprintf("Objet : %d cellules, %d gènes\\n", ncol(obj), nrow(obj)))

# \u2500\u2500 1. QC ──────────────────────────────────────────────────────────────────────
',
if (!has_mt) '
mt_pat <- if (any(grepl("^MT-",rownames(obj)))) { "^MT-"
          } else if (any(grepl("^mt-",rownames(obj)))) { "^mt-" } else NULL
if (!is.null(mt_pat)) obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern=mt_pat)
' else '# percent.mt déjà calculé dans l\'objet exporté.',
'
VlnPlot(obj, features=c("nFeature_RNA","nCount_RNA"',
if(has_mt) ',"percent.mt"' else '','), ncol=', if(has_mt) 3 else 2, ', pt.size=0)

MIN_GENES <- 100; MAX_GENES <- 8000; MAX_MT <- 20
# obj <- subset(obj, subset=nFeature_RNA>MIN_GENES & nFeature_RNA<MAX_GENES & percent.mt<MAX_MT)

# \u2500\u2500 2. Normalisation ────────────────────────────────────────────────────────────
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj); obj <- FindVariableFeatures(obj, nfeatures=2000); obj <- ScaleData(obj)
# Alternative : obj <- SCTransform(obj, verbose=FALSE, vst.flavor="v2")

# \u2500\u2500 3. PCA + Clustering + UMAP/t-SNE ────────────────────────────────────────────
PCA_DIMS  <- ', pca_dims, '
CLUST_RES <- 0.5
obj <- RunPCA(obj, npcs=PCA_DIMS, verbose=FALSE)
obj <- FindNeighbors(obj, dims=1:PCA_DIMS); obj <- FindClusters(obj, resolution=CLUST_RES)
obj <- RunUMAP(obj, dims=1:PCA_DIMS, verbose=FALSE)
obj <- RunTSNE(obj, dims=1:PCA_DIMS, verbose=FALSE)   # secondaire, dispo dans l\'app aux côtés d\'UMAP
p_umap <- DimPlot(obj, reduction="umap", label=TRUE, pt.size=0.5)
print(p_umap)
ggsave(paste0("umap_clusters_',date,'.png"), p_umap, width=8, height=6, dpi=300)

# \u2500\u2500 4. Marqueurs ────────────────────────────────────────────────────────────────
',
if (has_markers) paste0('# ', nrow(state_get(shared_rv, "markers_data")), ' marqueurs dans l\'app (recalculés ci-dessous, sur',
  ' l\'objet complet — l\'app peut avoir sous-échantillonné pour accélérer le calcul) :') else '',
'
Idents(obj) <- obj$seurat_clusters
markers <- FindAllMarkers(obj, only.pos=TRUE, min.pct=0.1, logfc.threshold=0.25, verbose=FALSE)
write.csv(markers, paste0("markers_', date, '.csv"), row.names=FALSE)
top5 <- markers |> dplyr::group_by(cluster) |> dplyr::slice_min(p_val_adj, n=5)
print(DotPlot(obj, features=unique(top5$gene)) + theme(axis.text.x=element_text(angle=45,hjust=1)))

# \u2500\u2500 5. Annotation SingleR (optionnel) ────────────────────────────────────────────
# BiocManager::install(c("SingleR","celldex"))
',
if (has_singler) paste0(
'# Déjà annoté (colonne : ', tail(singler_cols,1), ') :
print(DimPlot(obj, group.by="', tail(singler_cols,1), '", label=TRUE, repel=TRUE))'
) else
'# if (requireNamespace("SingleR",quietly=TRUE)) {
#   ref  <- celldex::HumanPrimaryCellAtlasData()
#   sce  <- as.SingleCellExperiment(obj)
#   pred <- SingleR::SingleR(test=sce, ref=ref, labels=ref$label.main)
#   obj[["SingleR"]] <- pred$labels
# }',
'

# \u2500\u2500 6. Gene Correlation ──────────────────────────────────────────────────────────
',
if (has_corr) paste0(
'# Gène cible utilisé dans l\'app : ', state_get(shared_rv, "corr_target_gene"), '
TARGET_GENE <- "', state_get(shared_rv, "corr_target_gene"), '"
# Corrélation (top 50 gènes les plus corrélés) :
# corr_df <- find_correlated_genes(obj, TARGET_GENE, method="pearson", threshold=0.3, top_n=50)
# print(plot_gene_correlation_network(corr_df, TARGET_GENE, top_n=20))'
) else
'# Lancez l\'étape 5 (Gene Correlation) dans l\'app pour générer le code de corrélation.',
'

# \u2500\u2500 7. Trajectory / Pseudotemps ────────────────────────────────────────────────
',
if (has_traj) paste0(
'# Pseudotemps déjà calculé dans l\'objet exporté.
ggplot(data.frame(pseudotime=obj$pseudotime, cluster=obj$seurat_clusters),
       aes(x=pseudotime, fill=cluster)) +
  geom_density(alpha=0.6) + scale_fill_viridis_d(option="turbo") +
  labs(title="Distribution Pseudotemps", x="Pseudotemps", y="Densité") + theme_minimal()'
) else
'# Step-3.9 : nouvelle signature (matrice embeddings -> liste de resultats) :
# emb <- Seurat::Embeddings(obj, reduction = "umap")
# attr(emb, "reduction") <- "umap"
# res <- calculate_pseudotime(embeddings = emb, k = 15, root_cells = NULL)
# obj$pseudotime <- res$pseudotime
# ggplot(data.frame(pseudotime=obj$pseudotime, cluster=obj$seurat_clusters),
#        aes(x=pseudotime, fill=cluster)) +
#   geom_density(alpha=0.6) + scale_fill_viridis_d(option="turbo") + theme_minimal()',
'

# \u2500\u2500 8. Sauvegarde ────────────────────────────────────────────────────────────────
saveRDS(obj, paste0("sc_obj_processed_', date, '.rds"))
cat("Objet sauvegardé.\\n")
'
  )
}

# =============================================================================
# Wave 2 — Publication Journal Presets, CVD Simulation & SVG/PNG Provenance
# =============================================================================

sc_journal_figure_presets <- function() {
  presets <- list(
    custom = list(
      label        = "Personnalis\u00e9",
      width_mm     = NA_real_,
      height_mm    = NA_real_,
      width_in     = NA_real_,
      height_in    = NA_real_,
      base_size_pt = NA_real_,
      dpi          = 300L
    ),
    nature_single = list(
      label        = "Nature \u2014 1 col (89 \u00d7 75 mm, 7 pt)",
      width_mm     = 89,
      height_mm    = 75,
      width_in     = 89 / 25.4,
      height_in    = 75 / 25.4,
      base_size_pt = 7,
      dpi          = 300L
    ),
    nature_1_5 = list(
      label        = "Nature \u2014 1.5 col (120 \u00d7 90 mm, 7 pt)",
      width_mm     = 120,
      height_mm    = 90,
      width_in     = 120 / 25.4,
      height_in    = 90 / 25.4,
      base_size_pt = 7,
      dpi          = 300L
    ),
    nature_double = list(
      label        = "Nature \u2014 2 col (183 \u00d7 120 mm, 8 pt)",
      width_mm     = 183,
      height_mm    = 120,
      width_in     = 183 / 25.4,
      height_in    = 120 / 25.4,
      base_size_pt = 8,
      dpi          = 300L
    ),
    cell_single = list(
      label        = "Cell \u2014 1 col (85 \u00d7 75 mm, 7 pt)",
      width_mm     = 85,
      height_mm    = 75,
      width_in     = 85 / 25.4,
      height_in    = 75 / 25.4,
      base_size_pt = 7,
      dpi          = 300L
    ),
    cell_double = list(
      label        = "Cell \u2014 2 col (174 \u00d7 120 mm, 8 pt)",
      width_mm     = 174,
      height_mm    = 120,
      width_in     = 174 / 25.4,
      height_in    = 120 / 25.4,
      base_size_pt = 8,
      dpi          = 300L
    ),
    science_single = list(
      label        = "Science \u2014 1 col (57 \u00d7 57 mm, 6 pt)",
      width_mm     = 57,
      height_mm    = 57,
      width_in     = 57 / 25.4,
      height_in    = 57 / 25.4,
      base_size_pt = 6,
      dpi          = 600L
    ),
    science_double = list(
      label        = "Science \u2014 2 col (184 \u00d7 120 mm, 8 pt)",
      width_mm     = 184,
      height_mm    = 120,
      width_in     = 184 / 25.4,
      height_in    = 120 / 25.4,
      base_size_pt = 8,
      dpi          = 300L
    ),
    slide_16_9 = list(
      label        = "Diapo 16:9 (254 \u00d7 143 mm, 11 pt)",
      width_mm     = 254,
      height_mm    = 143,
      width_in     = 254 / 25.4,
      height_in    = 143 / 25.4,
      base_size_pt = 11,
      dpi          = 300L
    )
  )
  presets
}

sc_journal_preset_choices_ui <- function() {
  presets <- sc_journal_figure_presets()
  stats::setNames(
    names(presets),
    vapply(presets, function(p) p$label, character(1))
  )
}

sc_cvd_filter_css <- function(mode = "none") {
  mode <- tolower(as.character(mode[[1L]] %||% "none"))
  switch(
    mode,
    deuteranopia  = "url(#biomentat-cvd-deuteranopia)",
    protanopia    = "url(#biomentat-cvd-protanopia)",
    tritanopia    = "url(#biomentat-cvd-tritanopia)",
    achromatopsia = "grayscale(100%)",
    "none"
  )
}

sc_cvd_svg_filters_html <- function() {
  paste0(
    '<svg aria-hidden="true" style="position:absolute;width:0;height:0;overflow:hidden;">',
    '<defs>',
    # Machado et al. (2009) severity=1.0 RGB color matrices
    '<filter id="biomentat-cvd-deuteranopia">',
    '<feColorMatrix type="matrix" values="',
    '0.367322 0.860646 -0.227968 0 0 ',
    '0.280085 0.672501  0.047413 0 0 ',
    '-0.011820 0.042940 0.968881 0 0 ',
    '0 0 0 1 0"/>',
    '</filter>',
    '<filter id="biomentat-cvd-protanopia">',
    '<feColorMatrix type="matrix" values="',
    '0.152286 1.052583 -0.204868 0 0 ',
    '0.114503 0.786281  0.099216 0 0 ',
    '-0.003882 -0.048116 1.051998 0 0 ',
    '0 0 0 1 0"/>',
    '</filter>',
    '<filter id="biomentat-cvd-tritanopia">',
    '<feColorMatrix type="matrix" values="',
    '1.255528 -0.076749 -0.178779 0 0 ',
    '-0.078411 0.930809 0.147602 0 0 ',
    '0.004733 0.691367 0.303900 0 0 ',
    '0 0 0 1 0"/>',
    '</filter>',
    '</defs>',
    '</svg>'
  )
}

.sc_xml_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&apos;", x, fixed = TRUE)
  x
}

sc_inject_svg_provenance <- function(svg_path, metadata = list()) {
  if (is.null(svg_path) || !nzchar(svg_path) || !file.exists(svg_path)) {
    return(invisible(FALSE))
  }
  txt <- tryCatch(
    paste(readLines(svg_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n"),
    error = function(e) NULL
  )
  if (is.null(txt) || !grepl("<svg\\b[^>]*>", txt, perl = TRUE)) {
    return(invisible(FALSE))
  }
  iso_now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  bm_lines <- character(0)
  if (is.list(metadata) && length(metadata) > 0L) {
    nms <- names(metadata)
    for (i in seq_along(metadata)) {
      k <- nms[[i]]
      v <- metadata[[i]]
      if (is.null(k) || !nzchar(k) || is.null(v) || length(v) == 0L || is.na(v[[1L]])) next
      k_safe <- gsub("[^A-Za-z0-9_.-]", "_", k)
      if (!grepl("^[A-Za-z_]", k_safe)) k_safe <- paste0("k_", k_safe)
      v_safe <- .sc_xml_escape(as.character(v[[1L]]))
      bm_lines <- c(bm_lines, paste0("      <bm:", k_safe, ">", v_safe, "</bm:", k_safe, ">"))
    }
  }
  meta_block <- paste0(
    "\n  <metadata>\n",
    '    <rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" ',
    'xmlns:dc="http://purl.org/dc/elements/1.1/" ',
    'xmlns:bm="https://biomentat.org/ns/provenance/1.0#">\n',
    "      <rdf:Description>\n",
    "        <dc:creator>Biomentat</dc:creator>\n",
    "        <dc:date>", .sc_xml_escape(iso_now), "</dc:date>\n",
    if (length(bm_lines) > 0L) paste0(paste(bm_lines, collapse = "\n"), "\n") else "",
    "      </rdf:Description>\n",
    "    </rdf:RDF>\n",
    "  </metadata>"
  )
  m <- regexpr("<svg\\b[^>]*>", txt, perl = TRUE)
  insert_pos <- as.integer(m) + attr(m, "match.length") - 1L
  out_txt <- paste0(
    substr(txt, 1L, insert_pos),
    meta_block,
    substr(txt, insert_pos + 1L, nchar(txt))
  )
  tryCatch({
    con <- file(svg_path, open = "wb")
    on.exit(close(con), add = TRUE)
    writeBin(charToRaw(enc2utf8(out_txt)), con)
    invisible(TRUE)
  }, error = function(e) invisible(FALSE))
}

.sc_png_crc32 <- function(raw_vec) {
  # Pure-R IEEE 802.3 CRC-32 (polynomial 0xEDB88320) using signed 32-bit ints
  crc <- -1L
  poly <- -306674912L # 0xEDB88320 as signed 32-bit integer
  bytes <- as.integer(raw_vec)
  for (b in bytes) {
    crc <- bitwXor(crc, b)
    for (j in 1:8) {
      if (bitwAnd(crc, 1L) != 0L) {
        crc <- bitwXor(bitwShiftR(crc, 1L), poly)
      } else {
        crc <- bitwShiftR(crc, 1L)
      }
    }
  }
  bitwNot(crc)
}

.sc_int32_be_raw <- function(x) {
  x <- as.integer(x)
  as.raw(c(
    bitwAnd(bitwShiftR(x, 24L), 255L),
    bitwAnd(bitwShiftR(x, 16L), 255L),
    bitwAnd(bitwShiftR(x,  8L), 255L),
    bitwAnd(x, 255L)
  ))
}

.sc_png_text_chunk <- function(key, value) {
  k_raw <- charToRaw(substr(gsub("[^ -~]", "_", as.character(key)), 1L, 79L))
  v_raw <- charToRaw(enc2utf8(as.character(value)))
  type_raw <- charToRaw("tEXt")
  payload <- c(k_raw, as.raw(0x00), v_raw)
  len_raw <- .sc_int32_be_raw(length(payload))
  crc_raw <- .sc_int32_be_raw(.sc_png_crc32(c(type_raw, payload)))
  c(len_raw, type_raw, payload, crc_raw)
}

sc_inject_png_provenance <- function(png_path, metadata = list()) {
  if (is.null(png_path) || !nzchar(png_path) || !file.exists(png_path)) {
    return(invisible(FALSE))
  }
  fsize <- file.info(png_path)$size
  if (is.na(fsize) || fsize < 20) return(invisible(FALSE))
  raw_bytes <- tryCatch(readBin(png_path, what = "raw", n = fsize), error = function(e) NULL)
  if (is.null(raw_bytes) || length(raw_bytes) < 20L) return(invisible(FALSE))
  png_sig <- as.raw(c(0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A))
  if (!identical(raw_bytes[1:8], png_sig)) return(invisible(FALSE))

  iend_chunk <- as.raw(c(0x00, 0x00, 0x00, 0x00, 0x49, 0x45, 0x4E, 0x44, 0xAE, 0x42, 0x60, 0x82))
  n_bytes <- length(raw_bytes)
  iend_pos <- NA_integer_
  if (n_bytes >= 12L && identical(raw_bytes[(n_bytes - 11L):n_bytes], iend_chunk)) {
    iend_pos <- n_bytes - 11L
  } else {
    # Search backward for IEND sequence
    for (i in seq.int(n_bytes - 11L, 9L, by = -1L)) {
      if (identical(raw_bytes[i:(i + 11L)], iend_chunk)) {
        iend_pos <- i
        break
      }
    }
  }
  if (is.na(iend_pos)) return(invisible(FALSE))

  entries <- list(
    Software = "Biomentat",
    CreationTime = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  if (is.list(metadata) && length(metadata) > 0L) {
    for (nm in names(metadata)) {
      v <- metadata[[nm]]
      if (is.null(nm) || !nzchar(nm) || is.null(v) || length(v) == 0L || is.na(v[[1L]])) next
      entries[[paste0("Biomentat_", nm)]] <- as.character(v[[1L]])
    }
  }
  extra_chunks <- unlist(
    mapply(.sc_png_text_chunk, names(entries), entries, SIMPLIFY = FALSE, USE.NAMES = FALSE),
    use.names = FALSE
  )
  updated <- c(raw_bytes[1:(iend_pos - 1L)], extra_chunks, raw_bytes[iend_pos:n_bytes])
  tryCatch({
    writeBin(updated, png_path)
    invisible(TRUE)
  }, error = function(e) invisible(FALSE))
}

# =============================================================================
# A-SC-04 (CELLxGENE Annotate): Non-Destructive Annotation CSV Auto-Save
# =============================================================================

.sc_annot_stop <- function(msg) {
  errorCondition(msg, class = "sc_annotation_autosave_error")
}

.sc_annot_protected_cols <- function() {
  c("seurat_clusters", "orig.ident", "nCount_RNA", "nFeature_RNA",
    "percent.mt", "percent_mito", "cell_barcode", "updated_utc")
}

.sc_annot_is_protected_col <- function(col_name) {
  if (!is.character(col_name) || length(col_name) != 1L || !nzchar(trimws(col_name))) {
    return(TRUE)
  }
  col_name %in% .sc_annot_protected_cols() ||
    grepl("^(SingleR_|predicted\\.)", col_name)
}

.sc_annot_confine_path <- function(path, allowed_roots = NULL, label = "path") {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path))) {
    stop(.sc_annot_stop(sprintf("%s must be a single non-empty path.", label)))
  }
  if (grepl("(^|[\\\\/])\\.\\.([\\\\/]|$)", path)) {
    stop(.sc_annot_stop(sprintf("%s must not contain '..' path traversal segments.", label)))
  }
  norm_one <- function(x) sub("/+$", "", normalizePath(x, winslash = "/", mustWork = FALSE))
  p_norm <- norm_one(path)
  if (!is.null(allowed_roots)) {
    if (!is.character(allowed_roots) || length(allowed_roots) == 0L) {
      stop(.sc_annot_stop("allowed_roots must be a non-empty character vector when supplied."))
    }
    roots <- vapply(allowed_roots, norm_one, character(1))
    if (identical(.Platform$OS.type, "windows")) { p_cmp <- tolower(p_norm); roots <- tolower(roots) } else { p_cmp <- p_norm }
    if (!any(nzchar(roots) & (p_cmp == roots | startsWith(p_cmp, paste0(roots, "/"))))) {
      stop(.sc_annot_stop(sprintf("%s escapes allowed_roots confinement.", label)))
    }
  }
  p_norm
}

.sc_annot_extract_meta <- function(obj) {
  if (inherits(obj, "Seurat")) {
    meta <- obj@meta.data
  } else if (is.data.frame(obj)) {
    meta <- obj
  } else {
    stop(.sc_annot_stop("obj must be a Seurat object or a cell metadata data.frame."))
  }
  if (!is.data.frame(meta) || nrow(meta) == 0L) {
    stop(.sc_annot_stop("Cell metadata is empty."))
  }
  rn <- rownames(meta)
  if (is.null(rn) || any(!nzchar(rn)) || anyDuplicated(rn) > 0L) {
    stop(.sc_annot_stop("Cell metadata must have unique non-empty rownames (cell barcodes)."))
  }
  meta
}

#' Non-destructively apply custom cluster-to-cell-type labels (A-SC-04)
#'
#' Maps cluster IDs to custom labels inside a separate metadata column
#' (`target_col`, default `"cell_type_manual"`), strictly refusing to overwrite
#' raw cluster IDs, QC columns, or automated `SingleR_*` / `predicted.*` columns.
#' Unmapped clusters preserve their existing `target_col` value (or cluster ID
#' if `target_col` does not yet exist).
#'
#' @param obj A `Seurat` object or cell metadata `data.frame` (rownames = barcodes).
#' @param cluster_map Named character vector (`c("0" = "T cell")`) or 2-column
#'   `data.frame(cluster, label)`.
#' @param target_col Destination metadata column name (default `"cell_type_manual"`).
#' @param cluster_col Source cluster column name (default `"seurat_clusters"`).
#' @return List with `obj`, `target_col`, `n_updated`, `n_cells`, `labels_summary`.
ts_sc_apply_cluster_labels <- function(obj,
                                       cluster_map,
                                       target_col = "cell_type_manual",
                                       cluster_col = "seurat_clusters") {
  meta <- .sc_annot_extract_meta(obj)
  target_col <- trimws(as.character(target_col)[1L])
  if (!nzchar(target_col) || !grepl("^[A-Za-z][A-Za-z0-9_.-]*$", target_col)) {
    stop(.sc_annot_stop("target_col must be a valid column identifier."))
  }
  if (.sc_annot_is_protected_col(target_col)) {
    stop(.sc_annot_stop(sprintf(
      "Refusing destructive overwrite of protected column '%s'. Use a dedicated manual annotation column.",
      target_col
    )))
  }
  if (!is.character(cluster_col) || length(cluster_col) != 1L || !(cluster_col %in% colnames(meta))) {
    stop(.sc_annot_stop(sprintf("cluster_col '%s' not found in cell metadata.", cluster_col)))
  }

  if (is.data.frame(cluster_map)) {
    if (!all(c("cluster", "label") %in% colnames(cluster_map)) || nrow(cluster_map) == 0L) {
      stop(.sc_annot_stop("cluster_map data.frame must contain non-empty 'cluster' and 'label' columns."))
    }
    cmap <- stats::setNames(trimws(as.character(cluster_map$label)),
                            as.character(cluster_map$cluster))
  } else if (is.character(cluster_map) && length(cluster_map) > 0L && !is.null(names(cluster_map))) {
    cmap <- stats::setNames(trimws(as.character(cluster_map)), names(cluster_map))
  } else {
    stop(.sc_annot_stop("cluster_map must be a non-empty named character vector or data.frame(cluster, label)."))
  }
  cmap <- cmap[!is.na(cmap) & nzchar(cmap) & !is.na(names(cmap)) & nzchar(names(cmap))]
  if (length(cmap) == 0L) {
    stop(.sc_annot_stop("cluster_map contains no valid non-empty cluster->label mappings."))
  }

  cl_vals <- as.character(meta[[cluster_col]])
  cur_vals <- if (target_col %in% colnames(meta)) {
    as.character(meta[[target_col]])
  } else {
    cl_vals
  }
  hit <- cl_vals %in% names(cmap)
  if (!any(hit)) {
    stop(.sc_annot_stop("No cluster in cluster_map matched existing values in cluster_col."))
  }
  cur_vals[hit] <- unname(cmap[cl_vals[hit]])

  if (inherits(obj, "Seurat")) {
    obj[[target_col]] <- stats::setNames(cur_vals, rownames(meta))
  } else {
    obj[[target_col]] <- cur_vals
  }

  tab <- as.data.frame(table(label = cur_vals), stringsAsFactors = FALSE)
  colnames(tab) <- c("label", "n_cells")
  tab$n_cells <- as.integer(tab$n_cells)
  tab <- tab[order(-tab$n_cells, tab$label), , drop = FALSE]
  rownames(tab) <- NULL

  list(
    obj            = obj,
    target_col     = target_col,
    n_updated      = as.integer(sum(hit)),
    n_cells        = as.integer(nrow(meta)),
    labels_summary = tab
  )
}

#' Non-destructive SC annotation CSV auto-save with atomic write & history (A-SC-04)
#'
#' Writes per-cell annotations from a `Seurat` object (or metadata `data.frame`)
#' to a confined directory using an atomic write-and-rename for the latest CSV
#' plus an optional immutable timestamped snapshot under `history/`. Never
#' mutates `obj`.
#'
#' @param obj A `Seurat` object or metadata `data.frame` (rownames = cell barcodes).
#' @param label_col Primary annotation column name to auto-save.
#' @param save_dir Destination directory path.
#' @param filename Optional single-segment `.csv` basename for the latest file.
#' @param keep_history Logical; if `TRUE` (default), writes an immutable
#'   timestamped snapshot copy under `file.path(save_dir, "history")`.
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return List with `ok`, `latest_path`, `snapshot_path`, `label_col`,
#'   `n_cells`, `n_labels`, `sha256`, `updated_utc`.
ts_sc_annotation_autosave_csv <- function(obj,
                                          label_col,
                                          save_dir,
                                          filename = NULL,
                                          keep_history = TRUE,
                                          allowed_roots = NULL) {
  meta <- .sc_annot_extract_meta(obj)
  if (!is.character(label_col) || length(label_col) != 1L || !(label_col %in% colnames(meta))) {
    stop(.sc_annot_stop(sprintf("Annotation column '%s' not found in metadata.", as.character(label_col)[1L])))
  }
  dir_norm <- .sc_annot_confine_path(save_dir, allowed_roots = allowed_roots, label = "save_dir")
  if (!dir.exists(dir_norm)) {
    ok_d <- dir.create(dir_norm, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(ok_d) && !dir.exists(dir_norm)) {
      stop(.sc_annot_stop(sprintf("Failed to create save_dir: %s", dir_norm)))
    }
  }

  safe_col <- gsub("[^A-Za-z0-9_.-]+", "_", label_col)
  if (is.null(filename)) {
    fname <- paste0("sc_annotation_autosave_", safe_col, ".csv")
  } else {
    if (!is.character(filename) || length(filename) != 1L || !nzchar(trimws(filename)) ||
        grepl("[/\\\\]|\\.\\.", filename)) {
      stop(.sc_annot_stop("filename must be a single safe basename without path separators."))
    }
    fname <- trimws(filename)
    if (!grepl("\\.csv$", fname, ignore.case = TRUE)) fname <- paste0(fname, ".csv")
  }

  updated_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  out_df <- data.frame(cell_barcode = rownames(meta), stringsAsFactors = FALSE)
  if ("seurat_clusters" %in% colnames(meta)) {
    out_df$seurat_clusters <- as.character(meta$seurat_clusters)
  }
  out_df[[label_col]] <- as.character(meta[[label_col]])

  extra_cols <- grep("^(SingleR_|cell_type|celltype|annotation|predicted\\.)", colnames(meta), value = TRUE)
  extra_cols <- setdiff(extra_cols, colnames(out_df))
  for (ec in extra_cols) {
    out_df[[ec]] <- as.character(meta[[ec]])
  }
  out_df$updated_utc <- updated_utc

  latest_path <- file.path(dir_norm, fname)
  tmp_path <- tempfile(".sc_annot_tmp_", tmpdir = dir_norm, fileext = ".csv")
  utils::write.csv(out_df, file = tmp_path, row.names = FALSE, na = "NA")
  ok_mv <- file.rename(tmp_path, latest_path)
  if (!isTRUE(ok_mv)) {
    ok_cp <- file.copy(tmp_path, latest_path, overwrite = TRUE)
    unlink(tmp_path)
    if (!isTRUE(ok_cp)) {
      stop(.sc_annot_stop(sprintf("Failed to finalize auto-saved annotation CSV: %s", latest_path)))
    }
  }

  snapshot_path <- NULL
  if (isTRUE(keep_history)) {
    hist_dir <- file.path(dir_norm, "history")
    if (!dir.exists(hist_dir)) dir.create(hist_dir, recursive = TRUE, showWarnings = FALSE)
    stem <- sub("\\.csv$", "", fname, ignore.case = TRUE)
    stamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
    cand <- file.path(hist_dir, sprintf("%s_%s.csv", stem, stamp))
    idx <- 1L
    while (file.exists(cand)) {
      idx <- idx + 1L
      cand <- file.path(hist_dir, sprintf("%s_%s_%02d.csv", stem, stamp, idx))
    }
    file.copy(latest_path, cand, overwrite = FALSE)
    snapshot_path <- cand
  }

  sha256 <- if (requireNamespace("digest", quietly = TRUE)) {
    unname(digest::digest(file = latest_path, algo = "sha256", serialize = FALSE))
  } else {
    NA_character_
  }
  lbls <- out_df[[label_col]]
  n_labels <- length(unique(lbls[!is.na(lbls) & nzchar(lbls)]))

  list(
    ok            = TRUE,
    latest_path   = latest_path,
    snapshot_path = snapshot_path,
    label_col     = label_col,
    n_cells       = as.integer(nrow(out_df)),
    n_labels      = as.integer(n_labels),
    sha256        = sha256,
    updated_utc   = updated_utc
  )
}

#' Restore a previously auto-saved SC annotation CSV by exact cell barcode (A-SC-04)
#'
#' @param csv_path Path to an auto-saved annotation `.csv` file.
#' @param obj Target `Seurat` object or metadata `data.frame`.
#' @param target_col Optional annotation column to restore (defaults to the
#'   first non-system column in `csv_path`, written into a non-protected column).
#' @param dest_col Optional destination column name in `obj` (defaults to
#'   `target_col`, or `paste0(target_col, "_restored")` if `target_col` is protected).
#' @param allowed_roots Optional character vector of permitted parent directories.
#' @return List with `obj`, `target_col`, `dest_col`, `n_matched`, `n_unmatched`.
ts_sc_annotation_restore_csv <- function(csv_path,
                                         obj,
                                         target_col = NULL,
                                         dest_col = NULL,
                                         allowed_roots = NULL) {
  meta <- .sc_annot_extract_meta(obj)
  csv_norm <- .sc_annot_confine_path(csv_path, allowed_roots = allowed_roots, label = "csv_path")
  if (!file.exists(csv_norm)) {
    stop(.sc_annot_stop(sprintf("Annotation CSV not found: %s", csv_norm)))
  }
  df <- utils::read.csv(csv_norm, stringsAsFactors = FALSE, check.names = FALSE)
  if (!("cell_barcode" %in% colnames(df)) || nrow(df) == 0L) {
    stop(.sc_annot_stop("Annotation CSV must contain a non-empty 'cell_barcode' column."))
  }

  sys_cols <- c("cell_barcode", "seurat_clusters", "updated_utc")
  cand_cols <- setdiff(colnames(df), sys_cols)
  if (is.null(target_col)) {
    if (length(cand_cols) == 0L) {
      stop(.sc_annot_stop("No annotation label column found in CSV."))
    }
    target_col <- cand_cols[1L]
  } else if (!(target_col %in% colnames(df))) {
    stop(.sc_annot_stop(sprintf("Column '%s' not found in annotation CSV.", target_col)))
  }

  if (is.null(dest_col)) {
    dest_col <- if (.sc_annot_is_protected_col(target_col)) {
      paste0(target_col, "_restored")
    } else {
      target_col
    }
  }
  if (.sc_annot_is_protected_col(dest_col)) {
    stop(.sc_annot_stop(sprintf("Refusing destructive restore into protected column '%s'.", dest_col)))
  }

  idx <- match(rownames(meta), as.character(df$cell_barcode))
  n_matched <- as.integer(sum(!is.na(idx)))
  if (n_matched == 0L) {
    stop(.sc_annot_stop("0 cell barcodes matched between annotation CSV and target object."))
  }
  restored <- rep(NA_character_, nrow(meta))
  restored[!is.na(idx)] <- as.character(df[[target_col]][idx[!is.na(idx)]])

  if (inherits(obj, "Seurat")) {
    obj[[dest_col]] <- stats::setNames(restored, rownames(meta))
  } else {
    obj[[dest_col]] <- restored
  }

  list(
    obj         = obj,
    target_col  = target_col,
    dest_col    = dest_col,
    n_matched   = n_matched,
    n_unmatched = as.integer(nrow(meta) - n_matched)
  )
}
