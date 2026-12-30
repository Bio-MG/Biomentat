# ==============================================================================
# tools/pkg_skeleton/R/reproducible_code_drawer.R
# F-10 : Live Reproducible R Code & Provenance Drawer (iSEEid / microViz pattern).
# ==============================================================================

#' Collect live session provenance metadata safely (F-10)
#'
#' @param global_data ReactiveValues (or list in unit tests).
#' @return Named list of session provenance fields.
ts_collect_session_provenance <- function(global_data) {
  gd <- global_data %||% list()
  pad <- gd$gene_scratchpad %||% list(genes = character(0), clusters = character(0),
                                      rois = character(0), signatures = character(0))

  sc_loaded <- !is.null(gd$sc_obj)
  sc_feats <- if (sc_loaded) tryCatch(as.integer(nrow(gd$sc_obj)) %||% 0L, error = function(e) 0L) else 0L
  sc_cells <- if (sc_loaded) tryCatch(as.integer(ncol(gd$sc_obj)) %||% 0L, error = function(e) 0L) else 0L

  sp_loaded <- is.list(gd$spatial_obj) && (!is.null(gd$spatial_obj$sketch) || !is.null(gd$spatial_obj$full))
  sp_o <- if (sp_loaded) (gd$spatial_obj$sketch %||% gd$spatial_obj$full) else NULL
  sp_feats <- if (!is.null(sp_o)) tryCatch(as.integer(nrow(sp_o)) %||% 0L, error = function(e) 0L) else 0L
  sp_spots <- if (!is.null(sp_o)) tryCatch(as.integer(ncol(sp_o)) %||% 0L, error = function(e) 0L) else 0L

  bk_mat <- if (is.list(gd$bulk_obj) && !is.data.frame(gd$bulk_obj)) {
    gd$bulk_obj$counts %||% gd$bulk_obj$vst %||% gd$bulk_vst %||% gd$bulk_counts
  } else {
    gd$bulk_obj %||% gd$bulk_vst %||% gd$bulk_counts
  }
  bk_loaded <- !is.null(bk_mat) || is.list(gd$bulk_obj)
  bk_feats <- if (!is.null(bk_mat)) tryCatch(as.integer(nrow(bk_mat)) %||% 0L, error = function(e) 0L) else 0L
  bk_samps <- if (!is.null(bk_mat)) tryCatch(as.integer(ncol(bk_mat)) %||% 0L, error = function(e) 0L) else 0L

  de_method <- as.character(
    gd$bulk_de_method %||%
      gd$active_de_method %||%
      (if (is.list(gd$bulk_obj)) gd$bulk_obj$de_method else NULL) %||%
      "none"
  )[1L]
  pal <- as.character(gd$global_palette %||% "default")[1L]
  lang <- as.character(gd$language %||% "en")[1L]

  list(
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    biomentat_version = if (exists("BIOMENTAT_VERSION", inherits = TRUE)) BIOMENTAT_VERSION else "v1.5",
    r_version = R.version.string,
    active_palette = pal,
    language = lang,
    active_bulk_de_method = de_method,
    modalities = list(
      single_cell = list(loaded = sc_loaded, n_features = sc_feats, n_obs = sc_cells),
      spatial     = list(loaded = sp_loaded, n_features = sp_feats, n_obs = sp_spots),
      bulk_rna    = list(loaded = bk_loaded, n_features = bk_feats, n_obs = bk_samps)
    ),
    study_cart = list(
      genes      = as.character(pad$genes %||% character(0)),
      clusters   = as.character(pad$clusters %||% character(0)),
      rois       = as.character(pad$rois %||% character(0)),
      signatures = as.character(pad$signatures %||% character(0))
    )
  )
}

#' Generate a parseable standalone R script reflecting the live Biomentat session (F-10)
#'
#' @param global_data ReactiveValues (or list in unit tests).
#' @return Single character string containing valid R code.
ts_generate_live_r_script <- function(global_data) {
  prov <- ts_collect_session_provenance(global_data)
  genes <- utils::head(prov$study_cart$genes, 20L)
  gene_vec_str <- if (length(genes) > 0L) {
    paste0("c(", paste(vapply(genes, function(g) deparse(g), character(1)), collapse = ", "), ")")
  } else {
    "character(0)"
  }

  # Collect executed provenance entries if present in session state (REP-01)
  gd <- global_data %||% list()
  prov_log <- tryCatch({
    sh <- gd$sc_shared %||% gd$bulk_shared_rv
    if (is.list(sh) && is.data.frame(sh$provenance)) sh$provenance
    else if (is.data.frame(gd$provenance)) gd$provenance
    else NULL
  }, error = function(e) NULL)
  prov_lines <- if (!is.null(prov_log) && nrow(prov_log) > 0L) {
    rows <- utils::head(seq_len(nrow(prov_log)), 25L)
    step_col <- intersect(c("step", "action", "domain", "operation", "module"), names(prov_log))[1L]
    id_col <- intersect(c("analysis_id", "id", "timestamp"), names(prov_log))[1L]
    c(
      "# 2b. Recorded Provenance Log (executed steps)",
      vapply(rows, function(i) {
        st <- if (!is.na(step_col)) as.character(prov_log[[step_col]][i]) else paste0("step_", i)
        aid <- if (!is.na(id_col)) as.character(prov_log[[id_col]][i]) else ""
        sprintf("#   - %s%s", st, if (nzchar(aid)) paste0(" [", aid, "]") else "")
      }, character(1)),
      ""
    )
  } else {
    character(0)
  }

  lines <- c(
    "# =============================================================================",
    sprintf("# Biomentat Reproducible Session Script (%s)", prov$biomentat_version),
    sprintf("# Generated (UTC): %s", prov$timestamp_utc),
    sprintf("# Runtime: %s", prov$r_version),
    "# =============================================================================",
    "",
    "# 1. Reproducibility Seed, Session Parameters & Active PiP Palette",
    "set.seed(42L)",
    sprintf("active_palette <- %s", deparse(prov$active_palette)),
    sprintf("active_language <- %s", deparse(prov$language)),
    sprintf("study_cart_genes <- %s", gene_vec_str),
    "",
    "# 2. Loaded Modalities Snapshot",
    sprintf("#   Single-Cell : loaded=%s (%s features x %s cells)",
            prov$modalities$single_cell$loaded,
            prov$modalities$single_cell$n_features,
            prov$modalities$single_cell$n_obs),
    sprintf("#   Spatial     : loaded=%s (%s features x %s spots)",
            prov$modalities$spatial$loaded,
            prov$modalities$spatial$n_features,
            prov$modalities$spatial$n_obs),
    sprintf("#   Bulk RNA    : loaded=%s (%s features x %s samples, DE=%s)",
            prov$modalities$bulk_rna$loaded,
            prov$modalities$bulk_rna$n_features,
            prov$modalities$bulk_rna$n_obs,
            prov$active_bulk_de_method),
    "",
    prov_lines,
    "# 3. Cross-Omics Marsilea Composable Heatmap (F-05)",
    "if (exists(\"build_cross_omics_marsilea_matrix\", mode = \"function\")) {",
    "  marsilea_bundle <- build_cross_omics_marsilea_matrix(",
    "    sc_obj = if (exists(\"sc_obj\")) sc_obj else NULL,",
    "    spatial_obj = if (exists(\"spatial_obj\")) spatial_obj else NULL,",
    "    bulk_de_df = if (exists(\"bulk_de_df\")) bulk_de_df else NULL,",
    "    bulk_vst = if (exists(\"bulk_vst\")) bulk_vst else NULL,",
    "    genes = if (length(study_cart_genes) > 0L) study_cart_genes else NULL,",
    "    max_genes = 20L",
    "  )",
    "  if (!is.null(marsilea_bundle)) {",
    "    ht <- plot_cross_omics_marsilea_heatmap(",
    "      marsilea_bundle,",
    "      tracks = c(\"bulk_lfc\", \"sc_pct\", \"spatial_mean\"),",
    "      palette = active_palette",
    "    )",
    "    ComplexHeatmap::draw(ht, merge_legend = TRUE)",
    "  }",
    "}",
    "",
    "# 4. Bulk -> Spatial Phenotype Transfer (F-04 SpacePhenotyper)",
    "if (exists(\"spatial_transfer_bulk_phenotype\", mode = \"function\") &&",
    "    exists(\"spatial_obj\") && exists(\"bulk_de_df\")) {",
    "  transfer_res <- spatial_transfer_bulk_phenotype(",
    "    expr_mat = SeuratObject::LayerData(spatial_obj$sketch, layer = \"data\"),",
    "    coords = spatial_obj$coords,",
    "    weights_df = bulk_de_df,",
    "    method = \"weighted_z\",",
    "    top_n = 100L",
    "  )",
    "  print(head(transfer_res$gene_contributions, 10L))",
    "}"
  )
  paste(lines, collapse = "\n")
}
