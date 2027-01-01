# =============================================================================
# tools/pkg_skeleton/R/capability_registry.R — BH-03 / BK-81
# =============================================================================
# Registre declaratif des capacites par operation (SOTA Bench v2 — BH-03) +
# estimateur RAM de materialisation matricielle / heatmap (BK-81).
#
# RÔLE :
#   - Declarer pour chaque operation majeure (Bulk, Single-Cell, Spatial, Core)
#     ses contraintes de stockage, materialisation, sous-echantillonnage,
#     worker d'execution et politique reseau.
#   - Fournir un estimateur deterministe de RAM avant materialisation dense.
#   - Logique PURE R (C2 : ZERO appel Shiny).
# =============================================================================

TS_CAPABILITY_ENUMS <- list(
  domain = c("bulk", "sc", "spatial", "core"),
  storage = c("in_memory", "bpcells_disk", "anndata_disk", "both"),
  materialization = c("none", "sparse_subset", "dense_matrix", "png_raster",
                      "html_widget", "tabular"),
  subset_strategy = c("none", "top_variable", "sketch_or_cap", "sample_cells",
                      "quantile_clip"),
  worker_mode = c("sync", "mirai_daemon", "python_optin", "sync_or_mirai"),
  network_policy = c("offline_strict", "optin_online")
)

.ts_cap_stop <- function(msg, class = "ts_capability_error") {
  stop(errorCondition(msg, class = c(class, "error", "condition")))
}

.ts_cap_row <- function(operation_id, domain, storage, materialization,
                        subset_strategy, worker_mode, network_policy,
                        max_items = NA_integer_, description = "") {
  data.frame(
    operation_id = as.character(operation_id),
    domain = as.character(domain),
    storage = as.character(storage),
    materialization = as.character(materialization),
    subset_strategy = as.character(subset_strategy),
    worker_mode = as.character(worker_mode),
    network_policy = as.character(network_policy),
    max_items = as.integer(max_items),
    description = as.character(description),
    stringsAsFactors = FALSE
  )
}

#' Registre declaratif des capacites par operation (BH-03)
#'
#' Retourne un data.frame immuable decrivant les contraintes de stockage,
#' materialisation, sous-echantillonnage, worker et reseau de chaque
#' operation Biomentat.
#'
#' @return data.frame avec 9 colonnes normalisees.
ts_capability_registry <- function() {
  rows <- list(
    # --- Core / Session / Export ---
    .ts_cap_row("core_session_save", "core", "both", "none", "none",
                "sync", "offline_strict", NA_integer_,
                "Sauvegarde session .rds/.qs2 avec checksum et provenance"),
    .ts_cap_row("core_packs_scan", "core", "in_memory", "tabular", "none",
                "sync", "offline_strict", NA_integer_,
                "Scan passif lecture seule des packs locaux datasets/packs/"),
    .ts_cap_row("core_enrichr_download", "core", "in_memory", "tabular", "none",
                "sync", "optin_online", NA_integer_,
                "Telechargement opt-in de librairies GMT Enrichr"),
    .ts_cap_row("core_report_bundle", "core", "in_memory", "html_widget", "none",
                "sync", "offline_strict", NA_integer_,
                "Generation du rapport consolide HTML/ZIP multi-domaines"),
    .ts_cap_row("core_storyboard_canvas", "core", "in_memory", "png_raster", "none",
                "sync", "offline_strict", 24L,
                "Canvas multi-panneaux Storyboard (Pluto Bio) et export PNG/SVG/HTML autonome"),
    .ts_cap_row("core_rag_context", "core", "in_memory", "tabular", "none",
                "sync", "offline_strict", 50L,
                "Indexation et recuperation locale RAG BM25-lite sur contexte session Bio-AI"),

    # --- Bulk RNA & Multi-omics ---
    .ts_cap_row("bulk_de_run", "bulk", "in_memory", "dense_matrix", "none",
                "sync_or_mirai", "offline_strict", 100000L,
                "Analyse differentielle Bulk (DESeq2, edgeR, limma-voom, dream)"),
    .ts_cap_row("bulk_heatmap_de", "bulk", "in_memory", "dense_matrix",
                "quantile_clip", "sync", "offline_strict", 5000L,
                "Heatmap DE avec clip_quantiles et garde memoire"),
    .ts_cap_row("bulk_wgcna", "bulk", "in_memory", "dense_matrix",
                "top_variable", "mirai_daemon", "offline_strict", 25000L,
                "Reseaux de co-expression WGCNA en daemon mirai"),
    .ts_cap_row("bulk_ora_gsea", "bulk", "in_memory", "tabular", "none",
                "sync_or_mirai", "offline_strict", NA_integer_,
                "Enrichissement ORA/GSEA/fgsea hors-ligne sur packs locaux"),
    .ts_cap_row("bulk_multiblock", "bulk", "in_memory", "dense_matrix",
                "top_variable", "sync", "offline_strict", 20000L,
                "Integration multi-blocs DIABLO/NEMO en R pur"),
    .ts_cap_row("bulk_dtu", "bulk", "in_memory", "tabular", "none",
                "sync_or_mirai", "offline_strict", 200000L,
                "Usage differentiel des transcrits (DRIMSeq/DEXSeq/t-test)"),
    .ts_cap_row("bulk_pattern_hunter", "bulk", "in_memory", "tabular", "none",
                "sync", "offline_strict", 100000L,
                "Detection de profils correles Pattern Hunter (modeles ou entite cible)"),
    .ts_cap_row("lipid_refmet_harmonizer", "bulk", "in_memory", "tabular", "none",
                "sync", "offline_strict", 100000L,
                "Harmonisation hors-ligne des identifiants lipides/metabolites vers RefMet"),

    # --- Single-Cell ---
    .ts_cap_row("sc_import_10x", "sc", "both", "sparse_subset", "none",
                "sync", "offline_strict", 1000000L,
                "Import 10x / h5ad / BPCells avec bascule disque optionnelle"),
    .ts_cap_row("sc_conf_metadata", "sc", "both", "tabular", "none",
                "sync", "offline_strict", 50L,
                "Configuration interactive des metadonnees SC (scConf ShinyCell2) et export JSON"),
    .ts_cap_row("sc_qc_wizard", "sc", "both", "sparse_subset", "none",
                "sync", "offline_strict", 1000000L,
                "Assistant QC pas-a-pas (Trailmaker) avec entonnoir d'attrition et stats pre/post"),
    .ts_cap_row("sc_auto_pipeline", "sc", "both", "sparse_subset",
                "sketch_or_cap", "sync_or_mirai", "offline_strict", 500000L,
                "Normalisation, HVG, PCA, clustering et UMAP"),
    .ts_cap_row("sc_cellvote", "sc", "both", "tabular", "none",
                "sync", "offline_strict", 500000L,
                "Consensus multi-annotateurs CellVote par vote pondere et accord Cohen kappa"),
    .ts_cap_row("sc_plot1cell", "sc", "both", "png_raster", "sample_cells",
                "sync", "offline_strict", 50000L,
                "UMAP circulaire concentrique (plot1cell) avec anneaux de metadonnees"),
    .ts_cap_row("sc_umap_scattergl", "sc", "both", "html_widget",
                "sample_cells", "sync", "offline_strict", 150000L,
                "Visualisation UMAP/tSNE WebGL scattergl avec plafond points"),
    .ts_cap_row("sc_heatmap_hier", "sc", "both", "dense_matrix",
                "sample_cells", "sync", "offline_strict", 20000L,
                "Heatmap hierarchique SC avec garde RAM et agregation par groupe"),
    .ts_cap_row("sc_markers_wilcox", "sc", "both", "tabular",
                "sketch_or_cap", "sync_or_mirai", "offline_strict", 250000L,
                "Detection de marqueurs (presto / Seurat FindAllMarkers)"),
    .ts_cap_row("sc_pseudobulk_de", "sc", "both", "dense_matrix", "none",
                "sync_or_mirai", "offline_strict", 500000L,
                "Agregation pseudobulk par donneur/condition + DE"),
    .ts_cap_row("sc_cellchat", "sc", "in_memory", "dense_matrix",
                "sample_cells", "mirai_daemon", "offline_strict", 80000L,
                "Communication cellulaire CellChat en daemon mirai"),
    .ts_cap_row("sc_velocity_scvelo", "sc", "anndata_disk", "dense_matrix",
                "sample_cells", "python_optin", "offline_strict", 100000L,
                "Velocite ARN scVelo opt-in via environnement Python local"),
    .ts_cap_row("sc_abundance_milo", "sc", "in_memory", "dense_matrix",
                "sketch_or_cap", "sync_or_mirai", "offline_strict", 100000L,
                "Abondance differentielle MiloR (multi-echantillons)"),

    # --- Spatial ---
    .ts_cap_row("spatial_import_visium", "spatial", "both", "sparse_subset",
                "none", "sync", "offline_strict", 500000L,
                "Import Visium / Visium HD / OME-Zarr hors-ligne"),
    .ts_cap_row("spatial_lazy_unload", "spatial", "both", "none",
                "sketch_or_cap", "sync", "offline_strict", 500000L,
                "Dechargement paresseux disque et rechargement RAM des objets spatiaux lourds"),
    .ts_cap_row("spatial_openseadragon", "spatial", "anndata_disk",
                "html_widget", "none", "sync", "offline_strict", NA_integer_,
                "Viewer pyramidal OpenSeadragon hors-ligne pour images HD"),
    .ts_cap_row("spatial_moran_svg", "spatial", "both", "tabular",
                "top_variable", "sync_or_mirai", "offline_strict", 200000L,
                "Detection de genes spatialement variables (Moran I)"),
    .ts_cap_row("spatial_deconv_rctd", "spatial", "in_memory", "dense_matrix",
                "sample_cells", "mirai_daemon", "offline_strict", 100000L,
                "Deconvolution spatiale RCTD en daemon mirai"),
    .ts_cap_row("spatial_banksy_niche", "spatial", "in_memory", "sparse_subset",
                "none", "sync", "offline_strict", 200000L,
                "Clustering spatial BANKSY-lite et niches MRF")
  )
  do.call(rbind, rows)
}

#' Valide l'integrite structurelle du registre de capacites
#'
#' @param reg data.frame retourne par `ts_capability_registry()`.
#' @return TRUE invisible si valide ; leve `ts_capability_error` sinon.
ts_capability_validate <- function(reg = ts_capability_registry()) {
  req_cols <- c("operation_id", "domain", "storage", "materialization",
                "subset_strategy", "worker_mode", "network_policy",
                "max_items", "description")
  if (!is.data.frame(reg) || !all(req_cols %in% names(reg))) {
    .ts_cap_stop("Registre de capacites invalide : colonnes requises manquantes.")
  }
  if (nrow(reg) == 0L) {
    .ts_cap_stop("Registre de capacites vide.")
  }
  if (anyNA(reg$operation_id) || any(!nzchar(reg$operation_id))) {
    .ts_cap_stop("operation_id vide ou NA detecte dans le registre.")
  }
  if (anyDuplicated(reg$operation_id) > 0L) {
    dups <- unique(reg$operation_id[duplicated(reg$operation_id)])
    .ts_cap_stop(sprintf("operation_id duplique(s) : %s", paste(dups, collapse = ", ")))
  }
  for (col in names(TS_CAPABILITY_ENUMS)) {
    allowed <- TS_CAPABILITY_ENUMS[[col]]
    bad <- setdiff(unique(reg[[col]]), allowed)
    if (length(bad) > 0L) {
      .ts_cap_stop(sprintf("Valeur(s) invalide(s) pour %s : %s",
                           col, paste(bad, collapse = ", ")))
    }
  }
  invisible(TRUE)
}

#' Recupere la fiche de capacite d'une operation
#'
#' @param operation_id Identifiant exact de l'operation.
#' @param reg Registre (defaut: `ts_capability_registry()`).
#' @return Liste nommee correspondant a la ligne.
ts_capability_get <- function(operation_id, reg = ts_capability_registry()) {
  if (!is.character(operation_id) || length(operation_id) != 1L || !nzchar(operation_id)) {
    .ts_cap_stop("operation_id doit etre une chaine non vide.")
  }
  idx <- match(operation_id, reg$operation_id)
  if (is.na(idx)) {
    .ts_cap_stop(sprintf("Operation inconnue dans le registre : '%s'", operation_id),
                 class = "ts_capability_unknown")
  }
  as.list(reg[idx, , drop = FALSE])
}

#' Filtre le registre selon un ou plusieurs criteres
#'
#' @param domain,storage,worker_mode,network_policy Filtres optionnels (NULL = tous).
#' @param reg Registre source.
#' @return Sous-ensemble data.frame du registre.
ts_capability_list <- function(domain = NULL, storage = NULL,
                               worker_mode = NULL, network_policy = NULL,
                               reg = ts_capability_registry()) {
  keep <- rep(TRUE, nrow(reg))
  if (!is.null(domain)) keep <- keep & (reg$domain %in% domain)
  if (!is.null(storage)) keep <- keep & (reg$storage %in% storage)
  if (!is.null(worker_mode)) keep <- keep & (reg$worker_mode %in% worker_mode)
  if (!is.null(network_policy)) keep <- keep & (reg$network_policy %in% network_policy)
  out <- reg[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Verifie si une operation est compatible avec le contexte d'execution
#'
#' @param operation_id Identifiant de l'operation.
#' @param storage Mode de stockage courant (`"in_memory"`, `"bpcells_disk"`, `"anndata_disk"`).
#' @param offline_strict Booleen (defaut: `TRUE` si `BIOMENTAT_OFFLINE_STRICT` actif).
#' @param n_items Nombre d'entites (cellules/genes) soumis, ou NULL.
#' @param reg Registre source.
#' @return Liste `list(allowed = TRUE/FALSE, reason = character(1), capability = list(...))`.
ts_capability_check <- function(operation_id,
                                storage = NULL,
                                offline_strict = NULL,
                                n_items = NULL,
                                reg = ts_capability_registry()) {
  cap <- ts_capability_get(operation_id, reg = reg)
  if (is.null(offline_strict)) {
    env_val <- tolower(trimws(Sys.getenv("BIOMENTAT_OFFLINE_STRICT", "")))
    offline_strict <- env_val %in% c("1", "true", "yes", "on")
  }
  if (isTRUE(offline_strict) && identical(cap$network_policy, "optin_online")) {
    return(list(
      allowed = FALSE,
      reason = sprintf("Operation '%s' bloquee en mode BIOMENTAT_OFFLINE_STRICT.", operation_id),
      capability = cap
    ))
  }
  if (!is.null(storage)) {
    compatible <- identical(cap$storage, "both") || identical(cap$storage, storage)
    if (!compatible) {
      return(list(
        allowed = FALSE,
        reason = sprintf("Stockage '%s' incompatible avec '%s' (requis: %s).",
                         storage, operation_id, cap$storage),
        capability = cap
      ))
    }
  }
  if (!is.null(n_items) && !is.na(cap$max_items) && is.numeric(n_items)) {
    if (n_items > cap$max_items) {
      return(list(
        allowed = FALSE,
        reason = sprintf("Volume %s depasse le plafond declare (%s) pour '%s' (strategie: %s).",
                         format(n_items, big.mark = " "),
                         format(cap$max_items, big.mark = " "),
                         operation_id, cap$subset_strategy),
        capability = cap
      ))
    }
  }
  list(allowed = TRUE, reason = "OK", capability = cap)
}

#' Estime l'empreinte RAM (Mo) d'une materialisation matricielle / heatmap (BK-81)
#'
#' @param n_rows Nombre de lignes (genes).
#' @param n_cols Nombre de colonnes (cellules ou echantillons).
#' @param storage `"dense_double"`, `"sparse_dgc"`, ou `"bpcells_disk"`.
#' @param sparsity Proportion de zeros pour `"sparse_dgc"` (defaut 0.90).
#' @param max_mb Plafond RAM recommande en Mo (defaut 512 Mo).
#' @return Liste `list(estimated_mb, n_entries, storage, within_budget, max_mb)`.
ts_estimate_matrix_ram_mb <- function(n_rows, n_cols,
                                      storage = "dense_double",
                                      sparsity = 0.90,
                                      max_mb = 512) {
  if (!is.numeric(n_rows) || !is.numeric(n_cols) ||
      length(n_rows) != 1L || length(n_cols) != 1L ||
      n_rows < 0 || n_cols < 0) {
    .ts_cap_stop("n_rows et n_cols doivent etre des scalaires numeriques >= 0.")
  }
  n_entries <- as.numeric(n_rows) * as.numeric(n_cols)
  bytes <- switch(
    storage,
    dense_double = n_entries * 8,
    sparse_dgc = {
      nnz <- n_entries * max(0, min(1, 1 - sparsity))
      nnz * 12 + (as.numeric(n_cols) + 1) * 4
    },
    bpcells_disk = {
      # Empreinte memoire minimale (index + tampons de lecture par blocs)
      min(n_entries * 8, (as.numeric(n_rows) + as.numeric(n_cols)) * 8 + 1024 * 1024)
    },
    .ts_cap_stop(sprintf("Mode de stockage inconnu pour estimation RAM : '%s'", storage))
  )
  est_mb <- round(bytes / (1024^2), 2)
  list(
    estimated_mb = est_mb,
    n_entries = n_entries,
    storage = storage,
    within_budget = est_mb <= max_mb,
    max_mb = as.numeric(max_mb)
  )
}

#' Resume structuré de capacite et RAM pour pastille UI / garde serveur (BH-03)
#'
#' Combine `ts_capability_check()` et `ts_estimate_matrix_ram_mb()` en un
#' contrat pure R sans dependance Shiny (C2).
#'
#' @param operation_id Identifiant d'operation dans `ts_capability_registry()`.
#' @param n_rows,n_cols Dimensions optionnelles pour estimation RAM.
#' @param storage Mode de stockage (`"in_memory"`, `"bpcells_disk"`, `"anndata_disk"`).
#' @param ram_storage Mode d'estimation RAM (`"dense_double"`, `"sparse_dgc"`, `"bpcells_disk"`).
#' @param sparsity Proportion de zeros (pour `"sparse_dgc"`).
#' @param max_mb Plafond RAM en Mo (defaut 512).
#' @param offline_strict Booleen ou NULL (lit `BIOMENTAT_OFFLINE_STRICT`).
#' @param reg Registre source.
#' @return Liste `list(allowed, reason, capability, ram, badge_label, badge_tone)`.
ts_capability_badge_info <- function(operation_id,
                                     n_rows = NULL,
                                     n_cols = NULL,
                                     storage = "in_memory",
                                     ram_storage = "dense_double",
                                     sparsity = 0.90,
                                     max_mb = 512,
                                     offline_strict = NULL,
                                     reg = ts_capability_registry(),
                                     lang = "fr") {
  is_en <- identical(tolower(as.character(lang)[1L]), "en")
  unit_mb <- if (is_en) "MB" else "Mo"
  n_items <- if (!is.null(n_rows) && is.numeric(n_rows)) n_rows else n_cols
  chk <- ts_capability_check(
    operation_id = operation_id,
    storage = storage,
    offline_strict = offline_strict,
    n_items = n_items,
    reg = reg
  )
  ram <- NULL
  if (!is.null(n_rows) && !is.null(n_cols) &&
      is.numeric(n_rows) && is.numeric(n_cols)) {
    ram <- ts_estimate_matrix_ram_mb(
      n_rows = n_rows,
      n_cols = n_cols,
      storage = ram_storage,
      sparsity = sparsity,
      max_mb = max_mb
    )
  }
  over_budget <- !is.null(ram) && !isTRUE(ram$within_budget)
  allowed <- isTRUE(chk$allowed) && !over_budget
  reason <- if (!isTRUE(chk$allowed)) {
    chk$reason
  } else if (over_budget) {
    if (is_en) {
      sprintf("Estimated RAM %.1f MB > limit %.0f MB (%s).",
              ram$estimated_mb, ram$max_mb, operation_id)
    } else {
      sprintf("RAM estimee %.1f Mo > plafond %.0f Mo (%s).",
              ram$estimated_mb, ram$max_mb, operation_id)
    }
  } else {
    "OK"
  }
  cap <- chk$capability
  parts <- c(
    if (!is.null(ram)) sprintf("~%s %s", format(ram$estimated_mb, trim = TRUE), unit_mb) else NULL,
    cap$network_policy,
    if (!identical(cap$subset_strategy, "none")) cap$subset_strategy else NULL
  )
  tone <- if (!allowed) {
    "danger"
  } else if (identical(cap$worker_mode, "mirai_daemon") ||
             identical(cap$network_policy, "optin_online")) {
    "warning"
  } else {
    "secondary"
  }
  list(
    allowed = allowed,
    reason = reason,
    capability = cap,
    ram = ram,
    badge_label = paste(parts, collapse = " · "),
    badge_tone = tone
  )
}

#' Routeur matériel auto pour grands atlas SC (Track 4 U2)
#'
#' Recommande le backend optimal (`"in_memory"`, `"bpcells_cpu"`, `"gpu_worker"`,
#' ou `"sketch"`) selon le nombre de cellules, la RAM disponible et les backends.
#'
#' @param n_cells Nombre de cellules.
#' @param n_genes Nombre de gènes (défaut `20000L`).
#' @param available_ram_mb RAM libre/totale en Mo (`NULL` = détection auto via `ps`).
#' @param has_bpcells Booléen (`NULL` = `requireNamespace("BPCells")`).
#' @param has_gpu_worker Booléen (défaut `FALSE`).
#' @return Liste `list(backend, reason, est_dense_mb, est_sparse_mb, available_ram_mb, eta_hint)`.
ts_recommend_sc_backend <- function(n_cells, n_genes = 20000L,
                                    available_ram_mb = NULL,
                                    has_bpcells = NULL,
                                    has_gpu_worker = FALSE) {
  n_cells <- as.numeric(n_cells)
  n_genes <- as.numeric(n_genes)
  if (is.null(has_bpcells)) has_bpcells <- requireNamespace("BPCells", quietly = TRUE)
  if (is.null(available_ram_mb)) {
    available_ram_mb <- tryCatch(
      as.numeric(ps::ps_system_memory()[["avail"]]) / (1024^2),
      error = function(e) 16384
    )
  }

  est_dense <- ts_estimate_matrix_ram_mb(n_genes, n_cells, storage = "dense_double")$estimated_mb
  est_sparse <- ts_estimate_matrix_ram_mb(n_genes, n_cells, storage = "sparse_dgc")$estimated_mb

  if (n_cells <= 50000 && est_dense <= 0.25 * available_ram_mb) {
    backend <- "in_memory"
    reason <- sprintf("Petit/moyen jeu (%d cellules, dense %.0f Mo <= 25%% RAM).", as.integer(n_cells), est_dense)
    eta <- "< 30s"
  } else if (isTRUE(has_gpu_worker) && n_cells > 150000) {
    backend <- "gpu_worker"
    reason <- sprintf("Grand atlas (%d cellules) avec worker GPU actif.", as.integer(n_cells))
    eta <- "~1-3 min"
  } else if (isTRUE(has_bpcells)) {
    backend <- "bpcells_cpu"
    reason <- sprintf("Stockage disque BPCells + svds/HNSW CPU (%d cellules).", as.integer(n_cells))
    eta <- if (n_cells >= 500000) "~5-15 min" else "~30s-3 min"
  } else {
    backend <- "sketch"
    reason <- sprintf("BPCells indisponible : repli Sketch requis (%d cellules).", as.integer(n_cells))
    eta <- "~15-45s (sketch)"
  }

  list(
    backend = backend,
    reason = reason,
    est_dense_mb = est_dense,
    est_sparse_mb = est_sparse,
    available_ram_mb = round(available_ram_mb, 1),
    eta_hint = eta
  )
}
