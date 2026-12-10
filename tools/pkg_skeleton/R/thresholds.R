# =============================================================================
# config/thresholds.R — Scientific thresholds and hard limits
# =============================================================================
# Hard caps and scientific thresholds. Modules read these; do not hardcode.
# =============================================================================

# --- Hard cell-count ceilings -----------------------------------------------
TS_MAX_TRAJECTORY_CELLS    <- 100000L  # trajectory disabled above this
TS_AUTO_TSNE_MAX_CELLS     <- 30000L   # auto t-SNE disabled above this
TS_BPCELLS_AUTO_THRESHOLD  <- 100000L  # auto disk-backend above this (S4; RAM-aware floor = 50k)
TS_PREVIEW_MAX_CELLS       <- 50000L   # viz preview subsample threshold
TS_DENSITY_MAX_CELLS       <- 50000L   # 2D density subsample cap
TS_3D_MAX_CELLS            <- 50000L   # 3D plot subsample cap

# --- Bulk RNA-seq ------------------------------------------------------------
TS_BULK_MIN_COUNT_DEFAULT  <- 10L      # default min total counts per gene
TS_BULK_MIN_SAMPLES_DEFAULT <- 1L      # default min samples above threshold

# --- Bulk V2 — provenance & diagnostics batch --------------------------------
TS_BULK_VARPART_MAX_GENES  <- 2000L    # cap gènes pour la décomposition de variance (repli R pur)

# --- Bulk — correction de batch (STAT-S1, ComBat-seq) ------------------------
# ComBat-seq (sva) estime une dispersion par gène ET par lot : il exige au
# moins 2 échantillons par niveau de lot (sva échoue/avertit en dessous).
# Plancher vérifié AVANT l'appel, pour un message français au lieu d'une
# erreur anglaise de sva.
TS_BULK_BATCH_MIN_SAMPLES_PER_BATCH <- 2L   # plancher ComBat-seq par niveau de lot

# --- Bulk V2 — scores par échantillon (GSVA / ssGSEA) -------------------------
TS_BULK_GSVA_MIN_SIZE      <- 10L      # taille min d'un jeu de gènes
TS_BULK_GSVA_MAX_SIZE      <- 500L     # taille max d'un jeu de gènes
TS_BULK_GSVA_OVERLAP_MIN   <- 0.20     # fraction min de gènes d'un set retrouvés dans la matrice (après strip Ensembl .1/.2)

# --- Bulk V2 — WGCNA safe-mode ------------------------------------------------
TS_BULK_WGCNA_MIN_SAMPLES  <- 15L      # arrêt dur en dessous (N < 15)
TS_BULK_WGCNA_MIN_GENES    <- 2000L    # pré-filtrage HVG : plancher
TS_BULK_WGCNA_MAX_GENES    <- 5000L    # pré-filtrage HVG : plafond
TS_BULK_WGCNA_R2_MIN       <- 0.80     # fit scale-free cible
TS_BULK_WGCNA_MAX_BLOCKSIZE<- 5000L    # maxBlockSize (calibré RAM 32 Go)
TS_BULK_WGCNA_MIN_MODULE   <- 30L      # minModuleSize blockwiseModules

# --- Bulk V2 — parallélisme (garde-fou mémoire 32 Go) -------------------------
TS_BULK_MAX_WORKERS        <- 4L       # min(detectCores()-1, 4) — jamais au-delà

# --- Bulk V2 — survie & association clinique ----------------------------------
TS_BULK_SURV_MIN_EVENTS    <- 10L      # événements observés minimum (statut=1)

# --- STAT-S3 — clustering de profils (kmeans MVP) -----------------------------
# Le nombre de clusters k est un CHOIX DECLARE de l'utilisateur (pas de défaut
# métier) ; ces constantes ne déclarent que le cadre d'exécution.
TS_PATTERN_KMEANS_NSTART   <- 10L      # relances kmeans (stabilité des centres)
TS_PATTERN_KMEANS_MAX_K    <- 12L      # plafond k (au-delà : profils illisibles)
TS_PATTERN_KMEANS_ITERMAX  <- 50L      # iter.max kmeans
TS_PATTERN_KMEANS_SEED     <- 15L      # graine par défaut de l'UI (déclarée, reproductible)

# --- NEW-1 — dose-réponse / time-course (drc) ---------------------------------
TS_BULK_DOSE_MIN_DOSES     <- 4L       # doses/temps distincts minimum (ajustement 4 paramètres)
TS_BULK_DOSE_MAX_GENES     <- 200L     # plafond de gènes ajustés (portée v1 : sous-ensemble)
TS_BULK_DOSE_CURVE_POINTS  <- 100L     # points de la grille de courbe ajustée

# --- MD-1 — conteneur bulk_datasets (jeux nommés) -----------------------------
TS_BULK_MULTI_MAX_DATASETS <- 20L      # plafond du conteneur (budget RAM 32 Go — chaque entrée duplique counts + filtré + VST)

# --- MD-4 — conteneur sc_datasets (double jeu SC) -----------------------------
TS_SC_MULTI_MAX_DATASETS   <- 20L      # plafond du conteneur (budget RAM 32 Go) — relevé de 5 à 20 le
                                       # 2026-09-27 (feature 6×10X : les 6 réplicats doivent tenir ; aligné bulk)

# --- NEW-3 — interactome local (réseau dérivé des voies Reactome) -------------
# La conversion UniProt -> SYMBOL perd des nœuds : le réseau est amputé en
# silence si personne ne regarde. Mesuré le 2026-09-16 sur le réseau entier :
# 10 523 / 11 030 = 95,4 %. Les 507 non convertis sont TOUS hors de l'espace de
# clés UNIPROT d'org.Hs.eg.db (507 hors espace, 0 dans l'espace mais sans
# symbole) — c'est un trou de la base d'annotation, pas du code. Le plancher
# sert de garde-fou par ANALYSE : un jeu de gènes d'intérêt peut être bien moins
# couvert que le réseau global.
TS_BULK_NETWORK_MIN_MAP_RATE <- 0.50   # fraction min d'identifiants convertis
# Plafond du nombre de primes (nœuds d'intérêt) par analyse. PCSF heuristique :
# le coût est dominé par une matrice de distances k x k (k = nb de primes), donc
# O(k^2) en mémoire et k appels de plus court chemin. 200 primes = 40 000
# distances, mesuré < 1 s sur le réseau réel (11 030 nœuds / 292 895 arêtes).
# Au-delà, on REFUSE plutôt que de laisser la session geler en silence.
TS_BULK_NETWORK_MAX_NODES   <- 200L    # plafond de primes par analyse PCSF

# --- Spatial deconvolution ---------------------------------------------------
TS_DECONV_MAX_CELLS_PER_TYPE <- 500L   # per-type subsample cap in artifact

# --- Trajectory / velocity ---------------------------------------------------
TS_TRAJECTORY_K_DEFAULT    <- 15L      # default kNN k for graph pseudotime
TS_VELOCITY_OVERLAP_MIN    <- 0.80     # min cell overlap fraction (0-1)

# --- STAT-S2 V2 — réseau d'enrichissement INTERACTIF (plotly + igraph) -------
# Cadrage §2bd.5 #3 : tenue sous 200-300 termes. Le plafond est une GARDE
# (repli demandé au-delà), pas la valeur par défaut de l'UI (100 au widget).
TS_PATHWAY_NETWORK_MAX_TERMS     <- 300L  # hard cap de termes dans le réseau
TS_PATHWAY_NET_MIN_SIM           <- 0.20  # similarité de Jaccard min pour une arête terme–terme (emap)
TS_PATHWAY_NETWORK_LAYOUT_SEED   <- 42L   # graine figée — disposition Fruchterman-Reingold DÉTERMINISTE

# --- Biostat wizard — diagnostics actifs (O27, 2026-10-29) -------------------
# Proposition : docs/proposals/BIOSTAT_DECISION_TREE_PROPOSAL.md · contrat :
# docs/contracts/BIOSTAT_DECISION_CONTRACT.md. Constantes déclarées dès M1 ;
# lues par tools/pkg_skeleton/R/biostat_tree.R à partir de M2 — jamais
# réimprimées ailleurs (frontière « aucun seuil codé en dur hors ce fichier »).
TS_BIOSTAT_ALPHA_DEFAULT        <- 0.05   # seuil Shapiro / Levene (décision O27 #3)
TS_BIOSTAT_SHAPIRO_MAX_N        <- 5000L  # shapiro.test() refuse n > 5000 (stats)
TS_BIOSTAT_LEVENE_MIN_PER_GROUP <- 2L     # plancher par niveau pour leveneTest() (car)

# --- Track 1 (1M+ Scale) — Dynamic Auto-BPCells & Scattermore Raster (S4/D1) -
TS_BPCELLS_RAM_FRACTION         <- 0.25   # trigger BPCells if sparse/dense RAM > 25% free RAM
TS_BPCELLS_MIN_CELLS_RAM_CHECK  <- 50000L # RAM-aware auto-BPCells floor (cells)
TS_SCATTERMORE_RASTER_THRESHOLD <- 50000L # D1: CPU rasterization via scattermore + ragg

#' Resolve whether BPCells disk-backed storage should activate automatically (S4).
#'
#' Combines the cell-count ceiling (`TS_BPCELLS_AUTO_THRESHOLD`) with a
#' RAM-aware check (`ts_estimate_matrix_ram_mb` vs available system memory) so
#' 50k-149k datasets do not OOM on 16-32 GB machines.
#'
#' @param n_cells Integer cell count.
#' @param n_genes Integer gene count (default 30000L).
#' @param threshold Cell-count threshold (default `TS_BPCELLS_AUTO_THRESHOLD`).
#' @param available_ram_mb Optional numeric available RAM in MB; auto-detected
#'   via `ps::ps_system_memory()` when NULL.
#' @param ram_fraction Max fraction of available RAM allowed before forcing
#'   disk-backed mode (default `TS_BPCELLS_RAM_FRACTION`).
#' @return Named list `(use_bpcells, reason, est_sparse_mb, est_dense_mb, threshold, available_ram_mb)`.
ts_resolve_bpcells_auto <- function(n_cells,
                                    n_genes = 30000L,
                                    threshold = TS_BPCELLS_AUTO_THRESHOLD,
                                    available_ram_mb = NULL,
                                    ram_fraction = TS_BPCELLS_RAM_FRACTION) {
  n_cells   <- suppressWarnings(as.integer(n_cells))[1L]
  n_genes   <- suppressWarnings(as.integer(n_genes))[1L]
  threshold <- suppressWarnings(as.integer(threshold))[1L]
  if (is.na(n_cells) || n_cells < 0L) n_cells <- 0L
  if (is.na(n_genes) || n_genes < 1L) n_genes <- 30000L
  if (is.na(threshold) || threshold < 1L) threshold <- TS_BPCELLS_AUTO_THRESHOLD

  if (is.null(available_ram_mb) && requireNamespace("ps", quietly = TRUE)) {
    available_ram_mb <- tryCatch({
      mem <- ps::ps_system_memory()
      as.numeric(mem[["avail"]]) / (1024^2)
    }, error = function(e) NULL)
  }

  est_sparse_mb <- if (exists("ts_estimate_matrix_ram_mb", mode = "function")) {
    ts_estimate_matrix_ram_mb(n_genes, n_cells, storage = "sparse_dgc")$estimated_mb
  } else {
    (as.numeric(n_genes) * as.numeric(n_cells) * 0.10 * 12) / (1024^2)
  }
  est_dense_mb <- (as.numeric(n_genes) * as.numeric(n_cells) * 8) / (1024^2)

  if (n_cells > threshold) {
    return(list(
      use_bpcells = TRUE,
      reason = sprintf("cell_count (%d > %d)", n_cells, threshold),
      est_sparse_mb = est_sparse_mb,
      est_dense_mb = est_dense_mb,
      threshold = threshold,
      available_ram_mb = available_ram_mb
    ))
  }

  ram_trigger <- !is.null(available_ram_mb) &&
    is.finite(available_ram_mb) &&
    available_ram_mb > 0 &&
    n_cells >= TS_BPCELLS_MIN_CELLS_RAM_CHECK &&
    est_sparse_mb > (available_ram_mb * ram_fraction)

  list(
    use_bpcells = isTRUE(ram_trigger),
    reason = if (isTRUE(ram_trigger)) {
      sprintf("ram_budget (est %.0f MB > %.0f%% of %.0f MB avail)",
              est_sparse_mb, ram_fraction * 100, available_ram_mb)
    } else {
      "in_memory_within_budget"
    },
    est_sparse_mb = est_sparse_mb,
    est_dense_mb = est_dense_mb,
    threshold = threshold,
    available_ram_mb = available_ram_mb
  )
}
