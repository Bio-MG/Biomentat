# ==============================================================================
# app.R - SOURCE 
# ==============================================================================

# 0. ENVIRONNEMENT GUARD (fail-fast) — bye-bye au message cryptique
#    "Erreur dans loadNamespace(x) : aucun package nommé 'shinyjs'".
#    Si shinyjs (premier requis à être *utilisé* par le UI) est introuvable,
#    la cause réelle est presque toujours une session R démarrée HORS du
#    contexte renv : la librairie projet renv/library/... n'est alors pas dans
#    .libPaths() et ~30 packages requis "disparaissent" en cascade de warnings
#    (global.R) avant l'échec dur. On diagnostique les deux cas ici, AVANT tout
#    le reste, et on dit à l'utilisateur quoi faire.
if (!requireNamespace("shinyjs", quietly = TRUE)) {
  lib_proj <- normalizePath(file.path(getwd(), "renv", "library"),
                            winslash = "/", mustWork = FALSE)
  on_proj_renv <- any(startsWith(
    normalizePath(.libPaths(), winslash = "/", mustWork = FALSE), lib_proj
  ))
  if (on_proj_renv) {
    stop(
      "Biomentat : packages requis introuvables alors que le renv du ",
      "projet est actif. Librairie projet incomplète — exécutez ",
      "renv::restore() puis relancez.",
      call. = FALSE
    )
  }
  stop(
    "Biomentat : cette session R a été démarrée en dehors du projet ",
    "(renv du projet inactif — renv/library/ absent de .libPaths()).\n",
    "Corrections possibles :\n",
    "  1. Ouvrez le projet via 'biomentat.Rproj' (renv s'active au ",
    "démarrage), puis relancez runApp() ;\n",
    "  2. ou dans la session courante : setwd('",
    getwd(), "') ; source('renv/activate.R') ; runApp().",
    call. = FALSE
  )
}
if (requireNamespace("ragg", quietly = TRUE)) options(shiny.useragg = TRUE)

# SOURCING (plan D2, jalon M2, 2026-10-24) : les 166 source() ci-dessous sont
# organisés en 13 BLOCS DE DOMAINE INLINE (corrigé 2026-11-03, comptes mesurés). L'ordre inter-bloc ET intra-bloc est
# FIGÉ par R/.sources_manifest.txt (généré par tools/sources_manifest.R ;
# gardes : test-app-sourcing.R + test-sources-manifest.R). Blocs INLINE par
# choix mesuré : des fichiers de blocs sous R/ seraient flottés « présents sur
# disque mais jamais sourcés » par le garde d'exhaustivité, et parsés comme
# code de package par R CMD check dès M3 (plan D2 §M2).

# ── Bloc 01 : global (options & packages) ────────────────────────────────────
source("global.R")

# Auto-detect pandoc when launched outside RStudio (e.g., native Rscript.exe)
if (requireNamespace("rmarkdown", quietly = TRUE) &&
    !isTRUE(tryCatch(rmarkdown::pandoc_available("2.8"), error = function(e) FALSE))) {
  .pandoc_candidates <- c(
    Sys.getenv("RSTUDIO_PANDOC", unset = ""),
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    "C:/Program Files/Quarto/bin/tools",
    file.path(Sys.getenv("LOCALAPPDATA", unset = ""), "Programs", "Quarto", "bin", "tools"),
    "C:/Program Files/Pandoc"
  )
  .pandoc_candidates <- .pandoc_candidates[nzchar(.pandoc_candidates)]
  for (.pd in .pandoc_candidates) {
    if (file.exists(file.path(.pd, "pandoc.exe")) || file.exists(file.path(.pd, "pandoc"))) {
      Sys.setenv(RSTUDIO_PANDOC = .pd)
      try(rmarkdown::find_pandoc(cache = FALSE, dir = .pd), silent = TRUE)
      break
    }
  }
}

# ── Bloc 02 : config (gardes défensives) ─────────────────────────────────────
# D2 M5 lot 5 (2026-10-25, mini-cartographie docs/audits/
# d2_core_config_cartography.md) : defaults.R + thresholds.R déménagent dans
# l'arbre du paquet (tools/pkg_skeleton/R/) — app.R les source() TOUJOURS, aux
# MEMES positions (zero changement de comportement ; le manifeste suit les
# chemins). Le répertoire config/ est vide : l'endgame TS_* est atteint.
source("tools/pkg_skeleton/R/defaults.R")
source("tools/pkg_skeleton/R/thresholds.R")
# M2 BIOSTAT (O27 2026-11-01) : moteur de l'arbre de décision biostatistique —
# LOGIQUE PURE (aucun appel Shiny ; feuilles = ORIENTATIONS, jamais un
# lancement de test ; contrat docs/contracts/BIOSTAT_DECISION_CONTRACT.md §8
# row M2 ; freeze test tests/testthat/test-biostat-tree.R). Position figée :
# après thresholds.R, bloc 02 — le manifeste R/.sources_manifest.txt suit
# (régénéré par tools/sources_manifest.R --build, jamais à la main).
source("tools/pkg_skeleton/R/biostat_tree.R")
# W8.2b: Opt-in Bio AI Assistant (pure R logic, offline-safe, privacy-first).
source("tools/pkg_skeleton/R/bio_ai_assistant.R")
source("tools/pkg_skeleton/R/bio_ai_btw_adapter.R")  # Pilot B ([sapho] Hidden Gem): read-only btw context adapter

# ── Bloc 03 : R/core (infrastructure transverse) ─────────────────────────────
# Contrat d'etat transversal source EN PREMIER (TREE BIOMENTAT step 3 :
# config/* -> state.R -> autres R/core/* -> domaines -> modules).
# D2 M5 lot 1 (2026-10-25) : les 4 FOURNISSEURS du rapport consolide
# (state, io_helpers, provenance, error_log) demenagent dans l'arbre du paquet
# (tools/pkg_skeleton/R/) — app.R le source() TOUJOURS, aux MEMES positions
# d'ordre (zero changement de comportement ; le manifeste suit les chemins).
# Contrairement au domaine plotting (M4), les TESTS gardent ici
# source_project_file() au NOUVEAU chemin : AUCUNE bascule de chargeur dans ce
# lot (cartographie docs/audits/d2_reports_cartography.md §1 ; lot 2 = le
# domaine R/reports ENTIER, livré au bloc 08 ci-dessous).
# D2 M5 lot 5 (2026-10-25) : les 9 fichiers R/core RESTANTS suivent (caching,
# drive_allowlist, drive_watcher, error_state, jobs, memory, pathway_helpers,
# rdata_io, validation) — même régime ; R/core ne gardait plus que le fichier
# étranger BIOMENTAT non câblé (biomentat_handoff.R, hors lot) — MAJ jalon PoC
# dataset directory P1 (2026-11-03) : biomentat_handoff.R est DÉSORMAIS CÂBLÉ
# (source() au bloc 03, juste avant dataset_directory.R) — dépendance runtime
# de l'app via le scan du répertoire de datasets ; son statut « étranger non
# câblé » prend fin ici (les tests BIOMENTAT étrangers ne sont pas concernés).
source("tools/pkg_skeleton/R/state.R")        # contrat d'etat + fabriques d'etat partagees
source("tools/pkg_skeleton/R/io_helpers.R")
source("tools/pkg_skeleton/R/rdata_io.R")     # import .rda/.RData "Inspect & Select" (contrat RDATA_IMPORT_CONTRACT)
source("tools/pkg_skeleton/R/validation.R")   # <-- NEW
source("tools/pkg_skeleton/R/provenance.R")   # <-- CHRYSALIS 2C : manifeste de provenance
source("tools/pkg_skeleton/R/jobs.R")         # <-- CHRYSALIS 2D : wrapper fin sync/async
source("tools/pkg_skeleton/R/memory.R")       # <-- QW-1 : RSS résident du processus (indicateur RAM)
source("tools/pkg_skeleton/R/capability_registry.R") # <-- BH-03 / BK-81 : registre capacites + estimateur RAM
source("tools/pkg_skeleton/R/panel_bus_repro.R")     # <-- BK-80 / BK-84 : Code R panneau + bus selection + sync multivue
source("tools/pkg_skeleton/R/sc_qc_report.R")        # <-- BK-82 : rapport QC multi-echantillons (SCTK-QC)
source("tools/pkg_skeleton/R/cross_omics_bridge.R")  # <-- BK-86 : pont signature Cross-Omics Bulk -> SC/Spatial
source("tools/pkg_skeleton/R/spatial_voltron_protigy.R") # <-- VoltRon + ProTIGY v2 : alignement spatial & multi-couches
source("tools/pkg_skeleton/R/sc_webgl_scatter.R")        # <-- Track 3 (D2,D4,S1) : encodeur binaire BMNT + routeur WebGL2
source("tools/pkg_skeleton/R/sc_gpu_worker.R")           # <-- Track 2 (G2,G4) : contrat R <-> GPU worker (RTX 5070 Ti)
source("tools/pkg_skeleton/R/sc_zarr_anndata_store.R")   # <-- S3 : Store d'echange Zarr / AnnData / Parquet
source("tools/pkg_skeleton/R/error_log.R")
source("tools/pkg_skeleton/R/caching.R")      # <-- CHRYSALIS 2D : memoisation a portee contrainte
source("tools/pkg_skeleton/R/pathway_helpers.R")
source("tools/pkg_skeleton/R/error_state.R")  # <-- §14.1 : ts_error_state(), l'accesseur generique d'etat d'erreur
# DRIVE LIVE CONTROL (docs/DRIVE_LIVE_CONTROL_PLAN.md) : canal de pilotage
# fichier -> session VIVANTE. Dev-only, SANS effet quand arm.json est absent
# (politique par defaut du poller). Source APRES error_state.R : le snapshot
# d'objet lit ts_error_state().
source("tools/pkg_skeleton/R/drive_allowlist.R")  # donnees gelees (aucun appel Shiny)
source("tools/pkg_skeleton/R/drive_watcher.R")    # poller fichier -> session (injecte)
# ASR (O29, passe points de pose) : moteur des checkpoints de session — PURE R
# self-contenue ; sans ce source() la voie ON du module session_ckpt est
# inerte au runtime (symboles moteur absents — gap preexistant ASR-1..3,
# signalé par la vérification indépendante de la passe câblage 2026-11-01).
source("tools/pkg_skeleton/R/session_checkpoint.R")
# PoC « répertoire de datasets » (fiche docs/proposals/
# PROPOSAL_DATASET_DIRECTORY_POC_2026-11-02.md §3.1-3.2, jalon P0) : moteur
# PUR du scanner passif (ts_datasets_dir + ts_dataset_dir_scan) — STRICTEMENT
# lecture seule (AC2) et JAMAIS appelé au cold-boot : aucun appel au scan
# dans app.R/server, l'appel vient du module bulk (jalon P1, section
# « Datasets découverts ») puis de l'outil drive passif
# transcripto_drive_datasets (jalon P2). Position bloc 03, immédiatement
# après session_checkpoint.R : ts_datasets_dir() suit le motif
# ts_session_checkpoint_dir() (résolution racine partagée .sc_project_root).
# Jalon P1 (2026-11-03) : la section UI appelle réellement le scan — la
# dépendance runtime annoncée en P0 (adjacence impossible alors, biomentat
# « hors lot » non sourcé) est CÂBLÉE ici, arbitrage opérateur : UNE ligne
# source() de plus, manifeste suit (rebuild mécanique, épingles re-basées
# dans le même geste).
source("tools/pkg_skeleton/R/biomentat_handoff.R")
source("tools/pkg_skeleton/R/dataset_directory.R")
# N5 dataset-doctor (satellites slice S2, jalon round8, 2026-11-03) : moteur
# PUR du rapport de santé unifié à l'import (ts_dataset_health) — échelle
# DÉLÉGUÉE à l'O16 bulk_counts_transformed_signature, jamais bloquant (AC2.4) ;
# consommé par mod_import_bulk aux 3 sites .warn_if_transformed_bulk.
source("tools/pkg_skeleton/R/dataset_health.R")
# PK-1 PACKS (fiche docs/proposals/PROPOSAL_PACKS_ECOSYSTEM_2026-11-09.md §3,
# jalon PK-1) : lecteur PUR des manifest.json de packs (datasets/packs/<pack>/,
# décision D2 — zone utilisateur, même philosophie que les catalogues
# datasets/ ; 2026-11-27 : ex-data_sc/packs/) — validation
# stricte + refus honnêtes classés (packs_error, chaque refus dit POURQUOI),
# scan passif STRICTEMENT lecture seule d'UNE profondeur (motif
# dataset_directory.R), registre session pur (motif sc_multi.R). ZÉRO nouvelle
# dépendance (jsonlite déjà au lock, décision D6). Le scan est appelé au
# démarrage de CHAQUE session (voir global_data) — déposer un dossier =
# installer une capacité. Ni enricher() (PK-2), ni palettes->ts_theme (PK-4),
# ni convergence (PK-3), ni outil MCP (non-goal §5) : ce fichier est le socle
# lecteur ; types validés ici = libraries | palette (fiche idéation §3/§7.1).
source("tools/pkg_skeleton/R/packs.R")
# N7 timebox (satellites slice S3, jalon round8, 2026-11-03) : helpers PURS du
# timebox des jobs — budget déclaré (TS_JOB_BUDGET_S_*, defaults.R) lu par
# ts_job_budget(), libellé « en cours — … (typique …) » par
# ts_job_budget_label(), overrun consigné via le canal provenance EXISTANT
# (ts_job_overrun_entry → new_provenance_entry/provenance_append) ; consommé
# par mod_bulk_pathways (ligne de statut + finalisation drive_record).
source("tools/pkg_skeleton/R/job_timebox.R")
# N4 biomentat-tour (satellites slice S6, mission A, 2026-11-04) : registre PUR
# des steps de la visite guidée (ts_tour_steps + validateur + vocabulaire) —
# ancres ⊆ vocabulaire GELÉ drive_allowlist.R (sourcé plus haut dans CE bloc)
# : la visite EST une suite d'acceptation, chaque step = une ancre
# drive-checkable. Aucun appel Shiny (C2) ; consommé par
# modules/session/mod_tour.R (Bloc 13) qui ne fabrique aucun id.
source("tools/pkg_skeleton/R/tour_registry.R")
# P1.1 (Pilier #5) : Shell adaptatif 3-Personas (Option X, pure R)
source("tools/pkg_skeleton/R/persona_shell.R")
# P1.2 (Pilier #3) : Pre-Sequencing Clinic (pure R, 0 dep renv.lock)
source("tools/pkg_skeleton/R/preseq_clinic.R")
# P2.1 (Pilier #4) : In-Silico Perturbation & Drug Repurposing (BYO-Parquet + decoupleR)
source("tools/pkg_skeleton/R/drug_repurposing.R")
# Racine applicative capturee UNE fois, au chargement (app.R tourne depuis la
# racine renv). JAMAIS getwd() au moment du tick : RStudio peut deriver.
ts_drive_boot(getwd())

# ── Bloc 04 : R/plotting + plotting SC/spatial (logique pure) ────────────────
# D2 M4-suite (2026-10-25) : le domaine R/plotting ENTIER vit desormais dans
# l'arbre du paquet (tools/pkg_skeleton/R/) — app.R le source() TOUJOURS, aux
# MEMES positions d'ordre (zero changement de comportement) ; seuls les TESTS
# le chargent via load_project_pkg() (cf. test-plotting-pkg-pilot.R).
source("tools/pkg_skeleton/R/palettes.R")
source("tools/pkg_skeleton/R/theme.R")   # PLOT-S1 : resolveur de theme partage (ts_theme)
source("tools/pkg_skeleton/R/gene_scratchpad.R")  # BH-28 : panier transversal de genes (Gene Scratchpad)
source("tools/pkg_skeleton/R/export.R")  # PLOT-S2 : helper d'export unifie (ts_export_plot)
source("tools/pkg_skeleton/R/datatable.R")  # PLOT-S3 : wrapper DT harmonise (ts_datatable)
source("tools/pkg_skeleton/R/complex_heatmap.R")  # PLOT-S4 : coeur ComplexHeatmap unifie (ts_complex_heatmap)
# PLOT-S6 : dimension MINIMALE de device (ts_render_plot_args). OBLIGATOIRE :
# global.R enveloppe renderPlot() et appelle ts_render_plot_args() a CHAQUE
# renderPlot(). Le fichier existait et etait teste (test-plot-dims.R le source
# directement) mais n'etait PAS source ici => « impossible de trouver la
# fonction "ts_render_plot_args" » des le premier plot. Garde :
# tests/testthat/test-app-sourcing.R.
# D2 M4-pilote (2026-10-25) : le fichier demenage dans l'arbre du paquet
# (tools/pkg_skeleton/R/) — app.R continue de le source() ICI, au MEME
# endroit de l'ordre (zero changement de comportement) ; seuls ses TESTS le
# chargent desormais via le paquet (pkgload, cf. test-plotting-pkg-pilot.R).
source("tools/pkg_skeleton/R/plot_dims.R")
# D2 M5 lot 6 (2026-10-25) : sc_plotting.R demenage dans l'arbre du paquet
# (tools/pkg_skeleton/R/) — app.R le source() TOUJOURS, a la MEME position
# d'ordre (zero changement de comportement).
source("tools/pkg_skeleton/R/sc_plotting.R")
# D2 M5 lot 4 (2026-10-25) : spatial_plotting.R demenage dans l'arbre du
# paquet (tools/pkg_skeleton/R/) — app.R le source() TOUJOURS, a la MEME
# position d'ordre (zero changement de comportement).
source("tools/pkg_skeleton/R/spatial_plotting.R")

# ── Bloc 05 : R/sc → paquet (logique pure) ──────────────────────────────────
# D2 M5 lot 6 (2026-10-25) : les 23 fichiers de logique pure du domaine sc
# demenagent dans l'arbre du paquet (tools/pkg_skeleton/R/) — app.R les
# source() TOUJOURS ICI, MEMES positions d'ordre (zero changement de
# comportement). Les deps externes (io_helpers %||%, pathway_helpers,
# plotting, state) et config TS_* sont deja residentes du paquet.
source("tools/pkg_skeleton/R/sc_helpers.R")
source("tools/pkg_skeleton/R/sc_bpcells.R")
source("tools/pkg_skeleton/R/sc_trajectory.R")
source("tools/pkg_skeleton/R/sc_velocity.R")
source("tools/pkg_skeleton/R/sc_communication.R")  # Stage 11 (4D-1) : APRES sc_velocity.R (reutilise velocity_object_fingerprint)
source("tools/pkg_skeleton/R/sc_communication_input.R")  # 4D-3 : entree CellChat depuis 10X/Seurat (APRES sc_communication.R)
source("tools/pkg_skeleton/R/sc_communication_views.R")  # Stage 12 (4D-2) : vues exploratoires, APRES sc_communication.R
source("tools/pkg_skeleton/R/sc_communication_spatial.R")  # V1.x-A (CCC avancée Phase 1) : contexte spatial, APRES sc_communication_views.R
source("tools/pkg_skeleton/R/sc_communication_trajectory.R")  # V1.x-B (CCC avancée Phase 3) : contexte trajectoire/pseudo-temps, APRES sc_communication_spatial.R
source("tools/pkg_skeleton/R/sc_communication_velocity.R")  # V1.x-C (CCC avancée Phase 2) : contexte vélocité, APRES sc_communication_trajectory.R
source("tools/pkg_skeleton/R/sc_communication_velocity_directional.R")  # CCC velocity directional (apres sc_communication_velocity.R)
source("tools/pkg_skeleton/R/sc_communication_perturbation.R")  # V1.x-D (CCC avancée Phase 4) : perturbation IN SILICO du réseau importé, APRES sc_communication_velocity.R
source("tools/pkg_skeleton/R/sc_communication_engine.R")  # Moteur CellChat natif (Path B) : APRES sc_communication_input.R (consomme build_cellchat_input). CellChat est une dependance PARESSeUSE : l'app demarre sans.
source("tools/pkg_skeleton/R/sc_abundance_design.R")  # Stage 13 (4E-0) : validation du design DA (reutilise check_design_confounding)
source("tools/pkg_skeleton/R/sc_abundance_milo.R")  # Stage 14 (4E-1) : Milo, GATED sur le design Stage 13
source("tools/pkg_skeleton/R/sc_abundance_milo_views.R")  # Stage 14 : vues pures du resultat Milo
source("tools/pkg_skeleton/R/sc_abundance_sccoda.R")  # Stage 15 (4E-2) : scCODA, GATED sur le design Stage 13 (reticulate, jamais de repli silencieux)
source("tools/pkg_skeleton/R/sc_abundance_sccoda_views.R")  # Stage 15 : vues pures du resultat scCODA
source("tools/pkg_skeleton/R/sc_abundance_cross_views.R")  # Stage 16 (4E-3) : vues croisées Milo x scCODA, consommatrices pures des deux contrats
source("tools/pkg_skeleton/R/sc_population_rarity.R")  # CCC 9 (question 1) : rareté par population annotée — DESCRIPTIF, aucun graphe (APRES sc_velocity.R : empreinte v2)
source("tools/pkg_skeleton/R/sc_pipeline.R")
source("tools/pkg_skeleton/R/sc_export.R")
source("tools/pkg_skeleton/R/sc_metadata.R")  # Design expérimental (condition/réplicat) — feature 6×10X, audit 2026-09-27 (PUR : aucun symbole Shiny)
source("tools/pkg_skeleton/R/sc_batch_metrics.R")  # Métrique de mélange des batchs (roadmap 4.3) — PUR : aucun symbole Shiny
# M4 (2026-10-26, jalon BIOMENTAT) : moteur doublets & RNA ambiant — scDblFinder,
# erreurs classées sc_qc_error (jamais de repli silencieux, feature 20),
# provenance new_provenance_entry (feature 23). PUR : aucun symbole Shiny ;
# résolu au runtime — les modules sont sourcés bien après. Garde manifeste :
# source littéral top-level (R/.sources_manifest.txt, test-sources-manifest.R).
source("tools/pkg_skeleton/R/sc_qc_doublets.R")

# ── Bloc 06 : paquet (ex-R/bulk, incl. ex-R/sc/sc_multi) (logique pure) ─────
source("tools/pkg_skeleton/R/bulk_helpers.R")
source("tools/pkg_skeleton/R/bulk_provenance.R")  # Bulk V2 M1 : manifeste bulk_obj$provenance (pur, testé)
source("tools/pkg_skeleton/R/bulk_batch_qc.R")    # Bulk V2 M1 : diagnostics batch (pur, contrat gelé)
source("tools/pkg_skeleton/R/batch_correction.R")  # STAT-S1 : correction de batch ComBat-seq (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_batch_metrics.R") # STAT-S1 : métrique de mélange des batchs avant/après ComBat (pur)
source("tools/pkg_skeleton/R/bulk_gsva.R")          # Bulk V2 M2 : scores de voies par échantillon (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_signatures.R")    # Bulk V2 M3 : signatures cellulaires (pur, contrat gelé)
# PLOT-S6b : jeux de genes NATIFS (bulk_gene_set_choices, bulk_load_gene_sets).
# OBLIGATOIRE : mod_bulk_pathways.R appelle bulk_gene_set_choices() a la
# CONSTRUCTION de l'UI => sans cette ligne l'app ne demarre pas du tout
# (« impossible de trouver la fonction "bulk_gene_set_choices" », appele depuis
# hasGroups(choices)). Le fichier etait teste (test-bulk-gene-sets.R le source
# directement) mais absent d'ici. Garde : tests/testthat/test-app-sourcing.R.
source("tools/pkg_skeleton/R/bulk_gene_sets.R")     # PLOT-S6b : jeux de gènes NATIFS (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_wgcna.R")         # Bulk V2 M4 : WGCNA safe-mode (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_survival.R")      # Bulk V2 M5 : survie & clinique (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_survival_glmnet.R") # Pilot C ([sapho] Hidden Gem): Cox pénalisé LASSO/Elastic-Net
source("tools/pkg_skeleton/R/sc_spatial_aucell.R")  # Pilot A ([sapho] Hidden Gem): AUCell SC/Spatial scoring
source("tools/pkg_skeleton/R/bulk_pattern.R")       # STAT-S3 : clustering de profils (kmeans MVP, pur, contrat gelé)
source("tools/pkg_skeleton/R/dose_response.R")      # NEW-1 : dose-réponse / time-course (drc, pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_multi.R")         # MD-1 : conteneur bulk_datasets & jeux nommés (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_multi_compare.R") # MD-2 : comparaison multi-jeux (pur, contrat gelé §10)
source("tools/pkg_skeleton/R/bulk_merge.R")         # NEW-2 : fusion de jeux bulk (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_network.R")       # NEW-3 : interactome local Reactome + PCSF (pur, contrat gelé)
source("tools/pkg_skeleton/R/sc_multi.R")             # MD-4 : conteneur sc_datasets & double jeu SC (pur, contrat gelé)
source("tools/pkg_skeleton/R/bulk_report_engine.R")
source("tools/pkg_skeleton/R/bulk_import_engine.R")
source("tools/pkg_skeleton/R/bulk_dtu.R")
source("tools/pkg_skeleton/R/bulk_meta_analysis.R")
source("tools/pkg_skeleton/R/bulk_mnar_de.R")
source("tools/pkg_skeleton/R/bulk_multiblock.R")
source("tools/pkg_skeleton/R/cohort_attrition.R")
source("tools/pkg_skeleton/R/spatial_hd_ingest.R")

# ── Bloc 07 : R/spatial → paquet (logique pure) ─────────────────────────────
# D2 M5 lot 4 (2026-10-25) : les 11 fichiers du domaine spatial vivent dans
# l'arbre du paquet (tools/pkg_skeleton/R/) — app.R le source() TOUJOURS, aux
# MEMES positions d'ordre (manifeste 67-77 : l'entree suit le chemin). Le
# fournisseur manquant rdata_io.R (4 symboles rdata_* ; D2 M5 lot 5 : il vit
# lui aussi dans tools/pkg_skeleton/R/) reste source() au Bloc 03 et
# globalement par les tests (pattern dual-load,
# docs/audits/d2_spatial_cartography.md). spatial_plotting.R est source au
# Bloc 04, sa position historique.
# SPMV-1 (2026-11-02) : composant unique de validation des colonnes de
# métadonnées Spatial — fiche docs/proposals/SPATIAL_META_COL_VALIDATION_PROPOSAL.md
# §4a/§4d ; consommé par mod_spatial_deconv_reference.R (fenêtre muette 2-200 +
# fallback silencieux « else cols » supprimés, §4c). Le composant VALIDE et
# EXPLIQUE, il ne transforme aucune donnée. (+1, pin test-app-sourcing 163 -> 164.)
source("tools/pkg_skeleton/R/spatial_meta_col_validation.R")
source("tools/pkg_skeleton/R/spatial_async.R")
source("tools/pkg_skeleton/R/spatial_io.R")
source("tools/pkg_skeleton/R/spatial_multi.R")
source("tools/pkg_skeleton/R/spatial_reference.R")
source("tools/pkg_skeleton/R/spatial_niche.R")
source("tools/pkg_skeleton/R/spatial_phenotype_transfer.R")
source("tools/pkg_skeleton/R/spatial_bin_lasso.R")
source("tools/pkg_skeleton/R/cross_omics_marsilea_heatmap.R")
source("tools/pkg_skeleton/R/cross_omics_ai_views.R")
source("tools/pkg_skeleton/R/reproducible_code_drawer.R")
source("tools/pkg_skeleton/R/plotomics_widgets.R")
source("tools/pkg_skeleton/R/multiomics_enrichment.R")
source("tools/pkg_skeleton/R/sc_scrapper_fast.R")
source("tools/pkg_skeleton/R/sc_duckdb_query.R")
source("tools/pkg_skeleton/R/sc_stier_views.R")
source("tools/pkg_skeleton/R/sc_stier_ext.R")
source("tools/pkg_skeleton/R/sc_stier_wave1b.R")
source("tools/pkg_skeleton/R/mcp_typed_otel.R")
source("tools/pkg_skeleton/R/brand_ggiraph.R")
source("tools/pkg_skeleton/R/generic_omics_t9.R")
source("tools/pkg_skeleton/R/lipidomics_core.R")
source("tools/pkg_skeleton/R/proteomics_qc_stats.R")
source("tools/pkg_skeleton/R/perseus_gnps_views.R")
source("tools/pkg_skeleton/R/bulk_pca_glimma.R")
source("tools/pkg_skeleton/R/bulk_stier_ext.R")
source("tools/pkg_skeleton/R/export_supp_table_s1.R")
source("tools/pkg_skeleton/R/reviewer_dossier.R")
source("tools/pkg_skeleton/R/repro_capsule.R")
source("tools/pkg_skeleton/R/figure_studio.R")
source("tools/pkg_skeleton/R/linked_brushing.R")
source("tools/pkg_skeleton/R/multitrack_dotplot.R")
source("tools/pkg_skeleton/R/spatial_dual_scale.R")
source("tools/pkg_skeleton/R/meta_analysis_plots.R")
source("tools/pkg_skeleton/R/network_layouts_explorer.R")
source("tools/pkg_skeleton/R/raincloud_ridgeline.R")
source("tools/pkg_skeleton/R/cross_omics_flow_chord.R")
source("tools/pkg_skeleton/R/effect_size_narrated.R")
source("tools/pkg_skeleton/R/export_bio_standards.R")
source("tools/pkg_skeleton/R/spatial_stats.R")
source("tools/pkg_skeleton/R/spatial_deconv_prep.R")
source("tools/pkg_skeleton/R/spatial_deconv_tasks.R")
source("tools/pkg_skeleton/R/spatial_export.R")
source("tools/pkg_skeleton/R/spatial_report.R")
source("tools/pkg_skeleton/R/spatial_roi_de.R")
source("tools/pkg_skeleton/R/spatial_banksy.R")
source("tools/pkg_skeleton/R/spatial_milo.R")
source("tools/pkg_skeleton/R/spatial_views_ext.R")
source("tools/pkg_skeleton/R/spatial_stier_core.R")
source("tools/pkg_skeleton/R/spatial_stier_ext.R")
source("tools/pkg_skeleton/R/spatial_stier_wave1b.R")

# ── Bloc 08 : R/reports → paquet (compilateur consolidé) ─────────────────────
# 4F / Stage 17 — COMPILATEUR d'etat + de provenance ; APRES tous les domaines
# (reutilise les gardes assert_*, les empreintes v2, sc_r_script_text et les
# vues croisées pures). D2 M5 lot 2 : les 4 fichiers vivent dans l'arbre du
# paquet (tools/pkg_skeleton/R/) — app.R le source() TOUJOURS, aux MEMES
# positions d'ordre (manifeste 77-80 : l'entree suit le chemin).
source("tools/pkg_skeleton/R/report_collector.R")
source("tools/pkg_skeleton/R/report_validator.R")
source("tools/pkg_skeleton/R/report_render.R")
source("tools/pkg_skeleton/R/report_bundle.R")

# ── Bloc 09 : modules/import (Shiny : UI + reactive glue) ────────────────────
source("modules/import/mod_rdata_picker.R")  # composant mutualise .rda/.RData
source("modules/import/mod_dataset_dirs_options.R")  # dossiers datasets enregistres (Bulk/SC/Spatial)
source("modules/import/mod_import_sc.R")
source("modules/import/mod_import_bulk.R")
source("modules/import/mod_import_spatial.R")
source("modules/import/mod_geo.R")

# ── Bloc 10 : modules/sc ─────────────────────────────────────────────────────
source("modules/sc/mod_sc_pipeline.R")
source("modules/sc/mod_sc_qc.R")  # BK-82 : rapport QC multi-échantillons standardisé
source("modules/sc/mod_sc_metadata.R")  # 0.5 Métadonnées — design condition/réplicat (feature 6×10X, audit 2026-09-27)
source("modules/sc/mod_sc_annotation_export.R")  # M3 : route d'export drive (métadonnées cellules SC)
source("modules/sc/mod_sc_annotation.R")
source("modules/sc/mod_sc_rarity.R")  # CCC 9 (Q1) : onglet « Rareté par population » (descriptif)
source("modules/sc/mod_sc_viz_export.R")  # M3 : route d'export drive (coordonnées 2D SC)
source("modules/sc/mod_sc_viz.R")
source("modules/sc/mod_sc_markers_export.R")  # S2c : route d'export drive (table marqueurs)
source("modules/sc/mod_sc_markers.R")
source("modules/sc/mod_sc_pseudobulk.R")
source("modules/sc/mod_sc_corr.R")
source("modules/sc/mod_sc_pathways_export.R")  # S2c : route d'export drive (table d'enrichissement SC)
source("modules/sc/mod_sc_pathways.R")
source("modules/sc/mod_sc_trajectory_export.R")  # M3 : route d'export drive (pseudotemps trajectoire SC)
source("modules/sc/mod_sc_trajectory.R")
source("modules/sc/mod_sc_velocity.R")
source("modules/sc/mod_sc_communication.R")
source("modules/sc/mod_sc_communication_spatial.R")  # V1.x-A : onglet « Contexte spatial » du panneau Communication
source("modules/sc/mod_sc_communication_trajectory.R")  # V1.x-B : onglet « Contexte trajectoire » du panneau Communication
source("modules/sc/mod_sc_communication_velocity.R")  # V1.x-C : onglet « Contexte vélocité » du panneau Communication
source("modules/sc/mod_sc_communication_perturbation.R")  # V1.x-D : onglet « Perturbation (in silico) » du panneau Communication
source("modules/sc/mod_sc_communication_nichenet.R")      # H-12 : NicheNet (activite ligand -> cible)
source("modules/sc/mod_sc_da_design.R")
source("modules/sc/mod_sc_da_milo.R")  # Stage 14 (4E-1) : orchestration Milo (consomme le design 8c)
source("modules/sc/mod_sc_da_sccoda.R")  # Stage 15 (4E-2) : orchestration scCODA (consomme le design 8c)
source("modules/sc/mod_sc_da_cross.R")  # Stage 16 (4E-3) : vues croisées (consomme 8d + 8e, aucun calcul)
source("modules/sc/mod_sc_report_consolidated.R")  # Stage 17 (4F) : rapport consolidé (compile l'état partagé, aucun calcul)
source("modules/sc/mod_sc_datasets.R")  # MD-4 : gestion du conteneur sc_datasets (double jeu SC)
source("modules/sc/mod_sc_mapping.R")
source("modules/sc/mod_sc.R")

# ── Bloc 11 : modules/bulk + modules/bulk_de (déplié) ────────────────────────
source("modules/bulk/mod_bulk_mapping.R")
source("modules/bulk/mod_bulk_filter_export.R")  # Slice 2.3 : route d'export drive (matrice VST)
source("modules/bulk/mod_bulk_filter.R")
# M2 (plan D2, 2026-10-24) : l'ancienne boucle de sourcing du dossier
# modules/bulk_de est DÉPLIÉE ci-dessous en 10 source() explicites. L'ordre
# (LC_COLLATE=C) est celui du manifeste R/.sources_manifest.txt — le tri
# alphabétique implicite de la boucle disparaît comme variable cachée.
source("modules/bulk_de/mod_bulk_de.R")
source("modules/bulk_de/mod_bulk_de_engine.R")
source("modules/bulk_de/mod_bulk_de_export.R")
source("modules/bulk_de/mod_bulk_de_multimethod.R")
source("modules/bulk_de/mod_bulk_de_pairwise.R")
source("modules/bulk_de/mod_bulk_de_run.R")
source("modules/bulk_de/mod_bulk_de_summary.R")
source("modules/bulk_de/mod_bulk_de_ui.R")
source("modules/bulk_de/mod_bulk_de_venn.R")
source("modules/bulk_de/mod_bulk_de_viz.R")
source("modules/bulk_de/mod_biostat_tree.R")  # M3 BIOSTAT O27 : accordéon latéral Bulk DE + miroir lecture SC (contrat BIOSTAT_DECISION_CONTRACT.md §8 row M3)
source("modules/bulk/mod_bulk_pathways_export.R")  # S2c : route d'export drive (table d'enrichissement)
source("modules/bulk/mod_bulk_pathways.R")
source("modules/bulk/mod_bulk_signatures_export.R")  # Slice 2.3 : route d'export drive (scores de signatures)
source("modules/bulk/mod_bulk_signatures.R")  # Bulk V2 M3 : signatures cellulaires
source("modules/bulk/mod_bulk_wgcna_export.R")  # Slice 4 : route d'export drive (gènes -> modules WGCNA)
source("modules/bulk/mod_bulk_wgcna.R")       # Bulk V2 M4 : WGCNA safe-mode
source("modules/bulk/mod_bulk_survival.R")    # Bulk V2 M5 : survie & clinique
source("modules/bulk/mod_bulk_pattern_export.R")  # Slice 2.3 : route d'export drive (clusters de profils)
source("modules/bulk/mod_bulk_pattern.R")     # STAT-S3 : clustering de profils (kmeans MVP)
source("modules/bulk/mod_bulk_dose_response.R")  # NEW-1 : dose-réponse / time-course (drc)
source("modules/bulk/mod_bulk_datasets.R")    # MD-1 : gestion du conteneur bulk_datasets
source("modules/bulk/mod_bulk_multi.R")       # MD-2 : comparaison multi-jeux
source("modules/bulk/mod_bulk_merge.R")       # NEW-2 : fusion de jeux bulk
source("modules/bulk/mod_bulk_network_export.R")  # Slice 2.3 : route d'export drive (noeuds PCSF)
source("modules/bulk/mod_bulk_network.R")     # NEW-3 : réseau PCSF / interactome
source("modules/bulk/mod_bulk_report.R")
source("modules/bulk/mod_bulk.R")

# ── Bloc 12 : modules/spatial ────────────────────────────────────────────────
source("modules/spatial/mod_spatial_qc.R")
source("modules/spatial/mod_spatial_cluster.R")
source("modules/spatial/mod_spatial_viz_roi.R")
source("modules/spatial/mod_spatial_viz.R")
source("modules/spatial/mod_spatial_multi.R")
source("modules/spatial/mod_spatial_niche.R")
source("modules/spatial/mod_spatial_lr.R")
source("modules/spatial/mod_spatial_transfer.R")
source("modules/spatial/deconv/mod_spatial_deconv_ui.R")
source("modules/spatial/deconv/mod_spatial_deconv_reference.R")
source("modules/spatial/deconv/mod_spatial_deconv_refviz.R")
source("modules/spatial/deconv/mod_spatial_deconv_outputs.R")
source("modules/spatial/deconv/mod_spatial_deconv.R")
source("modules/spatial/mod_spatial_pipeline.R")
source("modules/spatial/mod_spatial_export.R")
source("modules/spatial/mod_spatial_report.R")
source("modules/spatial/mod_spatial.R")

# ── Bloc 13 : modules/session (persistance de session) ───────────────────────
# ASR-3 (O29, SESSION_CHECKPOINT_RESTORE_CONTRACT.md §4/§5/§8 row ASR-3) : la
# surface UI des checkpoints de session — toggle opt-in (OFF par défaut),
# bannière de reprise (rend le payload du plan ASR-2, jamais un recalcul),
# ligne d'état. Module dédié : app.R n'est jamais sourcé par la suite
# (convention test-app-sourcing.R), le module est la surface testServer-
# testable (tests/testthat/test-asr3-ui.R) ; app.R n'en fait que le MONTAGE
# (sidebar + header= + server) et n'appelle jamais le moteur directement.
source("modules/session/mod_session_checkpoint.R")
# N4 biomentat-tour (satellites slice S6, mission A, 2026-11-04) : surface UI de
# la visite guidée — mod_tour_ui dans la sidebar (voisin de help_btn),
# mod_tour_server en fin de server(). Consomme le registre PUR
# tour_registry.R (Bloc 03) VERBATIM — aucun id fabriqué par le module ;
# skippable, first-run localStorage (clé TS_TOUR_STORAGE_KEY, côté navigateur,
# JAMAIS une écriture disque app), easyClose=FALSE (aucune sortie silencieuse).
source("modules/session/mod_tour.R")
# W8.2b: Opt-in Bio AI Assistant module (OFF by default, zero network calls until enabled).
source("modules/session/mod_bio_ai.R")
# Track 2b Slice 1: Cross-Omics Hub (Guided Tree, Concordance, Bundle, UpSet, Alluvial).
source("modules/session/mod_cross_omics_hub.R")
source("modules/session/mod_study_cart.R")
# Track 2b Slice 3: PiP Global Palette & Didactic Help Guide.
source("modules/session/mod_palette_pip.R")
source("modules/session/mod_help_guide.R")
source("modules/session/mod_status_ram.R")
# Track 2b Slice 5 (Final): Drive Control & Session Save/Load I/O.
source("modules/session/mod_drive_control.R")
source("modules/session/mod_session_io.R")
source("modules/session/mod_tabset_dedup.R")
# P1.1 (Pilier #5) : Shell adaptatif 3-Personas (Option X)
source("modules/session/mod_persona_shell.R")
# P1.2 (Pilier #3) : Pre-Sequencing Clinic (0 dep renv.lock)
source("modules/session/mod_preseq_clinic.R")
# P2.1 (Pilier #4) : In-Silico Perturbation & Drug Repurposing UI/server
source("modules/session/mod_drug_repurposing.R")







# --- UI ---

ui_static <- page_navbar(

  # LOT 4A (V1.x UX): explicit id so import modules can jump natively
  # (nav_select) to the analysis tabs that host the ID-mapping panels.
  id = "main_nav",
  selected = "tab_import_sc",

  # SPATIAL-SIDEBAR-A (proposal 2026-11-14, docs/proposals/ — option A
  # « quick win CSS ») : SEUL le pane Spatial devient fillable (fillable
  # accepte un vecteur de values — vérifié empiriquement : le pane
  # tab_spatial reçoit html-fill-item/html-fill-container, les autres
  # panes restent des tab-pane ordinaires). Le layout_sidebar du module
  # hérite d'une hauteur DÉFINIE → l'overflow:auto natif de bslib
  # (components/scss/sidebar.scss:104-106, `.bslib-sidebar-layout >
  # .sidebar { overflow: auto }`) s'engage et la sidebar devient une
  # région de scroll INDÉPENDANTE : plus de « sensation de scroll
  # infini » (double scroll sidebar DANS page) remontée par l'opérateur.
  # Garde-fou proposal : AUCUN id de contrôle renommé → allowlist drive
  # + pins intacts (l'option B, split V1.x, reste la cure structurelle
  # longue et TOUCHE les ids).
  #
  # DEMANDE OPÉRATEUR (2026-11-22, « spread les 2 choses ») : étendre le
  # fill aux 3 workflows — l'opérateur valide le comportement Spatial
  # (sidebar scrollable indépendamment + side-head sticky + poignée de
  # resize utile) et demande le même modèle sur Single-Cell et Bulk. Les
  # trois modules retournent layout_sidebar en enfant UNIQUE de leur
  # nav_panel (BULK-7 : jamais de tagList) → la chaîne fill est respectée.
  #
  # RÉVISION OPÉRATEUR (2026-11-29) : le fill sur tab_sc/tab_bulk est
  # RÉVOQUÉ. Mesuré au DOM : il verrouille chaque card de résultats à la
  # hauteur viewport et multiplie les régions de scroll imbriquées (header
  # du navset 137/215 px + card-body QC 126/239 px + plot), jugées « UX
  # Flaw » par l'opérateur (sélection DOM « Bulk RNA-seq Results »). Bulk
  # redevient un pane à croissance naturelle : la PAGE porte le scroll
  # unique, les cards grandissent avec leur contenu, plus aucune
  # scrollbar interne. Spatial CONSERVE son fill validé (sidebar à scroll
  # indépendant + head sticky + poignée de resize).
  #
  # RÉVISION 2 OPÉRATEUR (2026-11-29, « single cell ui is broken ») : le
  # fill de tab_sc est RÉTABLI. Mesuré au DOM sans fill : la sidebar SC en
  # mode « spécialisé » affiche volontairement les 5 panneaux du groupe
  # Préparation (~4 000 px, mod_sc.R:.sc_wf_mode_css — 0_autopipeline et
  # 0_mapping doivent rester atteignables) ; la grille du layout_sidebar
  # étire alors la colonne principale à la hauteur de la sidebar → vide
  # de ~3 200 px sous la card Graphiques (mesuré : sidebar 4 147 px,
  # card-body 4 748 px, contenu réel 793 px). Le fill est la seule mise
  # en page cohérente pour ce module sidebar+étapes : hauteur verrouillée
  # au viewport, sidebar à scroll interne (comportement déjà validé par
  # l'opérateur), colonne principale qui remplit sans vide. Bulk reste
  # sans fill (page scroll unique, validé).
  fillable = c("tab_spatial", "tab_sc"),

  title = paste0("Biomentat ", if (exists("BIOMENTAT_VERSION")) BIOMENTAT_VERSION else "v1.7.0"),
  
  theme = my_theme,

  # ── i18n (Phase 1): client-side translation shim ──────────────────────────
  # MUST appear exactly once in the UI. Injects the JS handler that
  # re-translates all STATIC labels (i18n$t() calls inside *_ui() functions)
  # in-browser when the server calls shiny.i18n::update_lang() — no page
  # reload, no UI rebuild.
  # FIX: injected via `header=` — page_navbar() strictly validates its `...`
  # children (nav_panel/nav_menu/nav_spacer only); a raw usei18n() fragment
  # among them aborts UI build with "Navigation containers expect a
  # collection of nav_panel()s".
  # FIX 2 (.usei18n_fixed, global.R): stock usei18n() lets htmltools
  # entity-escape the embedded translation dict ("&" -> "&amp;"), so every
  # key containing & ' " < > silently failed client-side lookup. The wrapper
  # re-renders the dict <script> as raw HTML.
  #
  # The DRIVE LIVE CONTROL badge rides in the SAME `header=` slot, for the same
  # reason: it is not a nav_panel(). The slot is shared with the i18n shim via
  # a tagList so neither can displace the other when one of them is absent.
  # `uiOutput()` yields an EMPTY container when renderUI() returns NULL, and it
  # is `display:contents`-free: it is a zero-height span until the badge shows,
  # so the layout is byte-identical to before when the protocol is off.
  header = tagList(
    if (I18N_AVAILABLE) .usei18n_fixed(i18n),
    # BULK-9 (fix 2026-11-06) : useShinyjs() appelé UNE fois au niveau page —
    # il a été retiré de mod_bulk_ui pour que layout_sidebar soit l'enfant
    # unique du nav_panel bulk (chaîne fill bslib intacte). shinyjs::useShinyjs
    # est un singleton : les appels restants dans mod_sc/mod_import_bulk sont
    # dédupliqués, cet appel garantit l'initialisation avant tout module.
    shinyjs::useShinyjs(),
    # R-3bis (fix 2026-11-06, cause racine mesurée live + shiny.trace) : les DT
    # ne rendent JAMAIS leur payload quand leur conteneur est écrasé (h=0) :
    # datatables-binding 0.34 garde la valeur (`instance.data = data; return`)
    # dès que offsetWidth OU offsetHeight vaut 0, et ne la rejoue QUE sur un
    # resize ultérieur — qui ne vient jamais si la taille reste 0. Mesuré dans
    # les sous-onglets DE : le card-header du navset (21 onglets repliés dans
    # ~545px) consomme 457px, laissant ~53px au tab-content, et la DT
    # (flex 1 1 400px, min-height 0) s'écrase à h=0 — 53/53 DT sans payload.
    # Le correctif (validé live : DT Up/Down dessinée avec ses données) garantit
    # une hauteur minimale aux DT fill-items : la passe de la garde réussit,
    # le card reprend sa hauteur au contenu, et le retry « empoisonné pendant
    # cachée → visible » fonctionne (instance.data survit à la suspension).
    tags$style(HTML(".html-fill-container > .html-fill-item.datatables { min-height: 120px !important; }")),
    # FIX 2026-11-08 (feedback opérateur : bande vide sous la navbar).
    # Cause racine MESURÉE sur le DOM réel (rendu headless de app.R, probe
    # QC/_ui_dom_probe.html) : <main class="bslib-page-main bslib-gap-spacing
    # html-fill-item html-fill-container"> empile comme flex-items la div
    # i18n-state (visibility:hidden), les 3 uiOutput header vides
    # (drive_badge / drive_not_selected_note / session_ckpt-restore_banner)
    # et le tab-content — 5 items, soit 4 gaps × 1rem (--bslib-mb-spacer)
    # = ~4rem de bande morte sous la navbar sur TOUS les onglets. Le gap:0
    # ciblé ici ne touche QUE le main de la page (les layout_sidebar/cards
    # internes gardent leur espacement propre) ; quand la bannière ASR ou le
    # badge drive rendent un contenu réel, celui-ci reste visible, simplement
    # sans espace réservé au-dessus du tab-content.
    tags$style(HTML("main.bslib-page-main.bslib-gap-spacing { gap: 0; }")),
    # Harmonised Import dataset discovery table (.ts-ds-table) & collapsible
    # helpers (.ts-import-details) — structured 4-column table without horizontal
    # scrollbar, matching the Spatial layout across SC, Bulk, Spatial, and GEO.
    tags$style(HTML(paste0(
      ".ts-ds-table { table-layout: fixed; width: 100%; margin-bottom: 0; font-size: 0.875rem; } ",
      ".ts-ds-table th, .ts-ds-table td { word-break: break-word; overflow-wrap: anywhere; vertical-align: middle; padding: 0.45rem 0.5rem; } ",
      ".ts-ds-table .ts-ds-col-chk { width: 36px; text-align: center; } ",
      ".ts-ds-table .ts-ds-col-chk .form-group, ",
      ".ts-ds-table .ts-ds-col-chk .checkbox, ",
      ".ts-ds-table .ts-ds-col-chk .form-check { margin: 0; padding: 0; display: flex; justify-content: center; } ",
      ".ts-ds-table .ts-ds-col-format { width: 18%; } ",
      ".ts-ds-table .ts-ds-col-status { width: 26%; } ",
      ".ts-ds-table .ts-ds-col-action { width: 112px; text-align: right; white-space: nowrap; } ",
      ".ts-ds-meta { font-size: 0.78rem; color: var(--bs-secondary-color); line-height: 1.3; margin-top: 2px; } ",
      ".ts-ds-reason { font-size: 0.76rem; color: var(--bs-danger-text-emphasis, #842029); margin-top: 2px; line-height: 1.25; } ",
      "details.ts-import-details { margin: 4px 0 8px 0; } ",
      "details.ts-import-details > summary { cursor: pointer; font-size: 0.82rem; color: var(--bs-secondary-color); user-select: none; margin-bottom: 4px; } ",
      ".ts-import-log-pre pre.shiny-text-output { max-height: 180px; overflow-y: auto; white-space: pre-wrap; margin-bottom: 0; } ",
      "/* UX-01: compact navbar & value-box word-wrap protection */ ",
      ".navbar { min-height: 40px !important; padding-top: 0.18rem !important; padding-bottom: 0.18rem !important; } ",
      ".navbar .navbar-brand { font-size: 0.95rem !important; padding-top: 0.1rem !important; padding-bottom: 0.1rem !important; margin-right: 0.65rem !important; white-space: nowrap !important; } ",
      ".navbar .nav-link, .navbar .dropdown-toggle { padding-top: 0.25rem !important; padding-bottom: 0.25rem !important; padding-left: 0.5rem !important; padding-right: 0.5rem !important; font-size: 0.86rem !important; white-space: nowrap !important; } ",
      ".bslib-value-box .value-box-value, .bslib-value-box .value-box-title { min-width: 110px; word-break: normal !important; overflow-wrap: normal !important; } ",
      "@media (max-width: 1280px) { ",
      "  .navbar .navbar-nav { flex-wrap: nowrap !important; } ",
      "  .navbar .nav-link, .navbar .dropdown-toggle { padding-left: 0.4rem !important; padding-right: 0.4rem !important; font-size: 0.82rem !important; white-space: nowrap !important; } ",
      "  .navbar .navbar-brand { font-size: 0.9rem !important; margin-right: 0.45rem !important; } ",
      "} ",
      "/* UX-08: keep notification toasts above Study Cart dock pill */ ",
      "#shiny-notification-panel { bottom: 58px !important; } ",
      "/* UX-20: keep System sidebar text clear of collapse chevron */ ",
      ".bslib-sidebar-layout > .sidebar > .sidebar-content { padding-right: 2rem !important; } ",
      "/* UX-21: Bulk sidebar independent sticky scrollbar without locking main Bulk cards (fillable stays SC+Spatial) */ ",
      ".tab-pane[data-value='tab_bulk'] > .bslib-sidebar-layout > aside.sidebar { position: sticky; top: 0; max-height: calc(100vh - 64px); overflow-y: auto; align-self: start; } ",
      "/* UX-15: compact dense tab bars so primary tabs stay concise */ ",
      "#conc_modal_tabs .nav-link { padding: 0.3rem 0.6rem; font-size: 0.82rem; } ",
      "#conc_modal_tabs { gap: 4px; flex-wrap: wrap; } ",
      "/* UX-18: horizontal gap on inline radio options */ ",
      ".shiny-input-radiogroup .radio-inline, .shiny-input-radiogroup .form-check-inline { margin-right: 1rem; }"
    ))),
    # UX-01: auto-collapse global System sidebar once on narrow viewports (<1280px)
    tags$script(HTML(
      "(function(){
        var collapsedOnce = false;
        function maybeCollapseSys(){
          if (window.innerWidth < 1280 && !collapsedOnce) {
            var btn = document.querySelector('button.collapse-toggle[aria-controls=\"sys_sidebar\"][aria-expanded=\"true\"], .bslib-page-navbar > .bslib-sidebar-layout > button.collapse-toggle[aria-expanded=\"true\"]');
            if (btn) { btn.click(); collapsedOnce = true; }
          }
        }
        document.addEventListener('DOMContentLoaded', function(){ setTimeout(maybeCollapseSys, 300); });
        window.addEventListener('resize', function(){
          if (window.innerWidth >= 1280) { collapsedOnce = false; }
          else { maybeCollapseSys(); }
        });
      })();"
    )),
    # Chantier 6 : auto-expire 15 s des notifications persistantes. Les 411
    # sites showNotification restent INTACTS — le timer client clique le bouton
    # close des persistantes (elles en ont une) ; les auto-expirantes (duration
    # fixée) se ferment seules avant les 15 s et n'ont rien à faire. Une
    # notification expirée d'elle-même est déjà partie : double fermeture
    # inoffensive.
    tags$script(HTML(
      "(function(){
        var TTL = 15000;
        setInterval(function(){
          var panel = document.getElementById('shiny-notification-panel');
          if (!panel) return;
          var now = Date.now();
          panel.querySelectorAll('.shiny-notification').forEach(function(n){
            if (!n.dataset.tsSeen) { n.dataset.tsSeen = String(now); return; }
            if (now - parseInt(n.dataset.tsSeen, 10) >= TTL) {
              var btn = n.querySelector('.shiny-notification-close');
              if (btn) btn.click();
            }
          });
        }, 1000);
      })();")),
    # W1.2 #3b : close open nav_menu Bootstrap dropdowns on Escape or outside click.
    tags$head(tags$script(HTML(
      "(function(){
        function closeOpenNavDropdowns(){
          document.querySelectorAll('.nav-item.dropdown [data-bs-toggle=\"dropdown\"][aria-expanded=\"true\"], .nav-item.dropdown .dropdown-toggle.show').forEach(function(toggle){
            try {
              if (window.bootstrap && window.bootstrap.Dropdown) {
                var inst = window.bootstrap.Dropdown.getInstance(toggle) || window.bootstrap.Dropdown.getOrCreateInstance(toggle);
                if (inst && typeof inst.hide === 'function') inst.hide();
              }
            } catch (e) {}
            toggle.classList.remove('show');
            toggle.setAttribute('aria-expanded', 'false');
          });
          document.querySelectorAll('.nav-item.dropdown .dropdown-menu.show').forEach(function(menu){
            menu.classList.remove('show');
          });
        }
        document.addEventListener('keydown', function(e){
          if (e.key === 'Escape' || e.key === 'Esc') closeOpenNavDropdowns();
        });
        document.addEventListener('click', function(e){
          if (e.target && typeof e.target.closest === 'function' && e.target.closest('.nav-item.dropdown')) return;
          closeOpenNavDropdowns();
        });
      })();"
    ))),
    tags$head(tags$script(src = "js/biomentat_shortcuts.js")),
    # P1.1 (Pilier #5) : Guided 5-step stepper + Reviewer banner outside nav_panel() (BULK-9 safe)
    mod_persona_header_ui(i18n),
    uiOutput("drive_badge"),
    # Chantier 6 (2026-11-08) : bannière last-wins multi-onglets — quand le
    # protocole drive vit mais que CETTE page n'est pas la session nommée par
    # ready.json (le dernier onglet booté gagne), l'opérateur doit savoir que
    # ses scénarios/inputs partent ailleurs. Passive, muette, jamais bloquante
    # : une ligne muted, aucun bouton.
    uiOutput("drive_not_selected_note"),
    # ASR-3 (O29) : bannière de reprise de session — même discipline que le
    # badge ci-dessus : renderUI() NULL (toggle OFF, aucun checkpoint validé,
    # offre refusée ou purgée) => conteneur vide, empreinte nulle, layout
    # inchangé (précédent app.R:341-346). Non intrusive, jamais d'injection
    # silencieuse : deux boutons explicites (Reprendre / Continuer sans).
    mod_session_checkpoint_banner_ui("session_ckpt")
  ),
  
  
  
  # Sidebar global pour infos système
  
  sidebar = sidebar(
    id = "sys_sidebar",
    title = i18n$t("Système"),
    
    width = 270,
    
    # ── Top Compact Status Bar (Language · RAM · Notifications) ────────────────
    # ── i18n (Phase 1): language selector ────────────────────────────────────
    # VALUES ("fr"/"en") are the contract — server logic keys off them.
    # DISPLAY names are endonyms (each language in its own name) and are
    # deliberately NEVER translated. Hidden entirely if shiny.i18n is absent.
    if (I18N_AVAILABLE) {
      # FIX 2026-11-29 (gate visuel Wave 1) : l'endonyme « Français » arrivait
      # au DOM en texte échappé « Fran<U+00E7>ais ». Causé par shiny::sourceUTF8
      # → parse(encoding="unknown") : la résolution de \u00e7 dépend du contexte
      # de PARSE (pas de la locale d'exécution) et matérialise le texte
      # d'échappement R. intToUtf8() construit la chaîne À L'EXÉCUTION en
      # UTF-8 propre, insensible au mode de parse.
      .lang_fr <- paste0("Fran", intToUtf8(0xE7), "ais")  # « Français »
      selectInput("selected_lang", label = i18n$t("Langue"),
                  choices = setNames(c("en", "fr"), c("English", .lang_fr)),
                  selected = I18N_DEFAULT_LANG, width = "100%")
    } else NULL,
    # P1.1 (Pilier #5) : compact persona switcher (Guided / Expert / Reviewer)
    mod_persona_switcher_ui(i18n),

    div(
      class = "p-2 rounded border bg-body-tertiary mb-2",
      div(
        class = "d-flex justify-content-between align-items-center mb-1",
        span(class = "small fw-bold", i18n$t("Mémoire Utilisée")),
        span(class = "small text-muted", textOutput("mem_usage", inline = TRUE))
      ),
      actionButton("gc_btn", i18n$t("🧹 Nettoyer RAM"),
                   class = "btn-xs btn-outline-secondary w-100"),
      # ── Chantier 6 (fix 2026-11-08) : lifecycle des notifications ─────────
      actionButton("clear_notifications",
                   label = i18n$t("🧹 Tout effacer les notifications"),
                   class = "btn btn-outline-secondary btn-xs w-100 mt-1",
                   onclick = paste(
                     "document.querySelectorAll",
                     "('#shiny-notification-panel .shiny-notification-close')",
                     ".forEach(function(b){b.click()});", sep = ""))
    ),

    # ── Accordion sections (Session & Objets open by default) ────────────────
    {
      .sys_panels <- list(
        bslib::accordion_panel(
          title = i18n$t("📦 Session & Objets"),
          value = "session_objects",
          h6(i18n$t("Objets Chargés"), class = "small fw-bold text-uppercase text-muted mb-1"),
          uiOutput("global_status_panel"),
          hr(class = "my-2"),
          h6(i18n$t("Session"), class = "small fw-bold text-uppercase text-muted mb-1"),
          downloadButton("save_session_btn", i18n$t("💾 Sauvegarder Session"),
                         class = "btn-sm btn-outline-primary w-100"),
          # Lane 3 (2026-11-14) : poids estimé du snapshot AVANT écriture
          div(class = "small text-muted mt-1", textOutput("save_session_weight")),
          fileInput("load_session_file", i18n$t("📂 Charger Session (.rds)"),
                    accept = c(".rds", ".rda", ".RData"), width = "100%",
                    buttonLabel = i18n$t("Parcourir..."),
                    placeholder = .tr_plain("Choisir .rds")),
          div(class = "small text-muted", style = "font-size:0.75rem;",
              i18n$t("La sauvegarde capture l'ensemble des données chargées (Single-Cell, Bulk, Spatial) —"),
              " ",
              i18n$t("elle est déclenchée uniquement par ce bouton, jamais automatiquement. Pour le Spatial,"),
              " ",
              i18n$t("seul le \"sketch\" (échantillon RAM) est garanti portable : les données BPCells sur"),
              " ",
              i18n$t("disque doivent rester disponibles au même chemin pour relancer clustering/deconvolution.")),
          # P3-ÉTAPE 1 : « Purger » = l'INVERSE du « Charger »
          actionButton("purge_data_btn", i18n$t("\U0001F9F9 Purger les donn\u00e9es charg\u00e9es"),
                       class = "btn-sm btn-outline-danger w-100 mt-2"),
          div(class = "small text-muted", style = "font-size:0.75rem; margin-top:2px;",
              i18n$t("L'inverse du chargement : efface les jeux et les résultats dérivés — les réglages (RAM, checkpoints, langue) sont conservés."))
        ),
        bslib::accordion_panel(
          title = i18n$t("⚙️ Paramètres & Workflow"),
          value = "params_workflow",
          # P1-ÉTAPE 3 : mode d'affichage du workflow latéral
          div(class = "small text-muted", style = "font-size:0.75rem;",
              i18n$t("Affichage du workflow latéral :")),
          radioButtons("workflow_display_mode", NULL,
                       choiceNames = list(
                         i18n$t("Spécialisé — une seule étape à la fois"),
                         i18n$t("Complet — toutes les étapes empilées")),
                       choiceValues = c("specialise", "complet"),
                       selected = "specialise"),
          hr(class = "my-2"),
          bslib::input_switch(
            "enable_bio_ai_toggle",
            i18n$t("Activer Assistant Bio IA (Local)"),
            value = isTRUE(getOption("biomentat.enable_bio_ai", FALSE)) ||
              identical(tolower(Sys.getenv("BIOMENTAT_ENABLE_BIO_AI", "false")), "true")
          ),
          div(class = "small text-muted mb-2", style = "font-size:0.75rem;",
              i18n$t("Activez ou masquez l'onglet Assistant Bio IA dans Cross-Omics & Tools sans redémarrage.")),
          bslib::input_switch(
            "persona_adaptive_nav_toggle",
            i18n$t("Adapter la navbar au persona"),
            value = TRUE
          ),
          div(class = "small text-muted mb-2", style = "font-size:0.75rem;",
              i18n$t("Adapte la mise en valeur de la barre de navigation selon le profil (Guided / Expert / Reviewer).")),
          hr(class = "my-2"),
          div(class = "small text-muted", style = "font-size:0.75rem;",
              i18n$t("Bulk n'est presque jamais limité par la RAM (matrices de quelques Mo)."),
              " ",
              i18n$t("La pression vient surtout du Single-Cell/Spatial (objets Seurat volumineux) —"),
              " ",
              i18n$t("ajustez ici si vous travaillez avec de très gros jeux de données.")),
          numericInput("ram_future_gb", i18n$t("Limite mémoire par tâche parallèle (Go)"),
                       value = 10, min = 1, max = 64, step = 1),
          numericInput("ram_upload_gb", i18n$t("Taille maximale d'upload (Go)"),
                       value = 5, min = 1, max = 50, step = 1),
          actionButton("apply_ram_settings", i18n$t("Appliquer"),
                       class = "btn-sm btn-outline-primary w-100"),
          hr(class = "my-2"),
          # Output Directory setting (reuses dataset_dirs.json persistence)
          div(class = "small fw-semibold mb-1", i18n$t("Dossier de sortie")),
          textInput(
            "custom_output_dir",
            label = NULL,
            placeholder = .tr_plain("Chemin du dossier de sortie..."),
            value = if (exists("ts_output_dir", mode = "function")) ts_output_dir() else ""
          ),
          div(
            class = "d-flex gap-1 mb-1",
            actionButton("btn_save_output_dir", i18n$t("Enregistrer"),
                         class = "btn-sm btn-outline-primary flex-fill",
                         icon = icon("bookmark")),
            actionButton("btn_reset_output_dir", i18n$t("Par défaut"),
                         class = "btn-sm btn-outline-secondary",
                         icon = icon("rotate-left"))
          ),
          uiOutput("current_output_dir_ui"),
          hr(class = "my-2"),
          # ASR-3 (O29) — checkpoints de session
          mod_session_checkpoint_ui("session_ckpt")
        )
      )
      # ── AGENT CONTROL (MCP / Live Control) ─────────────────────────────────
      if (isTRUE(ts_drive_interactive())) {
        .sys_panels <- c(.sys_panels, list(
          bslib::accordion_panel(
            title = i18n$t("Contrôle agent (MCP)"),
            value = "mcp_control",
            uiOutput("drive_control_ui"),
            uiOutput("drive_activity_line")
          )
        ))
      }
      do.call(
        bslib::accordion,
        c(list(
          id = "sidebar_sys_accordion",
          open = "session_objects",
          multiple = TRUE,
          class = "accordion-flush border-top border-bottom my-2"
        ), .sys_panels)
      )
    },

    # ── Footer (Help, Tour, Guided Tree, Reset) ──────────────────────────────
    div(
      class = "pt-1",
      actionButton("help_btn", i18n$t("📖 Guide / Aide"),
                   icon = icon("question-circle"),
                   class = "btn-info btn-sm w-100 mb-1"),
      # Hidden in v1.5 per operator request; server handler preserved for future doc-report evolution
      # actionButton("open_guided_tree_btn", i18n$t("🧭 Guide d'analyse"),
      #              class = "btn-outline-primary btn-sm w-100 mb-1"),
      actionButton("open_concordance_btn", i18n$t("🔬 Concordance Multi-Omics"),
                   class = "btn-outline-info btn-sm w-100 mb-1"),
      # N4 biomentat-tour (satellites slice S6, mission A)
      mod_tour_ui("tour"),
      actionButton("reset_app", i18n$t("\U0001F504 R\u00e9initialiser l'App"),
                   class = "btn-outline-danger btn-sm w-100 mt-1")
    )
    
  ),
  
  
  
  # === ONGLETS PLAN & IMPORT ===

  nav_menu(

    i18n$t("Plan & Import"),

    value = "nav_plan_import",

    icon = icon("compass"),

    # P1.2 (Pilier #3) : Pre-Sequencing Clinic — FIRST in Plan & Import
    nav_panel(i18n$t("Pre-Seq (Pre-Sequencing Clinic)"),

              value = "tab_preseq",

              icon = icon("clipboard-check"),

              mod_preseq_clinic_ui("preseq_clinic", i18n)),

    nav_item(tags$hr(class = "dropdown-divider")),

    nav_item(tags$h6(class = "dropdown-header py-1", i18n$t("Import de données"))),

    nav_panel(i18n$t("Single-Cell"),

              icon = icon("braille"),

              # 2026-11-27 : values EXPLICITES et stables — les auto-values
              # (tab-XXXX-N, aléatoires par boot) rendaient le fillable du
              # page_navbar inopérant sur ces 4 panneaux (le pane ne recevait
              # JAMAIS html-fill-item → colonne non bornée → scroll de
              # colonne). data-value change : le saut mod_sc.R suit (même
              # mécanique .sc_root_tab_js, valeur mise à jour).
              value = "tab_import_sc",

              mod_import_sc_ui("import_sc")),



    nav_panel(i18n$t("RNA Bulk"),

              icon = icon("table"),

              value = "tab_import_bulk",

              mod_import_bulk_ui("import_bulk")),



    nav_panel(i18n$t("Spatial"),

              icon = icon("map"),

              value = "tab_import_spatial",

              mod_import_spatial_ui("import_spatial")),

    # UX-06: direct shortcut to Generic Omics mode inside Bulk Import
    nav_item(
      actionLink(
        "nav_shortcut_generic_omics",
        label = tagList(icon("flask"), " ", i18n$t("Protéo / Lipido / Métabo")),
        class = "dropdown-item"
      )
    ),

    # LOT 6A (revised per user 2026-09-05): GEO stays labelled as a public
    # DATA SOURCE and MUST remain strictly LAST in the Plan & Import menu.
    nav_panel(i18n$t("Source publique (GEO)"),

              icon = icon("database"),

              value = "tab_import_geo",

              mod_geo_ui("geo")) ##ajout verif

  ),
  
  
  
  # === ONGLETS D'ANALYSE ===
  
  nav_spacer(),
  
  
  
  # NB: titles are French-by-default as required; English on switch via the
  # shiny.i18n JS shim (usei18n above + update_lang in the server observer).
  nav_panel(i18n$t("Analyse Single-Cell"), value = "tab_sc",

            icon = icon("microscope"),

            # M3 BIOSTAT O27 : miroir LECTURE SEULE de la recommandation
            # validée côté Bulk (même source global_data$biostat_decision,
            # aucune re-dérivation ; uiOutput NULL = empreinte nulle à vide).
            # BIOSTAT-SC-DISMOUNT-UI (décision opérateur 2026-11-07) : le
            # miroir lecture SC est démonté — « pas assez bon tel qu'imaginé,
            # retour au long-terme roadmap avec meilleure visuelle/intégration »
            # ; même règle fill que BULK-9 : enfant UNIQUE du nav_panel.
            # Réactivation future = layout fill-safe falsifié live, puis
            # décommenter les 2 blocs BIOSTAT-SC-DISMOUNT.
            # BIOSTAT-SC-DISMOUNT-UI:
            # tagList(mod_sc_ui("sc"), mod_biostat_mirror_ui("biostat_sc"))),
            mod_sc_ui("sc")),



  nav_panel(i18n$t("Analyse Bulk RNA"), value = "tab_bulk",

            icon = icon("chart-line"),

            # M3 BIOSTAT O27 : accordéon latéral de l'assistant biostatistique
            # DÉMONTÉ — arbitrage opérateur du merge 2026-11-07 (fix BULK-9 gagne
            # sur la réactivation P0-1 du 2026-11-06) : le tagList(mod_bulk_ui,
            # biostat) plaçait des ENFANTS MULTIPLES dans le nav_panel et
            # rompait la chaîne fill bslib (BULK-9 : sidebar 0×0, 14 panneaux
            # inaccessibles — mesure session bulk 335c293). BULK-9 fix : enfant
            # UNIQUE = mod_bulk_ui. Réactivation future = layout fill-safe à
            # falsifier live, puis décommenter les 2 blocs BIOSTAT-BULK-DISMOUNT.
            # BIOSTAT-BULK-DISMOUNT-UI:
            # tagList(mod_bulk_ui("bulk"), mod_biostat_tree_ui("biostat_bulk"))),
            mod_bulk_ui("bulk")),
  
  
  
  nav_panel(i18n$t("Analyse Spatiale"), value = "tab_spatial",
            
            icon = icon("layer-group"),
            
            mod_spatial_ui("spatial")),

  # === CROSS-OMICS & TOOLS ===

  nav_menu(

    title = tagList(
      i18n$t("Cross-Omics & Tools"),
      span(class = "badge rounded-pill text-bg-info ms-1 ts-guided-cross-badge", i18n$t("Outils"))
    ),

    value = "nav_cross_omics",

    icon = icon("diagram-project"),

    # Wave 2 IA Reform: Dedicated Cross-Omics Hub workspace
    nav_panel(
      i18n$t("Hub Cross-Omics"),
      value = "tab_cross_omics",
      icon = icon("diagram-project"),
      mod_cross_omics_hub_ui(i18n)
    ),

    nav_item(tags$hr(class = "dropdown-divider")),

    # P2.1 (Pilier #4) : In-Silico Perturbation & Drug Repurposing (single child, BULK-9 safe)
    nav_panel(i18n$t("Drug & Perturb"), value = "tab_drug_repurposing",
              icon = icon("pills"),
              mod_drug_repurposing_ui("drug_repurposing", i18n)),

    nav_item(
      actionLink(
        "nav_shortcut_concordance",
        label = tagList(icon("microscope"), " ", i18n$t("Concordance Cross-Omics")),
        class = "dropdown-item"
      )
    ),

    nav_item(
      actionLink(
        "nav_shortcut_multiblock",
        label = tagList(icon("cubes"), " ", i18n$t("Multi-Block (DIABLO / NEMO)")),
        class = "dropdown-item"
      )
    ),

    nav_item(
      actionLink(
        "nav_shortcut_meta_analysis",
        label = tagList(icon("layer-group"), " ", i18n$t("Méta-Analyse Horizontale")),
        class = "dropdown-item"
      )
    ),

    nav_item(
      actionLink(
        "nav_shortcut_study_cart",
        label = tagList(icon("shopping-cart"), " ", i18n$t("Panier d'étude (Study Cart)")),
        class = "dropdown-item",
        onclick = "if(window.__tsDock){window.__tsDock.restore('global_scratchpad_pip','ts_dock_pill_scratchpad');} else { var p=document.getElementById('global_scratchpad_pip'); if(p) p.style.display='block'; }"
      )
    ),

    # W8.2b: Statically mounted unconditionally for .ui_html_cache compatibility;
    # visibility is toggled per-session via bslib::nav_show / nav_hide.
    nav_panel(tagList("🤖 ", i18n$t("Assistant Bio IA (Local)")), value = "tab_bio_ai",
              icon = icon("robot"),
              mod_bio_ai_ui("bio_ai"))

  ),
  nav_spacer(),
  nav_item(
    actionButton(
      "open_global_palette_modal",
      i18n$t("🎨 Palette"),
      class = "btn btn-sm btn-warning fw-semibold text-dark my-1 shadow-sm",
      style = "color: #1e293b !important;",
      onclick = "var p=document.getElementById('global_palette_pip'); if(p){ p.style.display=(p.style.display==='none'||!p.style.display)?'block':'none'; }"
    )
  ),
  footer = tagList(
    div(
      id = "ts-utility-dock",
      style = "position:fixed; bottom:14px; right:18px; display:flex; flex-direction:row-reverse; align-items:center; gap:8px; z-index:1044;",
      tags$button(
        type = "button",
        id = "ts_dock_pill_palette",
        class = "btn btn-sm btn-primary shadow-sm rounded-pill d-none align-items-center gap-2 px-3 py-1",
        onclick = "if(window.__tsDock){window.__tsDock.restore('global_palette_pip','ts_dock_pill_palette');}",
        span(class = "small fw-semibold", i18n$t("🎨 Palette")),
        span(id = "ts_dock_dots_palette", class = "d-inline-flex align-items-center gap-1")
      ),
      tags$button(
        type = "button",
        id = "ts_dock_pill_scratchpad",
        class = "btn btn-sm btn-outline-primary bg-body shadow-sm rounded-pill d-inline-flex align-items-center gap-2 px-3 py-1",
        onclick = "if(window.__tsDock){window.__tsDock.restore('global_scratchpad_pip','ts_dock_pill_scratchpad');}",
        span(class = "small fw-semibold", i18n$t("🧬 Panier d'étude")),
        span(id = "ts_dock_count_scratchpad", class = "badge rounded-pill text-bg-primary", "0")
      )
    ),
    # Track 2b Slice 4: extracted to modules/session/mod_palette_pip.R
    palette_pip_ui(i18n, .tr_plain),
    # Track 2b Slice 4: extracted to modules/session/mod_study_cart.R
    study_cart_pip_ui(i18n, .tr_plain)
  )
)

ui_static <- .ts_deduplicate_tabset_ids(ui_static)

# ── F2 (2026-11-12) : cache du rendu HTML de la page GET / ──────────────────
# shiny 1.14.0 ré-sérialise le tag tree (~1,74 Mo, doRenderTags/flattenTags —
# Rprof F2) via renderPage() À CHAQUE GET / (baseline mesurée 2026-11-12 :
# get2/get3 ≈ 3,8-4,2 s sur la boucle later). Le HTML servi n'embarque AUCUN
# token par requête (shinycsrfnorm n'existe pas dans shiny 1.14.0 — 0
# occurrence dans le paquet ; workerId/sessionId passent par le WebSocket,
# www/shared/shiny.js addMessageHandler("config")) : deux GET / consécutifs
# sont byte-identiques (propriété mesurée sur boots frais 2026-11-12 ; la
# taille absolue varie selon les variantes d'assets résolues au boot).
# Rendu mémoïsé UNE FOIS par process, clé sur testmode (flag PAR PROCESS :
# .setupShinyApp:63 shinyOptions(testmode=) ; l'enfant shinytest2 démarre avec
# shiny.testmode=TRUE — tests/testthat/helper-app-driver.R:132 — et renderPage
# ajoute alors shiny-testmode.js). Hors périmètre de la clé, constants par
# process et jamais posés par les boots supportés du dépôt (grep = 0 hits) :
# showcase (.globals$showcaseDefault — tools/launch_dev_drive.R ne passe pas
# display.mode), shiny.devmode/shiny.client_devmode/shiny.minified.
# Chemin : shinyApp construit httpHandler <- uiHttpHandler(ui, "^/$") et
# uiHttpHandler.R:47-52 court-circuite renderPage quand ui(req) rend une
# httpResponse — shiny::httpResponse et shiny::getShinyOption sont EXPORTÉES ;
# seul shiny:::renderPage est interne (deparse vérifié, shiny 1.14.0 épinglé
# renv.lock ; repli = arbre brut, shiny re-rend par requête, comportement
# pré-cache inchangé, bytes identiques — validé 2026-11-12 via uiHttpHandler réel).
.ui_html_cache <- new.env(parent = emptyenv())
ui <- function(req) {
  tm <- shiny::getShinyOption("testmode", default = FALSE)
  html <- .ui_html_cache[[as.character(tm)]]
  if (is.null(html)) {
    html <- tryCatch(
      shiny:::renderPage(ui_static, testMode = tm),
      error = function(e) NULL
    )
    if (is.null(html)) {
      return(ui_static)  # repli transparent : shiny re-rend par requête, comportement pré-cache
    }
    .ui_html_cache[[as.character(tm)]] <- html
  }
  shiny::httpResponse(200, content = html)
}

# --- SERVER ---

server <- function(input, output, session) {
  
  # S-RES-1 (§5 #14 / O30) — le navigateur doit TOUJOURS tenter une reconnexion (veille PC) ; shinyOptions(allowReconnect=) est INERTE sur shiny 1.14.0 (renv.lock:16212), mécanisme effectif = session$allowReconnect (vérifié namespace/client/upstream, 2026-10-31)
  session$allowReconnect("force")
  
  # Chantier #5 : sans ce hook, fermer l'app laissait les workers mirai vivants
  # (processus orphelins sur Windows) — stop_spatial_daemons() n'avait AUCUN
  # appelant au shutdown. onStop() est le point de sortie propre de la session ;
  # le teardown est idempotent (no-op sans pool).
  onStop(stop_spatial_daemons)
  
  
  
  # === DONNÉES GLOBALES PARTAGÉES ===
  
  global_data <- reactiveValues(
    
    sc_obj = NULL,      # Objet Seurat Single-Cell

    sc_obj_epoch = 0L,  # incrémenté UNIQUEMENT au remplacement de jeu (imports) — déclenche la purge des résultats partagés (audit 2026-09-27 §1.5)

    sc_datasets = list(),  # MD-4 : jeux SC nommés (double jeu — modes 1/2 décision 5)
    # — docs/contracts/SC_MULTI_CONTRACT.md ; sc_obj reste le jeu "actif"

    bulk_obj = NULL,    # Objet Bulk (liste avec counts + metadata)

    bulk_obj_epoch = 0L,  # incrémenté UNIQUEMENT au remplacement de jeu (imports/fusion/activation) — déclenche la purge des résultats partagés bulk (parité SC, audit 2026-09-27 §1.5)

    bulk_datasets = list(),  # MD-1 : jeux bulk nommés (comparaison multi-jeux)
    # — docs/contracts/BULK_MULTI_CONTRACT.md ; bulk_obj reste le jeu "actif"

    packs = list(),          # PK-1 : registre session des packs valides (clé = pack id) — motif sc_datasets ; fiche PROPOSAL_PACKS_ECOSYSTEM_2026-11-09.md §3

    packs_refusals = list(), # PK-1 : refus honnêtes du scan des packs (manifest invalide = message isolé, JAMAIS un crash — fiche idéation §9) ; les jalons PK-2+ en font un statut visible

    # P1-ÉTAPE 3 (proposal 2026-11-15) : mode d'affichage du workflow —
    # DÉFAUT SPÉCIALISÉ (arbitrage opérateur 2026-11-15 : « défaut =
    # specialize »). wf_mode_version = compteur bumpé à chaque émission du
    # radio (y compris la valeur initiale à la connexion) : les renderUI de
    # visibilité des modules Spatial/Bulk/SC le lisent pour re-rendre leur
    # style (payloads pré-connect perdus — MEASURÉ boot33). INIT ICI, avant
    # les mod_*_server : une lecture de champ NULL ne crée PAS de dépendance.
    workflow_display_mode = "specialise",
    wf_mode_version = 0L,

    persona = TS_DEFAULT_PERSONA,  # P1.1 (Pilier #5) : guided | expert | reviewer
    persona_adaptive_nav = TRUE,

    spatial_obj = NULL,  # Spatial : liste (sketch, bpcells_dir, coords, ...) — voir tools/pkg_skeleton/R/spatial_io.R (ex-R/utils_spatial_io.R)
    # — POINTE TOUJOURS vers l'echantillon "actif" (voir spatial_datasets ci-dessous)
    
    spatial_datasets = list(),
    
    active_spatial_dataset = NULL,
    
    # v10 (backlog court-terme #2) : cache des resultats par-echantillon
    # (QC/clusters/deconv/niches), ecrit/lu par mod_spatial.R -- vit ici
    # (plutot que dans un reactiveVal interne au module) precisement pour
    # etre capturable par save_session_btn / restaurable par
    # load_session_file ci-dessous.
    spatial_results_cache = list(),
    
    # backlog court-terme #1 : reference scRNA-seq PARTAGEE (preparee une
    # fois depuis l'onglet Import > Spatial), reutilisee par RCTD ET Label
    # Transfer sans reparser -- voir mod_import_spatial.R et
    # mod_spatial_deconv.R. list(path=, n_cells=, n_genes=, backend=,
    # celltype_col=, source_label=, n_dropped_rare=, created_at=) ou NULL.
    spatial_reference = NULL,
    
    # Feedback biologiste (rapport multi-echantillons) : dernier resultat
    # d'integration conjointe (mod_spatial_multi.R), miroir en LECTURE pour
    # mod_spatial_report.R -- voir mod_spatial_multi.R v2. list(embeddings=,
    # n_per_dataset=, reduction_used=, datasets=, computed_at=) ou NULL.
    spatial_multi_integration = NULL,
    
    spatial_reimport_signal = NULL,   # {name=, at=} -- signal re-import sous nom deja actif (voir mod_spatial.R)

    gene_scratchpad = ts_scratchpad_new(),  # BH-28 / P2.1 : Cross-Omics Study Cart
    cart_project_req = NULL,                # P2.1 : 1-click project request {target, genes, ts}

    # ── i18n (Phase 1) ──────────────────────────────────────────────────────
    # language : reactive TRIGGER — every language-aware renderUI reads it,
    #            so those outputs re-render automatically on switch.
    # i18n     : SESSION-scoped Translator for all dynamic content
    #            (showNotification, renderUI, Progress, plot titles...).
    #            The global \`i18n\` is never mutated here (multi-user safety).
    language = I18N_DEFAULT_LANG,
    i18n     = .new_session_i18n()

  )

  # LOT 4A (V1.x UX): root (un-namespaced) session handle, read by the import
  # modules' "Go to ID mapping" buttons so they can nav_select() the top-level
  # page_navbar and open the analysis accordion panels. Write-once, never
  # mutated afterwards — no reactive side effects.
  global_data$session <- session

  # ── DRIVE LIVE CONTROL (docs/DRIVE_LIVE_CONTROL_PLAN.md) ──────────────────
  # A poller is ALWAYS registered, and does NOTHING until tools/_drive/arm.json
  # is valid. This is the only design that lets an agent drive a session the
  # human ALREADY opened (Run App clicked, Viewer or localhost tab, data
  # loaded): an env var set after the load cannot retrofit server(), and
  # session$setInputs() does not exist on a live session. Idle cost is a few
  # file.exists() calls per tick; with arm.json absent the app is
  # indistinguishable from before.
  #
  # `global_data$drive_registry` is the SESSION-scoped table in which the bulk
  # modules publish the button counters that `run_pipeline` fires (grade G2).
  # It lives here, not in a global environment, so two tabs can never share a
  # counter (spec §2.1).
  global_data$drive_registry <- new.env(parent = emptyenv())

  # ── PACKS (PK-1, fiche docs/proposals/PROPOSAL_PACKS_ECOSYSTEM_2026-11-09.md §3) ──
  # Scan des packs au démarrage de la session — datasets/packs/*/manifest.json,
  # STRICTEMENT lecture seule (décision D2 ; motif AC2 dataset_directory.R).
  # Un manifest invalide = refus ISOLÉ dans packs_refusals, porteur du
  # « pourquoi » (état classé packs_error + message) — JAMAIS un crash
  # (fiche idéation §9) ; les packs valides entrent dans le registre session
  # (motif sc_datasets) que les jalons PK-2+/PK-4 liront via l'API pure packs_*.
  .packs_scan <- pack_scan_directory()
  global_data$packs <- .packs_scan$packs
  global_data$packs_refusals <- .packs_scan$refusals
  # PK-4 (pilier 5) : les resolvers de palettes (palettes.R) lisent le
  # registre via options("TS_PACKS_REGISTRY") pour les choix
  # « <pack_id>::<palette> » — options() = arbitrage O6 (1 utilisateur /
  # 1 processus, sévérité re-arbitrée 2026-10-18). Les presets legacy ne
  # consultent JAMAIS cette option (zéro changement visuel).
  options(TS_PACKS_REGISTRY = .packs_scan$packs)
  .drive <- ts_drive_attach(session, input)
  # ASR-5 (D7, en-tête test-asr5-drive.R) : le token drive est posé sur la
  # surface userData de la session — un champ littéral session$token est
  # IMPOSSIBLE sur shiny 1.14.0 (ShinySession R6 lock_objects=TRUE, mesuré).
  # Le module session_ckpt le lit pour porter la santé checkpoint sur la
  # ligne sessions[] de CETTE session (aucun fichier nouveau, contrat ASR
  # §5.5/§7.6).
  session$userData$drive_token <- .drive$token

  # Track 2b Slice 5: extracted to modules/session/mod_drive_control.R
  register_drive_control_server(input, output, session, global_data, .drive, .tr)
  
  # ── i18n (Phase 1): language switch ───────────────────────────────────────
  # Three coordinated effects:
  #   1) session translator updated → every future dynamic string (notifs,
  #      Progress, renderUI rebuilds) uses the new language;
  #   2) global_data$language mutated → invalidates and re-renders every
  #      language-aware renderUI in every module (they read this field);
  #   3) shiny.i18n::update_lang() → the JS shim re-translates all STATIC
  #      labels (i18n$t() in *_ui() functions) in-browser, no reload.
  # ignoreInit=TRUE: avoids a pointless fr→fr round-trip at session start.
  observeEvent(input$selected_lang, {
    lang <- input$selected_lang
    if (is.null(lang) || !lang %in% c("fr", "en")) return()
    global_data$language <- lang
    global_data$i18n$set_translation_language(lang)
    # CQF-3 (2026-11-11) : les NOUVELLES tables DT (et les re-renders) lisent
    # l'option a la construction — les tables deja rendues ne se re-rendent
    # pas tant que leurs reactifs ne changent pas (limite honnete, notee
    # STATUS).
    .ts_dt_set_language(global_data$i18n)
    if (I18N_AVAILABLE) shiny.i18n::update_lang(language = lang, session = session)
  }, ignoreInit = TRUE)

  # ── i18n sidebar dynamic labels (fileInput has no update*; JS shim handles static h6/div text) ──
  observeEvent(global_data$language, {
    .tr_s <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    updateActionButton(session, "gc_btn", label = .tr_s("🧹 Nettoyer RAM"))
    updateNumericInput(session, "ram_future_gb", label = .tr_s("Limite mémoire par tâche parallèle (Go)"))
    updateNumericInput(session, "ram_upload_gb", label = .tr_s("Taille maximale d'upload (Go)"))
    updateActionButton(session, "apply_ram_settings", label = .tr_s("Appliquer"))
    # downloadButton has no update*; label flips via JS shim (i18n$t at UI build)
    updateActionButton(session, "help_btn", label = .tr_s("📖 Guide / Aide"))
    updateTextInput(session, "pip_save_pal_name", placeholder = .tr_s("Nom de la palette..."))
  }, ignoreInit = TRUE)
  
  
  
  # === MODULES D'IMPORT ===
  
  mod_import_sc_server("import_sc", global_data)
  
  mod_import_bulk_server("import_bulk", global_data)
  
  mod_import_spatial_server("import_spatial", global_data)
  
  
  # AFTER (fix #1) : mod_geo_server("geo", global_data) shared_rv undefined at app scope → crash
  mod_geo_server("geo", global_data)
  
  
  # === MODULES D'ANALYSE ===
  
  mod_sc_server("sc", global_data)
  
  # AUDIT FIX (quick win) : l'appel racine mod_sc_mapping_server("mapping", global_data)
  # a ete retire d'ici. Il enregistrait un moduleServer sous le namespace
  # top-level "mapping", qui n'a JAMAIS eu de UI correspondante (le vrai
  # panneau "0. Mapping IDs" du Single-Cell vit sous le namespace "sc-mapping",
  # cree par l'appel imbrique mod_sc_mapping_server("mapping", global_data)
  # DEJA present a l'interieur de mod_sc_server(), voir modules/sc/mod_sc.R).
  # C'etait donc un module fantome : aucun input ne pointait jamais vers son
  # namespace "mapping" nu, seulement de la reactivite morte. Retire.
  
  mod_bulk_server("bulk", global_data)

  # M3 BIOSTAT O27 : assistant biostatistique — parcours de l'arbre (moteur
  # M2, orientation seule) + confirmation -> provenance I2/I3 (couche module) ;
  # miroir lecture SC = rendu de la MÊME publication (aucune re-dérivation).
  # M4 : pont bulk_shared_rv (publié par mod_bulk_server, lecture seule I1) —
  # prefill des questions + moteur déclaré lu au clic ; NULL-safe (M3 si bulk
  # n'a pas tourné). isolate() OBLIGATOIRE : lecture d'un reactiveValues hors
  # consommateur au montage — dans une session RÉELLE, la lecture nue fait
  # mourir la session (shiny 1.14.0, reproduit 2026-11-02 sur app minimale :
  # shinytest2 « 404 for values URL .../dataobj/shinytest ») ; testServer
  # masquait le problème. La valeur est stable : le handle publié par
  # mod_bulk_server n'est jamais remplacé (la purge mute ses champs en place).
  # BIOSTAT-BULK-DISMOUNT-SERVER — arbitrage opérateur du merge 2026-11-07
  # (fix BULK-9 gagne sur la réactivation P0-1 du 2026-11-06 ; le site de
  # crash BUG #1 reste réglé par isolate() — pattern M4 — pour la
  # réactivation future). Le miroir SC est démonté aussi (bloc suivant).
  # mod_biostat_tree_server("biostat_bulk", global_data,
  #                         shared_rv = isolate(global_data$bulk_shared_rv))
  # BIOSTAT-SC-DISMOUNT-SERVER (décision opérateur 2026-11-07 : miroir
  # lecture SC démonté — retour au long-terme roadmap avec meilleure
  # visuelle/intégration ; même motif fill que BULK-9) :
  # mod_biostat_mirror_server("biostat_sc", global_data)

  mod_spatial_server("spatial", global_data)

  # P1-BOOT-DELIVERY (2026-11-19, mesuré sondes chromote + trace serveur,
  # worktree jetable sur f64c52c) : le bump one-shot introduit ici par
  # 779acb6 est RETIRÉ. Cause racine mesurée : la lecture
  # `global_data$wf_mode_version` dans le corps de server() (hors contexte
  # réactif) déclenche « Can't access reactive value 'wf_mode_version'
  # outside of reactive consumer » — server() ABORTE à cette ligne à
  # CHAQUE session fraîche : l'observateur du radio (l.2325+) et tout le
  # reste du server() ne s'enregistrent jamais, et la session ne livre
  # quasiment plus rien (3 messages WS en 46 s, 0 messages `values` — tous
  # les outputs dynamiques vides, dont les trois styles wf_mode_style).
  # Sans ce bump (état pré-779acb6), le premier flush — qui suit la fin de
  # server() — émet et livre les trois styles v=0 (Spécialisé appliqué)
  # SANS interaction : mesuré t=13 s sur session fraîche chaude (t=33 s sur
  # la première session d'un boot froid — le délai est le coût
  # d'enregistrement de server(), hors périmètre P1). L'émission initiale
  # du radio re-bump ensuite v→2 via l'observateur l.2325 (trace
  # « radio observeEvent FIRED value=specialise » mesurée). Suites
  # p1-workflow / spatial-sidebar / nav-wiring : 96/96 pass.
  # RÈGLE : toute écriture de champ reactiveValues qui LIT la valeur
  # précédente dans le corps de server() doit être enveloppée dans
  # isolate() — sinon crash silencieux (Warning uniquement dans le log).


  # Track 2b Slice 4: extracted to modules/session/mod_status_ram.R
  register_status_ram_server(input, output, session, global_data)
  
  
  
  # Track 2b Slice 5: extracted to modules/session/mod_session_io.R
  register_session_io_server(input, output, session, global_data, .tr)

  # P1.1 (Pilier #5) : registered AFTER register_session_io_server (flush order preserved)
  register_persona_shell_server(input, output, session, global_data, .tr)

  # P1.2 (Pilier #3) : Pre-Sequencing Clinic (0 dep renv.lock)
  mod_preseq_clinic_server("preseq_clinic", global_data)
  mod_drug_repurposing_server("drug_repurposing", global_data)
  
  
  
  # === PALETTE GLOBALE PARTAGÉE (PiP flottant + configurateur hex) ===
  # Track 2b Slice 3: extracted to modules/session/mod_palette_pip.R
  palette_pip <- register_palette_pip_server(
    input, output, session, global_data,
    .tr = .tr, .tr_plain = .tr_plain
  )

  # ── BH-28 / P2.1 : Cross-Omics Study Cart observers ─────────────────────────
  # Track 2b Slice 2: extracted to modules/session/mod_study_cart.R
  .resolve_bulk_de_df <- function() ts_resolve_bulk_de_df(global_data)

  # === AIDE DIDACTIQUE ===
  # Track 2b Slice 3: extracted to modules/session/mod_help_guide.R
  register_help_guide_server(input, output, session, global_data)

  
  
  # UX-06: shortcut from Data Import menu -> Bulk Import in generic_omics mode
  observeEvent(input$nav_shortcut_generic_omics, {
    nav_select("main_nav", selected = "tab_import_bulk", session = session)
    updateRadioButtons(session, "import_bulk-bulk_import_mode", selected = "merged_matrix")
    updateSelectInput(session, "import_bulk-bulk_data_type", selected = "generic_omics")
    try(bslib::accordion_panel_open(id = "import_bulk-bulk_import_accordion", values = "panel_options", session = session), silent = TRUE)
    showNotification(
      .tr("Mode Protéo / Lipido / Métabo activé dans l'importeur de matrices (Options > Omics générique)."),
      type = "message", duration = 5
    )
  }, ignoreInit = TRUE)

  # Wave 1 IA Reform: shortcuts from Cross-Omics & Tools menu
  observeEvent(input$nav_shortcut_multiblock, {
    bslib::nav_select("main_nav", selected = "tab_bulk", session = session)
    bslib::nav_select("bulk-main_tabs", selected = "tab_bulk_multi", session = session)
    try(bslib::accordion_panel_open(id = "bulk-acc_bulk", values = "panel_multi_compare", session = session), silent = TRUE)
    bslib::nav_select("bulk-multi-multi_tabs", selected = "tab_multiblock", session = session)
    if (length(global_data$bulk_datasets %||% list()) < 2L) {
      showNotification(
        .tr("Sélectionnez >= 2 datasets et exécutez la comparaison dans Bulk > Multi-jeux pour activer l'intégration multi-blocs."),
        type = "message", duration = 6
      )
    }
  }, ignoreInit = TRUE)

  observeEvent(input$nav_shortcut_meta_analysis, {
    bslib::nav_select("main_nav", selected = "tab_bulk", session = session)
    bslib::nav_select("bulk-main_tabs", selected = "tab_bulk_multi", session = session)
    try(bslib::accordion_panel_open(id = "bulk-acc_bulk", values = "panel_multi_compare", session = session), silent = TRUE)
    bslib::nav_select("bulk-multi-multi_tabs", selected = "tab_meta", session = session)
    if (length(global_data$bulk_datasets %||% list()) < 2L) {
      showNotification(
        .tr("Sélectionnez >= 2 datasets et exécutez la comparaison dans Bulk > Multi-jeux pour activer la méta-analyse."),
        type = "message", duration = 6
      )
    }
  }, ignoreInit = TRUE)

  observeEvent(input$nav_shortcut_study_cart, {
    session$sendCustomMessage("ts_open_study_cart", list())
  }, ignoreInit = TRUE)

  # Réinitialisation complète
  
  observeEvent(input$reset_app, {
    if (ts_guard_reviewer_readonly(global_data, .tr = .tr_plain, action_label = "Reset")) return()
    
    showModal(modalDialog(
      
      title = .tr_plain("⚠️ Confirmation"),
      
      .tr_plain("Êtes-vous sûr de vouloir effacer toutes les données chargées ?"),
      
      footer = tagList(
        
        modalButton(.tr_plain("Annuler")),
        
        actionButton("confirm_reset", .tr_plain("Oui, tout effacer"), class = "btn-danger")
        
      )
      
    ))
    
  })
  
  
  
  # P3-ÉTAPE 1 (proposal 2026-11-15) : le CORPS de purge est extrait UNE
  # fois — « Purger les données chargées » (purge_data_confirm) et
  # « Réinitialiser l'App » (confirm_reset) partagent EXACTEMENT le même
  # geste (jeux + résultats dérivés, réglages conservés) ; seuls les
  # libellés/toasts diffèrent. Extractions futures (settings distincts)
  # n'ont qu'une fonction à éditer.
  .ts_purge_loaded_data <- function(toast) {
    global_data$sc_obj <- NULL

    global_data$sc_datasets <- list()

    global_data$bulk_obj <- NULL

    global_data$bulk_datasets <- list()

    global_data$bulk_multi_comparison <- NULL

    global_data$spatial_obj <- NULL

    global_data$spatial_datasets <- list()

    global_data$active_spatial_dataset <- NULL

    global_data$spatial_results_cache <- list()

    global_data$spatial_reference <- NULL

    global_data$spatial_multi_integration <- NULL

    # F08 (revue externe 2026-10-28) : tout effacer = remplacer les jeux par
    # rien. Le bump est ce qui déclenche la purge des résultats partagés
    # (mod_sc.R / mod_bulk.R sur observeEvent(<domaine>_obj_epoch)).
    .ts_bump_all_epochs(global_data)

    clean_mem()

    removeModal()

    showNotification(toast, type = "message")
  }

  observeEvent(input$confirm_reset, {
    if (ts_guard_reviewer_readonly(global_data, .tr = .tr_plain, action_label = "Reset")) return()
    .ts_purge_loaded_data("✓ Application réinitialisée")
  })

  # P3-ÉTAPE 1 : « 🧹 Purger les données chargées » — l'INVERSE du
  # « Charger Session » (arbitrage opérateur) : purge explicite de la
  # session courante (jeux + résultats dérivés), réglages conservés,
  # AUCUNE purge automatique au chargement (le multi-chargement
  # traitement A puis B n'est pas touché).
  observeEvent(input$purge_data_btn, {
    if (ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Purge")) return()
    showModal(modalDialog(
      title = i18n$t("⚠️ Purger les données chargées ?"),
      i18n$t("Tous les jeux chargés (Single-Cell, Bulk, Spatial) et les résultats dérivés seront effacés. Les réglages (RAM, checkpoints, langue) sont conservés."),
      footer = tagList(
        modalButton(i18n$t("Annuler")),
        actionButton("purge_data_confirm", i18n$t("Oui, tout purger"), class = "btn-danger")
      )
    ))
  })

  observeEvent(input$purge_data_confirm, {
    if (ts_guard_reviewer_readonly(global_data, .tr = .tr, action_label = "Purge")) return()
    .ts_purge_loaded_data("✓ Données chargées purgées")
  })
  
  
  
  # Track 2b Slice 4: mem_usage & gc_btn extracted to modules/session/mod_status_ram.R
  
  
  
  # === P1-ÉTAPE 3 : MODE D'AFFICHAGE DU WORKFLOW ===
  # Défaut SPÉCIALISÉ (arbitrage opérateur 2026-11-15). La valeur vit dans
  # global_data (bus partagé, sérialisé avec la session) ; les modules
  # Spatial/Bulk/SC la lisent dans leurs styles réactifs (renderUI).
  # (init des champs : voir le bloc P1-ÉTAPE 3 juste après la CRÉATION de
  # global_data — les modules Spatial/Bulk/SC lisent wf_mode_version dans
  # leurs renderUI AVANT ces observers : une lecture de champ NULL ne crée
  # PAS de dépendance réactive, MEASURÉ boot33d : style vide au boot quand
  # l'init arrive après les mod_*_server.)
  # MEASURÉ boot33 : les payloads calculés AVANT la connexion client sont
  # perdus (sortie suspendue hors onglet actif) — la version est donc bumpée
  # À CHAQUE émission du radio, y compris la valeur initiale envoyée à la
  # connexion : les renderUI des modules lisent wf_mode_version et
  # re-rendent leur style exactement quand un client (re)devient présent.
  wf_mode_debounced <- shiny::debounce(shiny::reactive(input$workflow_display_mode), 250)
  observeEvent(wf_mode_debounced(), {
    val <- wf_mode_debounced()
    changed <- !identical(global_data$workflow_display_mode, val)
    global_data$workflow_display_mode <- val
    if (changed || isTRUE((global_data$wf_mode_version %||% 0L) == 0L)) {
      global_data$wf_mode_version <- (global_data$wf_mode_version %||% 0L) + 1L
    }
  }, ignoreNULL = FALSE)
  # Restauration de session : re-synchroniser le radio avec l'état restauré
  # (le rendu statique repart du défaut, l'état restauré peut différer).
  observeEvent(global_data$workflow_display_mode, {
    if (!identical(global_data$workflow_display_mode, input$workflow_display_mode)) {
      shiny::freezeReactiveValue(input, "workflow_display_mode")
      updateRadioButtons(session, "workflow_display_mode",
                         selected = global_data$workflow_display_mode)
    }
  }, ignoreInit = TRUE)

  # Track 2b Slice 4: apply_ram_settings extracted to modules/session/mod_status_ram.R
  # Output Directory setting (reuses dataset_dirs.json persistence)
  output_dir_rv <- reactiveVal(
    if (exists("ts_output_dir", mode = "function")) ts_output_dir() else normalizePath(file.path(getwd(), "output"), winslash = "/", mustWork = FALSE)
  )
  observe({ global_data$output_dir <- output_dir_rv() })
  output$current_output_dir_ui <- renderUI({
    global_data$language
    div(class = "text-muted text-break", style = "font-size:0.72rem;",
        tags$span(class = "fw-semibold", .tr_plain("Actuel : ")),
        output_dir_rv())
  })
  observeEvent(input$btn_save_output_dir, {
    p <- trimws(as.character(input$custom_output_dir %||% ""))
    if (!nzchar(p)) {
      showNotification(.tr_plain("Veuillez saisir un chemin de dossier."), type = "warning")
      return()
    }
    saved <- tryCatch(ts_save_output_dir(p), error = function(e) {
      showNotification(conditionMessage(e), type = "error")
      NULL
    })
    if (!is.null(saved)) {
      output_dir_rv(saved)
      global_data$output_dir <- saved
      updateTextInput(session, "custom_output_dir", value = saved)
      showNotification(.tr_plain("Dossier de sortie enregistré."), type = "message")
    }
  })
  observeEvent(input$btn_reset_output_dir, {
    if (exists("ts_reset_output_dir", mode = "function")) {
      def <- ts_reset_output_dir()
      output_dir_rv(def)
      global_data$output_dir <- def
      updateTextInput(session, "custom_output_dir", value = def)
      showNotification(.tr_plain("Dossier de sortie réinitialisé."), type = "message")
    }
  })
  
  # ── ASR-3 (O29) — checkpoints de session (toggle/bannière/ligne d'état) ───
  # Monté EN DERNIER : jamais avant la première instruction session$allowReconnect
  # (garde lexical S-RES-1, test-sres1-allow-reconnect.R). OFF par défaut =>
  # le module n'appelle AUCUNE fonction du moteur et ne rend rien (contrat
  # §4/§7.5) ; ON => scan événementiel unique, offre = plan ASR-2 validé,
  # acceptation = apply() dans global_data, refus = purge de l'offre seule.
  mod_session_checkpoint_server("session_ckpt", global_data)
  
  # ── N4 biomentat-tour (satellites slice S6, mission A) — visite guidée ─────
  # Monté APRÈS session_ckpt (modèle : les montages transversaux finissent
  # server()) ; consomme le registre PUR verbatim — machine à états pure,
  # effets session par seams à défauts de production (en-tête mod_tour.R).
  mod_tour_server("tour")

  # ── v1.4 P2.3 : Guided Analysis Tree (modal fill-safe) ───────────────────
  # BIOSTAT-GUIDED-HIDDEN (2026-12-11, décision opérateur) : Assistant biostatistique (M3) gardé masqué ; le Guide d'analyse sert de suivi/suggestion.
  # mod_biostat_tree_server("biostat_guided", global_data)
  # Track 2b Slice 1 & 2: extracted to modules/session/mod_cross_omics_hub.R + mod_study_cart.R
  cross_omics_hub <- register_cross_omics_hub_server(
    input, output, session, global_data,
    .tr = .tr,
    pip_manual_colors_rv = palette_pip$pip_manual_colors_rv,
    resolve_bulk_de_df = .resolve_bulk_de_df
  )
  observeEvent(input$nav_shortcut_concordance, {
    cross_omics_hub$open_concordance_modal()
  }, ignoreInit = TRUE)
  register_study_cart_server(
    input, output, session, global_data,
    .tr = .tr,
    open_concordance_modal = cross_omics_hub$open_concordance_modal
  )

  # W8.2b / Wave 1 IA Reform: Unconditionally mount Bio-AI server (safe: internal
  # enabled switch defaults to FALSE, zero network calls until enabled) and
  # toggle tab_bio_ai visibility per-session via bslib::nav_show / nav_hide.
  mod_bio_ai_server("bio_ai", global_data)

  .bio_ai_init_enabled <- isTRUE(getOption("biomentat.enable_bio_ai", FALSE)) ||
    identical(tolower(Sys.getenv("BIOMENTAT_ENABLE_BIO_AI", "false")), "true")
  .bio_ai_last_state <- .bio_ai_init_enabled
  .bio_ai_boot_synced <- FALSE
  if (!identical(isolate(input$enable_bio_ai_toggle), .bio_ai_init_enabled)) {
    shiny::freezeReactiveValue(input, "enable_bio_ai_toggle")
    bslib::update_switch("enable_bio_ai_toggle", value = .bio_ai_init_enabled, session = session)
  }
  .sync_bio_ai_tab_visibility <- function(show_tab) {
    if (isTRUE(show_tab)) {
      bslib::nav_show("main_nav", "tab_bio_ai", select = FALSE, session = session)
    } else {
      bslib::nav_hide("main_nav", "tab_bio_ai", session = session)
    }
  }
  .sync_bio_ai_tab_visibility(.bio_ai_init_enabled)
  session$onFlushed(function() {
    .sync_bio_ai_tab_visibility(.bio_ai_last_state)
  }, once = TRUE)

  observeEvent(input$enable_bio_ai_toggle, {
    val <- isTRUE(input$enable_bio_ai_toggle)
    if (!.bio_ai_boot_synced) {
      .bio_ai_boot_synced <<- TRUE
      .bio_ai_last_state <<- val
      .sync_bio_ai_tab_visibility(val)
      return()
    }
    if (identical(val, .bio_ai_last_state)) return()
    .bio_ai_last_state <<- val
    if (val) {
      bslib::nav_show("main_nav", "tab_bio_ai", select = FALSE, session = session)
      showNotification(.tr("Assistant Bio IA activé dans Cross-Omics & Tools"), type = "message", duration = 3)
    } else {
      if (identical(isolate(input$main_nav), "tab_bio_ai")) {
        bslib::nav_select("main_nav", selected = "tab_sc", session = session)
      }
      bslib::nav_hide("main_nav", "tab_bio_ai", session = session)
      showNotification(.tr("Assistant Bio IA masqué"), type = "message", duration = 3)
    }
  }, ignoreInit = FALSE, ignoreNULL = TRUE)
  
}



# ── F2 (2026-11-06) : init lourde APRÈS la mise à l'écoute (candidat 4) ─────
# « Listening » est imprimé AVANT le bind (shiny 1.14.0, code lu — O34) et la
# fenêtre bind→listen (15-25 s à vide, 300-945 s sous charge) vit côté C de
# httpuv 1.6.17. Le chargement d'analyse (~40 s frais cumulés mesurés 2026-11-06)
# et le spawn plan(multisession) (~6.5 s) ne la précèdent plus : schedulés sur
# la boucle httpuv via later, la porte .biomentat_deferred_boot_init()
# (global.R section 3bis) attend le PREMIER accept TCP armé — connexions
# REFUSÉES toute la fenêtre (HANDOFF.md:57 (iii)) — pour ne jamais ajouter de
# contention À L'INTÉRIEUR de la fenêtre. NE RACCOURCIT PAS la fenêtre
# elle-même (atome C, hors de portée d'une passe R) : gain = naissance→
# « Listening » ~38 s → ~10-15 s espéré + accept armé ~27 s plus tôt.
# Garde : tests/testthat/test-deferred-boot-init.R (scheduling AVANT
# shinyApp, exactement une fois).
if (requireNamespace("later", quietly = TRUE)) {
  later::later(function() .biomentat_deferred_boot_init(), delay = 0)
} else {
  # Repli honnête (later est une dépendance dure de shiny — inaccessible
  # uniquement hors renv) : sérialisation pré-F2, l'init repasse avant
  # l'écoute, exactement le comportement historique.
  .biomentat_deferred_boot_run()
}

# Lancement de l'application

# Teardown applicatif (arret de l'app, pas seulement d'une session) : ferme le
# pool mirai sans jamais lever (mirai absent / deja arrete) et supprime le
# pidfile de session s'il existe (BIOMENTAT_SESSION_PIDFILE).
shiny::onStop(function() {
  if (requireNamespace("mirai", quietly = TRUE)) {
    try(mirai::daemons(0), silent = TRUE)
  }
  pidfile <- Sys.getenv("BIOMENTAT_SESSION_PIDFILE", unset = "")
  if (nzchar(pidfile) && file.exists(pidfile)) {
    try(unlink(pidfile), silent = TRUE)
  }
})

shinyApp(ui, server)
