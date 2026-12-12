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
source("tools/pkg_skeleton/R/spatial_stats.R")
source("tools/pkg_skeleton/R/spatial_deconv_prep.R")
source("tools/pkg_skeleton/R/spatial_deconv_tasks.R")
source("tools/pkg_skeleton/R/spatial_export.R")
source("tools/pkg_skeleton/R/spatial_report.R")
source("tools/pkg_skeleton/R/spatial_roi_de.R")
source("tools/pkg_skeleton/R/spatial_banksy.R")
source("tools/pkg_skeleton/R/spatial_milo.R")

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







# --- UI ---

ui_static <- page_navbar(

  # LOT 4A (V1.x UX): explicit id so import modules can jump natively
  # (nav_select) to the analysis tabs that host the ID-mapping panels.
  id = "main_nav",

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

  title = "Biomentat v1.4 - Multi-Omics Platform",
  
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
      ".ts-import-log-pre pre.shiny-text-output { max-height: 180px; overflow-y: auto; white-space: pre-wrap; margin-bottom: 0; }"
    ))),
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
                    buttonLabel = i18n$t("Parcourir...")),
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
                   class = "btn-outline-warning btn-sm w-100 mt-1")
    )
    
  ),
  
  
  
  # === ONGLETS D'IMPORT ===

  nav_menu(

    tagList("📥 ", i18n$t("Import Données")),

    icon = icon("upload"),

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

    # LOT 6A (revised per user 2026-09-05): GEO stays labelled as a public
    # DATA SOURCE but is placed LAST in the Import menu (user preference).
    nav_panel(i18n$t("Source publique (GEO)"),

              icon = icon("database"),

              value = "tab_import_geo",

              mod_geo_ui("geo")) ##ajout verif

  ),
  
  
  
  # === ONGLETS D'ANALYSE ===
  
  nav_spacer(),
  
  
  
  # NB: titles are French-by-default as required; English on switch via the
  # shiny.i18n JS shim (usei18n above + update_lang in the server observer).
  nav_panel(tagList("🔬 ", i18n$t("Analyse Single-Cell")), value = "tab_sc",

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



  nav_panel(tagList("📊 ", i18n$t("Analyse Bulk RNA")), value = "tab_bulk",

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
  
  
  
  nav_panel(tagList("🗺️ ", i18n$t("Analyse Spatiale")), value = "tab_spatial",
            
            icon = icon("layer-group"),
            
            mod_spatial_ui("spatial")),

  # W8.2b: masked by default; enable via options(biomentat.enable_bio_ai = TRUE)
  # or env BIOMENTAT_ENABLE_BIO_AI=true.
  if (isTRUE(getOption("biomentat.enable_bio_ai", FALSE)) ||
      identical(tolower(Sys.getenv("BIOMENTAT_ENABLE_BIO_AI", "false")), "true")) {
    nav_panel(tagList("🤖 ", i18n$t("Assistant Bio IA")), value = "tab_bio_ai",
              icon = icon("robot"),
              mod_bio_ai_ui("bio_ai"))
  },
  nav_spacer(),
  nav_item(
    actionButton(
      "open_global_palette_modal",
      i18n$t("🎨 Palette"),
      class = "btn btn-sm btn-warning fw-semibold text-dark my-1 shadow-sm",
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
    div(
      id = "global_palette_pip",
      class = "card shadow-lg border-primary",
      style = "display:none; position:fixed; bottom:18px; right:18px; width:355px; max-height:82vh; overflow:hidden; z-index:1045;",
      div(
        id = "global_palette_pip_header",
        class = "card-header bg-primary text-white d-flex justify-content-between align-items-center py-2 px-3",
        style = "cursor:move; user-select:none; position:sticky; top:0; z-index:5;",
        span(class = "small fw-bold", i18n$t("🎨 Palette de couleurs partagée")),
        div(
          class = "d-flex align-items-center gap-1",
          tags$button(
            type = "button",
            id = "pip_minimize_btn",
            class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
            style = "font-size:0.95rem;line-height:1;",
            title = "Réduire dans le dock",
            onclick = "if(window.__tsDock){window.__tsDock.minimize('global_palette_pip','ts_dock_pill_palette');}",
            "—"
          ),
          tags$button(
            type = "button",
            class = "btn-close btn-close-white btn-sm",
            `aria-label` = "Close",
            onclick = "document.getElementById('global_palette_pip').style.display='none'; var dp=document.getElementById('ts_dock_pill_palette'); if(dp){dp.classList.add('d-none');dp.classList.remove('d-inline-flex');}"
          )
        )
      ),
      div(
        class = "card-body p-3",
        style = "max-height:calc(82vh - 42px); overflow-y:auto;",
        div(
          class = "nav nav-pills nav-fill gap-1 mb-2 small",
          role = "tablist",
          tags$button(type = "button", class = "nav-link active py-1 px-2 pip-tab-btn", `data-target` = "pip_tab_palettes", i18n$t("🎨 Palettes")),
          tags$button(type = "button", class = "nav-link py-1 px-2 pip-tab-btn", `data-target` = "pip_tab_import", i18n$t("📥 Importer")),
          tags$button(type = "button", class = "nav-link py-1 px-2 pip-tab-btn", `data-target` = "pip_tab_plots", i18n$t("⚙️ Plots"))
        ),
        div(
          id = "pip_tab_palettes",
          class = "pip-tab-pane",
          p(class = "small text-muted mb-2",
            i18n$t("Applique une palette cohérente aux graphiques Single-Cell (Visualisation, Gene Correlation, Annotation, Trajectoire, Pathways) et Bulk/Spatial.")),
          selectInput("global_palette_select", i18n$t("Palette active"),
                      choices = ts_palette_choices(.tr_plain, include_manual = TRUE),
                      selected = "default", width = "100%"),
          uiOutput("global_palette_swatches"),
          div(
            id = "pip_cvd_bar",
            class = "mt-2",
            div(
              class = "btn-group btn-group-sm w-100",
              role = "group",
              tags$button(type = "button", class = "btn btn-outline-secondary active py-0 px-1 pip-cvd-btn", `data-cvd` = "normal", style = "font-size:0.7rem;", "Normal"),
              tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "deutan", style = "font-size:0.7rem;", "Deutan"),
              tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "protan", style = "font-size:0.7rem;", "Protan"),
              tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "tritan", style = "font-size:0.7rem;", "Tritan"),
              tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "gray",   style = "font-size:0.7rem;", "Gray")
            ),
            div(id = "pip_cvd_warn", class = "text-warning mt-1", style = "font-size:0.72rem;display:none;")
          ),
          div(
            class = "d-flex gap-1 mt-2",
            actionButton("pip_reverse_btn", i18n$t("⇄ Inverser"), class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.75rem;"),
            actionButton("pip_shuffle_btn", i18n$t("🔀 Mélanger"), class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.75rem;"),
            tags$button(
              type = "button",
              id = "pip_copy_r_btn",
              class = "btn btn-outline-secondary btn-sm flex-fill py-0",
              style = "font-size:0.75rem;",
              onclick = "if(window.__tsCopyPaletteR){window.__tsCopyPaletteR(this);}",
              i18n$t("📋 Copier R")
            )
          ),
          div(
            id = "pip_custom_editor_box",
            class = "border rounded p-2 mt-2 bg-body-tertiary",
            div(
              class = "d-flex justify-content-between align-items-center mb-1",
              span(class = "small fw-bold", i18n$t("Couleurs personnalisées (hex)")),
              div(
                class = "btn-group btn-group-sm",
                actionButton("pip_add_color", "+", class = "btn btn-outline-secondary btn-xs"),
                actionButton("pip_rem_color", "-", class = "btn btn-outline-secondary btn-xs")
              )
            ),
            div(
              class = "text-center mb-2",
              tags$canvas(
                id = "pip_chroma_wheel",
                width = "140",
                height = "140",
                style = "border-radius:50%;cursor:crosshair;border:1px solid rgba(0,0,0,0.15);"
              ),
              div(class = "text-muted", style = "font-size:0.7rem;",
                  i18n$t("Cliquez sur la roue pour ajouter une couleur"))
            ),
            uiOutput("pip_manual_hex_ui"),
            div(
              class = "mt-2 pt-2 border-top",
              span(class = "small fw-semibold d-block mb-1", i18n$t("Gradient continu (Bas → Milieu → Haut)")),
              uiOutput("pip_manual_grad_ui")
            ),
            div(
              class = "mt-2 pt-2 border-top",
              span(class = "small fw-semibold d-block mb-1", i18n$t("Couleurs sémantiques (+ / - / NS)")),
              uiOutput("pip_manual_roles_ui")
            ),
            div(
              class = "d-flex gap-1 mt-2 pt-2 border-top align-items-center",
              div(class = "flex-fill",
                  textInput("pip_save_pal_name", NULL,
                            placeholder = .tr_plain("Nom de la palette..."), width = "100%")),
              actionButton("pip_save_pal_btn", "💾",
                           title = i18n$t("Sauvegarder cette palette"),
                           class = "btn btn-outline-primary btn-sm",
                           style = "height:31px;margin-bottom:15px;")
            )
          ),
          actionButton("apply_global_palette", i18n$t("Appliquer"), class = "btn-primary btn-sm w-100 mt-2")
        ),
        div(
          id = "pip_tab_import",
          class = "pip-tab-pane",
          style = "display:none;",
          radioButtons(
            "pip_import_mode", NULL,
            choices = stats::setNames(
              c("hex", "catalogue", "file", "image"),
              c(.tr_plain("Hex / R / Coolors / GitHub URL"),
                .tr_plain("Catalogue (RColorBrewer / HCL / paletteer)"),
                .tr_plain("Fichier (.json / .txt / .csv)"),
                .tr_plain("Image / Capture (Ctrl+V)"))
            ),
            selected = "hex"
          ),
          conditionalPanel(
            condition = "input.pip_import_mode == 'hex'",
            textAreaInput("pip_hex_input", NULL, rows = 3, width = "100%",
                          placeholder = '## [1] "#cd3122" "#f4c623" ... or https://coolors.co/... or https://github.com/...')
          ),
          conditionalPanel(
            condition = "input.pip_import_mode == 'catalogue'",
            selectInput("pip_catalogue_choice", NULL,
                        choices = ts_catalogue_palette_choices(.tr_plain),
                        width = "100%")
          ),
          conditionalPanel(
            condition = "input.pip_import_mode == 'file'",
            fileInput("pip_import_file", NULL, accept = c(".json", ".txt", ".csv", ".R"), width = "100%")
          ),
          conditionalPanel(
            condition = "input.pip_import_mode == 'image'",
            div(
              id = "pip_img_dropzone",
              tabindex = "0",
              class = "border border-dashed rounded p-2 text-center bg-body-tertiary mb-2",
              style = "cursor:pointer; font-size:0.78rem;",
              i18n$t("Collez une capture (Ctrl+V) ou choisissez une image"),
              tags$input(id = "pip_img_file", type = "file", accept = "image/*", class = "form-control form-control-sm mt-1")
            ),
            div(
              class = "d-flex align-items-center gap-2 mb-2 small",
              span("K :"),
              tags$input(id = "pip_img_k", type = "range", min = "4", max = "12", value = "7", class = "form-range flex-fill"),
              span(id = "pip_img_k_val", "7")
            ),
            div(id = "pip_img_preview_swatches", class = "d-flex flex-wrap gap-1 mb-2")
          ),
          textInput("pip_import_name", NULL, width = "100%",
                    placeholder = .tr_plain("Nom de la palette (optionnel)")),
          actionButton("pip_import_palette_btn", i18n$t("Importer & Appliquer"),
                       class = "btn-primary btn-sm w-100")
        ),
        div(
          id = "pip_tab_plots",
          class = "pip-tab-pane",
          style = "display:none;",
          div(
            class = "d-flex gap-1 mb-2",
            tags$button(type = "button", class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.72rem;",
                        onclick = "if(window.__tsPlotPreset){window.__tsPlotPreset('bw',9,'right');}", "Nature 9pt"),
            tags$button(type = "button", class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.72rem;",
                        onclick = "if(window.__tsPlotPreset){window.__tsPlotPreset('classic',11,'right');}", "Cell 11pt"),
            tags$button(type = "button", class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.72rem;",
                        onclick = "if(window.__tsPlotPreset){window.__tsPlotPreset('minimal',16,'bottom');}", "Slide 16pt")
          ),
          selectInput("global_plot_theme", i18n$t("Thème ggplot"),
                      choices = c("minimal", "classic", "bw", "light", "void"),
                      selected = "minimal", width = "100%"),
          sliderInput("global_plot_base_size", i18n$t("Taille police"),
                      min = 9, max = 18, value = 12, step = 1, width = "100%"),
          selectInput("global_plot_legend_pos", i18n$t("Position légende"),
                      choices = c("right", "bottom", "top", "none"),
                      selected = "right", width = "100%"),
          actionButton("apply_global_plot_params", i18n$t("Appliquer aux graphiques"),
                       class = "btn-primary btn-sm w-100 mt-1")
        ),
        tags$script(HTML("
          (function(){
            var pip = document.getElementById('global_palette_pip');
            if (!pip) return;
            pip.querySelectorAll('.pip-tab-btn').forEach(function(btn){
              btn.addEventListener('click', function(){
                pip.querySelectorAll('.pip-tab-btn').forEach(function(b){ b.classList.remove('active'); });
                pip.querySelectorAll('.pip-tab-pane').forEach(function(p){ p.style.display = 'none'; });
                btn.classList.add('active');
                var tgt = document.getElementById(btn.getAttribute('data-target'));
                if (tgt) tgt.style.display = 'block';
              });
            });
            window.__tsPopoutPalette = async function() {
              if (!('documentPictureInPicture' in window)) {
                alert('Document Picture-in-Picture requires Chrome/Edge 116+.');
                return;
              }
              try {
                var pipWin = await window.documentPictureInPicture.requestWindow({ width: 380, height: 560 });
                document.querySelectorAll('link[rel=\"stylesheet\"], style').forEach(function(node){
                  pipWin.document.head.appendChild(node.cloneNode(true));
                });
                var parentNode = pip.parentNode;
                pip.style.position = 'static';
                pip.style.width = '100%';
                pip.style.maxHeight = 'none';
                pip.style.display = 'block';
                pipWin.document.body.style.margin = '0';
                pipWin.document.body.appendChild(pip);
                pipWin.addEventListener('pagehide', function(){
                  pip.style.position = 'fixed';
                  pip.style.bottom = '18px';
                  pip.style.right = '18px';
                  pip.style.width = '355px';
                  pip.style.maxHeight = '82vh';
                  if (parentNode) parentNode.appendChild(pip);
                });
              } catch(e) { console.warn('PiP popout failed:', e); }
            };
            window.__tsDock = {
              minimize: function(panelId, pillId) {
                var p = document.getElementById(panelId), dp = document.getElementById(pillId);
                if (p) p.style.display = 'none';
                if (dp) { dp.classList.remove('d-none'); dp.classList.add('d-inline-flex'); }
                try { localStorage.setItem('ts_dock_' + panelId, 'docked'); } catch(e){}
                if (window.__tsSyncDockDots) window.__tsSyncDockDots();
              },
              restore: function(panelId, pillId) {
                var p = document.getElementById(panelId), dp = document.getElementById(pillId);
                if (p) {
                  p.style.display = 'block';
                  var bd = p.querySelector('.card-body');
                  if (bd) bd.style.display = 'block';
                }
                if (dp) { dp.classList.add('d-none'); dp.classList.remove('d-inline-flex'); }
                try { localStorage.setItem('ts_dock_' + panelId, 'open'); } catch(e){}
              },
              toggleShade: function(panelId) {
                var p = document.getElementById(panelId);
                if (!p) return;
                var bd = p.querySelector('.card-body');
                var btn = p.querySelector('.ts-shade-btn') || p.querySelector('#pip_shade_btn');
                if (!bd) return;
                var hidden = (bd.style.display === 'none');
                bd.style.display = hidden ? 'block' : 'none';
                if (btn) btn.textContent = hidden ? '▾' : '▸';
              }
            };
            window.__tsSyncDockDots = function() {
              var dots = document.getElementById('ts_dock_dots_palette');
              var sw = document.getElementById('global_palette_swatches');
              if (!dots || !sw) return;
              var spans = sw.querySelectorAll('span');
              dots.innerHTML = '';
              for (var i = 0; i < Math.min(5, spans.length); i++) {
                var c = spans[i].getAttribute('data-orig-bg') || spans[i].style.backgroundColor;
                var d = document.createElement('span');
                d.style.cssText = 'display:inline-block;width:8px;height:8px;border-radius:50%;border:1px solid rgba(255,255,255,0.65);background:' + c + ';';
                dots.appendChild(d);
              }
            };
            var _cvdMats = {
              normal: [1,0,0, 0,1,0, 0,0,1],
              deutan: [0.625,0.375,0, 0.70,0.30,0, 0,0.30,0.70],
              protan: [0.567,0.433,0, 0.558,0.442,0, 0,0.242,0.758],
              tritan: [0.95,0.05,0, 0,0.433,0.567, 0,0.475,0.525],
              gray:   [0.299,0.587,0.114, 0.299,0.587,0.114, 0.299,0.587,0.114]
            };
            function _parseRgb(s) {
              if (!s) return [128,128,128];
              if (s.charAt(0) === '#') {
                return [parseInt(s.slice(1,3),16), parseInt(s.slice(3,5),16), parseInt(s.slice(5,7),16)];
              }
              var m = s.match(/\\d+/g);
              return m ? [parseInt(m[0],10), parseInt(m[1],10), parseInt(m[2],10)] : [128,128,128];
            }
            window.__tsApplyCvd = function(mode) {
              var sw = document.getElementById('global_palette_swatches');
              var warn = document.getElementById('pip_cvd_warn');
              if (!sw) return;
              var m = _cvdMats[mode] || _cvdMats.normal;
              var spans = sw.querySelectorAll('span');
              var rgbs = [];
              spans.forEach(function(sp){
                var orig = sp.getAttribute('data-orig-bg');
                if (!orig) { orig = sp.style.backgroundColor || sp.getAttribute('title') || '#888888'; sp.setAttribute('data-orig-bg', orig); }
                var c = _parseRgb(orig);
                var r = Math.min(255, Math.max(0, Math.round(m[0]*c[0] + m[1]*c[1] + m[2]*c[2])));
                var g = Math.min(255, Math.max(0, Math.round(m[3]*c[0] + m[4]*c[1] + m[5]*c[2])));
                var b = Math.min(255, Math.max(0, Math.round(m[6]*c[0] + m[7]*c[1] + m[8]*c[2])));
                sp.style.backgroundColor = 'rgb(' + r + ',' + g + ',' + b + ')';
                rgbs.push([r,g,b]);
              });
              if (warn) {
                var minD = 999;
                for (var i = 0; i < rgbs.length; i++) {
                  for (var j = i + 1; j < rgbs.length; j++) {
                    var dr = rgbs[i][0]-rgbs[j][0], dg = rgbs[i][1]-rgbs[j][1], db = rgbs[i][2]-rgbs[j][2];
                    var dist = Math.sqrt(dr*dr + dg*dg + db*db);
                    if (dist < minD) minD = dist;
                  }
                }
                if (mode !== 'normal' && rgbs.length >= 2 && minD < 32) {
                  warn.textContent = '⚠ Contraste faible sous ' + mode + ' (Δ=' + Math.round(minD) + ')';
                  warn.style.display = 'block';
                } else {
                  warn.style.display = 'none';
                }
              }
            };
            pip.querySelectorAll('.pip-cvd-btn').forEach(function(btn){
              btn.addEventListener('click', function(){
                pip.querySelectorAll('.pip-cvd-btn').forEach(function(b){ b.classList.remove('active'); });
                btn.classList.add('active');
                window.__tsApplyCvd(btn.getAttribute('data-cvd'));
              });
            });
            window.__tsCopyPaletteR = function(btn) {
              var sw = document.getElementById('global_palette_swatches');
              if (!sw) return;
              var cols = Array.from(sw.querySelectorAll('span')).map(function(s){
                return '\"' + (s.getAttribute('title') || '#888888') + '\"';
              });
              var txt = 'c(' + cols.join(', ') + ')';
              if (navigator.clipboard && navigator.clipboard.writeText) {
                navigator.clipboard.writeText(txt).catch(function(){});
              }
              var old = btn.textContent;
              btn.textContent = '✓ Copié !';
              setTimeout(function(){ btn.textContent = old; }, 1400);
            };
            window.__tsPlotPreset = function(th, sz, leg) {
              if (window.Shiny && Shiny.setInputValue) {
                Shiny.setInputValue('global_plot_theme', th);
                Shiny.setInputValue('global_plot_base_size', sz);
                Shiny.setInputValue('global_plot_legend_pos', leg);
              }
              var thEl = document.getElementById('global_plot_theme'); if (thEl) thEl.value = th;
              var lgEl = document.getElementById('global_plot_legend_pos'); if (lgEl) lgEl.value = leg;
              setTimeout(function(){
                var applyBtn = document.getElementById('apply_global_plot_params');
                if (applyBtn) applyBtn.click();
              }, 80);
            };
            function _extractKMeans(imgEl, k) {
              var cvs = document.createElement('canvas');
              var w = 72, h = Math.max(1, Math.round(72 * (imgEl.height / Math.max(1, imgEl.width))));
              cvs.width = w; cvs.height = h;
              var ctx = cvs.getContext('2d');
              ctx.drawImage(imgEl, 0, 0, w, h);
              var data = ctx.getImageData(0, 0, w, h).data;
              var pts = [];
              for (var i = 0; i < data.length; i += 4) {
                if (data[i+3] < 128) continue;
                var r = data[i], g = data[i+1], b = data[i+2];
                if ((r > 242 && g > 242 && b > 242) || (r < 14 && g < 14 && b < 14)) continue;
                pts.push([r, g, b]);
              }
              if (!pts.length) return [];
              var cents = [], step = Math.max(1, Math.floor(pts.length / k));
              for (var c = 0; c < k; c++) cents.push(pts[(c * step) % pts.length].slice());
              for (var it = 0; it < 8; it++) {
                var sums = cents.map(function(){ return [0,0,0,0]; });
                for (var p = 0; p < pts.length; p++) {
                  var best = 0, bd = 1e9;
                  for (var c = 0; c < cents.length; c++) {
                    var dr = pts[p][0]-cents[c][0], dg = pts[p][1]-cents[c][1], db = pts[p][2]-cents[c][2];
                    var d = dr*dr + dg*dg + db*db;
                    if (d < bd) { bd = d; best = c; }
                  }
                  sums[best][0] += pts[p][0]; sums[best][1] += pts[p][1]; sums[best][2] += pts[p][2]; sums[best][3]++;
                }
                for (var c = 0; c < cents.length; c++) {
                  if (sums[c][3] > 0) cents[c] = [sums[c][0]/sums[c][3], sums[c][1]/sums[c][3], sums[c][2]/sums[c][3]];
                }
              }
              return cents.map(function(c){
                return '#' + c.map(function(v){ return ('0' + Math.round(v).toString(16)).slice(-2); }).join('');
              });
            }
            var _lastImg = null;
            function _runImgExtract() {
              if (!_lastImg) return;
              var kEl = document.getElementById('pip_img_k');
              var k = kEl ? parseInt(kEl.value, 10) : 7;
              var hexes = _extractKMeans(_lastImg, k);
              var pv = document.getElementById('pip_img_preview_swatches');
              if (pv) {
                pv.innerHTML = hexes.map(function(h){
                  return '<span title=\"'+h+'\" style=\"display:inline-block;width:20px;height:20px;border-radius:4px;border:1px solid rgba(0,0,0,0.2);background:'+h+';\"></span>';
                }).join('');
              }
              if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('pip_extracted_hex', hexes.join(','));
            }
            var imgFile = document.getElementById('pip_img_file');
            var imgK = document.getElementById('pip_img_k');
            var dropz = document.getElementById('pip_img_dropzone');
            if (imgK) imgK.addEventListener('input', function(){
              var kv = document.getElementById('pip_img_k_val'); if (kv) kv.textContent = imgK.value;
              _runImgExtract();
            });
            function _loadImgFile(f) {
              if (!f) return;
              var rd = new FileReader();
              rd.onload = function(ev){
                var im = new Image();
                im.onload = function(){ _lastImg = im; _runImgExtract(); };
                im.src = ev.target.result;
              };
              rd.readAsDataURL(f);
            }
            if (imgFile) imgFile.addEventListener('change', function(e){ _loadImgFile(e.target.files[0]); });
            if (dropz) dropz.addEventListener('paste', function(e){
              var items = (e.clipboardData || {}).items || [];
              for (var i = 0; i < items.length; i++) {
                if (items[i].type && items[i].type.indexOf('image') === 0) {
                  _loadImgFile(items[i].getAsFile()); break;
                }
              }
            });
            var swObs = new MutationObserver(function(){
              var activeCvd = pip.querySelector('.pip-cvd-btn.active');
              if (activeCvd) window.__tsApplyCvd(activeCvd.getAttribute('data-cvd'));
              if (window.__tsSyncDockDots) window.__tsSyncDockDots();
            });
            var swEl = document.getElementById('global_palette_swatches');
            if (swEl) swObs.observe(swEl, { childList: true, subtree: true });
          })();
        "))
      ),
      tags$script(HTML("
        (function(){
          var el = document.getElementById('global_palette_pip');
          var hdr = document.getElementById('global_palette_pip_header');
          if (!el || !hdr) return;
          var dx = 0, dy = 0, sx = 0, sy = 0;
          hdr.onmousedown = function(e) {
            if (e.target.closest('button')) return;
            e.preventDefault();
            sx = e.clientX; sy = e.clientY;
            document.onmouseup = function() { document.onmouseup = null; document.onmousemove = null; };
            document.onmousemove = function(ev) {
              dx = sx - ev.clientX; dy = sy - ev.clientY;
              sx = ev.clientX; sy = ev.clientY;
              el.style.right = 'auto'; el.style.bottom = 'auto';
              el.style.top = Math.max(8, el.offsetTop - dy) + 'px';
              el.style.left = Math.max(8, el.offsetLeft - dx) + 'px';
            };
          };
          var cvs = document.getElementById('pip_chroma_wheel');
          if (cvs && cvs.getContext) {
            var ctx = cvs.getContext('2d');
            var r = cvs.width / 2;
            var cx = r, cy = r;
            var img = ctx.createImageData(cvs.width, cvs.height);
            for (var y = 0; y < cvs.height; y++) {
              for (var x = 0; x < cvs.width; x++) {
                var dx0 = x - cx, dy0 = y - cy;
                var dist = Math.sqrt(dx0*dx0 + dy0*dy0);
                var idx = (y * cvs.width + x) * 4;
                if (dist <= r) {
                  var hue = (Math.atan2(dy0, dx0) * 180 / Math.PI + 360) % 360;
                  var sat = dist / r;
                  var c = sat, h6 = hue / 60, xval = c * (1 - Math.abs(h6 % 2 - 1));
                  var r1=0, g1=0, b1=0;
                  if (h6 < 1) { r1=c; g1=xval; }
                  else if (h6 < 2) { r1=xval; g1=c; }
                  else if (h6 < 3) { g1=c; b1=xval; }
                  else if (h6 < 4) { g1=xval; b1=c; }
                  else if (h6 < 5) { r1=xval; b1=c; }
                  else { r1=c; b1=xval; }
                  var m = 1 - c;
                  img.data[idx] = Math.round((r1+m)*255);
                  img.data[idx+1] = Math.round((g1+m)*255);
                  img.data[idx+2] = Math.round((b1+m)*255);
                  img.data[idx+3] = 255;
                }
              }
            }
            ctx.putImageData(img, 0, 0);
            cvs.addEventListener('click', function(ev) {
              var rect = cvs.getBoundingClientRect();
              var px = Math.floor(ev.clientX - rect.left);
              var py = Math.floor(ev.clientY - rect.top);
              var d = ctx.getImageData(px, py, 1, 1).data;
              if (d[3] === 0) return;
              var hex = '#' + [d[0], d[1], d[2]].map(function(v){
                var s = v.toString(16).toUpperCase();
                return s.length < 2 ? '0' + s : s;
              }).join('');
              if (window.Shiny) Shiny.setInputValue('pip_wheel_hex', hex, {priority: 'event'});
            });
          }
          if (window.Shiny && !window.__tsPipSyncReg) {
            window.__tsPipSyncReg = true;
            Shiny.addCustomMessageHandler('ts_pip_sync_inputs', function(msg) {
              if (!msg || !window.Shiny) return;
              var normHex = function(h) {
                if (!h || typeof h !== 'string') return h;
                return /^#[0-9A-Fa-f]{8}$/.test(h) ? h.slice(0, 7).toUpperCase() : h.toUpperCase();
              };
              if (Array.isArray(msg.hex)) {
                msg.hex.forEach(function(hx, idx) {
                  var nh = normHex(hx);
                  var hid = 'pip_hex_' + (idx + 1);
                  var p = document.getElementById(hid + '_picker');
                  var t = document.getElementById(hid);
                  if (p) p.value = nh;
                  if (t) t.value = nh;
                  Shiny.setInputValue(hid, nh, {priority: 'event'});
                });
              }
              if (msg.grad) {
                ['low', 'mid', 'high'].forEach(function(k) {
                  if (msg.grad[k]) {
                    var nh = normHex(msg.grad[k]);
                    var gid = 'pip_grad_' + k;
                    var p = document.getElementById(gid + '_picker');
                    var t = document.getElementById(gid + '_txt');
                    if (p) p.value = nh;
                    if (t) t.value = nh;
                    Shiny.setInputValue(gid, nh, {priority: 'event'});
                    var scId = 'sc-viz-sc_grad_' + k;
                    var el = document.getElementById(scId);
                    if (el) el.value = nh;
                    Shiny.setInputValue(scId, nh, {priority: 'event'});
                  }
                });
              }
              if (msg.roles) {
                ['up', 'down', 'ns'].forEach(function(k) {
                  if (msg.roles[k]) {
                    var nh = normHex(msg.roles[k]);
                    var rid = 'pip_role_' + k;
                    var p = document.getElementById(rid + '_picker');
                    var t = document.getElementById(rid + '_txt');
                    if (p) p.value = nh;
                    if (t) t.value = nh;
                    Shiny.setInputValue(rid, nh, {priority: 'event'});
                  }
                });
              }
            });
          }
        })();
      "))
    ),
    div(
      id = "global_scratchpad_pip",
      class = "card shadow-lg border-info",
      style = "display:none; position:fixed; bottom:18px; right:18px; width:345px; max-height:78vh; overflow-y:auto; z-index:1045;",
      div(
        id = "global_scratchpad_pip_header",
        class = "card-header bg-info text-white d-flex justify-content-between align-items-center py-2 px-3",
        style = "cursor:move; user-select:none;",
        span(class = "small fw-bold", i18n$t("🧬 Panier d'étude Cross-Omics")),
        div(
          class = "d-flex align-items-center gap-1",
          tags$button(
            type = "button",
            id = "scratchpad_shade_btn",
            class = "btn btn-link text-white p-0 px-1 text-decoration-none ts-shade-btn",
            style = "font-size:0.85rem;line-height:1;",
            title = "Replier / Déplier (Window-shade)",
            onclick = "if(window.__tsDock){window.__tsDock.toggleShade('global_scratchpad_pip');}",
            "▾"
          ),
          tags$button(
            type = "button",
            id = "scratchpad_minimize_btn",
            class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
            style = "font-size:0.95rem;line-height:1;",
            title = "Réduire dans le dock",
            onclick = "if(window.__tsDock){window.__tsDock.minimize('global_scratchpad_pip','ts_dock_pill_scratchpad');}",
            "—"
          ),
          tags$button(
            type = "button",
            class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
            style = "font-size:1.1rem;line-height:1;",
            `aria-label` = "Close",
            onclick = "if(window.__tsDock){window.__tsDock.minimize('global_scratchpad_pip','ts_dock_pill_scratchpad');}",
            "×"
          )
        )
      ),
      div(
        class = "card-body p-3",
        p(class = "small text-muted mb-2",
          i18n$t("Panier transversal partagé entre Bulk DE, Single-Cell et Spatial.")),
        uiOutput("scratchpad_status_ui"),
        div(
          class = "mt-2",
          textAreaInput(
            "scratchpad_paste_input",
            NULL,
            rows = 2,
            width = "100%",
            placeholder = .tr_plain("Coller gènes (ex: TP53, CD4, PTPRC ou c(...))")
          )
        ),
        div(
          class = "d-flex gap-1 mt-1",
          actionButton("scratchpad_add_btn", i18n$t("➕ Ajouter"), class = "btn-info btn-sm flex-fill fw-semibold"),
          tags$button(
            type = "button",
            id = "scratchpad_copy_r_btn",
            class = "btn btn-outline-secondary btn-sm flex-fill",
            onclick = "if(window.__tsCopyScratchpadR){window.__tsCopyScratchpadR(this);}",
            "📋 Copier R"
          ),
          actionButton("scratchpad_clear_btn", i18n$t("🗑️ Vider"), class = "btn-outline-danger btn-sm")
        ),
        div(
          class = "d-flex flex-wrap gap-1 mt-2 pt-2 border-top",
          actionButton("cart_pin_sc_cluster", i18n$t("+ Clusters SC"), class = "btn-outline-info btn-xs flex-fill", style = "font-size:0.72rem;"),
          actionButton("cart_pin_spatial_roi", i18n$t("+ ROIs Spatial"), class = "btn-outline-success btn-xs flex-fill", style = "font-size:0.72rem;"),
          actionButton("cart_pin_bulk_sig", i18n$t("+ Signature DE"), class = "btn-outline-warning btn-xs flex-fill", style = "font-size:0.72rem;")
        )
      ),
      tags$script(HTML("
        (function(){
          var el = document.getElementById('global_scratchpad_pip');
          var hdr = document.getElementById('global_scratchpad_pip_header');
          if (!el || !hdr) return;
          hdr.addEventListener('dblclick', function(e){
            if (!e.target.closest('button') && window.__tsDock) window.__tsDock.toggleShade('global_scratchpad_pip');
          });
          var dx = 0, dy = 0, sx = 0, sy = 0;
          hdr.onmousedown = function(e) {
            if (e.target.closest('button')) return;
            e.preventDefault();
            sx = e.clientX; sy = e.clientY;
            document.onmouseup = function() { document.onmouseup = null; document.onmousemove = null; };
            document.onmousemove = function(ev) {
              dx = sx - ev.clientX; dy = sy - ev.clientY;
              sx = ev.clientX; sy = ev.clientY;
              el.style.right = 'auto'; el.style.bottom = 'auto';
              el.style.top = Math.max(8, el.offsetTop - dy) + 'px';
              el.style.left = Math.max(8, el.offsetLeft - dx) + 'px';
            };
          };
          window.__tsCopyScratchpadR = function(btn) {
            var box = document.getElementById('scratchpad_status_ui');
            var rTxt = box ? (box.querySelector('[data-r-vec]') || {}).getAttribute('data-r-vec') : null;
            var txt = rTxt || 'character(0)';
            if (navigator.clipboard && navigator.clipboard.writeText) {
              navigator.clipboard.writeText(txt).catch(function(){});
            }
            var old = btn.textContent;
            btn.textContent = '✓ Copié !';
            setTimeout(function(){ btn.textContent = old; }, 1400);
          };
          if (window.Shiny && Shiny.addCustomMessageHandler) {
            Shiny.addCustomMessageHandler('ts_scratchpad_badge', function(msg) {
              var txt = (msg && typeof msg.count !== 'undefined') ? String(msg.count) : '0';
              var b = document.getElementById('ts_dock_count_scratchpad');
              if (b) b.textContent = txt;
              document.querySelectorAll('.ts-study-cart-badge').forEach(function(el) {
                el.textContent = txt;
              });
            });
          }
        })();
      "))
    )
  )
)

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

  # ── DEV-ONLY STATUS BADGE ─────────────────────────────────────────────────
  # A LIGHTWEIGHT, DEDICATED reactive state — deliberately NOT derived from
  # global_data, Seurat objects, matrices, plots, reports or long-running jobs.
  # Deriving it from any of those would (a) invalidate expensive reactives on
  # every protocol beat and (b) couple a dev affordance to the data path. This
  # value is written ONLY on a real protocol transition (see `.drive$events`).
  drive_state <- shiny::reactiveVal(ts_drive_badge_model())

  # DSTV-3 (C2) — the activity line's dedicated reactive state, on the SAME
  # discipline as the badge above: written ONLY when the emitter actually
  # wrote state.json (one event per real hash change, drained below in the
  # poller), never on an idle tick — zero re-render churn (fiche :85/:103).
  drive_activity <- shiny::reactiveVal(NULL)

  # This session is "selected" when ready.json names ITS token. With several
  # tabs open the last one to boot owns the file, so only that tab badges.
  .drive_selected <- function() {
    hb <- ts_drive_read_ready()
    !is.null(hb) && identical(as.character(hb$session_token), .drive$token)
  }

  # Read the badge view. `visible` is FALSE unless the dev protocol is on, the
  # session is live and selected, and it is armed — so in every other case
  # `output$drive_badge` renders NOTHING and the UI is untouched.
  output$drive_badge <- shiny::renderUI({
    st <- drive_state()
    vis <- ts_drive_badge_visible(
      enabled     = identical(Sys.getenv("TRANSCRIPTO_DEV_DRIVE"), "1"),
      interactive = isTRUE(ts_drive_interactive()),
      selected    = .drive_selected(),
      armed       = isTRUE(.drive$armed()),
      state       = st$state
    )
    if (!vis) return(NULL)
    ts_drive_badge_ui(ts_drive_badge_view(st))
  })

  # Chantier 6 (2026-11-08) — écho badge des runs FAITS À LA SOURIS. Les
  # modules publient `global_data$badge_ui_run <- list(module=, action=)` à la
  # fin d'un run réussi ; ce seul observateur le projette sur le badge (état
  # "ui", pas de seq drive). Un événement drive ultérieur réécrit le badge
  # par-dessus — l'écho ne masque jamais la vérité du protocole.
  shiny::observeEvent(global_data$badge_ui_run, {
    r <- global_data$badge_ui_run
    if (!is.list(r) || is.null(r$module)) return()
    m <- ts_drive_badge_model()
    m$state <- "ui"
    m$module <- r$module
    m$action <- r$action %||% ""
    drive_state(m)
  }, ignoreNULL = TRUE)

  # Chantier 6 — bannière last-wins : cette page N'EST PAS la session
  # pilotée. Réactive via drive_control (rafraîchi à chaque battement) — la
  # lecture ready.json de .drive_selected() est non réactive par elle-même.
  output$drive_not_selected_note <- shiny::renderUI({
    ctl <- drive_control()
    if (!isTRUE(ts_drive_interactive())) return(NULL)
    if (is.null(ctl)) return(NULL)
    # la note n'a de sens que si le protocole VIT (une session drive est
    # attachée quelque part — ready.json existe) et que ce n'est pas nous
    if (is.null(ts_drive_read_ready())) return(NULL)
    if (.drive_selected()) return(NULL)
    htmltools::tags$span(
      id = "ts_drive_not_selected",
      style = paste("display:inline-block; font-size:11px; padding:2px 8px;",
                    "border-radius:10px; background:rgba(108,117,125,.15);",
                    "color:#6c757d; vertical-align:middle;"),
      "\U0001f4c4 Cette page n'est pas la session pilot\u00e9e (le drive pilote un autre onglet)."
    )
  })

  # ── AGENT CONTROL PANEL — the human's side of `arm.json` ──────────────────
  # A dedicated, CHEAP reactive state on the same discipline as the badge: the
  # projection is recomputed on every protocol beat (two small reads the tick
  # already performs), but the reactive value is written ONLY when it CHANGED —
  # a `set()` per beat would repaint the sidebar 1.25 times per second and steal
  # focus from whatever the human is typing.
  #
  # Why it exists at all: the drive was ONE-WAY on `arm.json`. Only an external
  # agent wrote it, so a human had no way to tell whether an agent held the
  # session — MEASURED 2026-10-24, where the operator could not see the drive at
  # all and every symptom read as "the app ignores the agent".
  drive_control <- shiny::reactiveVal(NULL)

  .drive_control_now <- function() {
    ts_drive_control_state(
      token       = .drive$token,
      interactive = isTRUE(ts_drive_interactive()),
      ready       = ts_drive_read_ready(),
      arm         = ts_drive_read_json(ts_drive_path("arm.json")),
      # The wildcard is the launcher's privilege: `TRANSCRIPTO_DEV_DRIVE=1` is
      # set for that process only (tools/launch_dev_drive.R), never in .Renviron.
      wildcard_ok = identical(Sys.getenv("TRANSCRIPTO_DEV_DRIVE"), "1")
    )
  }

  .drive_control_refresh <- function(force = FALSE) {
    st <- .drive_control_now()
    if (isTRUE(force) || !identical(st, drive_control())) drive_control(st)
    invisible(st)
  }

  # First paint: the panel must be honest BEFORE the first tick (~800 ms).
  .drive_control_refresh(force = TRUE)

  # FIX 2026-11-08 (feedback opérateur) — checkpoints de session ON PAR DÉFAUT
  # quand l'agent pilote CETTE session. Déclencheur : drive_control() passe à
  # state="armed" (armed_self ou armed_wildcard — l'agent tient le handshake).
  # Le flip passe par bslib::update_switch sur l'input namespacé
  # "session_ckpt-enabled" : le module ASR-3 exécute donc son chemin
  # d'activation ÉPROUVÉ (publisher enregistré, pool booté, scan du magasin),
  # sans duplication de logique. Garde UNIQUETÉ (flag une fois par session) :
  # un flip manuel OFF de l'opérateur pendant une session agent n'est JAMAIS
  # écrasé (les battements suivants re-déclenchent l'observer — heartbeat_n
  # change — mais le flag bloque) ; l'observateur n'active que vers ON, ne
  # désactive jamais. Rétention : le défaut moteur vaut déjà 3 checkpoints
  # par dataset (TS_SESSION_CHECKPOINT_RETENTION_N, session_checkpoint.R:68)
  # et la purge au-delà de N conserve les plus récents — « garder les 3
  # derniers, jamais plus » est donc le comportement existant, sans réglage
  # supplémentaire. OFF sans drive : inchangé (contrat ASR §4 opt-in humain).
  .drive_ckpt_auton <- shiny::reactiveVal(FALSE)
  shiny::observeEvent(drive_control(), {
    st <- drive_control()
    if (!is.list(st) || !identical(st$state, "armed")) return(invisible(NULL))
    if (isTRUE(.drive_ckpt_auton())) return(invisible(NULL))
    .drive_ckpt_auton(TRUE)
    if (isTRUE(input[["session_ckpt-enabled"]])) return(invisible(NULL))
    bslib::update_switch(id = "session_ckpt-enabled", value = TRUE,
                         session = session)
  })

  output$drive_control_ui <- shiny::renderUI({
    global_data$language                      # re-render on language switch
    st <- drive_control()
    if (is.null(st)) return(NULL)
    label <- switch(
      st$state,
      unavailable  = .tr("Contr\u00f4le agent indisponible (session non interactive)"),
      no_handshake = switch(
        st$reason,
        other_session     = .tr("Un autre onglet d\u00e9tient le handshake agent"),
        handshake_invalid = .tr("Handshake agent invalide"),
        .tr("Aucun handshake agent publi\u00e9 pour cette session")
      ),
      idle = switch(
        st$reason,
        arm_invalid = .tr("Aucun agent \u2014 arm.json illisible, vous gardez le contr\u00f4le"),
        .tr("Aucun agent \u2014 vous gardez le contr\u00f4le")
      ),
      armed = switch(
        st$reason,
        armed_wildcard = .tr("AGENT EN CONTR\u00d4LE (wildcard dev)"),
        .tr("AGENT EN CONTR\u00d4LE \u2014 cette session est pilot\u00e9e")
      ),
      armed_other = switch(
        st$reason,
        wildcard_refused = .tr("Armement wildcard refus\u00e9 (lanceur dev requis)"),
        .tr("Une autre session est arm\u00e9e")
      ),
      ""
    )
    # ONE button, and its label states the direction. The three flags are
    # mutually exclusive by construction (idle arms, armed disarms, armed_other
    # may be taken over), so there is no ambiguous case to handle — and when
    # none holds (no handshake) no button is offered, because there is nothing
    # this tab may honestly do.
    btn <- if (isTRUE(st$can_arm)) {
      shiny::actionButton("drive_control_toggle",
                          .tr("Donner le contr\u00f4le \u00e0 un agent"),
                          class = "btn-xs btn-outline-warning w-100 mt-2")
    } else if (isTRUE(st$can_disarm)) {
      shiny::actionButton("drive_control_toggle",
                          .tr("Reprendre le contr\u00f4le"),
                          class = "btn-xs btn-outline-success w-100 mt-2")
    } else if (isTRUE(st$can_takeover)) {
      # A leftover arm.json from a session that no longer exists must not lock
      # the operator out of their own app (MEASURED live, :6515). The takeover
      # is an explicit click, and it only ever writes OUR token.
      shiny::actionButton("drive_control_toggle",
                          .tr("Reprendre le contr\u00f4le pour cette session"),
                          class = "btn-xs btn-outline-warning w-100 mt-2")
    } else NULL
    ts_drive_control_ui(
      st, label = label, button = btn,
      # The human has to be able to NAME this session when an agent is attached
      # (`transcripto_drive_status` publishes the same derived id), otherwise
      # "drive my session" is ambiguous as soon as a second tab exists.
      # MEASURED 2026-10-26: the fixed label "ID de session :" made a conflict
      # state read as if the DISPLAYED id were the other session's, when it is
      # always THIS connection's own derived id — the label now says which.
      session_id    = .drive$session_id,
      session_label = switch(
        st$state,
        armed        = .tr("ID de session (donnez-le \u00e0 l'agent) :"),
        armed_other  = .tr("Votre connexion (non arm\u00e9e) :"),
        no_handshake = .tr("Votre connexion (sans handshake) :"),
        .tr("ID de session :")
      ),
      hint = .tr("Un agent externe (MCP) peut piloter cette session pour des tests ou du d\u00e9bogage. L'app applique arm.json au tick suivant (~800 ms).")
    )
  })

  # DSTV-3 (C2/C3) — the agent-activity line: « Agent : module X — action A —
  # il y a Ns ». The reactive state (`drive_activity`) is written ONLY on a
  # real state.json write (hash change, drained in the poller above) — the
  # renderUI NEVER re-runs on an idle tick. The display gates live HERE, not
  # in the drain: interactive (the protocol gate), the headless discriminant
  # (fiche :87 « une session headless n'affiche rien de nouveau ») and armed
  # (the line says « Agent : » — an unarmed session is the human navigating).
  # The event carries armed, so the DISARM write is what removes the line
  # without a second subscription. Absent view => NO element at all (the
  # `sprintf("… : %s", "")` trap, same rule as the session line above).
  output$drive_activity_line <- shiny::renderUI({
    global_data$language                      # re-render on language switch
    view <- drive_activity()
    if (is.null(view)) return(NULL)
    if (!isTRUE(ts_drive_activity_visible(
          interactive = isTRUE(ts_drive_interactive()),
          viewer      = view$viewer,
          armed       = isTRUE(view$armed)))) return(NULL)
    age <- sprintf("%.0f", max(0, suppressWarnings(as.numeric(view$age_s)[1])))
    # ASR-5 (contrat SESSION_CHECKPOINT_RESTORE_CONTRACT.md §8 row ASR-5) :
    # la santé checkpoint de la ligne sessions[] est rendue en ligne
    # secondaire — le champ est déjà rédigé/borné par la vue
    # (ts_drive_activity_view) ; absent -> AUCUN élément (le piège
    # sprintf("… : %s", ""), même règle que la ligne d'activité au-dessus).
    ck_txt <- suppressWarnings(as.character(view$checkpoint)[1])
    ck_bit <- if (is.null(ck_txt) || is.na(ck_txt) || !nzchar(ck_txt)) NULL else
      shiny::div(
        style = "font-size:0.68rem; margin-top:1px; line-height:1.25;",
        sprintf(.tr("Checkpoint : %s"), ck_txt)
      )
    shiny::div(
      id = "ts_drive_activity_line",
      style = "margin-top:4px; font-size:0.72rem; line-height:1.3;",
      sprintf(.tr("Agent : module %s \u2014 action %s \u2014 il y a %s s"),
              view$module, view$action, age),
      ck_bit
    )
  })

  # Arm / disarm. The STATE decides the direction, never the click count: the
  # button label and the write must not be able to disagree.
  observeEvent(input$drive_control_toggle, {
    st <- drive_control()
    if (is.null(st)) return()
    target <- isTRUE(st$can_arm) || isTRUE(st$can_takeover)  # else take it back
    res <- ts_drive_write_arm(.drive$token, target)
    if (!isTRUE(res$wrote)) {
      showNotification(paste0(.tr("\u00c9chec du contr\u00f4le agent : "), res$reason),
                       type = "error", duration = 8)
      return(invisible(NULL))
    }
    .drive_control_refresh(force = TRUE)
    showNotification(
      if (target) .tr("Contr\u00f4le donn\u00e9 \u00e0 l'agent \u2014 il peut piloter cette session.")
      else .tr("Contr\u00f4le repris \u2014 l'agent ne peut plus piloter cette session."),
      type = "message", duration = 5
    )
    invisible(NULL)
  }, ignoreInit = TRUE)

  # The ONE reactive beat of the protocol. `invalidateLater()` is the only
  # polling style used (spec §6) — not `reactiveFileReader`, to avoid a second
  # mechanism. `R/` carries the decision; this observer only beats the heart.
  #
  # No `isolate()` is needed on `global_data`: the tick runs INSIDE this
  # observer, so reads of the reactiveValues are legitimately reactive. An
  # `isolate()` wrapper would ALSO be possible; what is forbidden is reading a
  # reactive value outside any reactive consumer.
  observe({
    # The single gate keeping production inert (spec §1).
    if (!isTRUE(ts_drive_interactive())) return()
    invalidateLater(.drive$poll_ms, session)

    tick <- .drive$on_tick(
      global_data,
      # `effects()` is how the poller reaches module-owned counters without any
      # reactive machinery living in R/. Two modes: bump one button, or list a
      # module's announced tokens.
      effects = function(input_id, mode = "bump", module = NULL, request = NULL) {
        # G3: `import_file` does NOT touch a counter. It calls the module's
        # published IMPORTER with an already-validated request. Returning NULL
        # means "no importer published", which the watcher reports as a missing
        # SEAM — never as a rejected file. Handled BEFORE the registry guard
        # below, because `ts_drive_importer_of()` does its own lookup and a
        # missing registry is one of the cases it already answers.
        if (identical(mode, "import")) {
          imp <- ts_drive_importer_of(global_data, module)
          if (is.null(imp)) return(NULL)
          return(imp(request))
        }
        # S2: `export_result` reaches a module's published EXPORTER, exactly as
        # `import_file` reaches its importer, and for the same reason it is handled
        # HERE and before the registry guard: the exporter is a function the poller
        # calls, not a counter it increments.
        #
        # MEASURED, and the omission was invisible offline. This branch was missing
        # at first, so an unknown `mode` fell THROUGH to the registry path below,
        # which returned atomic `FALSE` (an empty `ids` loop), and the watcher's
        # `!isTRUE(out$ok)` then raised "$ operator is invalid for atomic vectors".
        # The error escaped the ONE reactive beat, so the poller observer DIED: the
        # handshake stopped being rewritten and the session was reported lost. The
        # unit tests could not see it because they supply their own `effects` stub,
        # so only a live session found it — which is the whole argument for running
        # the real app.
        #
        # `exp()` takes NO ARGUMENTS, and that is deliberate. The module publishes a
        # closure over ITS OWN `shared_rv`, so the route is bound to the state that
        # produced the result and cannot be pointed at another module's store. It
        # also means this seam needs no `shared_rv`, which does not exist at app
        # scope (see the note at :699) — passing one here was the second, quieter
        # version of the same mistake.
        if (identical(mode, "export")) {
          exp <- ts_drive_export_of(global_data, module)
          if (is.null(exp)) return(NULL)
          return(exp())
        }
        reg <- global_data$drive_registry
        if (!is.environment(reg)) {
          # Should be unreachable: the registry is created a few lines above.
          # If it ever isn't, the protocol must SAY so rather than report a
          # silently unbound button (which would read as "G2 not implemented").
          message("[drive] drive_registry is missing — button binds unavailable")
          if (identical(mode, "tokens")) return(list())
          return(FALSE)
        }
        ids <- if (identical(mode, "tokens")) {
          if (is.null(module)) ls(reg) else ls(reg)[vapply(ls(reg), function(i) {
            identical(ts_drive_module_of(i), module)
          }, logical(1))]
        } else if (is.null(input_id)) {
          character(0)
        } else {
          input_id
        }
        if (identical(mode, "tokens")) {
          return(stats::setNames(lapply(ids, function(i) reg[[i]]), ids))
        }
        ok <- FALSE
        for (i in ids) ok <- isTRUE(ts_drive_bump_token(reg[[i]])) || ok
        ok
      }
    )

    # Navigation is an EFFECT (bslib + session), so it is performed here, from
    # the one-shot plan the tick stored. A plan is read ONCE: an idle tick
    # afterwards must not replay a tab jump the human has since undone.
    plan <- .drive$pending_nav()
    if (!is.null(plan)) ts_drive_perform_nav(session, plan)

    # Badge: apply ONLY the transitions the tick actually produced. An idle
    # tick returns an empty list, so the badge is untouched — no reactive
    # invalidation, no repaint, nothing. This keeps the badge OBSERVATIONAL:
    # it never triggers a pipeline, never touches `input`, never clears data.
    evs <- .drive$pending_events()
    if (length(evs) > 0L) {
      st <- drive_state()
      for (e in evs) {
        st <- ts_drive_badge_advance(
          st, e$event, status = e$status, ack_seq = e$ack_seq,
          module = e$module, action = e$action,
          elapsed_s = e$elapsed_s, error = e$error
        )
      }
      drive_state(st)
    }

    # Activity line (DSTV-3, C2): drain the ONE-SHOT events the emitter queued
    # on each real state.json write — the hash-change subscription the fiche
    # asks for (:85). No write -> empty list -> the reactive state is untouched
    # -> zero churn. The LAST event is the current truth; the DISPLAY gates
    # (interactive / headless / armed) live in the renderUI below, so an
    # unarmed write is what makes the line disappear when the agent lets go.
    acts <- ts_drive_pending_activity_events()
    if (length(acts) > 0L) {
      drive_activity(ts_drive_activity_view(acts[[length(acts)]]))
    }

    # Agent control: recompute the projection on every beat, but publish it to
    # the sidebar only when it changed (see `.drive_control_refresh`). This is
    # also what makes an arm/disarm written by an EXTERNAL agent visible here
    # within one tick, without polling anything new.
    .drive_control_refresh()
  })
  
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


  # === STATUT DES OBJETS — INDICATEUR DE PROGRESSION GLOBAL (point 8) ===

  output$global_status_panel <- renderUI({
    global_data$language
    .tr <- function(key) {
      tr <- global_data$i18n
      if (is.null(tr)) return(as.character(key))
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) as.character(key))
    }
    
    # ── Single-Cell state ────────────────────────────────────────────────
    
    sc_state <- if (is.null(global_data$sc_obj)) {
      
      list(icon = "⚪", label = .tr("Single-Cell"), detail = .tr("Aucune donnée"))
      
    } else {
      
      n_cells   <- ncol(global_data$sc_obj)
      
      n_samples <- length(unique(global_data$sc_obj$orig.ident))
      
      has_clusters <- "seurat_clusters" %in% colnames(global_data$sc_obj@meta.data)
      
      list(
        
        icon   = if (has_clusters) "🟢" else "🟡",
        
        label  = .tr("Single-Cell"),
        
        detail = paste0(format(n_cells, big.mark = ","), " ", .tr("cellules,"), " ", n_samples, " ", .tr("échantillon(s)"), if (has_clusters) paste0(" ", .tr("— pipeline exécuté")) else paste0(" ", .tr("— pipeline non lancé")))
        
      )
      
    }
    
    
    
    # ── Bulk state ───────────────────────────────────────────────────────
    
    bulk_state <- if (is.null(global_data$bulk_obj)) {
      
      list(icon = "⚪", label = .tr("Bulk RNA"), detail = .tr("Aucune donnée"))
      
    } else {
      
      n_samples <- ncol(global_data$bulk_obj$counts)
      
      list(
        
        icon   = "🟢",
        
        label  = .tr("Bulk RNA"),
        
        detail = .t_fmt(.tr("{n} échantillon(s) importé(s)"), n = n_samples)
        
      )
      
    }
    
    
    
    # ── Spatial state ────────────────────────────────────────────────────
    
    spatial_state <- if (is.null(global_data$spatial_obj)) {
      
      list(icon = "⚪", label = .tr("Spatial"), detail = .tr("Aucune donnée"))
      
    } else {
      
      obj <- global_data$spatial_obj
      
      n_total  <- obj$n_total %||% ncol(obj$sketch)
      
      n_sketch <- ncol(obj$sketch)
      
      disk_ok  <- !is.null(obj$bpcells_dir) && dir.exists(obj$bpcells_dir)
      
      n_ds     <- length(global_data$spatial_datasets)
      
      list(
        
        icon   = if (disk_ok) "🟢" else "🟠",
        
        label  = .tr("Spatial"),
        
        detail = paste0(format(n_total, big.mark = ","), " ", .tr("elements"), " (", format(n_sketch, big.mark = ","), " ", .tr("en RAM, sketch"), ")",
                         
                         if (!disk_ok) paste0(" ", .tr("— disque introuvable")) else "",
                         
                         if (n_ds > 1) paste0(" ", .t_fmt(.tr("— {n} échantillons charges"), n = n_ds)) else "",
                         
                         if (!is.null(global_data$spatial_reference)) {
                           
                           paste0(" ", .t_fmt(.tr("— référence partagée : {c} cellules"), c = format(global_data$spatial_reference$n_cells %||% 0, big.mark = ",")))
                           
                         } else "")
        
      )
      
    } 
    
    
    
    render_row <- function(state) {
      
      div(style = "padding:4px 0;border-bottom:1px solid #eee;font-size:0.82rem;",
          
          tags$strong(paste(state$icon, state$label)),
          
          tags$br(),
          
          tags$span(style = "color:#666;", state$detail))
      
    }
    
    
    
    tagList(render_row(sc_state), render_row(bulk_state), render_row(spatial_state))
    
  })
  
  
  
  # === SAUVEGARDE / CHARGEMENT DE SESSION (point 7) ===
  
  # Lane 3b (2026-11-14) : la ré-injection des résultats d'analyse doit
  # passer APRÈS les purges du cycle de chargement — l'observer d'epoch de
  # mod_sc (F08) purge shared_rv$velocity_result et l'observer sc_obj de
  # mod_sc_velocity RESET le panneau ; les observers s'exécutent dans l'ordre
  # de création, celui-ci étant créé APRÈS mod_sc_server(), il s'exécute
  # APRÈS ces purges dans le MÊME cycle de flush que le bump d'epoch. Les
  # hooks one-shot des modules (velocity_restore / communication_restore)
  # s'exécutent ensuite au cycle suivant, plus aucune purge en attente.
  observeEvent(global_data$session_results_pending, {
    pay <- global_data$session_results_pending
    global_data$session_results_pending <- NULL  # one-shot
    if (!is.list(pay)) return()
    shared <- global_data$sc_shared
    if (!is.null(shared)) {
      if (!is.null(pay$velocity_restore)) {
        shared$velocity_restore <- pay$velocity_restore
      }
      if (!is.null(pay$communication_restore)) {
        shared$communication_restore <- pay$communication_restore
      }
      if (!is.null(pay$provenance)) shared$provenance <- pay$provenance
      # P4.1b (gap n°3) : panier de viz du rapport SC — ré-appliqué TEL QUEL.
      # Affectation INCONDITIONNELLE : un snapshot antérieur sans panier le
      # laisse VIDE (le bump d'epoch l'a déjà purgé — jamais de panier d'un
      # ancien monde mélangé au monde restauré).
      shared$report_viz_list <- pay$report_viz_list %||% list()
      if (is.list(pay$sc_extra)) {
        for (nm in names(pay$sc_extra)) {
          val <- pay$sc_extra[[nm]]
          if (!is.null(val)) shared[[nm]] <- val
        }
      }
    }
    bulk_rv <- global_data$bulk_shared_rv
    if (!is.null(bulk_rv) && is.list(pay$bulk_restore)) {
      for (nm in names(pay$bulk_restore)) {
        val <- pay$bulk_restore[[nm]]
        if (!is.null(val)) bulk_rv[[nm]] <- val
      }
      if (length(pay$bulk_restore$contrasts %||% list()) > 0L) {
        bulk_rv$de_decl_valid <- TRUE
      }
    }
  })

  # Lane 3 (2026-11-14) : poids estimé du snapshot AVANT écriture — le panneau
  # énonce honnêtement ce qui est embarqué et à quel coût (§K proposition 2).
  output$save_session_weight <- renderText({
    shared <- global_data$sc_shared
    parts <- list(global_data$sc_obj, global_data$sc_datasets,
                  global_data$bulk_obj, global_data$bulk_datasets,
                  global_data$bulk_multi_comparison,
                  global_data$spatial_obj, global_data$spatial_datasets,
                  global_data$spatial_results_cache, global_data$spatial_reference,
                  global_data$spatial_multi_integration)
    extra <- if (!is.null(shared)) list(
      shared$velocity_result, shared$communication_result,
      shared$communication_collection, shared$communication_ccc_registry,
      shared$communication_ccc_comparison, shared$communication_ctx_view,
      shared$report_viz_list, shared$provenance) else list()
    total_bytes <- sum(vapply(c(parts, extra), function(x)
      if (is.null(x)) 0 else as.numeric(object.size(x)), numeric(1)))
    est_mb <- if (exists("ts_estimate_rds_size_mb", mode = "function")) {
      ts_estimate_rds_size_mb(total_bytes)
    } else {
      NA_real_
    }
    total_mb <- if (is.numeric(est_mb) && length(est_mb) == 1L && is.finite(est_mb)) {
      est_mb
    } else {
      total_bytes / 1024^2
    }
    global_data$language
    has_results <- !is.null(shared) &&
      (!is.null(shared$velocity_result) || !is.null(shared$communication_result))
    n_runs <- length(shared$communication_ccc_registry %||% list())
    if (total_mb < 0.1 && !has_results) {
      return(.tr("Snapshot : vide — importez d'abord des données."))
    }
    res_label <- if (has_results) {
      sprintf(.tr("résultats d'analyse (CellChat ×%d run(s), velocity ✓)"), n_runs)
    } else {
      .tr("aucun résultat d'analyse")
    }
    sprintf(.tr("Snapshot estimé ≈ %.0f Mo — datasets + %s."), total_mb, res_label)
  })

  output$save_session_btn <- downloadHandler(
    
    filename = function() paste0("biomentat_session_", Sys.Date(), ".rds"),
    
    content  = function(file) {

      # Lane 3 (2026-11-14) : résultats d'analyse embarqués dans le snapshot —
      # velocity (vecteurs d'embedding consommés par Communication/viz) +
      # communication (table canonique + objet CellChat) + registre comparatif
      # CC-2 + journal de provenance. Référence partagée publiée par
      # mod_sc_server (global_data$sc_shared — NULL avant init du module sc).
      shared <- global_data$sc_shared
      bulk_rv <- global_data$bulk_shared_rv
      bulk_allow <- c(
        "counts_mapped", "counts_original", "mapping_applied", "mapping_summary",
        "mapping_summary_data", "filtered_counts", "vst_mat", "contrasts",
        "active_contrast", "active_condition_col", "pathway_results",
        "pathway_scores", "pathway_db", "pathway_mode", "pathway_padj_method",
        "pathway_dir_results", "pathway_comp_results", "multimethod_de",
        "multimethod_consensus", "wgcna_power", "wgcna_modules",
        "signature_scores", "pattern_result", "dose_result", "survival_km",
        "survival_cox", "network_result", "de_bypass", "de_decl_valid",
        "lfc_thresh", "padj_thresh", "heatmap_top_n", "heatmap_annot",
        "pca_color_by", "pca_shape_by", "pca_manual_colors",
        "volcano_role_colors", "bulk_palette", "provenance"
      )
      bulk_results_snap <- if (!is.null(bulk_rv)) {
        stats::setNames(lapply(bulk_allow, function(k) bulk_rv[[k]]), bulk_allow)
      } else NULL

      session_snapshot <- list(

        sc_obj      = global_data$sc_obj,

        sc_datasets = global_data$sc_datasets,

        bulk_obj    = global_data$bulk_obj,

        bulk_datasets = global_data$bulk_datasets,

        bulk_multi_comparison = global_data$bulk_multi_comparison,

        bulk_results = bulk_results_snap,

        spatial_obj = global_data$spatial_obj,

        spatial_datasets = global_data$spatial_datasets,

        active_spatial_dataset = global_data$active_spatial_dataset,

        spatial_results_cache = global_data$spatial_results_cache,

        spatial_reference = global_data$spatial_reference,

        spatial_multi_integration = global_data$spatial_multi_integration,

        results = if (!is.null(shared)) list(
          velocity_result             = shared$velocity_result,
          velocity_panel_state        = shared$velocity_panel_state,
          communication_result        = shared$communication_result,
          communication_collection    = shared$communication_collection,
          active_communication_sample = shared$active_communication_sample,
          ccc_registry                = shared$communication_ccc_registry,
          ccc_comparison              = shared$communication_ccc_comparison,
          communication_ctx_view      = shared$communication_ctx_view,
          report_viz_list             = shared$report_viz_list,
          provenance                  = shared$provenance,
          markers_data                = shared$markers_data,
          correlated_genes            = shared$correlated_genes,
          corr_target_gene            = shared$corr_target_gene,
          pathway_results             = shared$pathway_results,
          pathway_db                  = shared$pathway_db,
          qc_snapshot                 = shared$qc_snapshot,
          pseudobulk_result           = shared$pseudobulk_result,
          population_rarity_result    = shared$population_rarity_result,
          da_design_result            = shared$da_design_result,
          da_milo_result              = shared$da_milo_result,
          da_sccoda_result            = shared$da_sccoda_result,
          traj_reduction              = shared$traj_reduction,
          traj_method                 = shared$traj_method,
          traj_genes                  = shared$traj_genes
        ) else NULL,

        saved_at        = Sys.time(),

        gene_scratchpad = global_data$gene_scratchpad,

        app_version     = "Biomentat v1.4"

      )

      saveRDS(session_snapshot, file)

      sz <- suppressWarnings(file.info(file)$size)
      if (!is.na(sz)) {
        showNotification(
          sprintf(paste0("💾 Session sauvegardée (%.1f Mo). Résultats d'analyse inclus : ",
                         "velocity %s · communication %s · registre CellChat %d run(s) · contextes CCC %s · panier viz %d."),
                  sz / 1024^2,
                  if (is.null(session_snapshot$results) ||
                      is.null(session_snapshot$results$velocity_result)) "✗" else "✓",
                  if (is.null(session_snapshot$results) ||
                      is.null(session_snapshot$results$communication_result)) "✗" else "✓",
                  length(session_snapshot$results$ccc_registry %||% list()),
                  if (is.null(session_snapshot$results) ||
                      is.null(session_snapshot$results$communication_ctx_view)) "✗" else "✓",
                  length(session_snapshot$results$report_viz_list %||% list())),
          type = "message", duration = 8
        )
      }

    }
    
  )
  
  
  
  observeEvent(input$load_session_file, {
    
    req(input$load_session_file)
    
    
    
    tryCatch({

      # .rda/.RData accepté (contrat RDATA_IMPORT_CONTRACT.md) : workspace à
      # objet unique = snapshot ; multi-objets -> message orientant.
      if (rdata_is_supported_file(input$load_session_file$datapath)) {
        rda_env <- rdata_load_env(input$load_session_file$datapath)
        rda_names <- ls(envir = rda_env)
        if (length(rda_names) > 1L) {
          showNotification(
            "❌ Le fichier .RData contient plusieurs objets — sauvegardez le snapshot de session seul (un objet unique) puis rechargez-le.",
            type = "error", duration = 10
          )
          rdata_free(rda_env)
          return()
        }
        snapshot <- rdata_extract_object(rda_env, rda_names[1])
        rdata_free(rda_env)
      } else {
        snapshot <- readRDS(input$load_session_file$datapath)
      }
      
      
      
      if (!is.list(snapshot) || !all(c("sc_obj", "bulk_obj", "spatial_obj") %in% names(snapshot))) {
        
        showNotification(
          
          "❌ Fichier de session invalide — structure non reconnue.",
          
          type = "error", duration = 8
          
        )
        
        return()
        
      }
      
      
      
      global_data$sc_obj      <- snapshot$sc_obj

      # MD-4 : conteneur absent des snapshots antérieurs — repli list() propre.
      global_data$sc_datasets <- snapshot$sc_datasets %||% list()

      global_data$bulk_obj    <- snapshot$bulk_obj

      # MD-1 : conteneur absent des snapshots antérieurs — repli list() propre.
      global_data$bulk_datasets <- snapshot$bulk_datasets %||% list()

      # MD-2 : résultat de comparaison absent des snapshots antérieurs.
      global_data$bulk_multi_comparison <- snapshot$bulk_multi_comparison %||% NULL

      if (!is.null(snapshot$gene_scratchpad) && is.list(snapshot$gene_scratchpad)) {
        global_data$gene_scratchpad <- snapshot$gene_scratchpad
      }

      global_data$spatial_obj <- snapshot$spatial_obj
      
      global_data$spatial_datasets <- snapshot$spatial_datasets %||%
        (if (!is.null(snapshot$spatial_obj)) {
          stats::setNames(list(snapshot$spatial_obj), snapshot$spatial_obj$project %||% "Échantillon_1")
        } else list())
      
      global_data$active_spatial_dataset <- snapshot$active_spatial_dataset %||%
        (if (length(global_data$spatial_datasets) > 0) names(global_data$spatial_datasets)[1] else NULL)
      
      # v10 (backlog court-terme #2/#1) : absents des sessions sauvegardees
      
      # AVANT cette version -- %||% list()/NULL degrade proprement (cache
      
      # vide / pas de reference partagee) plutot que d'echouer sur un
      
      # snapshot ancien.
      
      global_data$spatial_results_cache <- snapshot$spatial_results_cache %||% list()
      
      global_data$spatial_reference     <- snapshot$spatial_reference %||% NULL
      
      global_data$spatial_multi_integration <- snapshot$spatial_multi_integration %||% NULL
      
      # F08 (revue externe 2026-10-28) : restaurer une session REMPLACE les
      # jeux SC et Bulk. Sans bump d'epoch, les résultats partagés du jeu
      # précédent survivent et le rapport consolidé mélange deux jeux.
      .ts_bump_all_epochs(global_data)

      # Lane 3b (2026-11-14) : la restauration passe par le PENDING PAYLOAD —
      # l'observer session_results_pending (créé après mod_sc_server) réinjecte
      # APRÈS les purges d'epoch/sc_obj du même cycle de flush. Directement
      # poser shared$velocity_result ici = purgé juste après par l'observer
      # d'epoch (bug mesuré par l'opérateur : « velocity nothing saved »).
      # Anciens formats : dégradation HONNÊTE annoncée (pas de restauration
      # silencieuse partielle).
      shared <- global_data$sc_shared
      res <- snapshot$results
      bulk_res <- snapshot$bulk_results
      if ((!is.null(shared) && is.list(res)) || is.list(bulk_res)) {
        sc_extra_keys <- c(
          "markers_data", "correlated_genes", "corr_target_gene",
          "pathway_results", "pathway_db", "qc_snapshot", "pseudobulk_result",
          "population_rarity_result", "da_design_result", "da_milo_result",
          "da_sccoda_result", "traj_reduction", "traj_method", "traj_genes"
        )
        sc_extra_pay <- if (is.list(res)) {
          stats::setNames(lapply(sc_extra_keys, function(k) res[[k]]), sc_extra_keys)
        } else NULL
        if (!is.list(res)) res <- list()
        global_data$session_results_pending <- list(
          velocity_restore = list(
            velocity_result = res$velocity_result,
            panel_state     = res$velocity_panel_state
          ),
          communication_restore = if (!is.null(res$communication_result)) list(
            result        = res$communication_result,
            collection    = res$communication_collection,
            active_sample = res$active_communication_sample,
            ccc_registry  = res$ccc_registry,
            ccc_comparison = res$ccc_comparison,
            # PAS 1 (idéation saves 2026-11-17) : état léger des contextes —
            # absent des snapshots antérieurs = NULL propre.
            ctx_view      = res$communication_ctx_view
          ) else NULL,
          # P4.1b (gap n°3) : panier de viz du rapport SC — absent du snapshot
          # (format antérieur) = NULL → ré-appliqué vide (dégradation honnête).
          report_viz_list = res$report_viz_list,
          provenance = res$provenance,
          sc_extra = sc_extra_pay,
          bulk_restore = bulk_res
        )
        showNotification(
          paste0(
            "✓ Résultats d'analyse restaurés : velocity ",
            ifelse(is.null(res$velocity_result) && is.null(res$velocity_panel_state),
                   "absent du snapshot",
                   ifelse(is.null(res$velocity_panel_state), "✓ (résultat seul)",
                          "✓ (panneau complet)")),
            " · communication ",
            ifelse(is.null(res$communication_result), "absent du snapshot", "✓"),
            ifelse(length(res$ccc_registry %||% list()) > 0,
                   paste0(" (registre CellChat : ", length(res$ccc_registry),
                          " run(s) — Comparaison CC-2 disponible)"), ""),
            ifelse(is.null(res$communication_ctx_view), "",
                   " · contextes CCC (params de vue) ✓"),
            ifelse(length(res$report_viz_list %||% list()) > 0,
                   paste0(" · panier viz (", length(res$report_viz_list), ") ✓"), ""),
            " — rien n'est ré-inféré ni recalculé."),
          type = "message", duration = 8
        )
      } else if (is.null(res)) {
        showNotification(
          paste0("ℹ️ Snapshot d'un format antérieur : les résultats d'analyse ",
                 "(velocity/communication CellChat) ne sont pas embarqués — ",
                 "re-sauvegardez depuis cette version pour les inclure."),
          type = "warning", duration = 10
        )
      }
      
      
      
      saved_label <- if (!is.null(snapshot$saved_at)) {
        
        format(snapshot$saved_at, "%Y-%m-%d %H:%M")
        
      } else "date inconnue"
      
      
      
      showNotification(
        
        paste("✓ Session restaurée (sauvegardée le", saved_label, ")"),
        
        type = "message", duration = 6
        
      )
      
      
      
      if (!is.null(snapshot$spatial_obj)) {
        
        disk_ok <- !is.null(snapshot$spatial_obj$bpcells_dir) &&
          
          dir.exists(snapshot$spatial_obj$bpcells_dir)
        
        if (!disk_ok) {
          
          showNotification(
            
            paste0("⚠️ Session Spatial : donnees BPCells introuvables sur ce disque ",
                   
                   "(", snapshot$spatial_obj$bpcells_dir %||% "chemin inconnu", "). ",
                   
                   "Seule la vue \"sketch\" est disponible — reimportez pour relancer ",
                   
                   "clustering/deconvolution."),
            
            type = "warning", duration = 12
            
          )
          
        }
        
      }
      
      # v10 (backlog court-terme #1) : la reference scRNA-seq PARTAGEE est un
      
      # artefact sur DISQUE (tempdir(), voir prepare_reference_artifact())
      
      # -- jamais garanti survivre a un redemarrage/changement de machine,
      
      # contrairement au sketch (qui, lui, est bien serialise dans le .rds).
      
      # Meme logique d'avertissement que pour bpcells_dir ci-dessus.
      
      if (!is.null(global_data$spatial_reference)) {
        
        ref_disk_ok <- !is.null(global_data$spatial_reference$path) &&
          
          file.exists(global_data$spatial_reference$path)
        
        if (!ref_disk_ok) {
          
          showNotification(
            
            paste0("⚠️ Référence scRNA-seq partagee : artefact introuvable sur ce disque — ",
                   
                   "re-uploadez-la depuis l'onglet Import > Spatial avant de relancer RCTD/",
                   
                   "Label Transfer."),
            
            type = "warning", duration = 12
            
          )
          
          global_data$spatial_reference <- NULL
          
        }
        
      }
      
    }, error = function(e) {
      
      showNotification(
        
        paste("❌ Erreur lors du chargement de la session:", conditionMessage(e)),
        
        type = "error", duration = 10
        
      )
      
    })
    
  })
  
  
  
  # === PALETTE GLOBALE PARTAGÉE (PiP flottant + configurateur hex) ===
  pip_manual_colors_rv <- reactiveVal(c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00"))
  pip_manual_grad_rv <- reactiveVal(list(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B"))
  pip_manual_roles_rv <- reactiveVal(c(up = "#D73027", down = "#4575B4", ns = "#BDC3C7"))

  .pip_collect_manual_hex <- function() {
    base <- pip_manual_colors_rv()
    vapply(seq_along(base), function(i) {
      v <- input[[paste0("pip_hex_", i)]]
      if (!is.null(v) && grepl("^#[0-9A-Fa-f]{6}$", v)) v else base[i]
    }, character(1))
  }

  .pip_collect_manual_grad <- function() {
    cur <- pip_manual_grad_rv()
    list(
      low  = input$pip_grad_low  %||% cur$low  %||% "#2166AC",
      mid  = input$pip_grad_mid  %||% cur$mid  %||% "#FFFFFF",
      high = input$pip_grad_high %||% cur$high %||% "#B2182B"
    )
  }

  .pip_collect_manual_roles <- function() {
    cur <- pip_manual_roles_rv()
    c(
      up   = input$pip_role_up   %||% cur[["up"]]   %||% "#D73027",
      down = input$pip_role_down %||% cur[["down"]] %||% "#4575B4",
      ns   = input$pip_role_ns   %||% cur[["ns"]]   %||% "#BDC3C7"
    )
  }

  .pip_sync_targets <- function(pal, manual_vec = NULL, manual_grad = NULL, manual_roles = NULL) {
    global_data$global_palette <- pal
    if (!is.null(global_data$sc_shared)) {
      state_set(global_data$sc_shared, "sc_palette", pal)
      if (!is.null(manual_vec))   state_set(global_data$sc_shared, "sc_manual_colors", manual_vec)
      if (!is.null(manual_grad))  state_set(global_data$sc_shared, "sc_manual_gradient", manual_grad)
      if (!is.null(manual_roles)) state_set(global_data$sc_shared, "sc_manual_volcano_colors", manual_roles)
    }
    if (!is.null(global_data$bulk_shared_rv)) {
      global_data$bulk_shared_rv$bulk_palette <- pal
      if (!is.null(manual_vec)) global_data$bulk_shared_rv$pca_manual_colors <- manual_vec
      if (!is.null(manual_roles)) {
        global_data$bulk_shared_rv$manual_role_colors <- c(
          Up = manual_roles[["up"]], Down = manual_roles[["down"]], NS = manual_roles[["ns"]]
        )
      }
    }
    if (!is.null(global_data$spatial_shared_rv)) {
      global_data$spatial_shared_rv$color_palette <- pal
      if (!is.null(manual_vec))  global_data$spatial_shared_rv$manual_discrete <- manual_vec
      if (!is.null(manual_grad)) global_data$spatial_shared_rv$manual_gradient <- manual_grad
      if (!is.null(manual_roles)) {
        global_data$spatial_shared_rv$manual_hotspot <- c(
          "Hotspot (chaud)" = manual_roles[["up"]],
          "Coldspot (froid)" = manual_roles[["down"]],
          "NS" = manual_roles[["ns"]]
        )
        global_data$spatial_shared_rv$manual_ripley <- c(
          "Agregation" = manual_roles[["up"]],
          "Dispersion" = manual_roles[["down"]],
          "NS" = manual_roles[["ns"]]
        )
      }
    }
  }

  .pip_apply_manual_state <- function(cols, grad = NULL, roles = NULL) {
    pip_manual_colors_rv(cols)
    global_data$global_manual_colors <- cols
    if (!is.null(grad))  pip_manual_grad_rv(grad)
    if (!is.null(roles)) pip_manual_roles_rv(roles)
    cur_grad  <- grad  %||% pip_manual_grad_rv()
    global_data$global_manual_gradient <- cur_grad
    cur_roles <- roles %||% pip_manual_roles_rv()
    updateSelectInput(session, "global_palette_select", selected = "manual")
    try(session$sendCustomMessage("ts_pip_sync_inputs", list(
      hex   = unname(as.list(cols)),
      grad  = cur_grad,
      roles = as.list(cur_roles)
    )), silent = TRUE)
    .pip_sync_targets("manual", manual_vec = cols, manual_grad = cur_grad, manual_roles = cur_roles)
  }

  observeEvent(input$pip_add_color, {
    cols <- pip_manual_colors_rv()
    if (length(cols) < 16L) {
      extra <- c("#CC79A7", "#FA8072", "#2A9D8F", "#3C5488", "#8491B4", "#7E6148")
      next_col <- extra[((length(cols)) %% length(extra)) + 1L]
      new_cols <- c(cols, next_col)
      pip_manual_colors_rv(new_cols)
      if (!identical(isolate(input$global_palette_select), "manual")) {
        .pip_apply_manual_state(new_cols)
      }
    }
  })

  observeEvent(input$pip_wheel_hex, {
    hx <- input$pip_wheel_hex
    if (is.null(hx) || !grepl("^#[0-9A-Fa-f]{6}$", hx)) return()
    cols <- pip_manual_colors_rv()
    if (length(cols) < 16L) {
      cols <- c(cols, hx)
    } else {
      cols[length(cols)] <- hx
    }
    pip_manual_colors_rv(cols)
    if (!identical(isolate(input$global_palette_select), "manual")) {
      .pip_apply_manual_state(cols)
    }
  })

  observeEvent(input$pip_rem_color, {
    cols <- pip_manual_colors_rv()
    if (length(cols) > 2L) {
      new_cols <- cols[-length(cols)]
      pip_manual_colors_rv(new_cols)
      if (!identical(isolate(input$global_palette_select), "manual")) {
        .pip_apply_manual_state(new_cols)
      }
    }
  })

  output$pip_manual_hex_ui <- renderUI({
    cols <- pip_manual_colors_rv()
    div(
      class = "d-flex flex-column gap-1",
      lapply(seq_along(cols), function(i) {
        cid <- paste0("pip_hex_", i)
        cur <- sub("^#([0-9A-Fa-f]{6})[0-9A-Fa-f]{2}$", "#\\1", toupper(as.character(cols[i])))
        js_sync <- sprintf(
          "var t=document.getElementById('%s'); if(t){t.value=this.value.toUpperCase();} Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});",
          cid, cid
        )
        js_txt_live <- sprintf(
          "var c=document.getElementById('%s_picker'); if(c && /^#[0-9A-Fa-f]{6}$/.test(this.value)){c.value=this.value; Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});}",
          cid, cid
        )
        js_txt_chg <- sprintf(
          "var c=document.getElementById('%s_picker'); if(c && /^#[0-9A-Fa-f]{6}$/.test(this.value)){c.value=this.value;} Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});",
          cid, cid
        )
        div(
          class = "d-flex align-items-center gap-1",
          tags$label(
            `for` = paste0(cid, "_picker"),
            class = "d-flex align-items-center mb-0",
            style = "flex:1 1 52%;min-width:60px;cursor:pointer;",
            title = "Click to pick color",
            tags$input(
              id = paste0(cid, "_picker"),
              type = "color",
              value = cur,
              title = "Click to pick color",
              style = "width:100%;height:26px;border:1px solid #ccc;border-radius:4px;padding:1px;cursor:pointer;",
              oninput = js_sync,
              onchange = js_sync
            )
          ),
          tags$input(
            id = cid,
            type = "text",
            class = "form-control form-control-sm",
            value = cur,
            style = "flex:1 1 48%;font-family:monospace;font-size:0.78rem;height:26px;",
            oninput = js_txt_live,
            onchange = js_txt_chg
          )
        )
      })
    )
  })

  output$global_palette_swatches <- renderUI({
    pal <- input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) {
      base <- pip_manual_colors_rv()
      vapply(seq_along(base), function(i) {
        v <- input[[paste0("pip_hex_", i)]]
        if (!is.null(v) && grepl("^#[0-9A-Fa-f]{6}$", v)) v else base[i]
      }, character(1))
    } else if (exists("sc_discrete_colors", mode = "function")) {
      sc_discrete_colors(seq_len(8L), palette = pal)
    } else {
      c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
    }
    div(
      class = "d-flex flex-wrap gap-2 mt-2 mb-1",
      lapply(cols, function(col) {
        span(style = sprintf("display:inline-block;width:24px;height:24px;border-radius:6px;border:1px solid rgba(0,0,0,0.15);background:%s;", col), title = col)
      })
    )
  })

  .pip_all_palette_choices <- function(pks = global_data$packs %||% list()) {
    base_ch <- ts_palette_choices(.tr_plain, include_manual = TRUE)
    if (exists("packs_palette_choices", mode = "function")) {
      pk <- packs_palette_choices(pks)
      if (length(pk) > 0L) {
        pk_select <- stats::setNames(names(pk), unname(pk))
        return(c(base_ch, pk_select))
      }
    }
    base_ch
  }

  observe({
    pks <- global_data$packs %||% list()
    ch <- .pip_all_palette_choices(pks)
    try(updateSelectInput(session, "global_palette_select",
                          choices = ch,
                          selected = isolate(input$global_palette_select) %||% "default"), silent = TRUE)
  })

  .pip_color_chip <- function(id, val, lbl, upper = TRUE) {
    val <- if (isTRUE(upper)) {
      sub("^#([0-9A-Fa-f]{6})[0-9A-Fa-f]{2}$", "#\\1", toupper(as.character(val)))
    } else {
      as.character(val)
    }
    pick_val <- if (isTRUE(upper)) "this.value.toUpperCase()" else "this.value"
    js_pick <- sprintf(
      "var t=document.getElementById('%s_txt'); if(t){t.value=%s;} Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});",
      id, pick_val, id
    )
    js_txt <- sprintf(
      "var c=document.getElementById('%s_picker'); if(c && /^#[0-9A-Fa-f]{6}$/.test(this.value)){c.value=this.value; Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});}",
      id, id
    )
    div(
      class = "d-flex flex-column align-items-center gap-1",
      tags$label(
        `for` = paste0(id, "_picker"),
        class = "d-flex align-items-center gap-1 mb-0",
        style = "cursor:pointer;",
        tags$input(
          id = paste0(id, "_picker"),
          type = "color", value = val,
          style = "width:24px;height:20px;border:1px solid #ccc;border-radius:4px;padding:0;cursor:pointer;",
          oninput = js_pick,
          onchange = js_pick
        ),
        span(class = "small text-muted", style = "font-size:0.7rem;", lbl)
      ),
      tags$input(
        id = paste0(id, "_txt"),
        type = "text",
        class = "form-control form-control-sm",
        value = val,
        style = "width:66px;font-family:monospace;font-size:0.68rem;height:20px;padding:1px 3px;",
        oninput = js_txt,
        onchange = js_txt
      )
    )
  }

  output$pip_manual_grad_ui <- renderUI({
    gr  <- pip_manual_grad_rv()
    lo  <- gr$low  %||% "#2166AC"
    mid <- gr$mid  %||% "#FFFFFF"
    hi  <- gr$high %||% "#B2182B"
    div(
      class = "d-flex align-items-center justify-content-between gap-1",
      .pip_color_chip("pip_grad_low",  lo,  "Min", upper = TRUE),
      span(class = "small text-muted", "→"),
      .pip_color_chip("pip_grad_mid",  mid, "Mid", upper = TRUE),
      span(class = "small text-muted", "→"),
      .pip_color_chip("pip_grad_high", hi,  "Max", upper = TRUE)
    )
  })

  output$pip_manual_roles_ui <- renderUI({
    rl <- pip_manual_roles_rv()
    v_up <- rl[["up"]]   %||% "#D73027"
    v_dn <- rl[["down"]] %||% "#4575B4"
    v_ns <- rl[["ns"]]   %||% "#BDC3C7"
    div(
      class = "d-flex align-items-center justify-content-between gap-1",
      .pip_color_chip("pip_role_up",   v_up, "Up/+",   upper = FALSE),
      .pip_color_chip("pip_role_down", v_dn, "Down/-", upper = FALSE),
      .pip_color_chip("pip_role_ns",   v_ns, "NS",     upper = FALSE)
    )
  })

  # Pre-populate custom editor whenever a non-manual preset palette is selected
  observeEvent(input$global_palette_select, {
    pal <- input$global_palette_select %||% "default"
    if (identical(pal, "manual")) return()
    cols <- if (exists("sc_discrete_colors", mode = "function")) {
      unname(as.character(sc_discrete_colors(as.character(1:8), palette = pal, manual_colors = pip_manual_colors_rv())))
    } else {
      c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
    }
    ramp_cols <- if (exists(".ts_extra_palettes") && pal %in% names(.ts_extra_palettes)) {
      .ts_extra_palettes[[pal]]
    } else cols
    mid_idx <- max(1L, ceiling(length(ramp_cols) / 2L))
    grad <- list(low = ramp_cols[1L], mid = ramp_cols[mid_idx], high = ramp_cols[length(ramp_cols)])
    role_base <- if (exists("bulk_role_colors", mode = "function")) bulk_role_colors(pal) else c(Up = "#D73027", Down = "#4575B4", NS = "#BDC3C7")
    roles <- c(up = unname(role_base[["Up"]]), down = unname(role_base[["Down"]]), ns = unname(role_base[["NS"]]))
    pip_manual_colors_rv(cols)
    pip_manual_grad_rv(grad)
    pip_manual_roles_rv(roles)
    try(session$sendCustomMessage("ts_pip_sync_inputs", list(
      hex   = unname(as.list(cols)),
      grad  = grad,
      roles = as.list(roles)
    )), silent = TRUE)
  }, ignoreInit = FALSE)

  # Auto-switch to "manual" when any color is edited while a preset is active
  observeEvent(input$pip_user_edited_color, {
    pal <- isolate(input$global_palette_select %||% "default")
    cols <- .pip_collect_manual_hex()
    grad <- .pip_collect_manual_grad()
    roles <- .pip_collect_manual_roles()
    pip_manual_colors_rv(cols)
    pip_manual_grad_rv(grad)
    pip_manual_roles_rv(roles)
    global_data$global_manual_colors <- cols
    global_data$global_manual_gradient <- grad
    if (!identical(pal, "manual")) {
      updateSelectInput(session, "global_palette_select", selected = "manual")
    }
    .pip_sync_targets("manual", manual_vec = cols, manual_grad = grad, manual_roles = roles)
  }, ignoreInit = TRUE)

  observeEvent(input$pip_reverse_btn, {
    pal <- input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) .pip_collect_manual_hex() else {
      sc_discrete_colors(as.character(1:8), palette = pal, manual_colors = pip_manual_colors_rv())
    }
    rev_cols <- rev(unname(as.character(cols)))
    mid_idx <- max(1L, ceiling(length(rev_cols) / 2L))
    .pip_apply_manual_state(rev_cols, grad = list(low = rev_cols[1L], mid = rev_cols[mid_idx], high = rev_cols[length(rev_cols)]))
  })

  observeEvent(input$pip_shuffle_btn, {
    pal <- input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) .pip_collect_manual_hex() else {
      sc_discrete_colors(as.character(1:8), palette = pal, manual_colors = pip_manual_colors_rv())
    }
    shuf_cols <- sample(unname(as.character(cols)))
    .pip_apply_manual_state(shuf_cols)
  })

  observeEvent(input$pip_save_pal_btn, {
    cols <- .pip_collect_manual_hex()
    nm <- trimws(input$pip_save_pal_name %||% "")
    if (!nzchar(nm)) nm <- paste0("Custom_", format(Sys.time(), "%H%M%S"))
    m_path <- tryCatch(
      ts_save_palette_pack(
        pack_id = paste0("usr_", nm),
        name = nm,
        palettes = stats::setNames(list(cols), nm),
        attribution = "User Custom Palette",
        license = "CC0-1.0",
        source = "pip_studio"
      ),
      error = function(e) e
    )
    if (inherits(m_path, "error")) {
      showNotification(conditionMessage(m_path), type = "error", duration = 4)
      return(invisible())
    }
    rescanned <- ts_rescan_packs()
    if (!is.null(rescanned)) global_data$packs <- rescanned
    pack_slug <- basename(dirname(m_path))
    choice_id <- paste0(pack_slug, "::", nm)
    ch <- .pip_all_palette_choices(global_data$packs %||% list())
    try(updateSelectInput(session, "global_palette_select", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "sc-viz-sc_palette", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "bulk-filter-palette_choice", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "spatial-viz-color_palette", choices = ch, selected = choice_id), silent = TRUE)
    updateTextInput(session, "pip_save_pal_name", value = "")
    showNotification(sprintf(.tr("💾 Palette sauvegardée : %s"), nm), type = "message", duration = 3)
  })

  observeEvent(input$apply_global_palette, {
    pal <- input$global_palette_select %||% "default"
    manual_vec <- NULL
    manual_grad <- NULL
    manual_roles <- NULL
    if (identical(pal, "manual")) {
      manual_vec <- .pip_collect_manual_hex()
      pip_manual_colors_rv(manual_vec)
      global_data$global_manual_colors <- manual_vec
      manual_grad <- .pip_collect_manual_grad()
      pip_manual_grad_rv(manual_grad)
      global_data$global_manual_gradient <- manual_grad
      manual_roles <- .pip_collect_manual_roles()
      pip_manual_roles_rv(manual_roles)
      try(session$sendCustomMessage("ts_pip_sync_inputs", list(grad = manual_grad)), silent = TRUE)
    }
    .pip_sync_targets(pal, manual_vec = manual_vec, manual_grad = manual_grad, manual_roles = manual_roles)
    try(updateSelectInput(session, "sc-viz-sc_palette", selected = pal), silent = TRUE)
    try(updateSelectInput(session, "bulk-filter-palette_choice", selected = pal), silent = TRUE)
    try(updateSelectInput(session, "spatial-viz-color_palette", selected = pal), silent = TRUE)
    showNotification(sprintf(.tr("🎨 Palette appliquée : %s"), pal), type = "message", duration = 3)
  })

  observeEvent(input$apply_global_plot_params, {
    p_params <- list(
      active = TRUE,
      theme = input$global_plot_theme %||% "minimal",
      base_size = as.numeric(input$global_plot_base_size %||% 12),
      legend_pos = input$global_plot_legend_pos %||% "right"
    )
    global_data$plot_params <- p_params
    options(TS_GLOBAL_PLOT_PARAMS = p_params)
    showNotification(.tr("Paramètres graphiques appliqués."), type = "message", duration = 3)
  })

  # ── BH-28 / P2.1 : Cross-Omics Study Cart observers ─────────────────────────
  observe({
    pad <- global_data$gene_scratchpad
    n_g <- ts_cart_total_count(pad)
    session$sendCustomMessage("ts_scratchpad_badge", list(count = n_g))
  })

  .resolve_bulk_de_df <- function() {
    de <- global_data$bulk_de_results %||%
      (if (is.list(global_data$bulk_obj)) global_data$bulk_obj$de_results %||% global_data$bulk_obj$de_table else NULL)
    if (is.data.frame(de) && nrow(de) > 0L) return(de)
    rv <- global_data$bulk_shared_rv
    if (!is.null(rv)) {
      ct <- rv$contrasts
      if (is.list(ct) && length(ct) > 0L) {
        ac <- rv$active_contrast
        sel <- if (!is.null(ac) && ac %in% names(ct)) ct[[ac]] else ct[[1L]]
        if (is.data.frame(sel) && nrow(sel) > 0L) return(sel)
      }
    }
    NULL
  }

  output$scratchpad_status_ui <- renderUI({
    global_data$language
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    conc <- ts_cart_concordance_summary(
      pad$genes %||% character(0),
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      bulk_de = .resolve_bulk_de_df(),
      max_genes = 6L
    )
    ts_study_cart_render_body(pad, concordance_df = conc, tr_fn = .tr)
  })

  observeEvent(input$scratchpad_add_btn, {
    parsed <- ts_scratchpad_parse(input$scratchpad_paste_input %||% "")
    if (length(parsed) == 0L) {
      showNotification(.tr("Aucun symbole de gène valide détecté."), type = "warning", duration = 3)
      return()
    }
    before_n <- length((global_data$gene_scratchpad %||% ts_scratchpad_new())$genes)
    global_data$gene_scratchpad <- ts_scratchpad_add(
      global_data$gene_scratchpad, parsed, source = "manual"
    )
    after_n <- length(global_data$gene_scratchpad$genes)
    updateTextAreaInput(session, "scratchpad_paste_input", value = "")
    showNotification(
      sprintf(.tr("🧬 %d gène(s) ajouté(s) au panier (total : %d)."), after_n - before_n, after_n),
      type = "message", duration = 3
    )
  })

  observeEvent(input$scratchpad_remove_gene, {
    g <- input$scratchpad_remove_gene
    req(is.character(g), nzchar(g))
    global_data$gene_scratchpad <- ts_scratchpad_remove(global_data$gene_scratchpad, g)
  })

  observeEvent(input$scratchpad_clear_btn, {
    global_data$gene_scratchpad <- ts_scratchpad_clear(global_data$gene_scratchpad)
    showNotification(.tr("🧬 Panier de gènes vidé."), type = "message", duration = 2)
  })

  observeEvent(input$scratchpad_remove_item, {
    it <- input$scratchpad_remove_item
    req(is.list(it), is.character(it$category), is.character(it$value))
    if (it$category %in% c("clusters", "signatures", "rois")) {
      global_data$gene_scratchpad <- ts_cart_remove_item(
        global_data$gene_scratchpad, category = it$category, items = it$value
      )
    }
  })

  observeEvent(input$cart_pin_sc_cluster, {
    obj <- global_data$sc_obj
    if (is.null(obj)) {
      showNotification(.tr("Aucun objet Single-Cell chargé."), type = "warning", duration = 3)
      return()
    }
    cl <- tryCatch(utils::head(sort(unique(as.character(SeuratObject::Idents(obj)))), 4L),
                   error = function(e) character(0))
    if (length(cl) == 0L) {
      showNotification(.tr("Aucun cluster SC détecté."), type = "warning", duration = 3)
      return()
    }
    global_data$gene_scratchpad <- ts_cart_add_item(global_data$gene_scratchpad, "clusters", cl)
    showNotification(sprintf(.tr("📌 %d cluster(s) SC épinglé(s)."), length(cl)), type = "message", duration = 3)
  })

  observeEvent(input$cart_pin_spatial_roi, {
    sp <- global_data$spatial_obj
    if (is.null(sp) || is.null(sp$sketch)) {
      showNotification(.tr("Aucun objet Spatial chargé."), type = "warning", duration = 3)
      return()
    }
    md <- sp$sketch@meta.data
    roi_col <- intersect(c("roi_label", "niche_cluster", "seurat_clusters", "region"), colnames(md))[1L]
    vals <- if (!is.na(roi_col)) utils::head(sort(unique(as.character(md[[roi_col]]))), 4L) else c("ROI_1")
    global_data$gene_scratchpad <- ts_cart_add_item(global_data$gene_scratchpad, "rois", vals)
    showNotification(sprintf(.tr("📌 %d ROI(s) spatiale(s) épinglée(s)."), length(vals)), type = "message", duration = 3)
  })

  observeEvent(input$cart_pin_bulk_sig, {
    sig <- global_data$cross_omics_signature
    lbl <- if (is.list(sig) && nzchar(sig$source_label %||% "")) {
      sig$source_label
    } else if (!is.null(global_data$bulk_obj)) {
      "Bulk_Active_Cohort"
    } else {
      NULL
    }
    if (is.null(lbl)) {
      showNotification(.tr("Aucune signature Bulk DE active."), type = "warning", duration = 3)
      return()
    }
    global_data$gene_scratchpad <- ts_cart_add_item(global_data$gene_scratchpad, "signatures", lbl)
    showNotification(sprintf(.tr("📌 Signature '%s' épinglée."), lbl), type = "message", duration = 3)
  })

  observeEvent(input$cart_project_target, {
    target <- as.character(input$cart_project_target %||% "")
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    genes <- pad$genes %||% character(0)
    if (length(genes) == 0L) {
      showNotification(.tr("🧬 Le Panier de gènes est vide."), type = "warning", duration = 3)
      return()
    }
    if (identical(target, "sc_viz")) {
      global_data$cart_project_req <- list(target = "sc_viz", genes = genes, ts = as.numeric(Sys.time()))
      bslib::nav_select("main_nav", "tab_sc", session = session)
    } else if (identical(target, "spatial_viz")) {
      global_data$cart_project_req <- list(target = "spatial_viz", genes = genes, ts = as.numeric(Sys.time()))
      bslib::nav_select("main_nav", "tab_spatial", session = session)
    } else if (identical(target, "bulk")) {
      bslib::nav_select("main_nav", "tab_bulk", session = session)
      showNotification(sprintf(.tr("🧬 %d gène(s) du Panier prêts dans l'onglet Bulk RNA."), length(genes)),
                       type = "message", duration = 3)
    } else if (identical(target, "pathways")) {
      dest <- if (!is.null(global_data$sc_obj)) "tab_sc" else "tab_bulk"
      bslib::nav_select("main_nav", dest, session = session)
      showNotification(sprintf(.tr("🧬 %d gène(s) prêts pour l'enrichissement Pathways (ORA/GSEA)."), length(genes)),
                       type = "message", duration = 3)
    } else if (identical(target, "concordance")) {
      .open_concordance_modal()
    }
  }, ignoreInit = TRUE)

  observeEvent(input$pip_import_palette_btn, {
    mode <- input$pip_import_mode %||% "catalogue"
    custom_nm <- trimws(input$pip_import_name %||% "")
    res_obj <- tryCatch({
      if (identical(mode, "catalogue")) {
        spec <- input$pip_catalogue_choice %||% ""
        cat_res <- ts_resolve_catalogue_palette(spec, n = 8L)
        pal_nm <- if (nzchar(custom_nm)) custom_nm else cat_res$name
        pals <- stats::setNames(list(cat_res$hex), pal_nm)
        list(id = paste0("cat_", cat_res$name), name = pal_nm, palettes = pals,
             attribution = cat_res$attribution, license = cat_res$license, source = cat_res$source)
      } else if (identical(mode, "hex")) {
        pals <- ts_parse_hex_palette(input$pip_hex_input %||% "")
        if (nzchar(custom_nm) && length(pals) == 1L) names(pals) <- custom_nm
        pal_nm <- if (nzchar(custom_nm)) custom_nm else names(pals)[1L]
        list(id = paste0("ext_", pal_nm), name = pal_nm, palettes = pals,
             attribution = "External Hex / Coolors", license = "CC0-1.0", source = "user_input")
      } else if (identical(mode, "image")) {
        pals <- ts_parse_hex_palette(input$pip_extracted_hex %||% "")
        if (nzchar(custom_nm) && length(pals) == 1L) names(pals) <- custom_nm
        pal_nm <- if (nzchar(custom_nm)) custom_nm else "ImagePalette"
        names(pals) <- pal_nm
        list(id = paste0("img_", pal_nm), name = pal_nm, palettes = pals,
             attribution = "Extracted from Figure / Image", license = "CC0-1.0", source = "image_kmeans")
      } else {
        f <- input$pip_import_file
        if (is.null(f) || !file.exists(f$datapath)) {
          stop(errorCondition("Aucun fichier sélectionné.", class = "pathway_error"))
        }
        txt <- paste(readLines(f$datapath, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
        pals <- ts_parse_hex_palette(txt)
        if (nzchar(custom_nm) && length(pals) == 1L) names(pals) <- custom_nm
        pal_nm <- if (nzchar(custom_nm)) custom_nm else tools::file_path_sans_ext(f$name)
        list(id = paste0("file_", pal_nm), name = pal_nm, palettes = pals,
             attribution = paste("Imported file:", f$name), license = "CC0-1.0", source = f$name)
      }
    }, error = function(e) e)

    if (inherits(res_obj, "error")) {
      showNotification(conditionMessage(res_obj), type = "error", duration = 5)
      return(invisible())
    }

    m_path <- tryCatch(
      ts_save_palette_pack(
        pack_id = res_obj$id,
        name = res_obj$name,
        palettes = res_obj$palettes,
        attribution = res_obj$attribution,
        license = res_obj$license,
        source = res_obj$source
      ),
      error = function(e) e
    )
    if (inherits(m_path, "error")) {
      showNotification(conditionMessage(m_path), type = "error", duration = 5)
      return(invisible())
    }

    rescanned <- ts_rescan_packs()
    if (!is.null(rescanned)) {
      global_data$packs <- rescanned
    }
    pack_slug <- basename(dirname(m_path))
    choice_id <- paste0(pack_slug, "::", names(res_obj$palettes)[1L])
    ch <- .pip_all_palette_choices(global_data$packs %||% list())
    global_data$global_palette <- choice_id
    if (!is.null(global_data$sc_shared)) state_set(global_data$sc_shared, "sc_palette", choice_id)
    if (!is.null(global_data$bulk_shared_rv)) global_data$bulk_shared_rv$bulk_palette <- choice_id
    if (!is.null(global_data$spatial_shared_rv)) global_data$spatial_shared_rv$color_palette <- choice_id
    try(updateSelectInput(session, "global_palette_select", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "sc-viz-sc_palette", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "bulk-filter-palette_choice", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "spatial-viz-color_palette", choices = ch, selected = choice_id), silent = TRUE)
    showNotification(sprintf(.tr("🎨 Palette importée et appliquée : %s"), choice_id), type = "message", duration = 4)
  })

  # === AIDE DIDACTIQUE ===
  
  observeEvent(input$help_btn, {
    .tr_h <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    showModal(modalDialog(
      
      title = .tr_h("📖 Guide d'Utilisation - Biomentat v1.0"),
      
      size = "l",
      
      easyClose = TRUE,
      
      
      
      tags$div(
        
        h4(.tr_h("🎯 Workflow Recommandé"), style = "color: #2C3E50;"),
        
        
        
        h5(.tr_h("1️⃣ Importation des Données")),
        
        p(.tr_h("Utilisez le menu 'Import Données' pour charger vos fichiers :")),
        
        tags$ul(
          
          tags$li(.tr_h("Single-Cell: Dossiers 10X CellRanger, fichiers .rds, .h5, .h5ad")),
          
          tags$li(.tr_h("RNA Bulk: Matrices de counts (CSV/TSV) + Métadonnées optionnelles")),
          
          tags$li(.tr_h("Spatial: Visium / Xenium / CosMx — converti automatiquement en matrice BPCells sur disque + echantillon RAM (\"sketch\"). Importez plusieurs echantillons pour activer l'onglet \"5. Multi-échantillons\" (comparaison/ integration Harmony conjointe)."))
          
        ),
        
        
        
        tags$div(class = "alert alert-info", style = "font-size: 0.9rem;",
                 
                 bsicons::bs_icon("lightbulb"), 
                 
                 .tr_h("Astuce: Pour Harmony (correction de batch), importez 2 échantillons ou plus dans l'onglet Single-Cell (ou Spatial, voir \"Multi-échantillons\").")
                 
        ),
        
        
        
        h5(.tr_h("Multi-échantillons (Single-Cell)")),
        
        tags$ul(
          
          tags$li(.tr_h("Importez plusieurs dossiers 10X / fichiers .rds / .h5 dans une même session : chaque import devient un échantillon distinct (orig.ident).")),
          
          tags$li(.tr_h("Harmony s'applique automatiquement sur l'identité d'échantillon (orig.ident) dès que ≥ 2 échantillons sont détectés (choisissez Harmony comme méthode de réduction).")),
          
          tags$li(.tr_h("Les analyses aval (pseudobulk, Milo, scCODA) exploitent l'identité d'échantillon pour éviter la pseudo-réplication."))
          
        ),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("2️⃣ Analyse Single-Cell")),
        
        p(.tr_h("Suivez le workflow numéroté dans la barre latérale :")),
        
        tags$ol(
          
          tags$li(.tr_h("Pipeline: QC → Normalisation → Réduction dimensionnelle (UMAP/PCA/t-SNE/Harmony)")),
          
          tags$li(.tr_h("Annotation: Identification automatique des types cellulaires (SingleR)")),
          
          tags$li(.tr_h("Visualisation: Choix de plots interactifs (DimPlot, Violin, Heatmap, etc.)")),
          
          tags$li(.tr_h("Marqueurs: Recherche de gènes différentiels par cluster"))
          
        ),
        
        
        
        tags$div(class = "alert alert-success", style = "font-size: 0.9rem;",
                 
                 bsicons::bs_icon("star"), 
                 
                 .tr_h("Nouvelle fonctionnalité: Cliquez directement sur un gène dans le tableau des marqueurs pour l'ajouter automatiquement à la visualisation !")
                 
        ),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("3️⃣ Analyses Bulk et Spatial")),
        
        tags$ul(
          
          tags$li(.tr_h("Bulk RNA: Analyse différentielle avec DESeq2/edgeR")),
          
          tags$li(.tr_h("Spatial: Pipeline auto (1 clic) OU QC → Clustering (BANKSY, asynchrone) → Deconvolution (RCTD/Label Transfer/STdeconvolve, asynchrone) → Visualisation spatiale → Multi-échantillons (integration Harmony conjointe, asynchrone) → Export (paquet .zip / script R reproductible)"))
          
        ),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("💾 Gestion de la Mémoire")),
        
        p(.tr_h("Le bouton Nettoyer RAM permet de libérer la mémoire entre les analyses. Pour le Spatial, les calculs lourds (clustering, déconvolution, intégration multi-échantillons) s'exécutent dans des processus séparés (mirai).")),
        
        
        
        hr(),
        
        
        
        h5(.tr_h("📚 Ressources")),
        
        tags$ul(
          
          tags$li(tags$a(.tr_h("Documentation Seurat"), 
                         
                         href = "https://satijalab.org/seurat/", 
                         
                         target = "_blank")),
          
          tags$li(tags$a(.tr_h("SingleR Guide"), 
                         
                         href = "https://bioconductor.org/packages/release/bioc/vignettes/SingleR/inst/doc/SingleR.html", 
                         
                         target = "_blank"))
          
        )
        
      ),
      
      
      
      footer = tagList(

        modalButton(.tr_h("Fermer"))

        # P3-ÉTAPE 1 : « Réinitialiser l'App » est DÉMÉNAGÉ dans la sidebar
        # Système (au-dessus du bouton Guide/Aide) — arbitrage opérateur ;
        # l'action (modal de confirmation -> confirm_reset) est inchangée.

      )
      
    ))
    
  })
  
  
  
  # Réinitialisation complète
  
  observeEvent(input$reset_app, {
    
    showModal(modalDialog(
      
      title = "⚠️ Confirmation",
      
      "Êtes-vous sûr de vouloir effacer toutes les données chargées ?",
      
      footer = tagList(
        
        modalButton("Annuler"),
        
        actionButton("confirm_reset", "Oui, tout effacer", class = "btn-danger")
        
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
    .ts_purge_loaded_data("✓ Application réinitialisée")
  })

  # P3-ÉTAPE 1 : « 🧹 Purger les données chargées » — l'INVERSE du
  # « Charger Session » (arbitrage opérateur) : purge explicite de la
  # session courante (jeux + résultats dérivés), réglages conservés,
  # AUCUNE purge automatique au chargement (le multi-chargement
  # traitement A puis B n'est pas touché).
  observeEvent(input$purge_data_btn, {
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
    .ts_purge_loaded_data("✓ Données chargées purgées")
  })
  
  
  
  # === GESTION RAM ===
  
  output$mem_usage <- renderText({

    input$gc_btn

    invalidateLater(10000)  # Mise à jour toutes les 10 s — plus de gc() forcé dans le chemin de rendu (QW-1)

    mem_mb <- ts_process_rss_mb()
    if (is.na(mem_mb)) mem_mb <- round(sum(gc(full = FALSE)[, 2]))  # repli : tas R seul — gc()[, 2] est DÉJÀ en Mo, ne PAS diviser

    n_d <- tryCatch(if (requireNamespace("mirai", quietly = TRUE) && isTRUE(mirai::daemons_set())) mirai::status()$connections else 0L, error = function(e) 0L)
    if (is.numeric(n_d) && length(n_d) == 1L && is.finite(n_d) && n_d > 0L) {
      paste0("💾 ", mem_mb, " MB (session R · ", n_d, " daemons)")
    } else {
      paste0("💾 ", mem_mb, " MB (session R)")
    }

  })
  
  
  
  observeEvent(input$gc_btn, {

    # Chantier 6 (2026-11-08) : « effet mesurable ou suppression » (PROPOSAL).
    # clean_mem() n'était qu'un gc() muet — le notification n'apprenait rien.
    # Le bouton rend maintenant sa MESURE : Mo utilisés par R avant → après.
    # Honnêteté : gc() collecte l'intérieur de R ; la restitution à l'OS est
    # un autre mécanisme (et les gros objets restent tant que l'utilisateur
    # ne les purge pas — voir le panneau Objets Chargés).
    before <- if (exists("memory.size", where = baseenv()) ||
                  exists("memory.size", envir = globalenv())) {
      tryCatch(memory.size(FALSE), error = function(e) NA_real_)
    } else NA_real_
    clean_mem()
    after <- if (!is.na(before)) tryCatch(memory.size(FALSE), error = function(e) NA_real_) else NA_real_
    used_now <- sum(gc()[, 2])
    .tr_gc <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    if (!is.na(before) && !is.na(after)) {
      showNotification(.t_fmt(.tr_gc("🧹 RAM R : {a} → {b} Mo (collectés : {f} Mo). Les gros objets se purgent dans « Objets Chargés »."),
                              a = round(before), b = round(after),
                              f = sprintf("%+.0f", after - before)),
                     type = "message", duration = 8)
    } else {
      showNotification(.t_fmt(.tr_gc("🧹 RAM R : {u} Mo utilisés (gc forcé)."),
                              u = round(used_now)),
                     type = "message", duration = 8)
    }

  })
  
  
  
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

  # === PARAMÈTRES RAM AJUSTABLES À CHAUD ===

  observeEvent(input$apply_ram_settings, {
    
    options(future.globals.maxSize = input$ram_future_gb * 1024^3)
    
    options(shiny.maxRequestSize    = input$ram_upload_gb * 1024^3)
    .tr_ram <- function(k) { tr <- global_data$i18n; if (is.null(tr)) return(k); tryCatch(.strip_i18n_html(tr$t(k)), error=function(e) k) }
    showNotification(
      
      .t_fmt(.tr_ram("✓ Limites mises à jour : {a} Go (tâches parallèles), {b} Go (upload max)."),
              
              a = input$ram_future_gb, b = input$ram_upload_gb),
      
      type = "message", duration = 5
      
    )
    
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

  observeEvent(input$open_guided_tree_btn, {
    has_sc <- !is.null(global_data$sc_obj)
    has_sp <- !is.null(global_data$spatial_obj)
    has_bk <- !is.null(global_data$bulk_obj)
    has_rf <- !is.null(global_data$spatial_reference)
    atlas <- ts_guided_analysis_atlas(
      has_sc = has_sc, has_spatial = has_sp, has_bulk = has_bk, has_ref = has_rf
    )
    status_pill <- function(lbl, ok) {
      tags$span(
        class = paste("badge rounded-pill", if (ok) "text-bg-success" else "text-bg-secondary"),
        paste0(lbl, ": ", if (ok) .tr("Actif") else .tr("Non chargé"))
      )
    }
    cards <- lapply(atlas, function(item) {
      dest_tab <- if (isTRUE(item$ready)) item$target_tab else item$import_tab
      btn_lbl <- if (isTRUE(item$ready)) .tr("Ouvrir →") else .tr("Importer →")
      btn_cls <- if (isTRUE(item$ready)) "btn btn-sm btn-primary" else "btn btn-sm btn-outline-secondary"
      badge_el <- if (isTRUE(item$ready)) {
        tags$span(class = "badge text-bg-success", .tr("Prêt"))
      } else {
        tags$span(class = "badge text-bg-light border text-muted", .tr(item$req_label_key))
      }
      div(
        class = "card border shadow-sm",
        div(
          class = "card-body p-3 d-flex flex-column justify-content-between gap-2",
          div(
            div(class = "d-flex justify-content-between align-items-start gap-2 mb-1",
                tags$span(class = "badge text-bg-info-subtle text-dark", item$domain),
                badge_el),
            h6(class = "fw-bold mb-1", .tr(item$title_key)),
            p(class = "small text-muted mb-0", .tr(item$desc_key))
          ),
          div(
            class = "d-flex justify-content-end",
            tags$button(
              type = "button",
              class = btn_cls,
              onclick = sprintf("if(window.Shiny){Shiny.setInputValue('guided_jump_tab', %s, {priority:'event'});}",
                                jsonlite::toJSON(dest_tab, auto_unbox = TRUE)),
              btn_lbl
            )
          )
        )
      )
    })
    showModal(modalDialog(
      title = .tr("🧭 Guide d'analyse & Arbre de décision"),
      size = "xl",
      easyClose = TRUE,
      footer = modalButton(.tr("Fermer")),
      div(
        class = "p-2",
        div(
          class = "d-flex flex-wrap gap-2 mb-3 pb-2 border-bottom",
          status_pill("Single-Cell", has_sc),
          status_pill("Spatial", has_sp),
          status_pill("Bulk RNA", has_bk),
          status_pill(.tr("Réf SC partagée"), has_rf)
        ),
        div(
          class = "d-grid gap-3",
          style = "grid-template-columns: repeat(auto-fit, minmax(260px, 1fr));",
          cards
        )
      )
    ))
  })

  observeEvent(input$guided_jump_tab, {
    tab <- as.character(input$guided_jump_tab %||% "")
    req(nzchar(tab))
    removeModal()
    if (identical(tab, "modal_concordance")) {
      .open_concordance_modal()
    } else {
      bslib::nav_select("main_nav", tab, session = session)
    }
  }, ignoreInit = TRUE)

  # ── v1.4 P3.1 & P3.2 : Cross-Omics Concordance View + 1-Click Publication Bundle ──
  .conc_palette_info <- reactive({
    pal <- global_data$global_palette %||% input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) {
      pip_manual_colors_rv()
    } else if (exists("sc_discrete_colors", mode = "function")) {
      sc_discrete_colors(seq_len(8L), palette = pal)
    } else {
      c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999")
    }
    list(name = as.character(pal)[1L], colors = as.character(cols))
  })

  .conc_candidate_genes <- function() {
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    cand <- pad$genes %||% character(0)
    if (!is.null(global_data$sc_obj)) {
      sc_g <- tryCatch(utils::head(rownames(global_data$sc_obj), 20L), error = function(e) character(0))
      cand <- c(cand, sc_g)
    }
    if (is.list(global_data$spatial_obj)) {
      sp_o <- global_data$spatial_obj$sketch %||% global_data$spatial_obj$full
      sp_g <- tryCatch(utils::head(rownames(sp_o), 20L), error = function(e) character(0))
      cand <- c(cand, sp_g)
    }
    ts_scratchpad_normalize_genes(cand)
  }

  .open_concordance_modal <- function() {
    cand <- .conc_candidate_genes()
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    default_gene <- if (length(cand) > 0L) cand[1L] else ""
    pal_info <- isolate(.conc_palette_info())
    showModal(modalDialog(
      title = div(
        class = "d-flex flex-wrap justify-content-between align-items-center gap-2 w-100",
        span(.tr("🔬 Vue Concordance Cross-Omics (SC ↔ Spatial ↔ Bulk)")),
        div(
          class = "d-flex align-items-center gap-2",
          tags$span(class = "badge text-bg-light border",
                    sprintf("%s: %s", .tr("Palette active"), pal_info$name)),
          downloadButton("conc_pub_bundle_dl", .tr("📦 Bundle Publication 1-clic (.zip)"),
                         class = "btn-success btn-sm")
        )
      ),
      size = "xl",
      easyClose = TRUE,
      footer = modalButton(.tr("Fermer")),
      div(
        class = "p-1",
        tags$style(shiny::HTML(
          "#conc_plot_sc img, #conc_plot_spatial img, #conc_plot_bulk img, #conc_alluvial_plot img { max-width: 100% !important; height: auto !important; display: block; }"
        )),
        bslib::navset_card_pill(
          id = "conc_modal_tabs",
          bslib::nav_panel(
            title = .tr("⚖️ Concordance SC ↔ Spatial ↔ Bulk"),
            div(
              class = "p-2",
              div(
                class = "row g-2 align-items-end mb-3 pb-2 border-bottom",
                div(
                  class = "col-md-3",
                  radioButtons(
                    "conc_mode", .tr("Mode de comparaison"),
                    choices = stats::setNames(c("gene", "signature"),
                                              c(.tr("Gène unique"), .tr("Signature du Panier"))),
                    selected = if (length(pad$genes %||% character(0)) >= 2L) "gene" else "gene",
                    inline = TRUE
                  )
                ),
                div(
                  class = "col-md-5",
                  selectizeInput(
                    "conc_feature_select", .tr("Gène cible (ou signature)"),
                    choices = cand, selected = default_gene,
                    options = list(create = TRUE, placeholder = .tr("Saisir un symbole de gène..."))
                  )
                ),
                div(
                  class = "col-md-4",
                  uiOutput("conc_metrics_strip")
                )
              ),
              bslib::layout_columns(
                col_widths = c(4, 4, 4),
                div(class = "card border shadow-sm p-2", plotOutput("conc_plot_sc", height = "340px")),
                div(class = "card border shadow-sm p-2", plotOutput("conc_plot_spatial", height = "340px")),
                div(class = "card border shadow-sm p-2", plotOutput("conc_plot_bulk", height = "340px"))
              )
            )
          ),
          bslib::nav_panel(
            title = .tr("🧩 UpSet Cross-Omics (Intersections)"),
            div(
              class = "p-2",
              div(
                class = "row g-2 align-items-end mb-2 pb-2 border-bottom",
                div(
                  class = "col-md-6",
                  selectInput("conc_upset_combo_select", .tr("Intersection sélectionnée"),
                              choices = character(0), width = "100%")
                ),
                div(
                  class = "col-md-6 d-flex flex-wrap gap-2 justify-content-end",
                  actionButton("conc_upset_pin_btn", .tr("📌 Épingler dans le Panier"),
                               class = "btn-sm btn-primary"),
                  downloadButton("conc_upset_csv_dl", .tr("Export CSV"),
                                 class = "btn-sm btn-outline-secondary")
                )
              ),
              plotly::plotlyOutput("conc_upset_plot", height = "420px"),
              div(class = "mt-2 pt-2 border-top", uiOutput("conc_upset_genes_ui"))
            )
          ),
          bslib::nav_panel(
            title = .tr("🌊 Alluvial Bulk → SC → Spatial"),
            div(
              class = "p-2",
              div(
                class = "d-flex flex-wrap justify-content-between align-items-center gap-2 mb-2 pb-2 border-bottom",
                radioButtons(
                  "conc_alluvial_scope", .tr("Portée des gènes"),
                  choices = stats::setNames(
                    c("auto", "cart"),
                    c(.tr("Top gènes cross-omics"), .tr("Gènes du Panier"))
                  ),
                  selected = "auto",
                  inline = TRUE
                ),
                downloadButton("conc_alluvial_csv_dl", .tr("Export CSV"),
                               class = "btn-sm btn-outline-secondary")
              ),
              plotOutput("conc_alluvial_plot", height = "430px")
            )
          )
        )
      )
    ))
  }

  observeEvent(input$open_concordance_btn, {
    .open_concordance_modal()
  }, ignoreInit = TRUE)

  conc_active_query <- reactive({
    mode <- input$conc_mode %||% "gene"
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    if (identical(mode, "signature")) {
      g <- pad$genes %||% character(0)
      if (length(g) == 0L) g <- ts_scratchpad_normalize_genes(input$conc_feature_select %||% character(0))
      lbl <- if (length(pad$signatures %||% character(0)) > 0L) {
        pad$signatures[1L]
      } else {
        sprintf("Study Cart (%d genes)", length(g))
      }
      list(label = lbl, genes = g)
    } else {
      sel <- trimws(as.character(input$conc_feature_select %||% ""))
      if (!nzchar(sel)) {
        cand <- .conc_candidate_genes()
        sel <- if (length(cand) > 0L) cand[1L] else ""
      }
      list(label = if (nzchar(sel)) sel else "Feature", genes = if (nzchar(sel)) sel else character(0))
    }
  })

  conc_data_bundle <- reactive({
    q <- conc_active_query()
    bulk_de <- .resolve_bulk_de_df()
    bulk_surv <- if (is.list(global_data$bulk_obj)) global_data$bulk_obj$survival else NULL
    list(
      label = q$label,
      genes = q$genes,
      sc = ts_concordance_sc_data(global_data$sc_obj, q$genes),
      spatial = ts_concordance_spatial_data(global_data$spatial_obj, q$genes),
      bulk = ts_concordance_bulk_data(bulk_de, bulk_surv, q$genes)
    )
  })

  output$conc_metrics_strip <- renderUI({
    global_data$language
    d <- conc_data_bundle()
    sc_txt <- if (nrow(d$sc) > 0L) sprintf("SC max %.2f", max(d$sc$mean_expr, na.rm = TRUE)) else "SC —"
    sp_txt <- if (nrow(d$spatial) > 0L) {
      sprintf("Spatial %.2f (%.0f%%+)", attr(d$spatial, "mean_expr") %||% 0, attr(d$spatial, "pct_pos") %||% 0)
    } else "Spatial —"
    bk_lfc <- if (nrow(d$bulk) > 0L && any(!is.na(d$bulk$log2fc))) {
      sprintf("Bulk log2FC %.2f", stats::na.omit(d$bulk$log2fc)[1L])
    } else if (nrow(d$bulk) > 0L && any(!is.na(d$bulk$cox_hr))) {
      sprintf("Bulk HR %.2f", stats::na.omit(d$bulk$cox_hr)[1L])
    } else "Bulk —"
    div(
      class = "d-flex flex-wrap gap-1 justify-content-end",
      tags$span(class = "badge text-bg-primary-subtle text-dark border", sc_txt),
      tags$span(class = "badge text-bg-success-subtle text-dark border", sp_txt),
      tags$span(class = "badge text-bg-warning-subtle text-dark border", bk_lfc)
    )
  })

  output$conc_plot_sc <- renderPlot({
    d <- conc_data_bundle()
    pal <- .conc_palette_info()
    ts_concordance_plot_sc(d$sc, d$label, pal$colors)
  })

  output$conc_plot_spatial <- renderPlot({
    d <- conc_data_bundle()
    pal <- .conc_palette_info()
    ts_concordance_plot_spatial(d$spatial, d$label, pal$colors)
  })

  output$conc_plot_bulk <- renderPlot({
    d <- conc_data_bundle()
    pal <- .conc_palette_info()
    ts_concordance_plot_bulk(d$bulk, d$label, pal$colors)
  })

  output$conc_pub_bundle_dl <- downloadHandler(
    filename = function() {
      lbl <- gsub("[^A-Za-z0-9_-]+", "_", isolate(conc_active_query()$label %||% "study"))
      sprintf("biomentat_publication_bundle_%s_%s.zip", lbl, format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      d <- isolate(conc_data_bundle())
      pal <- isolate(.conc_palette_info())
      tmp_dir <- tempfile("biomentat_pub_bundle_")
      on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
      ts_build_publication_bundle(
        bundle_dir = tmp_dir,
        feature_label = d$label,
        genes = d$genes,
        sc_df = d$sc,
        sp_df = d$spatial,
        bulk_df = d$bulk,
        palette_name = pal$name,
        palette_colors = pal$colors,
        provenance = list(
          has_sc = !is.null(global_data$sc_obj),
          has_spatial = !is.null(global_data$spatial_obj),
          has_bulk = !is.null(global_data$bulk_obj)
        )
      )
      files_to_zip <- list.files(tmp_dir, full.names = TRUE)
      if (requireNamespace("zip", quietly = TRUE)) {
        zip::zipr(zipfile = file, files = files_to_zip)
      } else {
        old_wd <- getwd()
        on.exit(setwd(old_wd), add = TRUE)
        setwd(tmp_dir)
        utils::zip(zipfile = file, files = list.files(path = ".", recursive = TRUE))
      }
    }
  )

  # ── v1.5 H-03 : Cross-Omics Interactive UpSet ──────────────────────────────
  conc_upset_selected_rv <- reactiveVal(NULL)

  conc_upset_res <- reactive({
    bulk_de <- .resolve_bulk_de_df()
    sc_mk <- if (!is.null(global_data$sc_shared)) global_data$sc_shared$markers_data else NULL
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    gs <- ts_cross_omics_gene_sets(
      bulk_de = bulk_de,
      sc_markers = sc_mk,
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      spatial_cache = global_data$spatial_results_cache,
      cart_genes = pad$genes %||% character(0)
    )
    ts_upset_compute_intersections(gs, max_combos = 20L, min_size = 1L)
  })

  observe({
    res <- conc_upset_res()
    cdf <- res$combos_df
    if (is.data.frame(cdf) && nrow(cdf) > 0L) {
      ch <- stats::setNames(
        cdf$combo_id,
        sprintf("%s (%d)", cdf$combo_id, cdf$size)
      )
      cur <- isolate(conc_upset_selected_rv())
      sel <- if (!is.null(cur) && cur %in% cdf$combo_id) cur else cdf$combo_id[1L]
      conc_upset_selected_rv(sel)
      updateSelectInput(session, "conc_upset_combo_select", choices = ch, selected = sel)
    } else {
      conc_upset_selected_rv(NULL)
      updateSelectInput(session, "conc_upset_combo_select", choices = character(0), selected = "")
    }
  })

  observeEvent(input$conc_upset_combo_select, {
    sel <- as.character(input$conc_upset_combo_select %||% "")
    if (nzchar(sel)) conc_upset_selected_rv(sel)
  }, ignoreInit = TRUE)

  observe({
    ed <- tryCatch(plotly::event_data("plotly_click", source = "conc_upset"),
                   error = function(e) NULL)
    if (is.data.frame(ed) && nrow(ed) > 0L && "customdata" %in% colnames(ed)) {
      cid <- as.character(ed$customdata[1L])
      if (!is.na(cid) && nzchar(cid)) {
        conc_upset_selected_rv(cid)
        updateSelectInput(session, "conc_upset_combo_select", selected = cid)
      }
    }
  })

  output$conc_upset_plot <- plotly::renderPlotly({
    res <- conc_upset_res()
    pal <- .conc_palette_info()
    ts_upset_plot_plotly(
      res,
      palette_colors = pal$colors,
      selected_combo = conc_upset_selected_rv(),
      title = "Cross-Omics UpSet"
    )
  })

  output$conc_upset_genes_ui <- renderUI({
    global_data$language
    res <- conc_upset_res()
    if (!is.list(res) || nrow(res$combos_df) == 0L) {
      return(p(class = "small text-muted mb-0",
               .tr("Au moins 2 ensembles omiques non vides sont requis pour calculer les intersections UpSet.")))
    }
    sel <- conc_upset_selected_rv() %||% res$combos_df$combo_id[1L]
    genes <- res$genes_by_combo[[sel]] %||% character(0)
    row_info <- res$combos_df[res$combos_df$combo_id == sel, , drop = FALSE]
    pct_txt <- if (nrow(row_info) > 0L) sprintf("%.1f%%", row_info$pct_union[1L]) else ""
    shown <- utils::head(genes, 200L)
    div(
      div(
        class = "d-flex flex-wrap align-items-center gap-2 mb-2",
        tags$span(class = "badge text-bg-primary", sel),
        tags$span(class = "badge text-bg-light border",
                  sprintf("%d (%s)", length(genes), pct_txt)),
        tags$span(class = "small text-muted",
                  .tr("Cliquez sur une barre UpSet ou choisissez une intersection pour inspecter les gènes communs."))
      ),
      div(
        class = "d-flex flex-wrap gap-1",
        style = "max-height: 110px; overflow-y: auto;",
        lapply(shown, function(g) {
          tags$span(class = "badge text-bg-secondary-subtle text-dark border", g)
        })
      )
    )
  })

  observeEvent(input$conc_upset_pin_btn, {
    res <- conc_upset_res()
    sel <- conc_upset_selected_rv()
    req(is.list(res), !is.null(sel), nzchar(sel))
    genes <- res$genes_by_combo[[sel]] %||% character(0)
    req(length(genes) > 0L)
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    global_data$gene_scratchpad <- ts_scratchpad_add_genes(pad, genes)
    showNotification(
      sprintf("%s: %s (%d)", .tr("📌 Épingler dans le Panier"), sel, length(genes)),
      type = "message", duration = 3
    )
  })

  output$conc_upset_csv_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_upset_intersections_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_upset_res())
      if (!is.list(res) || nrow(res$combos_df) == 0L) {
        utils::write.csv(data.frame(gene = character(0), combo_id = character(0), degree = integer(0)),
                         file, row.names = FALSE)
        return()
      }
      rows <- lapply(seq_len(nrow(res$combos_df)), function(i) {
        cid <- res$combos_df$combo_id[i]
        deg <- res$combos_df$degree[i]
        g <- res$genes_by_combo[[cid]] %||% character(0)
        if (length(g) == 0L) return(NULL)
        data.frame(gene = g, combo_id = cid, degree = deg, stringsAsFactors = FALSE)
      })
      df_out <- do.call(rbind, Filter(Negate(is.null), rows))
      utils::write.csv(df_out, file, row.names = FALSE)
    }
  )

  # ── v1.5 H-01 : Cross-Omics Alluvial Flow (Bulk -> SC -> Spatial) ────────────
  conc_alluvial_data <- reactive({
    scope <- input$conc_alluvial_scope %||% "auto"
    pad <- global_data$gene_scratchpad %||% ts_scratchpad_new()
    target_genes <- if (identical(scope, "cart")) pad$genes %||% character(0) else NULL
    bulk_de <- .resolve_bulk_de_df()
    ts_cross_omics_alluvial_data(
      bulk_de = bulk_de,
      sc_obj = global_data$sc_obj,
      spatial_obj = global_data$spatial_obj,
      genes = target_genes,
      max_genes = 250L,
      max_strata = 6L
    )
  })

  output$conc_alluvial_plot <- renderPlot({
    res <- conc_alluvial_data()
    pal <- .conc_palette_info()
    ts_cross_omics_alluvial_plot(
      res,
      palette_colors = pal$colors,
      title = "Cross-Omics Alluvial Flow"
    )
  }, res = 110)

  output$conc_alluvial_csv_dl <- downloadHandler(
    filename = function() {
      sprintf("biomentat_alluvial_flows_%s.csv", format(Sys.Date(), "%Y-%m-%d"))
    },
    content = function(file) {
      res <- isolate(conc_alluvial_data())
      tbl <- if (is.list(res) && is.data.frame(res$gene_table)) res$gene_table else data.frame(gene = character(0))
      utils::write.csv(tbl, file, row.names = FALSE)
    }
  )

  # W8.2b: Opt-in Bio AI Assistant (mounted only when enabled by parameter).
  if (isTRUE(getOption("biomentat.enable_bio_ai", FALSE)) ||
      identical(tolower(Sys.getenv("BIOMENTAT_ENABLE_BIO_AI", "false")), "true")) {
    mod_bio_ai_server("bio_ai", global_data)
  }
  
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
