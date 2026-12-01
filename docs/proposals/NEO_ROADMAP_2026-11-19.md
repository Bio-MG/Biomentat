# NEO ROADMAP — Plan directeur consolidé Biomentat (2026-11-19)

> **Type** : proposition de roadmap consolidée (`PROPOSED` — en attente de `GO` opérateur, y compris pour l'enregistrement sur `docs/ROADMAP.md` §1).
> **Ancrage vérité** : `HEAD = d80371e` · mesuré le **2026-11-19 22:02** (`QC/status_census.md`) · branche `main` · `MODE BOOST` actif (Q7/O25).
> **Règle d'or** : en cas de contradiction entre cette proposition et `docs/STATUS.md` ou l'arbre git, **l'arbre et `docs/STATUS.md` font foi**. Aucune écriture sur `docs/ROADMAP.md`, `docs/STATUS.md`, `docs/agent/HANDOFF.md`, `docs/agent/DECISIONS.md` ni sur le code n'est exécutée par cette passe.

### Instantané d'avancement des vagues (`2026-11-27`, suite `UI_UX_SCIENTIFIC_AUDIT_2026-11-27.md` + `agent_audit.jsonl`)

| Vague | État | Avancement | Fait notable (mesuré) | Ouvert / Restant |
|---|---|---:|---|---|
| **Wave 0** | `IN PROGRESS` | ~95 % | W0.1 ledger (`status_ledger.py`), W0.2 sharded `N=6` (`8780f0a`), `HANDOFF.md` (53 l. ≤ 120), `LICENSE` GPL-3 / `README.md` alignés, `ROOT_HYGIENE` #4/#8 clos, 11 liens `docs/` corrigés (`audit_doc_refs.py` = 0 erreur live `docs/`), `O41` gèle relocalisation ~13,7 Go & URL GitHub privé | GO opérateur requis : `.RData`/`.Rhistory` racine, `BILAN` `N=6` frontière |
| **Wave 1** | `NEARLY DONE` | ~99 % | W1.1–W1.4 code + correctifs P0/P1 & UX/Layout de `UI_UX_SCIENTIFIC_AUDIT_2026-11-27.md` (`ab87304`, `c7a57ef`, `9c90c85`, `aeef468`, `2195855`, `a43dad9`, `340311e`, `a069f3b`, `7518cb4`, `1ed00d2`, `ab6f70a`, `8caad7d`, `14585e0`, `ccdae88`) + utilitaire hygiène zombies `tools/cleanup_zombie_r.R` livrés | Gate visuel live scVelo/H1 & re-vérification visuelle post-correctifs |
| **Wave 2** | `NEARLY DONE` | ~90 % | W2.1–W2.4 + hooks de base `BK-01` (`e32bcb5`), `BK-03` import (`6631328`), `BK-04` FeaturePlot (`3aa4e8d`) livrés | Extensions optionnelles (GO) : `run_generic_omics_de()` côté DE, `BK-01`/`BK-04` cross-domaine ; `VISUAL_RENDER_EXPORT` (`NO TOUCH`) & `Q6/GOV-4` (post-v1.0) gelés |
| **Wave 3** | `IN PROGRESS` | ~65 % | `#10 biomentat-dtu` & `BK-05..14` livrés | SOTA Bench Session #2 (`PROPOSAL_SOTA_BENCH_V2_2026-11-21.md`) & `DESCRIPTION` racine |
| **Wave 4** | `IN PROGRESS` | ~90 % | `tx2gene` (`c0d3183`), `BK-30..33`, Import multi-fichiers (`e593391`), MCP `B1/B3/B8` (`e0389fb`) + `B2/B4/B5/B6/B7/B12/C1-C3/C6-C8/C13` (`test-mcp-blind-spots.R`), audit P0/P1 & UX, dédup/rotation `agent_audit.jsonl` livrés | MCP `B10 run_dtu`, `C5` redaction contrat & bench BPCells ON |

---

## 1. En-tête & instantané de référence (`HEAD = d80371e`, 2026-11-19 22:02)

### 1.1 Commande exacte de référence

```bash
python -B docs/agent/skills/scan-inventory/scripts/census.py --root . --card docs/ROADMAP.md --out QC/status_census.md --profile docs/agent/skills/scan-inventory/references/profile.example.json
```

### 1.2 Populations `scan-inventory` (`QC/status_census.md`)

Avant ajout du présent document, le recensement couvre **13 familles**, **781 fichiers** sur disque (**0 famille vide** ; 782 fichiers après ajout de `docs/proposals/NEO_ROADMAP_2026-11-19.md`, 157 lignes classifiées en §2, **0 jeton d'état** posé sur la carte `docs/ROADMAP.md`).

| Famille | Fichiers (baseline 22:02) | Gate population | Classification §2 (`QC/status_census.md`) |
|---|---:|---|---|
| `(root)` | 10 | OK | 4 `SURFACE`, 1 `FROZEN`, 2 `PARTIAL`, 1 `DELIVERED` |
| `agent` | 280 | OK | 2 `SURFACE` (dont `HANDOFF.md` flag `stale`), reste `grouped / not judged` |
| `archive` | 73 | OK | 1 `SURFACE`, 27 `TERMINATED`, reste `folder_index / not judged` |
| `audits` | 143 | OK | `grouped / not judged` |
| `benchmarks` | 2 | OK | 2 `FROZEN` (`evidence`) |
| `contracts` | 40 | OK | 39 `FROZEN`, 1 `SURFACE` (`README.md`) |
| `decisions` | 2 | OK | 2 `FROZEN` (`ACCEPTED`) |
| `ideation` | 45 | OK | 1 `SURFACE`, 7 `ACTIVE` (`RESEARCH`), 9 `PARTIAL` (`EVALUATED`), 23 `UNTOUCHED`, 5 `DELIVERED` |
| `mcp` | 37 | OK | `grouped / not judged` |
| `proposals` | 30 | OK | 10 `ACTIVE`, 12 `PARTIAL`, 5 `UNTOUCHED`, 2 `DELIVERED`, 1 `FROZEN` |
| `release` | 100 | OK | `grouped / not judged` |
| `repomix` | 18 | OK | `grouped / not judged` |
| `skills` | 1 | OK | `grouped / not judged` |
| **Total** | **781** | **0 vide** | **157 lignes classifiées** (9 `SURFACE`, 45 `FROZEN`, 23 `PARTIAL`, 8 `DELIVERED`, 27 `TERMINATED`, 28 `UNTOUCHED`, 17 `ACTIVE`) |

### 1.3 Instruments `doc-lifecycle-cicd` & santé de la suite

| Instrument | Verdict mesuré (`HEAD = d80371e`) | Détail opérationnel |
|---|---|---|
| `docs/agent/skills/doc-lifecycle-cicd/scripts/inventory_docs.py` | **7 findings** en tier erreur (`exit 1`) | **6 propositions non enregistrées** sur `docs/ROADMAP.md` §1 (`DEEP_ANALYSIS_SUITE_ACCELERATION_2026-11-19.md`, `GROUPED_FULL_SUITE_PROPOSAL_2026-11-18.md`, `PROPOSAL_SPATIAL_WORKFLOW_SIDEBAR_LENGTH_2026-11-14.md`, `PROPOSAL_UX_SPREAD_SPATIAL_SLIDE_PANEL_2026-11-19.md`, `PROPOSAL_UX_UI_HARMONISATION_WORKFLOW_2026-11-15.md`, `ROADMAP_A_2026-11-14.md`) + `docs/agent/HANDOFF.md` **182 > 120 lignes** (`BUDGET_EXCEEDED`, `stale`). L'ajout de `NEO_ROADMAP_2026-11-19.md` porte temporairement les propositions non enregistrées à **7** jusqu'au `GO` M1. |
| `docs/agent/skills/doc-lifecycle-cicd/scripts/audit_doc_refs.py` | **60 erreurs** [§1 & §3] (`exit 1`) | **16 314 avertissements consultatifs** [§2] (non promus en erreurs) · 0 lien cassé dans l'archive gelée. |
| Suite complète sérielle (`QC/full_suite_results_equiv_serial.txt`, 2026-11-19) | **317 fichiers : `failed=6`, `passed=20705`, `error=0`** | Seul fichier encore rouge : `tests/testthat/test-sc-velocity-optin-handoff.R` (`fail=6`, `pass=22`, erreur `ExtendedTask$private$status` sur session `testServer` détruite). Les anciens échecs du bilan 2026-11-18 (`test-bulk-signatures-contract-freeze`, `test-report-contract-freeze`, `test-plot-datatable`) sont corrigés par `f64c52c`, et `test-plotting-pkg-pilot` (90→96) est corrigé par `512da72`. |
| Runner shardé (`M-SH1/2/4` : `4d61bd3`, `cb3304c`, `d80371e`) | `N=3` **ÉQUIVALENT** (1165 s, **2,04×** vs 2371 s) | `N=4` (647 s) **FALSIFIÉ** sur `tests/testthat/test-mod-bulk-de-run.R` (`err=5` — `QC/equiv_report_n4_2026-11-19.txt`). Les 4 tests E2E Chrome sont gatés derrière `TS_E2E=1` (`d80371e`). Aucun `BILAN` vert n'est encore ré-épinglé dans `docs/STATUS.md` §0. |

### 1.4 Vue d'ensemble des vagues

```mermaid
flowchart TD
    W0["Wave 0: Gouvernance M1-M4, Suite Verte N=3, Hygiene"] --> W1["Wave 1: Fiabilite Runtime P0 & Stabilisation UX"]
    W1 --> W2["Wave 2: Extensions Scientifiques & Branchement Moteurs"]
    W2 --> W3["Wave 3: Pipeline Ideation & Horizon SOTA"]
    W3 --> W4["Wave 4: Nouvelles Propositions, Ideation (11-20..25), Harvest & Audits"]
    F["Registre Gelee / Livree (Section 7)"] -.->|"Ne pas rouvrir sans nouveau GO"| W0
```

---

## 2. Wave 0 — Gouvernance, hygiène & stabilisation de la suite (Immédiat / M1–M3 + pins P0)

> **Objectif** : restaurer `inventory_docs.py = 0`, `audit_doc_refs.py = 0`, et un `BILAN` vert ré-épinglé dans `docs/STATUS.md` §0 avant d'ouvrir de nouveaux chantiers fonctionnels.

### W0.1 — Colonne vertébrale de statut M1 → M4 (`docs/proposals/PROPOSAL_STATUS_BACKBONE_LEDGER_2026-11-18.md`)

1. **M1 — Cure de `docs/ROADMAP.md` §1 (GO opérateur requis)** :
   - Enregistrer les **7 propositions non enregistrées** (les 6 listées en §1.3 + `docs/proposals/NEO_ROADMAP_2026-11-19.md`) sur la carte `docs/ROADMAP.md` §1.
   - Poser les jetons d'état en ligne sur la carte (`STATE`, `JALONS`, `EVIDENCE`, `NEXT`, `FLAGS`) — surface unique, zéro bandeau dupliqué dans les fiches.
   - Reclasser immédiatement les **12 propositions déjà livrées ou obsolètes** identifiées contre `git log` (§7.2) afin d'éliminer la dérive de statut.
   - Re-baseliner `docs/agent/HANDOFF.md` sous **120 lignes** (actuellement 182 lignes, `stale`, citant `683be5e` / `97f3043` et des blocs clos du 2026-11-09) après sauvegarde vérifiée via `tools/backup_docs.sh`.
2. **M2 — Générateur de registre JSON & gardes C6–C10** :
   - Déployer le générateur de registre machine-readable sous `docs/agent/` (nom arbitré en M2) et les gardes mécaniques associées, tout en conservant `inventory_docs.py` comme détecteur lecture seule.
3. **M3 — Passe d'archivage (sauvegarde obligatoire avant tout déplacement)** :
   - Archiver vers `docs/archive/` les propositions `DELIVERED` et `TERMINATED` listées en §7.2 (règle O23.1 / O25 « archive jamais suppression »).
4. **M4 — Routine de clôture O24** :
   - Intégrer `census.py` + `inventory_docs.py` + `audit_doc_refs.py` + `tools/docs_hash_manifest.R` en routine standard de clôture de session.

### W0.2 — Réconciliation de la suite & des pins de contrats

> **Re-mesure git (`HEAD = d80371e`)** : trois classes d'échecs du bilan 2026-11-18 sont **déjà soldées** dans l'arbre :
> - `tests/testthat/test-bulk-signatures-contract-freeze.R`, `tests/testthat/test-report-contract-freeze.R`, et la garde DT-EXPORT `tests/testthat/test-plot-datatable.R` (`modules/sc/mod_sc_communication.R`) → **corrigés par `f64c52c`** (0 fail dans `QC/full_suite_results_equiv_serial.txt`).
> - `tests/testthat/test-plotting-pkg-pilot.R` (re-pin 90 → 96 de `docs/proposals/PROPOSAL_PKG_PERIMETER_REPIN_2026-11-17.md` J1) → **corrigé par `512da72`** (110 pass, 0 fail ; seul le helper partagé optionnel J2 reste en suivi léger).

Reste à exécuter pour W0.2 :
1. **Corriger le dernier fichier rouge (`tests/testthat/test-sc-velocity-optin-handoff.R`, `fail=6`)** : adapter les tests `testServer()` à l'exécution asynchrone `ExtendedTask` introduite par `8989de4` (éviter l'accès à `ExtendedTask$private$status` après destruction de session, sans affaiblir le contrat de handoff).
2. **Vérifier l'isolation résiduelle** : contrôler `tests/testthat/test-biomentat-handoff.R` (isolation `globalenv`, reliquat W0.1 #5 de `docs/proposals/ROADMAP_2026-11-13.md`) et décider de J2 (helper partagé commit-time de `PROPOSAL_PKG_PERIMETER_REPIN_2026-11-17.md`).
3. **Exécuter M-SH3 (run complet propre shardé `N=3`)** :
   - Utiliser le runner `M-SH1/2/4` (`4d61bd3`, `cb3304c`, `d80371e`) à **`N=3`** (seule configuration prouvée équivalente — ne pas utiliser `N=4` tant que la cause racine des 5 erreurs de `tests/testthat/test-mod-bulk-de-run.R` n'est pas isolée).
   - Produire le `BILAN` vert canonique (`failed=0`, `error=0`), faire arbitrer l'amendement `Q7-bis` dans `docs/agent/DECISIONS.md` pour autoriser le pin `mode=sharded_3`, puis re-pinner `docs/STATUS.md` §0 + `docs/audits/BASELINES.txt` + `docs/audits/census.txt`, vérifier `tools/check_status_claims.R`, et ré-armer `MODE BOOST`.

### W0.3 — Nettoyage racine, références documentaires & conformité README/Licence

1. **Résoudre les 60 erreurs `audit_doc_refs.py` (§1 & §3)** : notamment les liens locaux invalides dans `docs/benchmarks/PROMPT_SOTA_TIERLIST_PHASE2_AUDIT.md`, les références périmées dans `docs/benchmarks/SOTA_OMICS_BENCHMARK.md`, et toute cible morte en section 1/3 (sans toucher `docs/archive/` gelé).
2. **Reliquats `docs/proposals/ROOT_HYGIENE_CLEANUP_PLAN.md` (consentement opérateur)** :
   - Item #4 (triage `Tests/`), item #7 (`.RData`/`.Rhistory` après arrêt des sessions R), item #8 (portabilité G3 `verify_release_gates.R`), item #10 (13,2–13,7 Go hors dépôt — **FROZEN `O41`, 2026-11-29**), et purges physiques parkées de `docs/proposals/PROPOSAL_DOC_TIDY_ARCHIVE_2026-11-03.md` (`_TO_DELETE` 17 Go, `UPSTREAM/` 11,6 Go, cold tier E:).
   - O25/D-A (`docs/proposals/GOVERNANCE_RETENTION_POLICY_PROPOSAL.md`) : URL du dépôt GitHub privé pour `tools/backup_docs.sh --push` — **FROZEN (`O41`, 2026-11-29)** (miroir local E: maintenu).
3. **Dette licence & documentation racine (`docs/ideation/EXTERNAL_FEEDBACK_SESSION_REPORT_2026-11-12.md` §5 — P0)** :
   - Lever la contradiction triple de licence (`README.md` indique MIT avec lien mort vs `tools/pkg_skeleton/DESCRIPTION` en `GPL-3` vs absence de licence GitHub).
   - Corriger les attributions inexactes de `README.md` (régression du cycle cellulaire, RNA ambiant) et purger les sur-promesses RGPD/HIPAA non étayées.

---

## 3. Wave 1 — Fiabilité runtime P0 & stabilisation UX

> **Objectif** : solder les derniers risques P0 runtime mesurés en audit live (2026-11-17/18), vérifier en conditions réelles les correctifs déjà commités, et livrer le lot UX actif.

### W1.1 — Durcissement scVelo opt-in & améliorations Vélocité (`docs/proposals/VELOCITY_IMPROVEMENTS_PROPOSAL_2026-11-17.md`)

- **Déjà livré dans l'arbre (`d80371e`)** : échappement des littéraux non-ASCII côté daemon (`4584db4`), durcissement `LC_CTYPE` UTF-8 + `encoding = 'UTF-8'` dans preload/`ExtendedTask` (`125814d`), test de régression IPC UTF-8 (`05e7edb`), boîte de log (`3ee60cb`), fix clipping des pills (`4283b8a`), préservation d'état par empreinte (`889f848`), orientation sparse-preserving (`cb839a2`).
- **Reste ouvert (P0/P1)** :
  1. **Défense en profondeur dans `modules/sc/mod_sc_velocity.R`** : câbler `.ts_nul_free_text()` (+ `enc2utf8()`) directement sur `scvelo_task$result()` et la branche erreur du callback (lignes ~821–836) pour empêcher définitivement tout crash `embedded nul in string` en `execCallbacks()`.
  2. **Gate visuel live post-`4584db4`/`125814d`** : re-jouer scVelo opt-in sur le jeu WB dans l'app live et valider visuellement les vecteurs UMAP fléchés, le dumbbell top-25 (`6f2e4ff`) et le contexte Vélocité CCC.
  3. **Items ouverts de `VELOCITY_IMPROVEMENTS_PROPOSAL_2026-11-17.md`** :
     - Lot Drive & robustesse : #1 sonde drive `import_velocity` (`has_vectors`/`optin_status`), #2 branchement drive `velocity_validate`/`velocity_scvelo_run`, #3 garde UMAP FR actionnable, #4 normalisation des barcodes RDS, #5 rafraîchissement des libellés périmés après import drive, pin `scvelo 0.3.4` dans `python_env_sccoda/`.
     - Lot Workflow & bugs : #8 étape partagée `0. Préparation & pipeline auto` (SC/Bulk/Spatial), #10 déplacement de la boîte de log vélocité dans la sidebar workflow, #11 option « rareté des populations » dans l'auto-pipeline SC, #12 correction du câblage auto-pipeline trajectoire → « Plot Trajectoire », #13 évaluation du passage à l'échelle UMAP 28k–500k cellules.

### W1.2 — Vérification H1 (tempête réactive), diffusion panneau Spatial & finitions UX

- **Re-mesure git (`d80371e`)** :
  - `docs/proposals/PROPOSAL_SPATIAL_WORKFLOW_SIDEBAR_LENGTH_2026-11-14.md` est **LIVRÉE** (`dcb6ec7`, `486aeaa`).
  - `docs/proposals/PROPOSAL_UX_UI_HARMONISATION_WORKFLOW_2026-11-15.md` est **LIVRÉE** (`398df9e`, `0332c70`, `48df677`, `797559c`, `4636054`, `71ac872`, `779acb6`, `8fc5313`).
  - Le correctif H1 anti-ping-pong `0.6 s` est posé dans `modules/sc/mod_sc.R` (`50e4451`) avec idempotence `wf_mode_version` (`71ac872`) et élimination de l'oscillateur spatial (`4636054`).
- **Reste ouvert (P0/P1)** :
  1. **Re-test de stress H1 (P0)** : rejouer le protocole hard-test `STATUS.md` §0 (rafale de 25–30 clics nav à 100–150 ms + 6 bascules `workflow_display_mode` à 400 ms) pour confirmer l'absence de gel `.recalculating` / boucle CPU 98 % et auditer les 3 sorties `suspendWhenHidden = FALSE`.
  2. **Implémentation de `docs/archive/proposals/PROPOSAL_UX_SPREAD_SPATIAL_SLIDE_PANEL_2026-11-19.md` (seule fiche UX encore vierge — 0 commit, GO requis)** :
     - Partie A : diffuser l'en-tête sticky + zone de scroll non-fillable Spatial vers Bulk et SC (en respectant la garde `BULK-9` no-fillable).
     - Partie B : ruban compact de progression du pipeline dans les en-têtes sticky Spatial/Bulk/SC.
     - Partie C : découverte locale `ts_spatial_dataset_dir_scan()` dans `modules/import/mod_import_spatial.R`.
     - Partie D : fil d'Ariane / cadenas SC (lot séparé si arbitré).
  3. **Quick-wins UX & i18n mesurés** :
     - `docs/ideation/UIUX_BULK_QUICKWIN_I18N_LOCK_2026-11-13.md` : remplacer `.tr_plain()` par `.tr()` dans `modules/bulk/mod_bulk_network.R` et actualiser les placeholders de `modules/bulk/mod_bulk_merge.R`.
     - Nits d'audit live (`docs/STATUS.md` §0) : fermeture des menus déroulants `nav_menu` au clic extérieur / touche Échap, désynchronisation sidebar/résultats SC après navigation dropdown, accordéon « Datasets découverts » non dépliable au clic, affinage de l'estimateur de taille de sauvegarde (surestime ~5×).
     - Validation 1920×1080 de `docs/ideation/UX_HARMONY_NAV_TRANSPOSITION.md` (levée explicite O32 requise si transposition 5 menus Bulk retenue).

### W1.3 — Retours multimodaux CCC — Quick wins Lot 1 & Lot 2 (`docs/proposals/PROPOSAL_GEMINI_HYDROGEN_CCC_MULTIMODAL_FEEDBACK_2026-11-17.md`)

- **Déjà livré dans l'arbre (`d80371e`)** : Lot 1 UI de base (`8edaf0c`, `372fdca`, `708db54`, `6f2e4ff`, `1ecdb37`, `4471a5e`), contraste DotPlot (`b9ed1a7`), **Option D** (5e pilule « Synthèse multi-modale », `d183d11`, `7813b47`, `f64c52c`), et `CC-3` `liftCellChat` (`298f13e`).
- **Quick wins UI restants (Wave 1, Option B résiduelle + Lot 2 §11 UI)** :
  1. **Résidus Lot 1** : en mode Spatial 2D, griser `Rayon`/`Permutations`, masquer les 4 colonnes 100 % `NA`, afficher unités/emprise des coordonnées et distinguer `0 (autocrine/self)` ou $k=2$ ; résoudre la collision verticale 143 paires vs 15 populations dans la heatmap Trajectoire.
  2. **Lot 2 §11 — `Exploration des interactions` (non encore implémenté)** : repli automatique du panneau de configuration sur `Calcul OK`, désactivation du slider `Rang maximum` ou `Probabilité` inactif, DotPlot Top-N / clustering, Heatmap des voies (Top-N, hauteur dynamique, vue Outgoing/Incoming, libellé `Score cumulé`), Réseau (slider Top-N arêtes, couleurs par émetteur, `geom_edge_loop()`, libellés radiaux), Centralité (hauteur dynamique, clarification `Influencer`/`minor`, bascule masquer `minor`, scatter 2D en quadrants).

### W1.4 — Cycle de vie des processus, checkpoints & gates visuels live manquants

1. **Hygiène des processus zombies (`docs/ideation/IDEATION_ZOMBIE_PROCESS_LIFECYCLE_2026-11-18.md`)** : suite aux 17 processus R orphelins / 7,6 Go RAM mesurés le 2026-11-18, livrer l'étape 1 (utilitaire de purge contrôlée de zombies) puis l'étape 2 (pidfile launcher + arrêt propre `mirai::daemons(0)`).
2. **Résidus W1.6 (`docs/proposals/ROADMAP_2026-11-13.md`)** : pic RAM de sérialisation brute et cohérence plafond 4 GiB vs 10 Go dans `session_checkpoint.R`, renommage atomique dans `drive_watcher.R`, RSS arbre de processus dans `memory.R`, et résolution de la contradiction du janitor sur les daemons `workRSOCK`.
3. **Gates visuels live en suspens (`docs/STATUS.md` §0)** : contrôle live des tiroirs Milo / scCODA / Vues croisées sur le jeu multi-échantillons `GSE96583`, vérification `GATE-B6` `rpca`/`cca`, et validation Spatial post-chargement dès qu'une fixture Visium locale est mise à disposition.

---

## 4. Wave 2 — Extensions scientifiques & analytiques (Propositions à forte valeur)

> **Objectif** : capitaliser sur les moteurs scientifiques déjà bâtis et livrer les extensions analytiques différenciantes sans dupliquer ce qui a déjà atterri.

### W2.1 — Réconciliation des propositions déjà livrées ou remplacées (zéro double travail)

L'audit croisé `git log` ↔ `docs/proposals/` à `d80371e` établit que quatre dossiers majeurs ne doivent **pas** être relancés comme chantiers vierges :

| Proposition | Statut réel à `HEAD = d80371e` | Action requise |
|---|---|---|
| `docs/proposals/PROPOSAL_GEMS_PA_V2_DREAM_2026-11-12.md` | **LIVRÉE** : PA v2a moteur (`8b56012`) + PA v2b UI & D-1 pseudobulk (`a339dbc`) | Reclasser `DELIVERED` en M1 / archiver en M3 (benchmark RAM/temps GSE52778 & GSE96583 rattaché à W3.2). |
| `docs/proposals/PROPOSAL_PILOTAGE_PROGRAMMATIQUE.md` | **REMPLACÉE / TERMINATED** par l'architecture MCP/drive (12 outils) ; le bug extrait CellChat `'0'`-label est corrigé (`7b52068`, `b9ed1a7`) | Reclasser `TERMINATED` en M1 / archiver en M3. |
| `docs/proposals/GROUPED_FULL_SUITE_PROPOSAL_2026-11-18.md` | **REMPLACÉE / TERMINATED** par `docs/proposals/SUITE_SHARDING_DESIGN_2026-11-18.md` (`4d61bd3`) | Reclasser `TERMINATED` en M1 / archiver en M3. |
| `docs/proposals/DEEP_ANALYSIS_SUITE_ACCELERATION_2026-11-19.md` | **PARTIAL (Phase 0 livrée)** : `cb3304c` (self-path + garde RAM) et `d80371e` (gate `TS_E2E=1`) atterris | Soldée par M-SH3 (W0.2), puis archiver. |

### W2.2 — CCC avancé & analytique multimodale approfondie

1. **Options C et E de `docs/proposals/PROPOSAL_GEMINI_HYDROGEN_CCC_MULTIMODAL_FEEDBACK_2026-11-17.md`** (après validation du lot UI W1.3) :
   - Vélocité directionnelle $T_{ij}$ (§4.3) ; perturbation multi-cibles / voie entière / KO de population (§5.4).
   - **Gemmes analytiques Lot 2 (§11)** : différentiel inter-conditions, consensus CellChat × LIANA par rangs, tiroir de vérification d'expression L-R, diagramme Sankey/Alluvial, cross-filtering clic-vers-panier.
2. **Phase 10 de `docs/ROADMAP_CCC_ADVANCED.md`** : galerie comparative (uniquement après levée des conditions §4 ; `identifyCommunicationPatterns` en reliquat `CC-3`). **Rappel strict** : les phases 5–6 restent **GELÉES** (`O32`, aucun import fastP côté `4D-3`).

### W2.3 — Branchement des moteurs déjà codés & gemmes dormantes (ROI maximal, zéro dépendance nouvelle)

Plusieurs capacités scientifiques existent déjà dans l'arbre (souvent testées unitairement) mais n'ont **aucun point d'appel UI ou app** :

1. **Branchement UI des moteurs `76d9b75` / `4471a5e`** (`docs/benchmarks/SOTA_OMICS_BENCHMARK.md` §6.11) :
   - `BK-01` : exposer `generate_biomentat_lite_app()` dans le flux export/rapport (`BK-02` CMAP est déjà branché en `8365b0b`).
   - `BK-03` : exposer `prepare_generic_omics_matrix()` (mode omics générique : protéomique / métabolomique / ATAC tabulaire) dans l'import Bulk.
   - `BK-04` : câbler le paramètre `clip_quantiles` (1er/99e percentile) dans les contrôles de heatmap / plots.
2. **Activation des gemmes déjà verrouillées (`docs/ideation/USED_PACKAGE_GEMS_2026-11-03.md` §21 Round 16)** :
   - Activer `presto::wilcoxauc()` (verrouillé v1.1.0 en `e4ff7db`, actuellement **0 site d'appel**) pour accélérer `FindAllMarkers`.
   - Câbler `ExtendedTask$cancel()` / `reset()` sur les 22 sites asynchrones existants.
3. **Branchement des aides statistiques & spatiales orphelines (`SOTA_OMICS_BENCHMARK.md` §6.11)** :
   - Brancher `check_design_cancor()` (`validation.R`) dans le module Bulk DE et réévaluer le montage de l'assistant `biostat_tree` (`app.R`).
   - Sourcer et câbler les moteurs spatiaux P2.4 déjà écrits et testés (`spatial_roi_de.R`, `spatial_banksy.R`, `spatial_milo.R`).
   - Afficher dans l'UI la réserve méthodologique PK-3 (BH globale sur union post-cutoff).
   - Purger la dérive morte `leafgl` (verrouillé dans `renv.lock` et annoncé dans `app.R` avec 0 site d'appel depuis `9875b27`).

### W2.4 — QA visuelle programmatique, E2E navigateur & reliquats des sous-roadmaps

1. **Outillage de rendu visuel & pont navigateur (GO opérateur requis)** :
   - `docs/proposals/VISUAL_RENDER_EXPORT_PROPOSAL_2026-10-30.md` (actuellement `NO TOUCH` — arbitrage requis avant tout code).
   - Fiabilisation E2E Chrome (erreur named-pipe `232`) via profil temporaire dédié (`docs/ideation/OBSCURA_CDP_BROWSER_CANDIDATE_2026-11-13.md` O1) et/ou extension pont onglet `chrome.debugger` (`docs/ideation/BROWSER_BRIDGE_EXTENSION_CANDIDATE_2026-11-13.md`, PoC validé) + test de survie WebSocket 10 min.
2. **Reliquats techniques ciblés** :
   - `docs/proposals/V1X_BULK_IMPORT_QA_AUDIT_FIXES_PROPOSAL.md` : détection TPM/FPKM à l'import Bulk + slot `de_allowed` inutilisé (`modules/import/mod_import_bulk.R`) + B2-B viewport regroupé avec session navigateur.
   - `docs/ROADMAP_SC_FUNCTION_TEST.md` : signalement d'aberrations multi-réplicats (§2.1), rapport de perte de gènes au merge (§1.6), lecteur CSC `.h5ad` ancien anndata (§2.7), log de stress 8×2.
   - Libellé QC honnête (`modules/sc/mod_sc_pipeline.R`), Swarm `M4`/`M5` (`SW-9`), et arbitrages long terme (`Q6`/`GOV-4` installeur poste de travail).

---

## 5. Wave 3 — Pipeline de promotion Ideation & horizon SOTA

> **Déduplication préalable** : les idées déjà livrées ne sont **pas** re-proposées ici — `#1 biomentat-handoff`, `#5 biomentat-doublets`, `#15 biomentat-methods-drafter` (`ad51a8f`, `c15f554`), `IDEATION_SAVE_PLOTS` Étape 1 (`7a3d0f1`), `BK-02` CMAP UI (`8365b0b`), et les moitiés moteur de `BK-01`/`BK-03`/`BK-04` (`76d9b75`, `4471a5e`).

### W3.1 — Synthèse dédupliquée des fiches `RESEARCH` (7) et `EVALUATED` (9)

| Priorité | Source `docs/ideation/` | Statut index | Candidat concret à promouvoir en proposition |
|---|---|---|---|
| **P1 (Quick)** | `UIUX_BULK_QUICKWIN_I18N_LOCK_2026-11-13.md` · `IDEATION_ZOMBIE_PROCESS_LIFECYCLE_2026-11-18.md` · `EXTERNAL_FEEDBACK_SESSION_REPORT_2026-11-12.md` | `IDEA` / `EVALUATED` | Déjà promus en **Wave 0/1** (W0.3 licence/README, W1.2 i18n Bulk, W1.4 purge zombies). |
| **P1 (Perf)** | `USED_PACKAGE_GEMS_2026-11-03.md` (+ Round 16) · `LOCKED_TREE_OPPORTUNITY_SCAN_2026-11-03.md` | `RESEARCH` | Déjà promu en **W2.3** (`presto::wilcoxauc()`, `ExtendedTask$cancel()`/`reset()`). |
| **P2 (Bench)** | `PRIORITIZED_IDEAS.md` · `SATELLITES_WAVE2_BLUEPRINT_2026-11-06.md` · `SOTA_TRANSCRIPTOMICS_BENCHMARK_2026.md` | `RESEARCH` / `IDEA` | **`#3 biomentat-forge` / `W2-S2 biomentat-bench`** : banc de mesure pré-enregistré sur données réelles (remplace le benchmark synthétique `5×160` pour le passage S-tier). |
| **P2 (Science)** | `PRIORITIZED_IDEAS.md` · `SCIENTIFIC_GEMS_SURVEY.md` · `SCIENTIFIC_GEMS_CODE_RECONCILIATION_2026-11-10.md` · `EXTERNAL_AGENT_SUGGESTIONS_RECONCILIATION_2026-11-12.md` | `RESEARCH` / `EVALUATED` | **`#10 biomentat-dtu`** (Differential Transcript Usage via `edgeR::diffSpliceDGE` déjà verrouillé ou `DRIMSeq` — convergence 3/4 agents externes) ; **`#6 biomentat-lab-notebook`** (extension du journal de provenance `ad51a8f`). |
| **P2 (Produit)** | `CURSOR_FEEDBACK_REPORT_2026-11-16.md` · `SIDE_PROJECTS_LANDSCAPE.md` · `NAME_COLLISION_ASSESSMENT.md` | `IDEA` / `RESEARCH` | Coquille produit v1.0, documentation utilisateur humaine, packaging R distribuable (`DESCRIPTION` racine) et CI hébergée. |
| **P3 (Écosystème)** | `GRAPH_PAD_PRISM_ADAPTER.md` · `ONCO_KG_BONES_2026-11-06.md` · `COMPARATIVE_REVIEW_{DEEPSEARCH,GPT_CLAUDE,PERPLEXITY}.md` · `EXTERNAL_FEEDBACK_05_MARKED_2026-11-12.md` · `TIERLIST_2026-10-26.md` | `EVALUATED` / `IDEA` | Adaptateur Prism, graphe de connaissances onco-os, arbitrages comparatifs consolidés dans les jalons SOTA ci-dessous. |

### W3.2 — Lacunes SOTA (`docs/benchmarks/SOTA_OMICS_BENCHMARK.md` §6 & `docs/benchmarks/PROMPT_SOTA_TIERLIST_PHASE2_AUDIT.md`)

1. **Exigences de preuve S-tier (`PROMPT_SOTA_TIERLIST_PHASE2_AUDIT.md`)** :
   - Remplacer le benchmark synthétique `5×160` (`benchmark_stage18.R`) par des mesures exécutées sur jeux réels : pic RSS hôte, RSS par worker, temps horloge, tests de confidentialité en mode réseau coupé (`BIOMENTAT_OFFLINE_STRICT`, y compris `renv/activate.R` + `ts_require_online` durci), et parité numérique indépendante.
2. **Backlog SOTA `BK-05` → `BK-14` (`SOTA_OMICS_BENCHMARK.md` §6.11)** :
   - *Statistiques & multi-omics* : `BK-05` PolySTest MNAR, `BK-06` DIABLO multi-bloc + NEMO tolérance aux blocs partiels, `BK-07` méta-analyse horizontale MetaDE, `BK-08` validation croisée anti-fuite + hachage complet SHA-256 des jeux de données (au lieu de `xxhash64` / métadonnées >10 Mo).
   - *Spatial & multimodal haute résolution* : `BK-09` histologie pyramidale WebGL/OpenSeadragon, `BK-10` segmentation bayésienne MRF Visium HD, ingestion MERSCOPE/MERFISH, scATAC-seq (Signac/ArchR), `BK-14` protéomique subcellulaire.
   - *Reproductibilité, CLI & gouvernance clinique* : `BK-11` diagramme d'attrition OMOP, `BK-12` couche sémantique MCP (au-delà des 12 schémas JSON existants) + lecteur/exporteur notebook Quarto depuis `agent_audit.jsonl` (actuellement écriture seule), `BK-13` exécution batch CLI hors-UI, mode Basic/Expert à verrouillage réel des paramètres sûrs (aujourd'hui visibilité seule en `48df677`), et vrai rendu Quarto (actuellement `.Rmd` seul).
3. **Nouveau benchmark SOTA à mesurer — RESERVÉ à l'essaim Zcode, PAS WorkBuddy** :
   - Objectif : produire un benchmark réel, commit-pinned et execution-backed. Ne pas confondre cette tâche avec le datapoint figé `docs/benchmarks/BIOMENTAT_SIZE_COMPARISON_2026-11-20.md`, qui mesure uniquement la taille du dépôt.
   - Candidat obligatoire à inclure : **OmicVerse** — https://github.com/omicverse/omicverse (candidate identifié lors de la comparaison de taille du 2026-11-20). Ajouter les autres candidats pertinents depuis `SOTA_OMICS_BENCHMARK.md` et `PROMPT_SOTA_TIERLIST_PHASE2_AUDIT.md`.
   - Routage : **réservé au Zcode agent swarm**. WorkBuddy ne l'exécute pas. WorkBuddy a seulement créé le datapoint de taille et enregistré ce to-do ; aucune mesure de performance, aucun score ni classement SOTA n'est produit dans cette passe.
   - Preuve attendue : commits SHA épinglés, jeux de données réels avec checksums, OS/runtime, CPU/RAM, RSS hôte et par worker, wall-time, I/O, tests réseau coupé, parité numérique externe, licences, limites scientifiques et incertitudes explicites.
4. **Plan d'extraction SOTA V2 — Manques, gemmes cachées, améliorations & nouvelles méthodes (`SOTA_EXEC_BENCHMARK_2026-11-20.md` + `SOTA_FEATURE_RACE_MATRIX_2026-11-20.md` + `SOTA_OMICS_BENCHMARK_V2_2026-11-20.md` + `PROPOSAL_SOTA_BENCH_V2_2026-11-21.md`)** :
   - **A. Capacités manquantes (`ABSENT` / `BEHIND`) à haute valeur scientifique** :
     1. *R1 Protéomique & MNAR (`BK-05`)* : imputation + tests statistiques MNAR/MAR type PolySTest (écart mesuré face à ProTIGY / MSstatsShiny / AlphaPept).
     2. *R7 Intégration multi-blocs supervisée (`BK-06`)* : câbler `mixOmics` DIABLO + tolérance aux blocs partiels type NEMO (Biomentat 3ᵉ face à MultiScholaR / BiomiX 3.0 / Holomics).
     3. *R8 Spatial massif & histologie pyramidale (`BK-09`)* : support OME-NGFF / Zarr / OpenSeadragon / WebGL (Biomentat 4ᵉ face à Vitessce / TissUUmaps 3 / napari-spatialdata / Cellucid).
     4. *R9 Méta-analyse horizontale multi-études (`BK-07`)* : combinaison inter-études type MetaDE / combine-p (Biomentat `ABSENT` face à metaOmics / OmicNavigator / Omics Playground).
   - **B. Gemmes cachées & améliorations d'architecture extraites des pairs** :
     1. *Reproductibilité & Agent IPC (`BK-12`, inspiré de Lobster AI / OmicsClaw / ClawBio)* : lecteur/exporteur Quarto/Rmd depuis `agent_audit.jsonl` (actuellement write-only), et bibliothèque structurée de skills locaux (référence OmicsClaw 88 skills / ClawBio 111 skills).
     2. *Annotation sans référence (`CASSIA`)* : piste optionnelle d'annotation multi-agents/LLM (opt-in stricte, offline-safe par défaut) en complément de SingleR + MapQuery.
     3. *Explorateur interactif (`iSEE`, `KANA`)* : sélections liées (linked brush/selections) entre panneaux et mode export léger autonome (`BK-01` lite-app).
     4. *Hygiène interne détectée par le cross-check* : activer `ts_require_online("renv_cran")` (`defaults.R:298`), nettoyer le reliquat `leafgl` dans `global.R:644`, et réévaluer le montage de l'assistant `biostat_tree` (`app.R:1501,1506`).
   - **C. Plan de revue & session de bench #2 (`PROPOSAL_SOTA_BENCH_V2_2026-11-21.md` — sans exécution avant `GO`)** :
     - **Gate A** (intake opérateur + licences lues) + **2 axes** (`Standing × Evidence Class` : `FRESH`/`SOURCE`/`DOC`/`AUTHOR`/`ORCHESTRATION`/`NOT RUN`) + **gate anti-vacuité**.
     - **Session #2 (fermer G5 / `NOT RUN`)** : capturer RSS par worker `mirai`, compteurs I/O par étape, tests réseau coupé `BIOMENTAT_OFFLINE_STRICT`, parité numérique externe (avec `leidenalg`), artefact disque `iSEE`, et re-auditer les 6 lignes `DATED-11-13` (iModMix, MetaProViz, GraphOmics, BioBuntu, JBrowse 2, OmicsSuite).

### W3.3 — Parking `UNTOUCHED` (23 fiches `docs/ideation/`) & horizon long terme

Les **23 fiches `UNTOUCHED`** du recensement (`17` `IDEA`, `4` `INPUT`, `1` `TEMPLATE`, `1` `GATED` — `VELOCITY_GEMS_MINING_MARKER_2026-11-11.md`) restent en **parking contrôlé** jusqu'à clôture des vagues 0–2, à l'exception des 4 déjà promues en W1/W2 (`UIUX_BULK_QUICKWIN_I18N_LOCK_2026-11-13.md`, `IDEATION_ZOMBIE_PROCESS_LIFECYCLE_2026-11-18.md`, `BROWSER_BRIDGE_EXTENSION_CANDIDATE_2026-11-13.md`, `OBSCURA_CDP_BROWSER_CANDIDATE_2026-11-13.md`). Les autres (`AGENT_TEST_SANDBOX_DRIVE.md`, `BROWSER_FREE_DRIVE_SESSION_2026-11-09.md`, `EXTERNAL_DATA_SATELLITES_2026-11-07.md`, `IDEATION_MULTI_SESSIONS_2026-11-15.md`, `IDEATION_SAVE_PLOTS_2026-11-17.md` suites 2+, `SC_EXTENDED_TASK_ASYNC.md` §3/§4, triages UI/UX historiques) ainsi que l'horizon `docs/ROADMAP.md` §6 (transpositions Bulk→SC sous `O32`, `MD-1` `network_result`, dette conventions `C9`/`C10`/`C11`, `S-RES-1`/`S-RES-2` `O30`, `4E-4` `ExtendedTask` DA, import `HTO`, `SearchBuilder` D6) exigent une **re-mesure contre l'arbre + GO opérateur** avant toute promotion.

---

## 6. Wave 4 — Nouvelles propositions, idéation récente (2026-11-20 → 2026-11-25) & consolidation Benchmark / Audit

> **Objectif** : regrouper les propositions, fiches d'idéation, récoltes SOTA et benchmarks produits entre le 2026-11-20 et le 2026-11-25, ainsi que les audits et vérifications live en attente avant clôture de version.

### W4.1 — Nouvelles propositions post-2026-11-19 & arbitrages différés

1. **`docs/proposals/PROPOSAL_TX2GENE_GENERATOR_2026-11-23.md`** : générateur in-app `tx2gene` (`build_tx2gene()` via annotation locale ou upload GTF/GFF, **0 dépendance nouvelle**) pour débloquer l'onglet DTU (`f24abf1`).
2. **`docs/proposals/PROPOSAL_RENV_R_UPGRADE_2026-11-23.md`** : programme de mise à niveau R + `renv.lock` (505 paquets) en bac à sable isolé avec promotion contrôlée et rollback vérifié par checksum — à déclencher uniquement sur besoin Bioconductor ou pré-gel v1.0.
3. **Résidus ouverts de `docs/proposals/ANTIGRAVITY_PROPOSALS.md`** (hors corps P1–P4 déjà livré) : sweep `.building_*`/TTL ASR, outil `transcripto_drive_abort_inflight`, et couche diagnostics biostat (Shapiro/Levene) si retenue.
4. **Arbitrages maintenus différés** : `docs/proposals/VISUAL_RENDER_EXPORT_PROPOSAL_2026-10-30.md` (`NO TOUCH` maintenu — éventuellement T0 statique seul si besoin) et installeur poste de travail (`Q6`/`GOV-4` — reporté post-v1.0 après `DESCRIPTION` racine).

### W4.2 — Nouvelles fiches d'idéation (2026-11-20 → 2026-11-25)

1. **`docs/ideation/IDEATION_IMPORT_UX_HARMONY_AND_UNIFIED_DATASETS_2026-11-25.md`** : harmonisation UX/UI des 3 écrans d'import (Bulk / SC / Spatial), indicateurs visuels (`🟢` valid / `🔴` invalid / `🟡` warning) dans « Datasets découverts », et dossier unifié gitignoré `datasets/` déplaçable hors dépôt.
2. **`docs/ideation/MCP_PILOTING_BLIND_SPOTS_IDEATION_2026-11-23.md`** : 12 angles morts mesurés (`B1`–`B12`) + 13 constats code (`C1`–`C13`) sur le pilotage MCP/drive (`has_data` import, `wait` écrasant `result.json`, cohérence `session_id`/`set_armed`, `run_dtu`, bannière 11 vs 12 outils).
3. **`docs/ideation/LARGE_N_RENDERING_IDEATION_2026-11-23.md`** : rendu interactif 100k → 1M cellules (WebGL2 + LOD + repli CPU, vérification BPCells > 15,9k, aligné `BK-09` / `BH-24`).
4. **`docs/ideation/IDEATION_MONOLITHIC_SCISSION_OPTIMIZATION_2026-11-23.md`** : scission opportuniste (« boy-scout rule ») des 12 fichiers R > 2 000 lignes (`drive_watcher.R` 5 399 l., `sc_velocity.R` 3 022 l., `mod_spatial_viz.R` 2 306 l.) + alerte informative `> 2 500` l. dans `tools/check_conventions.R`.
5. **`docs/ideation/RUST_REWRITE_FEASIBILITY_2026-11-20.md`** (`EVALUATED`, **NOT A GO**) : couture bornée infra/calcul uniquement si justifiée par un benchmark ; aucune réécriture complète.

### W4.3 — Récolte SOTA & Benchmarks exécutés (2026-11-20 → 2026-11-21)

1. **`docs/benchmarks/FEATURE_HARVEST_IDEA_DONOR_2026-11-21.md`** : 71 candidats clean-room (`BK-15..65`, `BH-23..27`, 15 IDs existants) issus de 5 donneurs (`rakaia`, `iDEP`, `Omics Playground`, `Loupe v9.1`, `Cellucid`) ; quick-wins haute valeur en tête (`BK-32` bouton Démo 1-clic, `BK-30` import FC/P-val, `BK-31` PCA loadings → voies, `BK-33` enrichissement par cluster k-means).
2. **`benchmarks/bench_sc_2026-11-21.md`** (`bench_sc_run.R` / `.json`) : benchmark SC réel 1k vs 29k cellules (clustering 61 % = 383 s / 623 s, t-SNE ×102, pic RAM 22,0 Go) ; prolongement : run BPCells ON + presets sketch + mesure *first render* DOM.
3. **`docs/benchmarks/SOTA_TIERLIST_REBUILT_2026-11-21.md`** : tier list job-scoped (4 jobs, 51 verdicts vérifiés, 6 erreurs licence/identité corrigées, Biomentat `B+` limité par la distribution) + backlog `BH-01..22` en attente de `GO`.

### W4.4 — Audits, vérifications live & hygiène de clôture

1. **Validation live avant `git push`** : re-tester dans l'app réelle les 22 commits locaux (`62038f9..b4ef643`) — MRF Bayésien (`BK-10`), anti-ping-pong Spatial, `btn_add_to_report`, cartes « Datasets découverts » Bulk/SC/Spatial, et lecteur `.h5ad` legacy CSC/CSR.
2. **Audit gouvernance & documentation** : ramener `audit_doc_refs.py` à 0 erreur (116 erreurs §1 & §3 actuelles), compresser `docs/agent/HANDOFF.md` ≤ 120 l., enregistrer les fiches sur `docs/ROADMAP.md` §1 (O24), et exécuter un `BILAN` complet shardé à la prochaine frontière de version.
3. **Audit benchmark SOTA Session #2 (`docs/proposals/PROPOSAL_SOTA_BENCH_V2_2026-11-21.md`)** : RSS par worker `mirai`, compteurs I/O, `BIOMENTAT_OFFLINE_STRICT`, parité numérique externe (`leidenalg`), et inclusion d'`OmicVerse`.

---

## 7. Registre gelé & consommé (Ne pas rouvrir sans nouveau GO)

### 7.1 Périmètre `FROZEN` (45 items au recensement)

| Catégorie | Volume (`QC/status_census.md`) | Périmètre & règle de garde |
|---|---:|---|
| Propositions UX gelées | 1 | `docs/proposals/V1X_UX_REFACTOR_PROPOSAL.md` — 3A/4A/6A livrées ; **3B/4B/6B fermées (`O32`)**. Toute évolution UX passe par les voies vivantes, jamais par réouverture de 3B/4B/6B. |
| Roadmaps gelées | 1 (+ CCC 5–6) | `docs/archive/ROADMAP_BULK_V2.md` (M1→M5 complets ; archivé 2026-11-22) · Phases 5–6 de `docs/ROADMAP_CCC_ADVANCED.md` (`O32`, pas d'import fastP côté `4D-3`). |
| Contrats API & données | 39 (+ 1 `README.md`) | Ensemble des contrats sous `docs/contracts/` — modifiables uniquement en mode **contract-first** (code + freeze test + contrat simultanés, garde `C8 = 0`). |
| Benchmarks externes | 3 | `docs/benchmarks/SOTA_OMICS_BENCHMARK.md`, `docs/benchmarks/PROMPT_SOTA_TIERLIST_PHASE2_AUDIT.md` (evidence datée — re-mesurer avant citation) + `docs/benchmarks/BIOMENTAT_SIZE_COMPARISON_2026-11-20.md` (FROZEN — taille uniquement, pas un benchmark SOTA). |
| Décisions architecturales | 2 | `docs/decisions/ADR-2026-10-07-git-reconciliation.md`, `docs/decisions/ADR-2026-10-25-golem-adoption-rejected.md` (`ACCEPTED`). |
| Cible mobile 390×844 | Hors périmètre | Arbitrage opérateur 2026-11-17 (`docs/STATUS.md` §0) : surface poste de travail uniquement (`O6`, 127.0.0.1) — aucun correctif mobile sans nouveau chantier dédié. |

### 7.2 Propositions `DELIVERED` / `TERMINATED` prêtes pour nettoyage M1/M3

| Fichier | État census 22:02 | État vérifié (`HEAD = d80371e`) | Preuve git / action M1→M3 |
|---|---|---|---|
| `docs/proposals/COMMIT_PLAN_DIRTY_TREE_2026-11-12.md` | `DELIVERED` | **DELIVERED** | 8/8 soldé (`7283c2a`..`690cedf`, #7 `4f100fd`) → M3 archive |
| `docs/proposals/PACKS_PK3_CONVERGENCE_DESIGN_2026-11-10.md` | `DELIVERED` | **DELIVERED** | `250ee1e` → M3 archive / référence consommée |
| `docs/archive/ROADMAP_SWARM.md` (archivée 2026-11-20) | `DELIVERED` | **DELIVERED** | `SW-0..8` + `SW-5c` `fe47823` → garder référence active (`SW-9` en W2.4) |
| `docs/proposals/PROPOSAL_GEMS_PA_V2_DREAM_2026-11-12.md` | `ACTIVE` | **DELIVERED** | `8b56012` (PA v2a) + `a339dbc` (PA v2b/D-1) → M1→M3 |
| `docs/proposals/PROPOSAL_PACKS_ECOSYSTEM_2026-11-09.md` | `PARTIAL` | **DELIVERED** | PK-1..PK-5 + PK-4bis + D4 souris `d4852fe` → M1→M3 |
| `docs/proposals/PROPOSAL_CCC_CENTRALITY_COMPARATIVE_2026-11-03.md` | `PARTIAL` | **DELIVERED** | CC-1 `6989de7`, CC-2 `95185f6`, CC-3 `298f13e` → M1→M3 |
| `docs/proposals/PROPOSAL_GEMS_IMPROVEMENT_PACKAGES_2026-11-04.md` | `PARTIAL` | **DELIVERED** | PA/PB/PC/PD livrés (D6 SearchBuilder parké) → M1→M3 |
| `docs/proposals/CCC_NAV_DRAWER_GENERALIZATION_PROPOSAL_2026-11-11.md` | `PARTIAL` | **DELIVERED** | 7/7 tiroirs livrés & audités (`5f0a906`..`739d383`) → M1→M3 |
| `docs/proposals/PROPOSAL_DOC_TIDY_ARCHIVE_2026-11-03.md` | `PARTIAL` | **DELIVERED** | B0–B4 livrés (`ed69783`, `a6f7b33`) → M1→M3 |
| `docs/proposals/DOC_LIFECYCLE_V12_INVENTORY_PROPOSAL.md` | `PARTIAL` | **DELIVERED** | O24 adopté (`inventory_docs.py`), prolongé par `PROPOSAL_STATUS_BACKBONE_LEDGER_2026-11-18.md` → M1→M3 |
| `docs/proposals/PROPOSAL_PKG_PERIMETER_REPIN_2026-11-17.md` | `ACTIVE` | **DELIVERED (J1)** | `512da72` (90→96) ; J2 optionnel suivi en W0.2 → M1 reclassement |
| `docs/proposals/PROPOSAL_UX_UI_HARMONISATION_WORKFLOW_2026-11-15.md` | `UNREGISTERED` | **DELIVERED** | `398df9e`, `0332c70`, `48df677`, `797559c`, `8fc5313` → M1→M3 |
| `docs/proposals/PROPOSAL_SPATIAL_WORKFLOW_SIDEBAR_LENGTH_2026-11-14.md` | `UNREGISTERED` | **DELIVERED** | `dcb6ec7`, `486aeaa` → M1→M3 |
| `docs/proposals/GROUPED_FULL_SUITE_PROPOSAL_2026-11-18.md` | `UNREGISTERED` | **TERMINATED** | Remplacée par `SUITE_SHARDING_DESIGN_2026-11-18.md` + `4d61bd3` → M1→M3 |
| `docs/proposals/PROPOSAL_PILOTAGE_PROGRAMMATIQUE.md` | `ACTIVE` | **TERMINATED** | Remplacée par 12 outils MCP/drive + fix `'0'`-label `7b52068`/`b9ed1a7` → M1→M3 |
| `docs/proposals/PROPOSAL_SEURAT_V56_GEMS_2026-11-05.md` | `PARTIAL` | **DELIVERED (9/9)** | `c7fcc2c`..`6380127` ; seuls `HTO` parké & `GATE-B6` live ouverts → référence consommée |
| `docs/proposals/GOVERNANCE_RETENTION_POLICY_PROPOSAL.md` | `PARTIAL` | **DELIVERED (O25)** | D-A..D exécutées ; reste URL GitHub privé opérateur (W0.3) → référence consommée |
| `docs/archive/proposals/PRE_ROADMAP_2026-11-12.md` · `docs/proposals/ROADMAP_A_2026-11-14.md` · `docs/proposals/ROADMAP_2026-11-13.md` | `PARTIAL` / `ACTIVE` | **CONSOLIDÉES** | Reliquats absorbés dans `docs/proposals/NEO_ROADMAP_2026-11-19.md` → archiver en M3 après `GO` opérateur |

---

## 8. Portes d'exécution (`GO`) & routage des modèles d'agents

### 8.1 Règles invariantes sur toutes les vagues

1. **Ouverture** : `Rscript tools/check_writers.R` obligatoire avant toute écriture ; périmètre disjoint en mode essaim (`docs/archive/ROADMAP_SWARM.md`).
2. **Granularité** : 1 jalon = 1 commit ; tests chirurgicaux par défaut (`MODE BOOST`), suite complète uniquement au gate W0.2 (`M-SH3`, `N=3`) puis ré-armement immédiat de `MODE BOOST`.
3. **Clôture O24** : `inventory_docs.py` (0 finding), `audit_doc_refs.py` (0 erreur §1+§3), `tools/check_conventions.R` (0 erreur), `tools/check_duplication.R` (0 nouveau bloc), `tools/docs_hash_manifest.R --check` (ou `--build` après passe doc). Aucun `git push` sans instruction explicite opérateur.

### 8.2 Routage recommandé (Neon / Hydrogen / Argon) & portes `GO`

| Vague | Porte d'entrée (`GO` opérateur) | Orchestrateur (Gemini 4 **Neon**) | Collecteur / Vérificateur (Gemini 4 **Hydrogen**) | Bâtisseur (Gemini 4 **Argon**) | Critère de sortie observable |
|---|---|---|---|---|---|
| **Wave 0** (Gouvernance, suite `N=3`, hygiène) | **`GO-W0`** : adoption `NEO_ROADMAP_2026-11-19.md` + autorisation M1/M3 + `Q7-bis` + arbitrages `ROOT_HYGIENE`/licence | Planifie M1→M4, arbitre les reclassements, synthétise le bilan final | Exécute `census.py`, `inventory_docs.py`, `audit_doc_refs.py`, `check_status_claims.R`, vérifie le `BILAN` `N=3` à froid | Corrige `test-sc-velocity-optin-handoff.R`, pose les tokens M1, compresse `HANDOFF.md` ≤ 120 l., corrige les 60 refs + `README.md`/licence | `inventory_docs = 0` · `audit_doc_refs = 0` · `BILAN` `N=3` vert (`failed=0`, `error=0`) épinglé en `STATUS.md` §0 · `HANDOFF.md` ≤ 120 l. |
| **Wave 1** (Runtime P0 & UX) | **`GO-W1`** : autorisation `PROPOSAL_UX_SPREAD_SPATIAL_SLIDE_PANEL_2026-11-19.md` (A/B/C/D) + lots Velocity / CCC Lot 2 UI / Zombies | Séquencement par périmètres fichiers disjoints (`mod_sc_velocity`, `mod_sc_communication`, `mod_bulk`/`mod_sc`/`mod_spatial`, `tools/`) | Vérification visuelle live (scVelo vecteurs, stress burst H1, `GSE96583` Milo/scCODA/Cross, CCC Lot 2) + gates RED→GREEN | Câble `.ts_nul_free_text()`, implémente Velocity #1–#12, UX Spread A–C, CCC Lot 2 UI, i18n Bulk, utilitaire zombies | 0 crash scVelo live · 0 gel H1 sous rafale · tests ciblés + conventions/duplication verts · captures live validées |
| **Wave 2** (Science & branchement moteurs) | **`GO-W2`** : sélection des moteurs à exposer (`BK-01`/`BK-03`/`BK-04`/`presto`/P2.4 spatial) + `CCC` Options C/E + politique `VISUAL_RENDER_EXPORT` | Découpage contract-first (gel API + freeze tests avant UI) et gestion des dépendances | Relecture statistique indépendante, audit contrats `C8 = 0`, vérification non-régression par domaine | Branche les moteurs existants, étend les contrats gelés + i18n FR/EN, fiabilise le profil CDP E2E | Tous les moteurs ciblés câblés et couverts par tests ciblés + freeze tests · `leafgl` purgé · E2E reproductible |
| **Wave 3** (Ideation & SOTA) | **`GO-W3`** : promotion formelle des candidats (`biomentat-bench`, `biomentat-dtu`, `BK-05..14`, `biomentat-lab-notebook`) | Promouvoir chaque candidat retenu en fiche `docs/proposals/` dédiée avant tout code | Collecte des métriques réelles (RSS hôte/worker, wall-time, test offline strict, parité externe) | Implémentation jalon par jalon des fiches promues + banc de mesure réel | Rapport de benchmark réel exécuté + fiches `ideation/` promues mises à jour dans `docs/ideation/README.md` §4 |
| **Wave 4** (Nouvelles propositions, idéation 11-20..25, harvest & audits) | **`GO-W4`** : arbitrage opérateur sur `tx2gene`, harmonie Import/`datasets/`, quick-wins `FEATURE_HARVEST`, scission opportuniste et `PROPOSAL_SOTA_BENCH_V2` | Séquence les promotions `ideation/ → proposals/`, garde `VISUAL_RENDER_EXPORT` (`NO TOUCH`) et `Q6/GOV-4` (post-v1.0) | Exécute tests live (22 commits locaux), audit gouvernance (`audit_doc_refs.py`, `HANDOFF.md`), et bench SOTA Session #2 + BPCells ON | Implémente `build_tx2gene()`, harmonie Import/`datasets/`, quick-wins `BK-30..33`, corrections blind-spots MCP et scissions ciblées | 22 commits validés et poussés · `tx2gene` + quick-wins livrés · `audit_doc_refs = 0` · bench SOTA Session #2 exécuté |
