# Biomentat v1.0 — UI / UX / Scientific Audit Report

**Target:** `http://127.0.0.1:5484/` (verified live + code inspection)  
**Status:** Bulk RNA audit **COMPLETE** · Spatial audit **COMPLETE** · Single-Cell & Communication audit **COMPLETE**

---

## 1. Bulk RNA — Workflow & Autopipeline Findings
- **Specialized workflow (`Spécialisé`) hides Step 0:** In Bulk `"Spécialisé"` mode, Step 0 (ID mapping) is hidden; **autopipeline needs a solution** so Step 0 / ID-mapping and downstream steps still work or fail gracefully when Step 0 is not visible.
- **Stale state on dataset switch:** Uploading a new dataset does not clear `dtu_tx2gene_preview`, `Contraste actif`, or the sticky `"Importez d'abord vos données..."` sidebar alert.
- **Console error:** `Uncaught TypeError: Cannot read properties of undefined (reading 'value')` (`shiny.min.js`) logged when switching to `Analyse Bulk RNA`.

---

## 2. Bulk RNA — Critical / Functional Bugs
1. **WGCNA `Modules <-> Traits` crash + mojibake:** Fails with `Erreur : bulk_wgcna_module_trait() : moins de 3 Ã©chantillons communs MEs/traits (0)` (0 common samples + UTF-8 mojibake).
2. **`7. Livrables > Brouillon Matériels & Méthodes (.md)` empty:** Reports `"Aucune étape d analyse enregistrée dans la provenance."` even after full pipeline execution. `Table d'attrition (.csv)` only logs 3 rows (up to VST, missing DE); `Export Script R (.zip)` exposes internal temp filename (`file*.zip`).
3. **DTU `t-test (transcrit)` mode bug:** `dtu_gene_table` renders the transcript-level table (duplicating `Transcrits / Isoformes`) and `dtu_status` counts significant transcripts as significant genes (e.g., `2 FDR < 0.05` for 1 gene `ACACA`).
4. **DTU Gene Symbol fallthrough:** Gene-symbol matrices fall through `.detect_tx_id_kind()` to `"txdb"` (`0 / N`) instead of flagging a gene-level matrix.
5. **PCSF broken feedback:** Toast shows bare `"19"` and sidebar status shows `"19 2 avertissement(s)."`.

---

## 3. Bulk RNA — Global & Per-Tab UI / UX Flaws
1. **Oversized, redundant header stack (`Contraste actif` + breadcrumb + sync bar):**
   - `div.bulk-contrast-bar.bg-light.border-bottom.p-2.mb-3` (~103 px) + `active_step_breadcrumb_ui` + `bulk_step_sync_bar` are stacked inside a `135–171 px` scrollable strip.
   - Breadcrumb (`Bulk RNA · ... · X / 12`) clips/scrolls offscreen; `active_step_breadcrumb_ui` and `bulk_step_sync_bar` duplicate the step title back-to-back; `Contraste actif` shows on contrast-independent tabs; `3 · Enrichissement` (`Multi-méthodes`, `Venn / UpSet`) shows `2. Design & Contrastes (2 / 12)`.
2. **Double scrollbars & cramped `240 px` plots:** `card(..., max_height = ...)` without `card_body(fillable = FALSE)` causes nested scrollbars and `240 px` cramped plots (`Volcano`, `MA-Plot`, `Heatmap`, `Venn / UpSet`, `WGCNA`, `DTU`).
3. **Sticky sidebar alerts & stale status/locks:** `.ts-bulk-side-head` alerts overlap `Pipeline auto` buttons and stay visible after import; `🔒` icons and `"En attente..."` messages remain stale on `4b`, `4d`, `5` after Steps 1 & 2 complete; duplicate FA + emoji icons (`📥`, `📄`, `⚠️ ⚠️`).
4. **Jammed / stretched buttons & empty cards:**
   - `Clustering`, `Dose–réponse`, `PCSF`: `Export CSV` jammed against card title; `Clustering`/`PCSF` render empty white boxes with no placeholder; `Dose–réponse` `Export PNG` and `Survie` `Export CSV (Cox)` / `Export RDS` stretch to 50–100% width.
   - `Table DE` & `Multi-méthodes`: duplicate Shiny + DataTables export buttons.
   - `Multi-méthodes`: instruction alert styled like a solid blue button.
   - `Venn / UpSet`: `selectize` contrast chips clip under card header.
   - `Pathway` & `Signatures cellulaires`: `HALLMARK_*` labels clipped on right edge; `Pathway` PCA sample labels overlap; `Signatures` defaults to `Connectivité CMAP` instead of `Heatmap`.
   - `Comparaison multi-jeux`: inner 7-tab bar wraps into 3 rows above an empty pane; `6a` duplicates `"Aucun dataset enregistré..."` twice.
   - `7 · Résumé`: `Statut pipeline` shows only a bare `🟡` emoji with no explanation.
   - `Import Données > RNA Bulk`: `↻ Inverser lignes / colonnes` clipped on right; `Santé du dataset` alert clipped on left.

---

## 4. Bulk RNA — Scientific / Analytical Flaws
1. **`QC Batch` false collinearity error:** Both `Colonne batch` and `Colonne condition` default to `treatment`.
2. **`PCA` redundant defaults:** Both `Colorer par` and `Forme par` default to `treatment`.
3. **`Volcano` / `Heatmap` false stale-data banner:** Shows `"Jeu de données remplacé"` immediately after DE runs on the active dataset.
4. **`MA-Plot` broken reference:** Help text references a non-existent `"Manuel"` palette in Étape 1.
5. **`Résumé Up/Down` & `7 · Résumé` contrast duplication:** Stores/displays 11 contrasts (including reverse pairs), inflating `Résumé Up/Down` from 6 to 12 bars.
6. **`Multi-méthodes` LFC scale mismatch:** `apeglm` shrinkage in DESeq2 yields 45 DEGs vs 927 (edgeR) / 921 (limma-voom) without a clear note.
7. **`PCSF` node labels:** Plots raw UniProt IDs (`O15534`) instead of gene symbols.
8. **`DTU` column names & precision:** `ExonID` / `exon.F` not relabeled to `TranscriptID` / `tx.F`; floats unrounded (16 digits).

---

## 5. Spatial Module Audit

**Tested on:** `visium_human_lymph_node` (`4,032` spots, `36,601` genes, `4` histology images) + shared scRNA-seq reference `sc_reference_seurat.rds` (`20,853` cells, `56` `CellType2` types via RCTD). `0` JS console errors observed.

### 5.1 Critical / Functional Bugs
1. **`#spatial-qc-btn_svg_grid` ("Afficher la grille des top SVGs") renders invisibly (`0 × 0` px):**
   - **Observed:** Clicking the button generates a valid `1148 × 240` px PNG (`156 KB`) inside `#spatial-qc-svg_grid_plot`, with no Shiny/JS error, **but nothing is visible on screen**.
   - **Root cause (`modules/spatial/mod_spatial_qc.R:455`):** `card(full_screen = TRUE, uiOutput(ns("svg_grid_plot_ui")))` wraps `uiOutput()` in a fillable `bslib::card_body()` without `fillable = FALSE` (and `uiOutput` lacks `html-fill-item`), collapsing `card-body` to `height: 32px` (padding only) and `#spatial-qc-svg_grid_plot_ui` to `0 × 0` px.
   - **Note:** Also if Moran's I has not been run yet, `svg_grid_long` (`mod_spatial_qc.R:834`) silently cancels on `req(shared_rv$moran_results, ...)` without any message.
2. **Uninterpolated `{gènes}` template literal (`modules/import/mod_import_spatial.R:954, 974, 1089, 1105`):**
   - `.t_fmt(..., genes = ...)` passes `genes`, while the French template strings contain accented `{gènes}`, displaying literal `{gènes}` in notifications, `Référence lue`, and `Référence partagée ACTIVE` banners.
3. **Moran's I DataTable defaults to blank rows (`modules/spatial/mod_spatial_qc.R:825-830`):**
   - Sorted alphabetically by `gene` (`MIR1302-2HG`, `FAM138A`, ...), showing ~36,301 untested rows with blank `moran_i` / `p_value` before the 300 tested HVGs. Sorting descending by `moran_i` (or filtering `NA`) is needed so top SVGs appear first.

### 5.2 Global & Per-Tab UI / UX Flaws
1. **Sidebar status bar & stale `"En attente..."` indicators:**
   - The horizontal status pills row under `Reinitialiser les daemons` overflows the sidebar and clips after `Deconv` (`Niches` and `Stats` cut off).
   - After autopipeline completes all 9 steps, sidebars for `2. Clustering`, `3. Deconvolution`, and `6. Niches spatiales` (all 3 sub-statuses) still read `"En attente..."`.
2. **Nested scrollbars & `240 px` cramped/clipped plots (`card(full_screen = TRUE, ...)` without `fillable = FALSE`):**
   - `1. QC` (`Distributions QC`, `Hotspots`), `2. Clustering` (table pagination), `4. Visualisation` (`Carte spatiale`, `UMAP`, `Vue combinee`), and `6. Niches spatiales` (`Composition par niche`, `Enrichissement`, `Ripley's K`) squeeze plots into `240 px` or nested scrollable boxes that clip legends, axis labels, and pagination.
3. **`3. Deconvolution` (`56` cell types):**
   - `Proportions par spot/cellule`: 56-type legend clips top and bottom; DataTable toolbar touches plot x-axis label; 4,032 individual spots rendered in one stacked barplot (`1 px` slivers).
   - `Colocalisation (types cellulaires)`: `56 × 56` correlation heatmap locked at `240 px` height (`modules/spatial/deconv/mod_spatial_deconv_ui.R`) smears y-axis labels into an unreadable black bar.
4. **Navigation, numbering, and debug chrome flaws:**
   - `4. Visualisation`: 4th sub-tab is misnumbered **`5. ROI isolee`** (`modules/spatial/mod_spatial_viz.R:297`), conflicting with main tab `5. Multi-échantillons`, and opens with a red validation message (`"Aucun marqueur a afficher..."`). Sidebar exposes debug buttons (`"Fond brut (debug PNG)"`, `mod_spatial_viz.R:133`, and `"Outil de diagnostic (debug)"`).
   - `5. Multi-échantillons`: Header lock badge (`"🔒 Importez au moins 2..."`) clips mid-character (`Spatia(`) on the right; opens on `Resume` instead of the first sub-tab (`Cartes par section`).
   - `Résumé Pipeline` (`modules/spatial/mod_spatial_pipeline.R:262`): References `"7. Export" / "8. Rapport"`, whereas the UI has a single `"7. Export & Rapport"` tab.
   - `7. Export & Rapport`: Duplicates sub-tab pills in both sidebar and main pane; `"Aperçu"` heading touches the nav pill with zero top margin.
   - `Import Données > Spatial`: Duplicate FA + emoji icons (`📁`, `🚀`), folder path input truncates with horizontal scrollbar, and `"En attente d'import..."` remains at the bottom of `Console de Log` after import.
5. **Pervasive missing French accents (i18n):**
   - Unaccented strings across Spatial UI (`Autocorrelation`, `Resume clustering`, `Deconvolution`, `Combinee`, `Isolee`, `Opacite`, `geometriques`, `decroissant`, `echantillon(s)`, etc.).

### 5.3 Second Pass (`2560 × 1440` / ~75% Zoom + Full Scroll & DOM Geometry)
- **Layout & `240 px` plot clamp confirmed independent of zoom:** Zooming out to `2560 × 1440` does **not** uncollapse `#spatial-qc-svg_grid_plot_ui` (`33.28 px` card / `32 px` card-body / `0 × 0` `uiOutput`, only half a title line visible) and leaves `500–800 px` of empty card space below `~150–240 px` scroll-boxed plots (`Distributions QC`, `Hotspots`, `Niches > Composition` & `Enrichissement`).
- **Below-the-fold verification:**
  - `1. QC > Hotspots`: `Carte des hotspots` (`1,066` hotspots, `878` coldspots) and 4,032-row table render cleanly below the fold.
  - `2. Clustering > Marqueurs`: 19,117-row `FindMarkers` table scrolls cleanly below the fold.
  - `3. Deconvolution > Référence`: 57-class legend is wider than the plot area, squeezing the UMAP scatter into a narrow left strip.
  - `3. Deconvolution > Colocalisation`: `56 × 56` matrix prints numeric values in every cell while overlapping all 56 y-axis labels.
  - `4. Visualisation > 5. ROI isolee`: Empty `Vue zoomee (ROI)` / `Contexte (ROI encadree)` cards extend below the fold with no initial hint.
  - `5. Multi-échantillons`: Header lock badge fits cleanly at `2560 × 1440` (only clips on narrower viewports); still defaults to `Resume`.
  - `Import Données > Spatial`: `Sketch (RAM)` / `Statut` value boxes wrap awkwardly and `Colonne 'type cellulaire'` caret wraps onto a second line; `{gènes}` remains uninterpolated below the fold.

### 5.4 Multi-Sample Verification (`Visium_Brain_Anterior_1` + `visium_human_lymph_node`, `6,727` spots) & `Expand card` Proof
- **`Composition différentielle` severe DataTable-over-plots overlap (`modules/spatial/mod_spatial_multi.R:119-129`):**
  - `layout_columns()` (`row_heights = "520px"`, two `520 px` cards) shrinks inside `navset_card_underline()`'s fillable container while its `520 px` cards overflow vertically (`y = 300..820 px`), causing `.dataTables_wrapper` (`y = 388..666 px`) to render **directly on top of both plots**.
  - Also prints `p = 0` instead of `< 2.2e-16`.
- **Silent Harmony → PCA fallback (`5. Multi-échantillons > UMAP conjoint`):** Harmony checkbox is enabled and step `[4/6]` logs Harmony, yet `[5/6]` and `Resume` silently report `reduction = pca` with no warning/explanation when Harmony is skipped/fails.
- **2-sample clipping & header collision:** Sidebar `Actif :` dropdown text (`Visium_Brain_Anterior_1`) overlaps its `▾` caret; `Cartes par section` and `UMAP conjoint` clip at the bottom (and 16-cluster legend overflows vertically).
- **`Expand card` (`#bslib-card-3584`) proof:** Expanding the collapsed `svg_grid_plot_ui` card full-screen renders the `2 × 2` SVG grid (`Calb2`, `S100a5`, `Gng4`, `Cck`) cleanly, confirming the R plot is healthy and the `0 × 0` collapse is purely `bslib` fillable-card CSS.

---

## 6. Single-Cell Module Audit (Live `2560 × 1440` + Code Corroboration)

**Dataset inspected:** `pbmc2cond_test.rds` (`gse96583_test`, `2,387` cells kept after QC from `2,400`, `35,635` genes, `12` clusters at `res=0.5`, `14` SingleR `hpca_main` types, `5,940` markers, `338` pathways, `50` genes correlated with `IL1RN`, kNN trajectory, DA design + Milo + scCODA + DA croisées on `sample_id` × `condition` = 8 `control` vs 8 `stim`). `0` JS console errors observed.

### 6.1 Critical Scientific, Logic & Blank-Output Bugs
1. **Inconsistent sample-column defaults (`orig.ident` vs `sample_id`) break `Métadonnées` & `2a. Pseudobulk DE`:**
   - `Préparation > Métadonnées` (`modules/sc/mod_sc_metadata.R:94-108`) and `2a. Pseudobulk DE` (`modules/sc/mod_sc_pseudobulk.R:288-292`) hardcode `orig.ident` as the default `sample_col` even when `sample_id` (16 biological replicates: 8 `control` vs 8 `stim`) is present.
   - `2b. DA design` auto-detects `sample_id` and succeeds, while `2a. Pseudobulk DE` immediately fails with `Erreur: Moins de 2 groupes (echantillon) avec au moins 10 cellules -- pseudobulk impossible.` leaving `QC Pseudobulk (PCA)`, `Volcano + MA-Plot`, and `Table DE` empty.
2. **`4b. Vélocité ARN` (`Velocity`) renders a completely blank card across all 4 sub-tabs (`modules/sc/mod_sc_velocity.R:210-234`):**
   - `Phase portrait`, `Vecteurs UMAP`, `Couverture vecteurs`, and `QC alignement` all show a completely empty white box (no empty-state card or guidance text when spliced/unspliced layers are absent).
   - Sidebar copy is also self-contradictory: `"Aucune inference n'est effectuee dans l'application."` (`mod_sc_velocity.R:57`) sits directly above an active `"Calculer les vecteurs (scVelo — opt-in)"` button (`mod_sc_velocity.R:147`) and a stale `"Objet Seurat modifie : réimportez et validez les données velocity."` alert.
3. **`2d. scCODA` low Effective Sample Size (`ESS min = 13`) not flagged:**
   - `Diagnostics MCMC` reports `ESS min = 13` (well below typical MCMC reliability thresholds of 100–200) without surfacing a dedicated low-ESS warning in the diagnostics verdict/table.
4. **Cluster label mangling & raw internal keys/booleans (`X0..X11`, `TRUE`/`false`):**
   - `2c. Milo DA > Composition échantillons`: R `make.names()` prefixes numeric cluster IDs into `X0, X1, X10, X11, X2...`, and sample labels along the x-axis overlap.
   - `1b. Rareté par population` (`modules/sc/mod_sc_rarity.R:165-176`): Auto-pipeline runs rarity on `SingleR_hpca_main` (`5/14` rare), whereas the UI defaults to `seurat_clusters` (`n_rare = 0`). The summary table exposes raw R keys (`analysis_id`, `identity_column`, `rule_type`, `threshold`, `declared_rule_label`, `n_populations`, `n_rare`, `n_cells_total`, `n_cells_counted`, `n_labels_na`, `n_levels_empty`, `descriptive_only`, `TRUE`, `absolute_n_cells`), and the detail table prints raw `false` and 16-digit unrounded floats (`0.008797653958944282`).
5. **`5 · Rapport consolidé` green `absent` badges & pathway count mismatch:**
   - `modules/sc/mod_sc_report_consolidated.R:123` uses `bg-secondary` for `absent` badges, which renders **bright green** under the current `bslib` theme — visually indistinguishable from `valid` (`bg-success`).
   - `Résumé Pipeline` reports `21 pathways`, whereas the pipeline log and `3b. Pathways` report `338 pathways`.
   - `5 · QC` shows `percent.mt` flat at `0.000` (dataset lacks mitochondrial counts), yet the QC banner still states `% Mito < 20%`.
6. **Stale default label & stale sidebar statuses:**
   - `Datasets SC enregistrés` pre-fills `Label du dataset` with `"pbmc1000_test"` while `pbmc2cond_test.rds` (`gse96583_test`) is active.
   - `1e. Annotation Cellulaire` sidebar says `"En attente de l'annotation..."` despite `14` SingleR types already computed; `3c. Communication` shows a stale `"Objet Seurat modifie..."` alert even after a fresh pipeline run; `4b. Velocity` console mixes `[19:19:52]` and `[02:47:43]` timestamps.

### 6.2 `Import Données > Single-Cell` Flaws
1. **Duplicated `"Datasets découverts"` UI (`modules/import/mod_import_sc.R:439, 476`):** Rendered both inside the sidebar accordion and as a main card; the sidebar accordion squashes the folder/file path input down to ~40 px width.
2. **Corrupted literal filename (`gènes.tsv`):** `mod_import_sc.R:442, 477` prints `features/gènes.tsv` instead of the literal 10x Genomics filename `features/genes.tsv`.
3. **Duplicate icon + emoji:** `mod_import_sc.R:379` (`🚀 Charger Tous les Échantillons`) combines a FontAwesome icon and an emoji.
4. **Raw vs post-QC cell count mismatch:** Import console logs `2,400 cellules` while the post-QC value box shows `2,387` without labeling raw vs filtered counts.

### 6.3 Layout, `bslib` Geometry & UX Flaws
1. **Clipped top status pills in sidebar:** `✅ QC ✅ Norm ✅ Clust ✅ UMAP ✅ Annot ✅ Marq` overflows the sidebar width even at `2560 × 1440`, clipping `Annot` and hiding `Marq`.
2. **Nested scrollable `.card-body` clips plots & pushes controls off-screen:**
   - `5 · QC` (x-axis clipped), `1c. Visualisation` (card header/toolbar scrolls off top + overlapping UMAP labels), `1e. Annotation` (UMAP clipped + label overlap), `1b. Rareté par population` (both side-by-side cards clip vertically + table pushed below fold), `4a. Trajectory` (x-axis `dim1` clipped + disconnected clusters `2, 3, 9, 10` grey/omitted + full-width `Export Distribution` touching `Expand card`).
3. **Button spacing & duplicate DT exports:**
   - `3b. Pathways` (`modules/sc/mod_sc_pathways.R:201`): `Export` button sits flush against the card title (`gap` missing), and `P-adj` displays 16-digit unformatted floats.
   - `1d. Table Marqueurs` & `1e. Annotation`: Card-level `Export CSV` duplicates DataTables' built-in `CSV` button.
   - `2e. DA croisées > Concordance par identité`: Subtitle text is right-clipped (`...fraction >=`).

### 6.4 i18n, Missing French Accents & Internal Leaks
- **Internal path leaked to UI:** `2b. DA design > Limites` (`modules/sc/mod_sc_da_design.R:75`) displays `— config/defaults.R.` to users.
- **Obsolete roadmap note:** `2c. Milo > Limites` (`modules/sc/mod_sc_da_milo.R:108`) still says `"voir scCODA (4E-2, à venir)."` even though `scCODA` is live right next to it.
- **Pervasive missing French accents & ASCII `--`:** `Reduction à Visualiser`, `predits`, `ECHANTILLON`, `Necessite`, `Agregation`, `sommees`, `etiquetage`, `interpreter`, `Differentielle`, `equilibres`/`desequilibres`, `terminee`, `modifie`, `pondere`, `sans unite`, `pre-calculés`, `alignees`, `effectuee`, `desactivees`.

### 6.5 Communication (`3c`) Deep Inspection (`CellChat` `423` interactions, `14` populations, `23` pathways)
1. **`Colonne de condition` defaults to `SingleR_hpca_main` (`modules/sc/mod_sc_communication.R:135-147`):**
   - Defaults to cell types (`SingleR_hpca_main`) instead of `condition`, causing `CC-2` (`Comparaison`) to compare a cell-type subset (`B_cell — 6 voies`) against `Run 6 (03:34) — 23 voies` instead of comparing experimental conditions (`stim` vs `control`).
   - Also displays raw R `mergeCellChat` warning (`Duplicated cell names...`) and `computeNetSimilarityPairwise: sautée — hang/crash session mesuré sur la version épinglée (2.2.0.9001)`.
2. **Plot & Table Clipping + Layout Flaws:**
   - **Right-clipped subtitles / axes:** `DotPlot` (`Sender (noeud harm...`, `...Couleur : score`), `Réseau` (`...51 auto-in`, `...somme des scores importe`, plus `ANNEXIN` box touching bottom axis), and `Contexte trajectoire` (both plot subtitles clipped; heatmap missing x-axis tick labels).
   - **`Heatmap pathways` (`modules/sc/mod_sc_communication.R:354`):** Stacks `Top N voies` above an unlocalized lowercase English label `"role"` (`both`), pushing the heatmap halfway below the fold.
   - **`Table interactions` & `Perturbation`:** `p_adjusted` and `source_file` columns are completely blank; rightmost columns (`sender_mapped`, `receiver_mapped`, `duplicate_interaction`, `delta_fraction`, `affected`) overflow horizontally; `Exporter deltas (CSV)` stretches full width of the 50% left column; `Synthèse multi-modale` duplicates `Exporter CSV` above DT's `CSV`/`Excel` toolbar.
3. **Badge Contrast, Internal Leaks & Stale Labels:**
   - **`Documentation & méthodes > Limites`:** Dark text on bright-blue and orange badges has very low contrast / is nearly illegible.
   - **Internal leaks:** `Contexte vélocité` exposes `config/thresholds.R (TS_VELOCITY_OVERLAP_MIN)` (`modules/sc/mod_sc_communication_velocity.R:29`) and `panneau Vélocité (8.6)` (`:206`).
   - **Stale / imprecise labels:** Panel still says `3c. Communication (import)` even in `Calculer dans l'application (CellChat)` mode; `QC import` shows `386` source rows → `423` canonical rows (`0` dropped) without explaining the expansion; missing French accents across all 4 tab groups.

---

## 7. Cross-Module Display Optimization & Convention Coherence (Bulk · Spatial · Single-Cell)

1. **`bslib` Fillable Card Standard (Root Cause of Crushed Plots & Overlaps):**
   - Across Bulk (`Résumé Up/Down`), Spatial (`svg_grid_plot_ui`, `Composition différentielle`, `Colocalisation 56×56`, `Niches`), and Single-Cell (`Velocity`, `Rareté`, `QC`, `Trajectory`), `navset_card_underline()` / `card(full_screen = TRUE)` forces fillable flex compression unless wrapped with `card_body(fillable = FALSE, ...)` and explicit `min-height`. Standardizing `fillable = FALSE` on scrollable plot/table cards eliminates `0 × 0` collapses, `240 px` crushed plots, and DataTable-over-plot overlaps across all 3 modules.
2. **Sidebar Status Pills & Stale `"En attente..."` Indicators:**
   - Both Spatial and Single-Cell overflow their horizontal status pill strips in the sidebar and leave `"En attente..."` status banners stale after autopipeline/module completion. Use `flex-wrap: wrap` (or a compact 2-row grid) for status pills and bind sidebar status text to actual reactive state.
3. **Consistent Tab Numbering, Auto-Pipeline & Export Conventions:**
   - **Numbering:** Remove internal roadmap IDs (`4E-2`, `1b/1c/1d/1e` vs `2a..2e`) and stale cross-references (`"8. Rapport"` in Spatial, `"à venir"` in Milo, `"Étape 0"` in Bulk).
   - **Auto-sample detection:** Port `DA design`'s `sample_id` auto-detection to `Métadonnées` and `Pseudobulk DE` so multi-sample datasets work out of the box.
   - **Exports & Chrome:** Remove duplicate card-level `Export CSV` buttons where `ts_datatable()` already provides `CSV/Excel`, remove debug buttons (`Fond brut (debug PNG)`, `Outil de diagnostic`), and use `btn-outline-secondary` / `bg-light text-dark` (not `bg-secondary` which renders green) for `absent` badges.
   - **i18n & Filename Hygiene:** Never run French accent/glossary replacements over literal filenames (`genes.tsv`, `config/defaults.R` shouldn't even be in UI text), and normalize missing accents + `p = 0` → `p < 2.2e-16` / scientific formatting (`signif(..., 3)`) across all tables.

---

## 8. Operator Live Feedback Pass #2 (`2026-11-27`, `http://127.0.0.1:6515/`)

All 19 items reported by the operator on the live session are tracked below:

| # | Area | Reported Issue / Idea | Status | Resolution / Note |
|---:|---|---|---|---|
| 1 | Bulk | `Pipeline auto (1 clic)` hidden in `Spécialisé` workflow | `BACKLOG` | Design choice of `Spécialisé` mode; switching to `Complet` exposes it. |
| 2 | Bulk | `⚪ Map ⚪ Filtre 🔒 DE 🔒 Pathway 🔒 Rapport` after loading `.rds` | `EXPLAINED` | Session `.rds` tested was saved *before* Jalon 7B (`340311e`), so it lacked `bulk_results`. Re-saving under 7B persists Bulk state. |
| 3 | Bulk | Had to relaunch autopipeline | `EXPLAINED` | Same pre-7B `.rds` snapshot without `bulk_results`. |
| 4 | Bulk | Header box (`Contraste actif` + breadcrumb) scrollbar | `FIXED (Jalon 8)` | Set `overflow:visible;flex-shrink:0;` on `mod_bulk.R` `navset_card_underline(header=...)`. |
| 5 | Bulk | `DTU` — any visual could be developed? | `FIXED (Jalon 9)` | Added `plot_bulk_dtu_volcano()` and `plot_bulk_dtu_gene()` in `bulk_dtu.R` + `Graphiques DTU` tab in `mod_bulk_de_ui.R` / `mod_bulk_de_summary.R`. |
| 6 | Bulk | `Heatmap` parameter rows take vertical space | `FIXED (Jalon 8)` | Wrapped Heatmap parameters in collapsible `tags$details` (`Paramètres Heatmap (cliquer pour afficher / masquer)`). |
| 7 | Bulk | No more scrollbars in plot boxes (`Volcano`, `MA`, `Heatmap`, `Venn`, `DTU`, `WGCNA`) | `FIXED (Jalon 8)` | Removed `max_height` clamps and added `fill = FALSE` on all Bulk plot cards. |
| 8 | Bulk | `4 · Signatures & profils`: include all missing features in autopipeline | `FIXED (Jalon 10)` | Added opt-in checkboxes (`ap_run_wgcna`, `ap_run_pattern`, `ap_run_network`) with individual `tryCatch` + provenance logging in `mod_bulk.R`. |
| 9 | Bulk | `Comparaison multi-jeux` controls should be in left sidebar | `FIXED (Jalon 13)` | Split `mod_bulk_multi_controls_ui()` / `mod_bulk_multi_output_ui()` in `mod_bulk_multi.R` and mounted controls as `6c` in `mod_bulk.R` left sidebar. |
| 10 | Bulk | Full autonomous ZCode test covering all Bulk features | `FIXED (Jalon 11)` | Added `tests/testthat/test-bulk-e2e-autonomous.R` and `docs/audits/BULK_AUTONOMOUS_TEST_PLAN.md`. |
| 11 | SC | `Au moins 2 datasets enregistrés...` untranslated in EN | `FIXED (Jalon 8)` | Added `global_data$language` dependency to `output$ds_compare_ui` in `mod_sc_datasets.R`. |
| 12 | SC | `Milo DA` lock card untranslated in EN | `FIXED (Jalon 8)` | Added `global_data$language` dependency to `pseudobulk_*` / `da_*_guarded` outputs in `mod_sc.R`. |
| 13 | SC | Add loading notifications for Milo and scCODA | `FIXED (Jalon 8)` | Added persistent `showNotification(..., duration = NULL)` with `on.exit(removeNotification)` in `mod_sc_da_milo.R` and `mod_sc_da_sccoda.R`. |
| 14 | RAM | `💾 5268 MB` — clarify if daemons/other sessions are included | `FIXED (Jalon 8)` | Clarified `output$mem_usage` in `app.R` as `💾 <RSS> MB (session R · <N> daemons)`. |
| 15 | SC | `scCODA` MCMC warnings untranslated in EN | `FIXED (Jalon 8)` | Added `global_data$language` dependency and EN mapping in `mod_sc_da_sccoda.R` `sccoda_spec_note`. |
| 16 | SC | `Navigation & filters` drawer — any ideation? | `PINNED` | Contract frozen by `test-mod-sc-viz-drawer-ui.R` (live state summary only; no nav/navset inside drawer). |
| 17 | SC | `1d. Markers`, `Rarity`, `Correlation`, `Pathway` not saved in pre-7B `.rds` | `EXPLAINED + FIXED (7B)` | Pre-7B `.rds` lacked those fields; Jalon 7B (`340311e`) now persists & restores all of them. |
| 18 | SC | `5 · Control & Reports` — use for future session-retention testing | `NOTE` | Adopted as canonical verification target for `.rds` session round-trips. |
| 19 | SC | Link `1 · Exploration > Plots` to `1c. Visualisation` in sidebar | `FIXED (Jalon 8)` | Opening `tab_viz` (`Plots`) now opens `grp_analyse` + `3_viz` (`1c. Visualisation`) in `mod_sc.R`. |
