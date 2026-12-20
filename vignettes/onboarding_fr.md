# Vignette d'onboarding Biomentat (FR)

Biomentat (`GPL-3.0`, hors-ligne par défaut via `BIOMENTAT_OFFLINE_STRICT=TRUE`) est un poste de travail R/Shiny unifié pour le Bulk RNA-seq, le Single-Cell, la Spatial Omics et l'Omique Générique (Protéomique, PTM, Lipidomique, Métabolomique).

## 1. Contrat d'entrée Bulk & Salmon `quant.sf`

Utilisez `ts_import_contract_spec()`, `ts_validate_counts_contract()`, `ts_validate_salmon_quant()` et `ts_validate_salmon_dir()` pour valider vos données avant l'import :

- **Matrice de comptages (`counts_matrix`)** : matrice numérique, identifiants gènes (lignes) et échantillons (colonnes) uniques et non vides, sans `NA`, valeur non finie ni valeur négative. Des comptages bruts entiers sont attendus pour DESeq2/edgeR (un avertissement signale les valeurs fractionnaires de type TPM/FPKM). Fournissez une table de métadonnées avec `sample_id` et `condition` (>= 2 réplicats par groupe).
- **Salmon (`salmon_quant`)** : un sous-dossier par échantillon contenant `quant.sf` ou `quant.sf.gz` avec les colonnes requises `Name`, `Length`, `EffectiveLength`, `TPM`, `NumReads` (finies, >= 0, somme `NumReads > 0`).
- **TSV par échantillon (`per_sample_tsv`)** : un fichier TSV/CSV (ou `.gz`) par échantillon avec les colonnes `gene_id` et `count`.

```r
spec <- ts_import_contract_spec("salmon_quant")
res  <- ts_validate_salmon_dir("chemin/vers/salmon_outputs")
if (!res$ok) stop(paste(res$errors, collapse = "\n"))
```

## 2. Single-Cell (10x, `.h5ad`, BPCells) + GPU / WebGL2

- Importez des dossiers 10x CellRanger, des fichiers `.h5ad` (`anndataR`) ou des matrices disque `BPCells`.
- Pour les grands jeux de données (100k–1M+ cellules), activez le stockage disque `BPCells` et le rendu WebGL2.
- Le sous-échantillonnage `Sketch` affiche automatiquement les bornes à 95 % en population finie, la prévalence minimale détectable et les métriques ARI/NMI via `ts_sketch_fidelity_metrics()` et `ts_sketch_disclosure_badge()`.
- Les calculs asynchrones longs (`mirai`) rejettent les résultats obsolètes via `ts_async_handle_accept()`.

## 3. Omique Spatiale (Visium, Xenium, CosMx) & SpatialData Zarr

- Chargez des jeux Visium, Xenium, CosMx ou MERFISH avec scoring QC imagerie (type `SpaceTrooper` GLM/MAD).
- Transférez les annotations SC vers le Spatial par méthode de rangs (`RankMap`).
- Exportez et interrogez des archives **SpatialData OME-NGFF v0.4 Zarr** via SQL spatial **DuckDB** (`ts_export_spatialdata_zarr()`, `ts_duckdb_query_spatialdata()`).

## 4. Omique Générique T9 (Protéomique, PTM, Lipidomique, Métabolomique)

- **Protéomique** : heatmap de valeurs manquantes/MNAR et diagnostic de décalage post-imputation.
- **PTM** : volcano plot au niveau site, enrichissement KSEA kinase-substrat et motif logo ±7aa.
- **Lipidomique** : heatmap classe × chaînes acyles et enrichissement LION hors-ligne (`fgsea`).
- **Métabolomique** : MSEA sous licences ouvertes (Reactome / WikiPathways) et bubble plot de topologie `igraph`. Le mode Bring-Your-Own-File (GMT/TSV local) couvre les bases propriétaires.

## 5. API Plugin (`plugin.json` & `ts_plugin_load_dir()`)

Étendez Biomentat sans modifier le cœur en déposant un sous-dossier contenant `plugin.json` et `plugin.R` :

```json
{
  "id": "my_qc_plugin",
  "name": "Mon Plugin QC",
  "version": "1.0.0",
  "api_version": "1.0.0",
  "domain": "bulk",
  "license": "MIT",
  "network_policy": "offline_strict",
  "entry_file": "plugin.R",
  "entry_fn": "run_my_qc"
}
```

```r
loaded <- ts_plugin_load_dir("chemin/vers/plugins", enforce_offline = TRUE)
ts_plugin_list(loaded$registry)
ts_plugin_capabilities(loaded$registry)
```

Chaque plugin est validé face à `TS_CAPABILITY_ENUMS`, chargé dans un environnement isolé enfant de `baseenv()`, et bloqué contre toute traversée de chemin (`..`).
