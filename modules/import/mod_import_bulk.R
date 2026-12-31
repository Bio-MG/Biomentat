# modules/import/mod_import_bulk.R - Import RNA Bulk
# v3: ajout du mode "Un fichier par échantillon" (import multi-fichiers bulk)
#     en plus du mode "Merged matrix" existant (inchangé).
#
# Depends on helpers_io.R (sourced by global.R, not defined there):
# infer_metadata_from_names(), preview_metadata_split(), detect_gene_id_type()

# ── Helpers mode per-sample ───────────────────────────────────────────────────

# `%||%` — re-import du socle R/core/io_helpers.R (unification D2-M3) : cette
# définition doit rester IDENTIQUE au socle — sémantique canonical (NULL ou
# longueur 0 -> repli ; NA et "" passent au travers). Garde :
# test-pipe-or-null-unification.R.
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

#' Guess delimiter from filename (.csv → comma, others → tab).
#' @param filename Uploaded filename.
#' @return Character delimiter.

#' Read one bulk sample file (csv/tsv/txt, optionally .gz).
#' @param path Temp path from fileInput.
#' @param filename Original uploaded filename.
#' @return data.frame with trimmed column names.

#' Fraction of numeric-like values in a vector.
#' @param x Vector.
#' @return Numeric in [0,1].

#' Infer sample ID from filename (stem, sanitized).
#' @param filename Uploaded filename.
#' @return Character sample ID.

#' Infer condition from filename stem (heuristic).
#' @param filename Uploaded filename.
#' @return Character or NA_character_.

#' Detect candidate gene-ID and count columns in one file.
#' @param df Raw data.frame.
#' @return Named list: gene_candidates, count_candidates, auto_gene, auto_count.

#' Standardize one file to a feature_id + one sample column.
#' @param df Raw data.frame.
#' @param sample_id Name to give the count column.
#' @param gene_col Gene ID column name.
#' @param count_col Count column name.
#' @param dup_threshold Max fraction of duplicated feature IDs allowed.
#' @return list(ok, status, data, id_type, integer_like)

#' Merge list of per-sample tables by feature_id (full join).
#' @param tbls List of data.frames.
#' @return Merged data.frame.

#' Validate design readiness (min 2 groups, >=2 replicates, sample match).
#' @param counts_mat Gene x sample matrix.
#' @param metadata data.frame with sample_id + condition columns.
#' @return list(ok, de_ok, messages, metadata)

# ─────────────────────────────────────────────────────────────────────────────
# PoC DATASET DIRECTORY (jalon P1, fiche §3.3) : constructeur PUR de lignes
# ─────────────────────────────────────────────────────────────────────────────
#' Build the « Datasets découverts » table rows from the P0 scan table.
#'
#' PURE (no session symbol): takes the scan table returned by
#' `ts_dataset_dir_scan()`, the module `ns` and a translator, and returns ONE
#' named entry per dataset: `row` (the <tr> tag), `button` (the per-dataset
#' « Charger » actionButton — DISABLED unless status == "valid", AC3),
#' `checkbox` (the multi-selector checkboxInput `chk_ds_<id>`, champ ADDITIF
#' 2026-11-13 — cf. bouton de lot `btn_load_selected`) and
#' `loadable` (logical, headless-assertable). Top-level FILE function (not a
#' server closure) so tests assert the structure directly, without HTML
#' serialisation. Zero CSS: bootstrap utility classes only.
#'
#' Multi-sélecteur : cases à cocher par LIGNE, PAS de conversion DT — la
#' table n'est pas un DT et la conversion casserait les assertions
#' structurelles T6-3 pour zéro gain ; `checkboxInput` est du shiny CORE
#' (zéro nouvelle dépendance, zéro JS).
#'
#' @param scan Named list as returned by `ts_dataset_dir_scan()`.
#' @param ns Module namespace function.
#' @param tr Translator (server `.tr` / identity in tests).
#' @return Named list of list(row =, button =, checkbox =, loadable =).
.bulk_format_ds_status_badge <- function(status) {
  if (is.null(status) || length(status) != 1L || is.na(status)) return("")
  st <- as.character(status)
  if (!nzchar(st)) return("")
  if (identical(st, "valid")) {
    return(shiny::tags$span(class = "badge bg-success", "\U0001F7E2 valid"))
  }
  if (st %in% c("warning", "partial")) {
    return(shiny::tags$span(class = "badge bg-warning text-dark", paste("\U0001F7E1", st)))
  }
  if (identical(st, "empty")) {
    return(shiny::tags$span(class = "badge bg-secondary", "\u26AA empty"))
  }
  shiny::tags$span(class = "badge bg-danger", paste("\U0001F534", st))
}

.bulk_datasets_table_rows <- function(scan, ns, tr) {
  out <- list()
  for (id in names(scan)) {
    e <- scan[[id]]
    checkbox <- shiny::checkboxInput(ns(paste0("chk_ds_", id)),
                                     label = NULL, width = NULL)
    btn <- shiny::actionButton(ns(paste0("btn_load_ds_", id)),
                               label = tr("Charger"),
                               class = "btn-outline-primary btn-sm text-nowrap")
    loadable <- identical(e$status, "valid")
    if (!loadable) {
      # AC3 : désactivation RÉELLE au markup — attribut HTML `disabled` nu,
      # effectif sans JS. MESURÉ (jalon P1) : shinyjs::disabled() ne pose
      # qu'une classe "shinyjs-disabled" activée par le JS shinyjs — le
      # bouton resterait actif sans JS et l'état n'est pas assertable
      # headless (tagGetAttribute -> NULL).
      btn <- shiny::tagAppendAttributes(btn, disabled = NA)
    }
    raison <- if (is.null(e$raison) || is.na(e$raison)) "" else e$raison
    espece <- if (is.null(e$manifest$species) || is.na(e$manifest$species)) "" else e$manifest$species
    mtype <- if (is.null(e$manifest$matrix_type) || is.na(e$manifest$matrix_type)) "" else e$manifest$matrix_type
    nsamp <- e$checks$experimental_design$n_samples
    if (is.null(nsamp)) nsamp <- e$checks$matrix_semantics$n_samples
    nsamp_txt <- if (is.null(nsamp) || length(nsamp) != 1L || is.na(nsamp)) "" else as.character(nsamp)
    meta_parts <- c(
      if (nzchar(espece)) espece,
      if (nzchar(mtype)) mtype,
      if (nzchar(nsamp_txt)) paste0(nsamp_txt, " ", tr("échantillon(s)"))
    )
    row <- shiny::tags$tr(
      shiny::tags$td(class = "ts-ds-col-chk", checkbox),
      shiny::tags$td(
        shiny::tags$strong(id),
        if (length(meta_parts)) shiny::tags$div(class = "ts-ds-meta", paste(meta_parts, collapse = " \u00b7 "))
      ),
      shiny::tags$td(
        class = "ts-ds-col-status",
        .bulk_format_ds_status_badge(e$status),
        if (nzchar(raison)) shiny::tags$div(class = "ts-ds-reason", raison)
      ),
      shiny::tags$td(class = "ts-ds-col-action", btn)
    )
    out[[id]] <- list(row = row, button = btn, checkbox = checkbox,
                      loadable = loadable)
  }
  out
}

# ─────────────────────────────────────────────────────────────────────────────
# N5 DATASET-DOCTOR (satellites slice S2, jalon round8, 2026-11-03) : rendu
# PUR du rapport de santé unifié (ts_dataset_health, moteur pkg tree)
# ─────────────────────────────────────────────────────────────────────────────
#' Render the dataset health report as a small bootstrap warning block.
#'
#' PURE (no session symbol) — motif `.bulk_datasets_table_rows()` ci-dessus :
#'
#' top-level FILE function so tests assert the structure directly (leçon
#' CQF-2 : MockShinySession n'observe pas update* — fonctions pures + verrous
#' structurels). Warn-only (AC2.4) : un rapport sans finding warn ne rend
#' RIEN (pas de bruit sur un import propre) ; les findings « ok » restent
#' visibles dans le log opérateur. Les libellés/messages des findings sont
#' les données du moteur (FR actionnable, même convention que le message O16
#' de `.warn_if_transformed_bulk()` et les raisons v1 du scan P0) ; les
#' chaînes POSÉES ici passent par le traducteur.
#'
#' @param health Résultat de `ts_dataset_health()` (ou NULL).
#' @param tr Traducteur (server `.tr` / identité en tests).
#' @return Un tag shiny::div (bloc alert-warning) ou NULL si rien à montrer.
.dataset_health_html <- function(health, tr = function(x) x) {
  fd <- if (is.null(health)) NULL else health$findings
  if (is.null(fd) || !is.data.frame(fd) || nrow(fd) == 0L) return(NULL)
  warns <- fd[fd$severity == "warn", , drop = FALSE]
  if (nrow(warns) == 0L) return(NULL)
  items <- lapply(seq_len(nrow(warns)), function(i) {
    shiny::tags$li(shiny::tags$strong(warns$label[i]), " — ", warns$message[i])
  })
  shiny::div(
    class = "alert alert-warning",
    style = "font-size:0.82rem;",
    shiny::tags$strong(tr("Santé du dataset — anomalies détectées :")),
    do.call(shiny::tags$ul, items)  # falsification live 2026-11-03 : tags$ul(.list=) sérialisait les <li> en ATTRIBUT (liste invisible à l'écran) — les <li> doivent être des enfants
  )
}

#' Detect expression matrix scale and RNA-seq DE eligibility at import (W2.4).
#'
#' Pure helper (no Shiny session): delegates to `bulk_counts_transformed_signature()`
#' when available (with a self-contained fallback for isolated unit tests) and
#' enriches the result with `de_allowed`, `is_raw_counts`, `has_negative`,
#' `has_fractional`, `is_tpm_like`, and `all_zero`.
#'
#' @param mat Numeric matrix or data.frame (features x samples).
#' @return Named list with `verdict`, `de_allowed`, `is_raw_counts`,
#'   `has_negative`, `has_fractional`, `is_tpm_like`, `all_zero`, and signature metrics.
.bulk_parse_fc_pval_table <- function(df) {
  .stop <- function(msg) {
    stop(errorCondition(msg, class = "bulk_import_error"))
  }
  if (is.null(df) || (!is.data.frame(df) && !is.matrix(df))) {
    .stop("Table pré-calculée invalide : un data.frame ou une matrice est requis.")
  }
  d <- as.data.frame(df, check.names = FALSE, stringsAsFactors = FALSE)
  if (!nrow(d) || !ncol(d)) {
    .stop("Table pré-calculée vide.")
  }
  genes <- rownames(d)
  if (is.null(genes) || identical(genes, as.character(seq_len(nrow(d))))) {
    if (is.character(d[[1L]]) || is.factor(d[[1L]])) {
      genes <- as.character(d[[1L]])
      d <- d[, -1L, drop = FALSE]
    }
  }
  genes <- as.character(genes)
  if (!length(genes) || anyNA(genes) || any(!nzchar(trimws(genes)))) {
    .stop("Noms de gènes manquants ou vides dans la table pré-calculée.")
  }
  for (cc in names(d)) {
    if (is.character(d[[cc]])) d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
  }
  num_cols <- names(d)[vapply(d, is.numeric, logical(1))]
  if (!length(num_cols)) {
    .stop("Aucune colonne numérique détectée dans la table pré-calculée.")
  }
  pick_col <- function(cands) {
    idx <- match(tolower(cands), tolower(num_cols))
    idx <- idx[!is.na(idx)]
    if (length(idx)) num_cols[idx[1L]] else NULL
  }
  lfc_col <- pick_col(c("log2FoldChange", "log2FC", "logFC", "lfc", "fold_change", "log2fc"))
  if (is.null(lfc_col)) lfc_col <- num_cols[1L]
  pval_col <- pick_col(c("pvalue", "p_val", "pval", "P.Value", "PValue", "p.value"))
  padj_col <- pick_col(c("padj", "FDR", "qvalue", "adj.P.Val", "p_val_adj", "fdr"))

  lfc <- as.numeric(d[[lfc_col]])
  keep <- is.finite(lfc)
  if (sum(keep) < 2L) {
    .stop("Au moins 2 gènes avec un log2FC fini sont requis.")
  }
  genes_k <- make.unique(genes[keep])
  lfc_k <- lfc[keep]
  pv_k <- if (!is.null(pval_col)) as.numeric(d[[pval_col]])[keep] else rep(NA_real_, length(lfc_k))
  pa_k <- if (!is.null(padj_col)) as.numeric(d[[padj_col]])[keep] else rep(NA_real_, length(lfc_k))

  tab <- data.frame(
    gene = genes_k,
    log2FoldChange = lfc_k,
    pvalue = pv_k,
    padj = pa_k,
    stringsAsFactors = FALSE
  )
  rownames(tab) <- genes_k
  lfc_mat <- matrix(lfc_k, ncol = 1L, dimnames = list(genes_k, "log2FoldChange"))
  list(
    table = tab,
    lfc_matrix = lfc_mat,
    lfc_col = lfc_col,
    pval_col = pval_col,
    padj_col = padj_col
  )
}

.bulk_detect_matrix_scale <- function(mat) {
  invalid <- list(
    verdict = "unknown", de_allowed = FALSE, is_raw_counts = FALSE,
    has_negative = FALSE, has_fractional = FALSE, is_tpm_like = FALSE,
    all_zero = FALSE, n_values = 0L, n_non_integer = 0L,
    frac_integer = NA_real_, max_dev = NA_real_,
    frac_unit_interval = NA_real_, median_colsum = NA_real_,
    message = "entr\u00e9e invalide (matrice num\u00e9rique requise)"
  )
  if (is.null(mat)) return(invalid)
  if (is.data.frame(mat)) {
    mat <- as.data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE)
    for (cc in colnames(mat)) {
      if (is.character(mat[[cc]])) mat[[cc]] <- suppressWarnings(as.numeric(mat[[cc]]))
    }
  }
  if (!is.matrix(mat)) mat <- tryCatch(as.matrix(mat), error = function(e) NULL)
  if (is.null(mat) || !is.numeric(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
    return(invalid)
  }
  vals <- as.vector(mat)
  fin <- vals[is.finite(vals)]
  if (length(fin) == 0L) return(invalid)

  has_neg <- any(fin < 0)
  is_int <- abs(fin - round(fin)) < 1e-8
  n_non_int <- sum(!is_int)
  has_frac <- n_non_int > 0L
  all_zero <- !has_neg && !has_frac && all(fin == 0)

  sig <- if (exists("bulk_counts_transformed_signature", mode = "function")) {
    tryCatch(bulk_counts_transformed_signature(mat), error = function(e) NULL)
  } else NULL

  if (is.null(sig) || identical(sig$verdict, "unknown")) {
    nz <- fin[fin > 0]
    frac_unit <- if (length(nz) > 0L) mean(nz < 1) else 0
    cs <- colSums(mat)
    cs_pos <- cs[is.finite(cs) & cs > 0]
    med_cs <- if (length(cs_pos) > 0L) stats::median(cs_pos) else NA_real_
    tpm_like <- !has_neg && has_frac && isTRUE(frac_unit >= 0.01) &&
      is.finite(med_cs) && med_cs >= 5e5 && med_cs <= 5e6
    verdict <- if (has_neg) "transformed_generic"
               else if (!has_frac) "raw"
               else if (tpm_like) "tpm_fpkm_likely"
               else "transformed_generic"
    msg <- if (has_neg) {
      "\u26a0\ufe0f Cette matrice ne ressemble PAS \u00e0 des counts bruts (valeurs n\u00e9gatives pr\u00e9sentes)."
    } else if (identical(verdict, "tpm_fpkm_likely")) {
      "\u26a0\ufe0f Matrice TPM/FPKM/CPM PROBABLE \u00e0 l'import : fournissez des counts bruts."
    } else if (has_frac) {
      "\u26a0\ufe0f Matrice continue d\u00e9tect\u00e9e \u00e0 l'import : fournissez la matrice de counts bruts."
    } else {
      "counts bruts (toutes les valeurs finies sont enti\u00e8res >= 0)"
    }
    sig <- list(
      verdict = verdict, n_values = length(fin), n_non_integer = n_non_int,
      frac_integer = mean(is_int),
      max_dev = if (has_frac) max(abs(fin[!is_int] - round(fin[!is_int]))) else NA_real_,
      frac_unit_interval = frac_unit, median_colsum = med_cs, message = msg
    )
  }

  is_raw <- identical(sig$verdict, "raw") && !has_neg && !has_frac
  sig$is_raw_counts  <- is_raw
  sig$has_negative   <- has_neg
  sig$has_fractional <- has_frac
  sig$is_tpm_like    <- identical(sig$verdict, "tpm_fpkm_likely")
  sig$all_zero       <- all_zero
  sig$de_allowed     <- is_raw && !all_zero
  sig
}

# ─────────────────────────────────────────────────────────────────────────────
# UI
# ─────────────────────────────────────────────────────────────────────────────

mod_import_bulk_ui <- function(id) {
  ns <- NS(id)
  tagList(
    shinyjs::useShinyjs(),
    
    layout_sidebar(
      sidebar = sidebar(
        width = 400,
        title = i18n$t("Import RNA Bulk"),
        
        div(class = "alert alert-info", style = "font-size: 0.85rem;",
            bsicons::bs_icon("info-circle"),
            i18n$t(" Importez des données RNA-Seq en Bulk (matrice de counts + métadonnées).")),

        conditionalPanel(
          condition = sprintf("input['%s'] === 'generic_omics'", ns("bulk_data_type")),
          div(
            id = ns("generic_omics_banner"),
            class = "alert alert-success py-2 px-3 mb-2",
            style = "font-size: 0.82rem;",
            tags$strong(icon("flask"), " ", i18n$t("Mode Omics générique actif")),
            tags$div(
              class = "small mt-1",
              i18n$t("Protéomique, lipidomique, métabolomique ou méthylation : importez une matrice continue (features × échantillons) ci-dessous.")
            )
          )
        ),

        # LOT 4A (V1.x UX): mapping stays in the analysis module (no UI move);
        # remind + native jump to the existing Bulk "0. Mapping IDs" panel.
        div(class = "alert alert-light", style = "font-size:0.8rem;",
            bsicons::bs_icon("info-circle"), " ",
            i18n$t("Identifiants non-symboles (Ensembl, Entrez, sondes Affymetrix) ? Le mapping d'IDs est disponible à l'étape 0 de l'analyse.")),
        actionButton(ns("goto_mapping"), i18n$t("Aller au mapping des IDs"),
                     class = "btn-outline-secondary btn-sm w-100 mb-2", icon = icon("arrow-right")),
        # O14 (2026-10-27) : second CTA « Configurer design & QC » — AJOUTÉ à
        # côté du CTA LOT 4A (les deux usages coexistent, pas de remplacement).
        # Apparaît dès le statut Chargé (bulk_obj présent), via uiOutput.
        uiOutput(ns("cta_design_qc")),

        # ── Mode selector ──────────────────────────────────────────────────
        radioButtons(
          ns("bulk_import_mode"),
          label    = i18n$t("Mode d'import"),
          choices  = setNames(c("merged_matrix", "per_sample"),
                              c(.tr_plain("Matrice fusionnée (un seul fichier)"), .tr_plain("Un fichier par échantillon"))),
          selected = "merged_matrix",
          inline   = TRUE
        ),
        
        accordion(
          id = ns("acc_import"),
          # ── Panel 1 : counts (mode merged_matrix) ───────────────────────
          accordion_panel(
            i18n$t("1. Matrice de Counts"),
            value = "panel_counts",
            icon = icon("table"),
            
            conditionalPanel(
              condition = sprintf("input['%s'] === 'merged_matrix'", ns("bulk_import_mode")),
              
              fileInput(ns("counts_file"), i18n$t("Fichier de Counts (CSV/TSV/TXT)"),
                        accept = c(".csv", ".tsv", ".txt", ".xlsx",
                                   ".rda", ".RData", ".rds", ".RDS"),
                        buttonLabel = i18n$t("Parcourir...")),
              
              helpText(i18n$t("Format attendu : Lignes = Gènes, Colonnes = Échantillons. "),
                       i18n$t("Un filtrage fin (par réplicat) est disponible à l'étape 1 du module d'analyse — "),
                       i18n$t("le seuil ci-dessous (Options d'Import) n'est qu'un pré-nettoyage grossier.")),
              
              radioButtons(ns("counts_format"), i18n$t("Format de la matrice"),
                           choices  = setNames(c("rows", "cols"),
                                              c(.tr_plain("Gènes en lignes (standard)"), .tr_plain("Gènes en colonnes (transposé)"))),
                           selected = "rows"),
              
              checkboxInput(ns("counts_has_header"),   i18n$t("La 1ère ligne est un en-tête"), value = TRUE),
              checkboxInput(ns("counts_has_rownames"), i18n$t("La 1ère colonne est le nom des gènes"), value = TRUE),
              
              h6(i18n$t("Aperçu de la matrice:"), style = "font-weight: bold; margin-top: 10px;"),
              # IMP-B1-B (O26, 2026-10-29) : pastille d'orientation ACTIVE + override manuel
              div(class = "d-flex align-items-center gap-2 mb-2",
                  uiOutput(ns("orientation_badge")),
                  actionButton(ns("toggle_transpose"), i18n$t("↻ Inverser lignes / colonnes"),
                               class = "btn-xs btn-outline-secondary")),
              div(style = "max-height: 200px; overflow: auto; border: 1px solid #ddd; padding: 5px;",
                  tableOutput(ns("counts_preview"))),
              
              uiOutput(ns("detected_gene_id_banner")),

              # .rda/.RData "Inspect & Select" — objet = matrice de comptages
              rdata_picker_ui(ns("rdata_picker_bulk_counts"))
            )
          ),
          
          # ── Panel 2 : métadonnées (mode merged_matrix) ──────────────────
          accordion_panel(
            i18n$t("2. Métadonnées (Optionnel)"),
            value = "panel_metadata",
            icon = icon("tags"),
            
            conditionalPanel(
              condition = sprintf("input['%s'] === 'merged_matrix'", ns("bulk_import_mode")),
              
              fileInput(ns("metadata_file"), i18n$t("Fichier de Métadonnées (CSV/TSV/TXT)"),
                        accept = c(".csv", ".tsv", ".txt", ".xlsx",
                                   ".rda", ".RData", ".rds", ".RDS"),
                        buttonLabel = i18n$t("Parcourir...")),
              
              helpText(i18n$t("Format : Lignes = Échantillons, Colonnes = Variables (condition, batch, etc.).")),
              
              checkboxInput(ns("metadata_has_header"),   i18n$t("La 1ère ligne est un en-tête"), value = TRUE),
              checkboxInput(ns("metadata_has_rownames"), i18n$t("La 1ère colonne est le nom des échantillons"), value = TRUE),
              
              h6(i18n$t("Aperçu des métadonnées actives:"), style = "font-weight: bold; margin-top: 10px;"),
              div(style = "max-height: 200px; overflow: auto; border: 1px solid #ddd; padding: 5px;",
                  tableOutput(ns("metadata_preview"))),

              # .rda/.RData "Inspect & Select" — objet = métadonnées
              rdata_picker_ui(ns("rdata_picker_bulk_meta")),

              hr(),
              
              div(
                class = "border rounded p-2",
                style = "background:#f8f9fa;",
                h6(i18n$t("Pas de fichier ? Inférer depuis les noms d'échantillons"),
                   style = "font-weight: bold; font-size: 0.85em;"),
                helpText(style = "font-size:0.78em;",
                         i18n$t("Ex: 'Ctrl_1', 'Ctrl_2', 'KO_1', 'KO_2' → colonnes condition + réplicat. "),
                         i18n$t("Ignoré si un fichier de métadonnées est fourni ci-dessus.")),
                
                textInput(ns("infer_delimiter"), i18n$t("Délimiteur (regex)"), value = "[_-]"),
                actionButton(ns("btn_infer_preview"), i18n$t("👁 Prévisualiser le découpage"),
                             class = "btn-outline-secondary btn-sm w-100"),
                
                uiOutput(ns("infer_preview_ui")),
                uiOutput(ns("infer_colnames_ui")),
                
                actionButton(ns("btn_infer_apply"), i18n$t("✓ Utiliser ces métadonnées inférées"),
                             class = "btn-outline-success btn-sm w-100 mt-2")
              )
            )
          ),
          
          # ── Panel 3 : options d'import ───────────────────────────────────
          accordion_panel(
            i18n$t("3. Options d'Import"),
            value = "panel_options",
            icon = icon("cogs"),
            
            textInput(ns("project_name"), i18n$t("Nom du Projet"),
                      value = "BulkRNA_Project", placeholder = "Ex: Study_2024"),

            # MD-1 : label optionnel — enregistre aussi le jeu importé dans
            # global_data$bulk_datasets (producteur "import") sans toucher
            # bulk_obj (contrat docs/contracts/BULK_MULTI_CONTRACT.md §6).
            textInput(ns("multi_label"), i18n$t("Label multi-datasets (optionnel)"),
                      placeholder = .tr_plain("ex : GSE123_T2")),
            helpText(i18n$t("Si renseigné, le jeu importé est aussi enregistré sous ce nom pour la comparaison multi-jeux (Bulk > Multi-jeux).")),
            # MULTI-SELECTOR (2026-11-13) : interaction connue, documentée
            # plutôt que corrigée dans l'importeur — si ce label est renseigné,
            # CHAQUE chargement du lot déclenche aussi .register_multi_dataset
            # (2e+ chargement = avertissement duplicate_label, non bloquant)
            # pendant que l'enregistrement du lot sous l'id de scan aboutit.
            helpText(i18n$t("Le chargement par lot (« Charger la sélection ») enregistre chaque dataset coché sous son identifiant de scan, indépendamment du label ci-dessus.")),

            conditionalPanel(
              condition = sprintf("input['%s'] === 'merged_matrix'", ns("bulk_import_mode")),
              selectInput(
                ns("bulk_data_type"),
                i18n$t("Type de données"),
                choices = setNames(
                  c("rna_counts", "generic_omics", "fc_pval"),
                  c(.tr_plain("RNA-seq (counts bruts)"),
                    .tr_plain("Omics générique (protéomique / métabolomique / ATAC)"),
                    .tr_plain("Table pré-calculée (log2FC / P-value)"))
                ),
                selected = "rna_counts"
              ),
              conditionalPanel(
                condition = sprintf("input['%s'] === 'rna_counts'", ns("bulk_data_type")),
                numericInput(ns("min_counts"), i18n$t("Counts minimum par gène (pré-filtre grossier)"),
                             value = 10, min = 0, step = 1),
                helpText(i18n$t("Les gènes avec moins de counts seront filtrés dès l'import."))
              ),
              conditionalPanel(
                condition = sprintf("input['%s'] === 'fc_pval'", ns("bulk_data_type")),
                helpText(i18n$t("Mode pré-calculé : les colonnes log2FC et P-value/FDR sont importées sans counts bruts. L'analyse DE est désactivée ; les voies, signatures et réseaux restent disponibles."))
              ),
              conditionalPanel(
                condition = sprintf("input['%s'] === 'generic_omics'", ns("bulk_data_type")),
                helpText(i18n$t("Mode omics générique : importez une matrice de features × échantillons (protéomique, métabolomique, lipidomique, méthylation).")),
                selectInput(
                  ns("generic_modality"),
                  i18n$t("Modalité omics"),
                  choices = stats::setNames(
                    c("proteomics", "metabolomics", "lipidomics", "methylation", "generic"),
                    c(.tr_plain("Protéomique"), .tr_plain("Métabolomique"),
                      .tr_plain("Lipidomique"), .tr_plain("Méthylation"),
                      .tr_plain("Générique"))
                  ),
                  selected = "proteomics"
                ),
                checkboxInput(ns("generic_log_transform"),
                              i18n$t("Transformation log2(x + 1)"), value = FALSE),
                selectInput(
                  ns("generic_impute"),
                  i18n$t("Imputation des NA"),
                  choices = stats::setNames(
                    c("none", "min_half", "median"),
                    c(.tr_plain("Aucune"), .tr_plain("Min / 2 (MNAR)"), .tr_plain("Médiane"))
                  ),
                  selected = "none"
                ),
                selectInput(
                  ns("generic_normalize"),
                  i18n$t("Normalisation"),
                  choices = stats::setNames(
                    c("none", "median_center", "zscore"),
                    c(.tr_plain("Aucune"), .tr_plain("Centrage médian"), "Z-score")
                  ),
                  selected = "none"
                )
              )
            )
          ),
          
          # ── Panel 4 : NEW — one file per sample ─────────────────────────
          accordion_panel(
            i18n$t("4. Import multi-fichiers (one file per sample)"),
            value = "panel_multi",
            icon = icon("copy"), # previous icon("files") = problem
            
            conditionalPanel(
              condition = sprintf("input['%s'] === 'per_sample'", ns("bulk_import_mode")),
              
              fileInput(
                ns("ps_files"),
                i18n$t("Fichiers bulk (un fichier = un sample)"),
                multiple = TRUE,
                accept   = c(".csv", ".tsv", ".txt", ".gz"),
                buttonLabel = i18n$t("Parcourir...")
              ),
              
              numericInput(
                ns("ps_dup_threshold"),
                i18n$t("Seuil max. gène IDs dupliqués (fraction)"),
                value = 0.05, min = 0, max = 1, step = 0.01
              ),
              
              hr(),
              
              # Résolution ambiguïté colonnes (rendu dynamique)
              uiOutput(ns("ps_resolve_ui")),
              
              h6(i18n$t("📋 Aperçu des fichiers détectés"),
                 style = "font-weight:bold; margin-top:8px;"),
              DT::DTOutput(ns("ps_preview_table")),
              
              hr(),
              
              checkboxInput(
                ns("ps_fill_zero"),
                i18n$t("✅ J'accepte de remplacer les counts manquants (full join) par 0"),
                value = FALSE
              ),
              
              # P0 2026-10-21 : sans cette entrée, le mode « un dossier = un
              # échantillon » ne pouvait PAS produire de `condition` correcte
              # (elle était déduite du basename, donc NA quand tous les
              # fichiers s'appellent `counts.tsv` ⇒ DE désactivée). Les vraies
              # métadonnées vivent dans les dossiers, invisibles du navigateur.
              fileInput(
                ns("ps_metadata_file"),
                i18n$t("Métadonnées (CSV/TSV, optionnel — 1 ligne par fichier)"),
                accept = c(".csv", ".tsv", ".txt"),
                buttonLabel = i18n$t("Parcourir...")
              ),
              helpText(i18n$t("Alignées par ORDRE des fichiers ci-dessus (ligne 1 ↔ 1er fichier). Si une colonne « sample_id » est présente, elle remplace les identifiants déduits du nom de fichier ; les autres colonnes sont ajoutées telles quelles. La colonne utilisée comme condition doit être choisie ci-dessous.")),
              uiOutput(ns("ps_meta_condition_ui")),
              
              h6(i18n$t("📝 Métadonnées auto-générées (éditables)"),
                 style = "font-weight:bold; margin-top:8px;"),
              DT::DTOutput(ns("ps_metadata_dt")),
              
              uiOutput(ns("ps_status_banner"))
            )
          ),

          # ── Panel 5 : PoC « Datasets découverts » (jalon P1, fiche §3.3) ──
          # Scan À LA DEMANDE seulement (AC2/§5 : jamais au cold-boot, jamais
          # au montage — le serveur ne scanne qu'au clic). Table = la table de
          # scan P0 ; « Charger » n'est actif que sur un dataset valid (AC3 —
          # refus doublé côté serveur). ZÉRO nouveau chemin de chargement :
          # l'importeur bulk publié pour le canal drive est réutilisé tel quel.
          # fix 2026-11-03 : i18n$use_js() fait de i18n$t() un <span> htmltools
          # au build — or accordion_panel exige value = is_string(title) (bslib
          # 0.12) → boot fatal. Convention mod_bulk.R : titre i18n + `value=`
          # explicite (cf. panel_mapping/panel_filter/panel_datasets).
          accordion_panel(
            i18n$t("Datasets découverts"),
            value = "panel_datasets",
            icon = icon("folder-open"),
            tags$details(class = "ts-import-details",
              tags$summary(i18n$t("Formats acceptés — détails")),
              helpText(i18n$t("Déposez des datasets conformes biomentat-exchange/v1 dans le répertoire, puis scannez : rien n'est lu au démarrage et rien n'est chargé sans votre clic."))),
            div(class = "d-flex flex-wrap align-items-center gap-2 mb-2",
                actionButton(ns("btn_scan_datasets"), i18n$t("Scanner le répertoire"),
                             class = "btn-outline-secondary btn-sm")
            )
          )
        ),
        uiOutput(ns("import_mode_style")),

        hr(),
        # ── Bouton persistant (inchangé) ───────────────────────────────────
        div(
          style = "background:#eef2f5;padding:10px;border-radius:6px;border:1px solid #d6dde1;",
          uiOutput(ns("readiness_banner")),
          div(id = ns("load_button_container"), style = "margin-top:8px;",
              actionButton(ns("btn_load"), i18n$t("🚀 Charger les Données"),
                           class = "btn-success w-100", icon = icon("play"))
          )
        )
      ),
      
      card(
        fill = FALSE,
        card_header(i18n$t("Résumé des Données Bulk")),
        # O15 (2026-10-27) : grille fluide .bulk-kpi-grid (règle injectée sur
        # my_theme via bs_add_rules) remplace layout_columns — les 4 KPI ne
        # s'enveloppent plus en colonnes rigides sur 1080p (correctif B2-A).
        div(class = "bulk-kpi-grid",
          value_box(title = i18n$t("Échantillons"),
                    value   = textOutput(ns("nb_samples")),
                    showcase = bsicons::bs_icon("grid-3x3"),
                    theme   = "primary", fill = FALSE),
          value_box(title = i18n$t("Gènes"),
                    value   = textOutput(ns("nb_genes")),
                    showcase = bsicons::bs_icon("diagram-3"),
                    theme   = "secondary", fill = FALSE),
          value_box(title = i18n$t("Variables Métadonnées"),
                    value   = textOutput(ns("nb_metadata_vars")),
                    showcase = bsicons::bs_icon("tags"),
                    theme   = "info", fill = FALSE),
          value_box(title = i18n$t("Statut"),
                    value   = textOutput(ns("status_obj")),
                    showcase = bsicons::bs_icon("check-circle"),
                    theme   = "light", fill = FALSE)
        ),
        # B3-A (round 5, 2026-10-28) : badge PERSISTANT de concordance
        # counts ↔ métadonnées. La garde historique (.validate_design,
        # bulk_import_engine.R:184-186) est une notification ÉPHÉMÈRE à
        # l'import, et le fallback :567 remplace silencieusement la
        # métadonnée — ce badge laisse une trace durable, re-rendue à chaque
        # invalidation de global_data$bulk_obj.
        uiOutput(ns("concordance_badge")),
        card_body(
          fillable = FALSE,
          tags$details(class = "ts-import-details", open = NA,
            tags$summary(i18n$t("Console de Log")),
            div(class = "ts-import-log-pre",
                verbatimTextOutput(ns("console_log"), placeholder = TRUE)))
        )
      ),

      card(
        fill = FALSE,
        card_header(i18n$t("Datasets découverts")),
        tags$details(class = "ts-import-details",
          tags$summary(i18n$t("Formats acceptés — détails")),
          helpText(i18n$t("Déposez des datasets conformes biomentat-exchange/v1 dans le répertoire, puis scannez : rien n'est lu au démarrage et rien n'est chargé sans votre clic."))),
        div(class = "d-flex flex-wrap align-items-center gap-2 mb-2",
            actionButton(ns("btn_scan_datasets_main"), i18n$t("Scanner le répertoire"),
                         class = "btn-outline-secondary btn-sm"),
            # MULTI-SELECTOR (2026-11-13) : chargement par LOT des datasets
            # cochés dans la table de scan — un seul actionButton statique ;
            # libellé « Charger la sélection (N) » + état désactivé tant
            # qu'aucune case n'est cochée, via le motif shinyjs existant
            # (observe + toggleState/html, bloc btn_load).
            actionButton(ns("btn_load_selected"), .tr_plain("Charger la sélection"),
                         class = "btn-outline-primary btn-sm"),
            actionButton(ns("btn_load_demo"), i18n$t("\U0001F3AF Charger la d\u00e9mo"),
                         class = "btn-outline-info btn-sm"),
            uiOutput(ns("datasets_dir_txt"))),
        if (exists("dataset_dirs_options_ui", mode = "function")) tags$details(class = "ts-import-details",
          tags$summary(i18n$t("Dossiers sauvegardés")),
          dataset_dirs_options_ui(ns, i18n)),
        div(class = "d-flex flex-wrap align-items-center gap-3 mb-2",
            textInput(ns("ds_filter_query"), label = NULL, placeholder = .tr_plain("Filtrer les datasets..."), width = "220px"),
            checkboxInput(ns("ds_filter_valid_only"), i18n$t("Valides uniquement"), value = FALSE)),
        uiOutput(ns("datasets_table_ui")),
        uiOutput(ns("dataset_health_ui"))
      )
    )
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# SERVER
# ─────────────────────────────────────────────────────────────────────────────

mod_import_bulk_server <- function(id, global_data) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # ── DRIVE LIVE CONTROL (docs/DRIVE_LIVE_CONTROL_PLAN.md, grade G2) ─────
    # `updateActionButton()` does NOT click an actionButton, and
    # `session$setInputs()` does not exist on a LIVE session. So the existing
    # `observeEvent(input$btn_load, ...)` below is given a SECOND trigger: a
    # counter the file-drop poller increments.
    #
    # The counter is created HERE (a `reactiveVal` is reactivity, and reactivity
    # belongs to modules/ — C2), then published into the session-scoped registry
    # that `app.R` gave us via `global_data$drive_registry`, so the poller can
    # increment it. With `tools/_drive/arm.json` absent the counter never moves
    # and the observer behaves exactly as before.
    drive_btn <- ts_drive_bind_button("import_bulk-btn_load")
    drive_counter <- shiny::reactiveVal(0L)
    # READINESS GUARD (G2). `btn_load`'s observer opens with
    # `req(counts_reactive())` — and `counts_reactive()` itself opens with
    # `req(input$counts_file)` — so with no file chosen the observer aborts in
    # SILENCE and the poller would report `done` for an import that never
    # happened. The guard tests the WIDGET's own value, never a path string
    # (spec S5: the fileInput is never faked), and it deliberately does NOT
    # call `counts_reactive()`: that PARSES the file, and a readiness probe
    # must stay cheap enough to run on every scenario.
    drive_ready <- function() {
      if (is.null(shiny::isolate(input$counts_file))) {
        "no counts file selected (fileInput `counts_file` is empty)"
      } else TRUE
    }
    # ── STATE PROBE (gap 1) ───────────────────────────────────────────────
    # `import_bulk` published NO entry in `snapshot.modules`, so `done` on an
    # import was indistinguishable from `done` on an import that loaded nothing.
    # Same defect §2dn closed for `bulk_pathways`, and the same fix: ONE bounded
    # probe on the module's primary token, through the EXISTING `state =` seam.
    #
    # BOUNDED is a contract the collector does NOT enforce: `ts_drive_module_states()`
    # projects only `descriptor` and passes every other field through whole
    # (drive_watcher.R:1164-1185), so keeping this small and scalar is the
    # module's job. Five scalars, no matrix, no object, no path.
    #
    # `has_data` FALSE + NULL dimensions is how "nothing imported" is spelled: a
    # probe returning `NULL` would be reported as `probe_error`, not as absence.
    # ⚠️ Hence `if (is.null(x)) NULL` and never `as.integer(x)` — `as.integer(NULL)`
    # is `integer(0)`, which serialises as `[]`, i.e. a SECOND shape for one field.
    drive_state <- function() {
      obj <- tryCatch(shiny::isolate(global_data$bulk_obj), error = function(e) NULL)
      cnt <- tryCatch(obj$counts, error = function(e) NULL)
      list(module = "import_bulk", has_data = !is.null(obj),
           n_genes = if (is.null(cnt)) NULL else suppressWarnings(as.integer(nrow(cnt))),
           n_samples = if (is.null(cnt)) NULL else suppressWarnings(as.integer(ncol(cnt))),
           import_mode = tryCatch(shiny::isolate(input$bulk_import_mode),
                                  error = function(e) NULL))
    }
    ts_drive_publish_token(global_data, "import_bulk-btn_load", drive_counter,
                           ready = drive_ready, state = drive_state)
    # A `reactive()` is the documented trigger type that respects both a
    # reactiveVal and an actionButton counter, so drag-and-click share one path.
    drive_trigger <- shiny::reactive(list(drive_counter(), input$btn_load))

    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    # ── MD-1 : enregistrement optionnel du jeu importé dans bulk_datasets ───
    # Producteur "import" (contrat BULK_MULTI_CONTRACT.md §6) : lecture seule
    # de bulk_obj ; un échec (ex. label déjà pris) est un AVERTISSEMENT et ne
    # bloque jamais l'import.
    .register_multi_dataset <- function(obj) {
      lbl <- trimws(input$multi_label %||% "")
      if (!nzchar(lbl)) return(invisible(NULL))
      res <- tryCatch(
        bulk_multi_register(global_data$bulk_datasets, lbl, obj,
                            producer = "import"),
        bulk_multi_error = function(e) e)
      if (inherits(res, "bulk_multi_error")) {
        add_log(sprintf(.tr(" ⚠️ Dataset non enregistré (multi-jeux) : %s"), res$message))
        showNotification(
          sprintf(.tr("⚠️ Dataset non enregistré (multi-jeux) : %s"), res$message),
          type = "warning", duration = 8)
        return(invisible(NULL))
      }
      global_data$bulk_datasets <- res
      if (is.function(global_data$session_checkpoint_publish)) global_data$session_checkpoint_publish("import_complete", lbl)  # ASR-WIRING : point de pose (contrat SESSION_CHECKPOINT_RESTORE_CONTRACT.md §3.1)
      add_log(sprintf(.tr(" 📦 Dataset enregistré pour la comparaison multi-jeux : %s"), lbl))
      showNotification(
        sprintf(.tr("📦 Import enregistré pour la comparaison multi-jeux : « %s »."), lbl),
        type = "message", duration = 6)
      invisible(NULL)
    }

    .publish_bulk_business_state <- function(obj) {
      if (!exists("ts_drive_feed_business_state", mode = "function")) return(invisible(NULL))
      global_data$business_state <- ts_drive_feed_business_state(
        has_data = !is.null(obj),
        object_class = if (is.null(obj)) NULL else class(obj)[1L],
        n_elements = tryCatch(ncol(obj$counts), error = function(e) NULL),
        n_clusters = NULL,
        deconv_done = FALSE
      )
      invisible(NULL)
    }

    # ── LOT 4A (V1.x UX): native jump to the EXISTING Bulk mapping panel ────
    # No UI duplication: select the analysis page (top-level page_navbar via
    # the root session handle) and open the "0. Mapping IDs" accordion panel.
    # Silent no-op if the handles are missing.
    observeEvent(input$goto_mapping, {
      sess <- global_data$session
      req(!is.null(sess))
      nav_select(id = "main_nav", selected = "tab_bulk", session = sess)
      try(accordion_panel_open(id = "bulk-acc_bulk", values = "panel_mapping", session = sess), silent = TRUE)
    })

    # ── O14 (2026-10-27) : second CTA « Configurer design & QC » ────────────
    # AJOUTÉ (pas de remplacement) à côté du CTA LOT 4A : apparaît dès le
    # statut Chargé (bulk_obj présent) et ouvre LES DEUX panneaux visés
    # (« 1. Contrôle qualité & filtrage » + « 2. Design & Contrastes »).
    # Le libellé suit global_data$language (re-rendu i18n).
    output$cta_design_qc <- renderUI({
      l <- global_data$language
      obj <- global_data$bulk_obj
      if (is.null(obj)) return(NULL)
      actionButton(ns("goto_design_qc"), i18n$t("Configurer design & QC"),
                   class = "btn-primary btn-sm w-100 mb-2", icon = icon("sliders-h"))
    })
    observeEvent(input$goto_design_qc, {
      sess <- global_data$session
      req(!is.null(sess))
      nav_select(id = "main_nav", selected = "tab_bulk", session = sess)
      try(accordion_panel_open(id = "bulk-acc_bulk", values = c("panel_filter", "panel_de"), session = sess), silent = TRUE)
    })

    observeEvent(global_data$language, {
      updateRadioButtons(session, "bulk_import_mode",
        label = .tr("Mode d'import"),
        choices = setNames(
          c("merged_matrix", "per_sample"),
          c(.tr("Matrice fusionnée (un seul fichier)"), .tr("Un fichier par échantillon"))
        ),
        selected = isolate(input$bulk_import_mode) %||% "merged_matrix"
      )
      updateRadioButtons(session, "counts_format",
        label = .tr("Format de la matrice"),
        choices = setNames(
          c("rows", "cols"),
          c(.tr("Gènes en lignes (standard)"), .tr("Gènes en colonnes (transposé)"))
        ),
        selected = isolate(input$counts_format) %||% "rows"
      )
    }, ignoreInit = TRUE)

    output$import_mode_style <- renderUI({
      mode <- input$bulk_import_mode %||% "merged_matrix"
      css <- if (identical(mode, "per_sample")) {
        sprintf(
          "#%1$s > .accordion-item[data-value='panel_counts'], #%1$s > .accordion-item[data-value='panel_metadata'] { display: none; }",
          ns("acc_import")
        )
      } else {
        sprintf(
          "#%1$s > .accordion-item[data-value='panel_multi'] { display: none; }",
          ns("acc_import")
        )
      }
      tags$style(HTML(css))
    })
    outputOptions(output, "import_mode_style", suspendWhenHidden = FALSE)

    observeEvent(input$bulk_import_mode, {
      mode <- input$bulk_import_mode
      if (!is.character(mode) || length(mode) != 1L ||
          !(mode %in% c("merged_matrix", "per_sample"))) {
        return(invisible(NULL))
      }
      target <- if (identical(mode, "per_sample")) "panel_multi" else "panel_counts"
      try(bslib::accordion_panel_open(id = "acc_import", values = target,
                                      session = session), silent = TRUE)
      invisible(NULL)
    }, ignoreInit = TRUE)

    # ── Logger (B2-G : garde anti-spam ajoutée, le reste inchangé) ─────────
    logs <- reactiveVal("En attente d'import...")
    .last_log_msg <- ""
    add_log <- function(msg) {
      # B2-G (O21, 2026-10-28) : une réactive qui ré-invalide ne rejoue plus
      # la même ligne horodatée à chaque beat (dossier round 5 : add_log
      # prepend brut, 0 debounce dans l'arbre).
      if (log_msg_is_repeat(.last_log_msg, msg)) return(invisible(NULL))
      .last_log_msg <<- msg
      timestamp <- format(Sys.time(), "%H:%M:%S")
      logs(paste0("[", timestamp, "] ", msg, "\n", isolate(logs())))
    }
    
    temp_data <- reactiveValues(is_loaded = FALSE)
    
    # ── Metadata auto-inference state (inchangé) ───────────────────────────
    infer_preview_rv  <- reactiveVal(NULL)
    inferred_metadata <- reactiveVal(NULL)
    
    # ── Per-sample reactive state ──────────────────────────────────────────
    rv_ps <- reactiveValues(
      metadata  = NULL,   # auto-generated metadata data.frame
      preview   = NULL    # preview table (one row per file)
    )
    
    # ── smart_read (inchangé) ──────────────────────────────────────────────
    smart_read <- function(filepath, has_header = TRUE, has_rownames = TRUE) {
      ext <- tolower(tools::file_ext(filepath))
      # Le separateur est une propriete du FICHIER, pas de son extension :
      # Excel en locale francaise ecrit ';' DANS un .csv. Lu avec la virgule
      # par defaut, un tel fichier ne rend qu'UNE colonne -- que row.names = 1
      # consomme ensuite => zero colonne de donnees (mesure 2026-10-19 :
      # dim = 2 x 0 pour "Gene;S1;S2"). L'extension ne sert plus que de
      # valeur par defaut quand la premiere ligne ne porte aucun separateur.
      ext_default <- if (ext %in% c("tsv", "txt")) "\t" else ","
      first_line <- tryCatch(readLines(filepath, n = 1L, warn = FALSE),
                             error = function(e) character(0))
      sep <- .ts_detect_delim(first_line, default = ext_default)
      tryCatch({
        df <- switch(
          ext,
          "csv"  = read.csv(filepath, header = has_header,
                            row.names = if (has_rownames) 1 else NULL,
                            sep = sep, check.names = FALSE,
                            stringsAsFactors = FALSE,
                            fileEncoding = "UTF-8-BOM"),
          "tsv"  = read.delim(filepath, header = has_header,
                              row.names = if (has_rownames) 1 else NULL,
                              sep = sep, check.names = FALSE,
                              stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM"),
          "txt"  = read.delim(filepath, header = has_header,
                              row.names = if (has_rownames) 1 else NULL,
                              sep = sep, check.names = FALSE,
                              stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM"),
          "xlsx" = {
            if (!requireNamespace("readxl", quietly = TRUE))
              stop(errorCondition(.tr("Package 'readxl' nécessaire pour lire les fichiers .xlsx"), class = "bulk_import_error"))
            tmp <- readxl::read_excel(filepath, col_names = has_header)
            tmp <- as.data.frame(tmp, check.names = FALSE, stringsAsFactors = FALSE)
            if (has_rownames) { rownames(tmp) <- tmp[[1]]; tmp <- tmp[, -1, drop = FALSE] }
            tmp
          },
          stop(errorCondition(.tr("Format de fichier non supporté"), class = "bulk_import_error"))
        )
        if (!is.null(colnames(df))) colnames(df) <- trimws(sub("^\ufeff", "", colnames(df)))
        if (!is.null(rownames(df))) rownames(df) <- trimws(sub("^\ufeff", "", rownames(df)))
        df
      }, error = function(e) stop(errorCondition(sprintf(.tr("Erreur de lecture: %s"), e$message), class = "bulk_import_error")))
    }

    # ── Assemblage de l'objet bulk — UNE seule source de vérité (G3) ───────
    # Extrait du corps de l'observer `btn_load` pour que l'import par le widget
    # ET l'import piloté par l'agent (`import_file`) passent par EXACTEMENT le
    # même code. Dupliquer ces lignes aurait créé deux objets bulk pouvant
    # diverger selon le chemin d'entrée, et `check_duplication.R` l'aurait
    # refusé — à juste titre.
    #
    # Ne touche à AUCUN état : l'appelant écrit `global_data$bulk_obj`. C'est ce
    # qui rend la fonction réutilisable depuis l'importeur, qui n'est pas un
    # observer et n'a donc pas de contexte réactif.
    #
    # `counts`   : data.frame/matrix gènes × échantillons.
    # `metadata` : data.frame aligné par ROWNAMES, ou NULL.
    assemble_bulk_obj <- function(counts, metadata, min_counts, project_name,
                                  data_type = "rna_counts",
                                  generic_modality = "generic",
                                  generic_log_transform = FALSE,
                                  generic_impute = "none",
                                  generic_normalize = "none") {
      if (identical(data_type, "fc_pval")) {
        parsed <- .bulk_parse_fc_pval_table(counts)
        add_log(sprintf(.tr(" → Table pré-calculée (%s) : %d gènes importés (DE désactivée)"),
                        parsed$lfc_col, nrow(parsed$table)))
        return(list(
          counts          = parsed$lfc_matrix,
          precomputed_de  = parsed$table,
          metadata        = NULL,
          project         = project_name,
          type            = "bulk",
          data_type       = "fc_pval",
          is_count_matrix = FALSE,
          de_allowed      = FALSE,
          timestamp       = Sys.time()
        ))
      }
      add_log(.tr(" → Conversion des valeurs en numérique..."))
      counts <- as.data.frame(counts, check.names = FALSE, stringsAsFactors = FALSE)
      for (col in colnames(counts)) {
        if (is.character(counts[[col]]))
          counts[[col]] <- suppressWarnings(as.numeric(counts[[col]]))
      }
      if (anyNA(as.matrix(counts)))
        add_log(.tr(" ⚠️ Certaines valeurs ne sont pas numériques (NA après conversion)"))

      if (identical(data_type, "generic_omics") &&
          exists("prepare_generic_omics_matrix", mode = "function")) {
        prep <- prepare_generic_omics_matrix(
          as.matrix(counts),
          modality = generic_modality,
          log_transform = isTRUE(generic_log_transform),
          impute = generic_impute,
          normalize = generic_normalize
        )
        counts_matrix <- prep$matrix
        add_log(sprintf(.tr(" → Omics générique (%s): %d/%d entités conservées"),
                        prep$modality, nrow(counts_matrix), prep$qc$n_features_in))
        bulk_obj <- list(counts          = counts_matrix,
                         metadata        = NULL,
                         project         = project_name,
                         type            = "bulk",
                         data_type       = "generic_omics",
                         modality        = prep$modality,
                         is_count_matrix = FALSE,
                         de_allowed      = TRUE,
                         generic_omics   = prep,
                         timestamp       = Sys.time())
      } else {
        counts_matrix <- as.matrix(counts)
        raw_scale     <- .bulk_detect_matrix_scale(counts_matrix)
        gene_counts   <- rowSums(counts_matrix, na.rm = TRUE)
        keep_genes    <- if (isTRUE(raw_scale$is_raw_counts)) {
          gene_counts >= min_counts
        } else {
          rep(TRUE, nrow(counts_matrix))
        }
        counts_matrix <- counts_matrix[keep_genes, , drop = FALSE]
        add_log(sprintf(.tr(" → Gènes filtrés: %d retirés, %d conservés"),
                      sum(!keep_genes), sum(keep_genes)))
        post_scale <- if (isTRUE(raw_scale$is_raw_counts)) {
          .bulk_detect_matrix_scale(counts_matrix)
        } else {
          raw_scale
        }

        bulk_obj <- list(counts       = counts_matrix,
                         metadata     = NULL,
                         project      = project_name,
                         type         = "bulk",
                         data_type    = "rna_counts",
                         de_allowed   = isTRUE(post_scale$de_allowed) && nrow(counts_matrix) > 0L,
                         matrix_scale = post_scale,
                         timestamp    = Sys.time())
      }

      if (!is.null(metadata)) {
        sample_names   <- colnames(counts_matrix)
        metadata_names <- rownames(metadata)
        if (all(sample_names %in% metadata_names)) {
          bulk_obj$metadata <- metadata[sample_names, , drop = FALSE]
          # BULK-8 (diagnosis 2026-11-06) : le refus runtime « colonne de dose
          # 'dose' absente des métadonnées » (H21, dataset clinique) implique
          # un drop en amont que le code de CET assembleur ne montre pas —
          # tracer les colonnes réellement retenues à l'assemblage.
          add_log(sprintf(.tr(" ✓ Métadonnées alignées: %d variables : %s"), ncol(bulk_obj$metadata),
                        paste(colnames(bulk_obj$metadata), collapse = ", ")))
        } else {
          bulk_obj$metadata <- data.frame(sample = sample_names, row.names = sample_names)
          add_log(.tr(" ⚠️ Métadonnées non alignées - création de métadonnées par défaut"))
        }
      } else {
        bulk_obj$metadata <- data.frame(
          sample = colnames(counts_matrix), row.names = colnames(counts_matrix))
        add_log(.tr(" → Aucune métadonnée — colonne 'sample' par défaut créée"))
      }
      bulk_obj
    }

    # ── O16 (2026-10-27) : détection TPM/FPKM À L'IMPORT (bannière avant analyse) ──
    # Le garde aval bulk_assert_raw_counts() refuse l'analyse APRÈS coup (piège
    # mesuré 2026-10-24) ; ce signal prévient DÈS le chargement : notification
    # PERSISTANTE (duration = NULL) + ligne de log, jamais bloquant.
    .warn_if_transformed_bulk <- function(obj) {
      if (identical(obj$data_type, "generic_omics") || isFALSE(obj$is_count_matrix)) {
        return(invisible(NULL))
      }
      sig <- tryCatch(bulk_counts_transformed_signature(obj$counts),
                      error = function(e) NULL)
      if (is.null(sig) || identical(sig$verdict, "unknown")) {
        sig <- obj$matrix_scale %||% .bulk_detect_matrix_scale(obj$counts)
      }
      if (is.null(sig) || identical(sig$verdict, "raw") ||
          identical(sig$verdict, "unknown")) return(invisible(NULL))
      add_log(paste("⚠️", sig$message))
      showNotification(sig$message, type = "warning", duration = NULL)
      invisible(NULL)
    }

    # ── N5 DATASET-DOCTOR (satellites slice S2, jalon round8, 2026-11-03) ──
    # ADDITIF au signal O16 (qui reste TEL QUEL ci-dessus) : le doctor
    # ts_dataset_health() délègue l'échelle à la MÊME signature O16 et ajoute
    # doublons de rownames / gènes MT. Rendu : log opérateur + notification
    # warn PERSISTANTE + petit bloc UI additif à côté du panneau
    # « Datasets découverts » (.dataset_health_html, warn-only).
    # AC2.4 : JAMAIS bloquant — aucun stop()/validate() ici ; un échec du
    # doctor est absorbé (tryCatch) et ne casse jamais le chemin d'import ;
    # proceed immédiat (l'import reste utilisable après le warn).
    ds_health_rv <- shiny::reactiveVal(NULL)
    .dataset_health_report <- function(obj) {
      mod <- if (is.null(obj)) {
        "rnaseq"
      } else {
        obj$modality %||%
          if (identical(obj$data_type, "generic_omics") || isFALSE(obj$is_count_matrix)) {
            "generic_omics"
          } else {
            "rnaseq"
          }
      }
      health <- tryCatch(
        ts_dataset_health(mat = if (is.null(obj)) NULL else obj$counts,
                          modality = mod),
        error = function(e) NULL)
      if (is.null(health)) return(invisible(NULL))
      ds_health_rv(health)
      warns <- health$findings[health$findings$severity == "warn", , drop = FALSE]
      if (nrow(warns) > 0L) {
        for (i in seq_len(nrow(warns))) add_log(paste(" ⚠️", warns$message[i]))
        showNotification(
          sprintf(.tr("Santé du dataset : %d avertissement(s) — détail dans le panneau « Datasets découverts »."),
                  nrow(warns)),
          type = "warning", duration = NULL)
      }
      # Gate #21: non-blocking canonical input contract check (import_contract.R)
      if (!is.null(obj) && !is.null(obj$counts) &&
          identical(mod, "rnaseq") &&
          exists("ts_validate_counts_contract", mode = "function")) {
        meta_c <- if (!is.null(obj$metadata) && is.data.frame(obj$metadata)) {
          m <- obj$metadata
          if (!("sample_id" %in% names(m)) && !is.null(rownames(m))) {
            m$sample_id <- rownames(m)
          }
          m
        } else {
          NULL
        }
        grp_c <- if (!is.null(meta_c) && "condition" %in% names(meta_c)) "condition" else NULL
        c_res <- tryCatch(
          ts_validate_counts_contract(
            counts_mat = obj$counts,
            metadata   = meta_c,
            id_col     = "sample_id",
            group_col  = grp_c
          ),
          error = function(e) NULL
        )
        if (!is.null(c_res)) {
          is_en <- identical(global_data$language, "en")
          add_log(if (is_en) c_res$summary_en else c_res$summary_fr)
          for (msg in c(c_res$errors, c_res$warnings)) {
            add_log(paste(" ⚠️", msg))
          }
        }
      }
      invisible(NULL)
    }

    # =========================================================================
    # MODE MERGED_MATRIX — inchangé
    # =========================================================================

    # ── .rda/.RData "Inspect & Select" (composant mutualisé) ───────────────
    # Deux instances du composant : l'une désigne la matrice de comptages,
    # l'autre les métadonnées (un .rda peut alimenter les deux slots —
    # déposer le même fichier dans les deux panneaux, sélectionner 1 objet
    # par instance). Contrat docs/contracts/RDATA_IMPORT_CONTRACT.md.
    rdata_counts_rv <- reactiveVal(NULL)
    rdata_meta_rv   <- reactiveVal(NULL)
    counts_rda_obj  <- reactiveVal(NULL)  # objet validé (comptages)
    metadata_rda_obj <- reactiveVal(NULL) # objet validé (métadonnées)

    rdata_picker_server(
      "rdata_picker_bulk_counts",
      file_rv      = rdata_counts_rv,
      commit_fn    = function(obj, obj_name) {
        if (is.data.frame(obj)) obj <- as.matrix(obj)
        counts_rda_obj(obj)
        add_log(sprintf(.tr("✓ Objet .RData sélectionné comme comptages : %s"), obj_name))
      },
      expected     = c("matrix", "dgCMatrix", "dgTMatrix", "data.frame"),
      context      = "import bulk counts (.RData)",
      import_label = "Utiliser comme matrice de comptages",
      tr           = .tr,
      log_fn       = add_log
    )
    rdata_picker_server(
      "rdata_picker_bulk_meta",
      file_rv      = rdata_meta_rv,
      commit_fn    = function(obj, obj_name) {
        metadata_rda_obj(obj)
        add_log(sprintf(.tr("✓ Objet .RData sélectionné comme métadonnées : %s"), obj_name))
      },
      expected     = c("data.frame", "matrix", "dgCMatrix", "dgTMatrix"),
      context      = "import bulk metadata (.RData)",
      import_label = "Utiliser comme métadonnées",
      tr           = .tr,
      log_fn       = add_log
    )

    counts_reactive <- reactive({
      req(input$counts_file)
      tryCatch({
        # Flux .rda/.RData/.rds : l'objet est déjà extrait/validé par le composant
        if (rdata_is_explorable_file(input$counts_file$datapath)) {
          obj <- counts_rda_obj()
          if (is.null(obj)) {
            add_log(.tr("ℹ Aperçu .RData actif : sélectionnez l'objet à utiliser comme comptages."))
            return(NULL)
          }
          if (input$counts_format == "cols") obj <- t(obj)
          df <- as.data.frame(obj)
          add_log(sprintf(.tr("✓ Matrice de counts .RData chargée: %d gènes × %d échantillons"), nrow(df), ncol(df)))
          return(df)
        }
        add_log(.tr("📂 Lecture du fichier de counts..."))
        df <- smart_read(input$counts_file$datapath,
                         input$counts_has_header, input$counts_has_rownames)
        if (input$counts_format == "cols") {
          df <- as.data.frame(t(df))
          add_log(.tr(" ↻ Matrice transposée (gènes étaient en colonnes)"))
        }
        if (nrow(df) == 0 || ncol(df) == 0) {
          stop(errorCondition(.tr("Matrice vide après lecture. Vérifie les options d'en-tête/rownames."), class = "bulk_import_error"))
        } else {
          add_log(sprintf(.tr("✓ Matrice de counts chargée: %d gènes × %d échantillons"), nrow(df), ncol(df)))
        }
        df
      }, error = function(e) {
        err_msg <- e$message
        add_log(sprintf(.tr("⚠️ Erreur lecture counts: %s"), err_msg))
        showNotification(sprintf(.tr("⚠️ Erreur lecture counts: %s"), err_msg), type = "error", duration = 10)
        NULL
      })
    })

    # IMP-B1-B (O26, 2026-10-29) : override manuel de l'APERÇU au-dessus du choix
    # counts_format — pastille, aperçu et logs reflètent l'orientation ACTIVE.
    transposed <- reactiveVal(FALSE)
    active_counts <- reactive({
      df <- counts_reactive()
      if (is.null(df)) return(NULL)
      if (transposed()) as.data.frame(t(df)) else df
    })
    observeEvent(input$toggle_transpose, {
      transposed(!transposed())
      add_log(.tr("↻ Inversion manuelle lignes / colonnes (pastille mise à jour)"))
    })
    output$orientation_badge <- renderUI({
      df <- active_counts()
      req(!is.null(df))
      span(class = "badge bg-info",
           sprintf(.tr("Matrice active : %d gènes (lignes) × %d échantillons (colonnes)"),
                   nrow(df), ncol(df)))
    })

    metadata_file_reactive <- reactive({
      if (is.null(input$metadata_file)) return(NULL)
      tryCatch({
        # Flux .rda/.RData/.rds : objet extrait/validé par le composant
        if (rdata_is_explorable_file(input$metadata_file$datapath)) {
          obj <- metadata_rda_obj()
          if (is.null(obj)) {
            add_log(.tr("ℹ Aperçu .RData actif : sélectionnez l'objet à utiliser comme métadonnées."))
            return(NULL)
          }
          df <- as.data.frame(obj)
          add_log(sprintf(.tr("✓ Métadonnées .RData chargées: %d échantillons × %d variables"), nrow(df), ncol(df)))
          return(df)
        }
        add_log(.tr("📂 Lecture du fichier de métadonnées..."))
        df <- smart_read(input$metadata_file$datapath,
                         input$metadata_has_header, input$metadata_has_rownames)
        add_log(sprintf(.tr("✓ Métadonnées chargées: %d échantillons × %d variables"), nrow(df), ncol(df)))
        df
      }, error = function(e) {
        add_log(sprintf(.tr("⚠️ Erreur lecture métadonnées: %s"), e$message))
        showNotification(sprintf(.tr("Erreur métadonnées: %s"), e$message), type = "warning", duration = 10)
        NULL
      })
    })
    
    effective_metadata <- reactive({ metadata_file_reactive() %||% inferred_metadata() })

    # ── DRIVE LIVE CONTROL (G3) : l'importeur publié pour `import_file` ─────
    # Spec G3 : « reuse the existing bulk import helper ; do not fake the
    # widget ». Le chemin vient d'un SCÉNARIO déjà validé par le watcher
    # (spec S11 : `..` refusé, hors racines refusé, répertoire refusé). Il est
    # lu par `smart_read()` — le MÊME lecteur que le widget — puis assemblé par
    # `assemble_bulk_obj()` — le MÊME assembleur. Aucun `update*()` ne reçoit
    # jamais ce chemin : on CONTOURNE le widget, on ne le falsifie pas (S5).
    #
    # Les options (format, min_counts, project_name) sont lues sur les widgets
    # par `isolate()`. Elles se règlent donc par un `set_inputs` ANTÉRIEUR : un
    # `update*()` part vers le client, et la valeur ne revient côté serveur
    # qu'après un aller-retour. C'est le seul ordre correct.
    #
    # Retourne une LISTE, jamais une exception : le watcher traduit `ok = FALSE`
    # en `invalid` (charge utile déclinée) et une exception en `error` (échec
    # applicatif). Les deux doivent rester distinguables.
    ts_drive_publish_importer(global_data, "import_bulk", function(request) {
      warnings <- character(0)

      counts_df <- tryCatch(smart_read(request$counts_path, TRUE, TRUE),
                            error = function(e) e)
      if (inherits(counts_df, "condition")) {
        return(list(ok = FALSE, status = "invalid",
                    errors = sprintf("counts: %s", conditionMessage(counts_df)),
                    warnings = warnings))
      }
      if (nrow(counts_df) == 0L || ncol(counts_df) == 0L) {
        return(list(ok = FALSE, status = "invalid",
                    errors = "the counts matrix is empty after reading",
                    warnings = warnings))
      }
      # Le widget `counts_format` est honoré, exactement comme `counts_reactive()`.
      if (identical(shiny::isolate(input$counts_format), "cols")) {
        counts_df <- as.data.frame(t(counts_df))
        add_log(.tr(" ↻ Matrice transposée (gènes étaient en colonnes)"))
      }

      meta_df <- NULL
      if (!is.null(request$metadata_path)) {
        meta_df <- tryCatch(smart_read(request$metadata_path, TRUE, TRUE),
                            error = function(e) e)
        if (inherits(meta_df, "condition")) {
          # Les métadonnées sont OPTIONNELLES — l'assembleur retombe sur des
          # métadonnées par défaut — donc un échec ici est un AVERTISSEMENT,
          # jamais un refus de la matrice.
          warnings <- c(warnings, sprintf("metadata ignored: %s",
                                          conditionMessage(meta_df)))
          meta_df <- NULL
        }
      }

      min_counts <- shiny::isolate(input$min_counts) %||% 10
      project    <- shiny::isolate(input$project_name) %||% "Bulk"

      add_log(.tr("🚀 Import piloté par l'agent (import_file)..."))
      bulk_obj <- tryCatch(
        assemble_bulk_obj(counts_df, meta_df, min_counts, project),
        error = function(e) e)
      if (inherits(bulk_obj, "condition")) {
        return(list(ok = FALSE, status = "error",
                    errors = sprintf("assembly: %s", conditionMessage(bulk_obj)),
                    warnings = warnings))
      }

      global_data$bulk_obj <- bulk_obj
      global_data$bulk_obj_epoch <- (global_data$bulk_obj_epoch %||% 0L) + 1L  # purge résultats partagés (jeu remplacé)
      .publish_bulk_business_state(global_data$bulk_obj)
      temp_data$is_loaded  <- TRUE
      .register_multi_dataset(global_data$bulk_obj)
      .warn_if_transformed_bulk(global_data$bulk_obj)  # O16 : bannière TPM/FPKM avant analyse
      .dataset_health_report(global_data$bulk_obj)  # N5 dataset-doctor : rapport unifié (warn, jamais bloquant — AC2.4)
      add_log(sprintf(.tr("✅ Import (drive) réussi : %d gènes × %d échantillons"), nrow(bulk_obj$counts),
                    ncol(bulk_obj$counts)))
      showNotification(sprintf(.tr("✅ Import piloté réussi : %d échantillons, %d gènes"), ncol(bulk_obj$counts),
                             nrow(bulk_obj$counts)),
                       type = "message", duration = 5)

      list(ok = TRUE, status = "applied", errors = character(0),
           warnings = warnings)
    })

    # ── PoC « DATASETS DÉCOUVERTS » (fiche §3.3, jalon P1) ─────────────────
    # Scan À LA DEMANDE (bouton) — JAMAIS au montage (AC2/§5) : rien de ce
    # bloc ne s'exécute à l'init. « Charger » réutilise l'importeur bulk
    # PUBLIÉ ci-dessus pour le canal drive (ts_drive_importer_of,
    # drive_allowlist.R:1945) — ZÉRO nouveau chemin de chargement ; l'état
    # aboutit dans global_data$bulk_obj exactement comme un import manuel
    # (règle « deux voies, un dépôt »). Double garde AC3 : le bouton est
    # désactivé côté UI (.bulk_datasets_table_rows) ET le serveur refuse tout
    # statut ≠ valid, même si l'input est forcé.
    ds_scan_rv <- shiny::reactiveVal(NULL)
    ds_dir_rv <- shiny::reactiveVal(NULL)
    ds_seen_ids <- shiny::reactiveVal(character(0))

    .charger_dataset <- function(id) {
      entry <- shiny::isolate(ds_scan_rv())[[id]]
      if (is.null(entry)) return(invisible(list(ok = FALSE, status = "unknown")))
      if (!identical(entry$status, "valid")) {
        raison <- if (is.null(entry$raison) || is.na(entry$raison)) "?" else entry$raison
        msg <- sprintf(.tr("Refusé : dataset « %s » non valide (raison : %s)."), id, raison)
        add_log(paste("⛔", msg))
        showNotification(msg, type = "warning", duration = 8)
        # MULTI-SELECTOR (2026-11-13) : le retour RENSEIGNE le lot (statut
        # exploitable par le handler btn_load_selected) — les appelants
        # unitaires ignorent la valeur, zéro changement de comportement.
        return(invisible(list(ok = FALSE, status = "refused")))
      }
      if (exists("ts_is_generic_omics_drop", mode = "function") &&
          isTRUE(ts_is_generic_omics_drop(entry$paths$dir))) {
        add_log(paste0("\U0001f4c2 ", sprintf(.tr("Chargement du bundle omics g\u00e9n\u00e9rique \u00ab %s \u00bb..."), id)))
        bulk_obj <- tryCatch(ts_read_generic_omics_bundle(entry$paths$dir), error = function(e) e)
        if (inherits(bulk_obj, "condition")) {
          err_msg <- conditionMessage(bulk_obj)
          showNotification(sprintf(.tr("Erreur chargement dataset : %s"), err_msg),
                           type = "error", duration = 10)
          return(invisible(list(ok = FALSE, status = "error",
                                errors = err_msg, warnings = character(0))))
        }
        global_data$bulk_obj <- bulk_obj
        global_data$bulk_obj_epoch <- (global_data$bulk_obj_epoch %||% 0L) + 1L
        .publish_bulk_business_state(global_data$bulk_obj)
        temp_data$is_loaded <- TRUE
        .register_multi_dataset(global_data$bulk_obj)
        .dataset_health_report(global_data$bulk_obj)
        add_log(sprintf(.tr("\u2713 Bundle omics (%s) charg\u00e9 : %d entit\u00e9s \u00d7 %d \u00e9chantillons"),
                        bulk_obj$modality, nrow(bulk_obj$counts), ncol(bulk_obj$counts)))
        showNotification(sprintf(.tr("\u2713 Dataset \u00ab %s \u00bb charg\u00e9."), id),
                         type = "message", duration = 5)
        return(invisible(list(ok = TRUE, status = "applied",
                              errors = character(0), warnings = character(0))))
      }
      imp <- ts_drive_importer_of(global_data, "import_bulk")
      if (is.null(imp)) {
        showNotification(.tr("Importeur bulk indisponible — relancez l'application."),
                         type = "error", duration = 10)
        return(invisible(list(ok = FALSE, status = "no_importer")))
      }
      add_log(paste0("📂 ", sprintf(.tr("Chargement du dataset « %s » depuis le répertoire..."), id)))
      res <- tryCatch(
        imp(list(counts_path = entry$paths$matrix,
                 metadata_path = entry$paths$samplesheet)),
        error = function(e) list(ok = FALSE, status = "error",
                                 errors = conditionMessage(e),
                                 warnings = character(0)))
      if (isTRUE(res$ok)) {
        showNotification(sprintf(.tr("✓ Dataset « %s » chargé."), id),
                         type = "message", duration = 5)
      } else {
        showNotification(sprintf(.tr("Erreur chargement dataset : %s"),
                                 paste(unlist(res$errors), collapse = " ; ")),
                         type = "error", duration = 10)
      }
      invisible(res)
    }

    if (exists("dataset_dirs_options_server", mode = "function")) {
      dataset_dirs_options_server(input, output, session, modality = "bulk",
                                  language = reactive(global_data$language))
    }

    observeEvent(input$btn_scan_datasets_main, {
      if (requireNamespace("shinyjs", quietly = TRUE)) {
        shinyjs::click("btn_scan_datasets")
      }
    }, ignoreInit = TRUE)

    observeEvent(input$btn_load_demo, {
      e_demo <- new.env(parent = globalenv())
      dl_path <- if (exists(".sc_project_root", mode = "function")) file.path(.sc_project_root(), "tools", "pkg_skeleton", "R", "demo_loader.R") else "tools/pkg_skeleton/R/demo_loader.R"
      sys.source(dl_path, envir = e_demo)
      demo <- tryCatch(e_demo$load_biomentat_demo("bulk"), error = function(e) e)
      if (inherits(demo, "condition")) {
        showNotification(sprintf(.tr("Erreur: %s"), conditionMessage(demo)), type = "error", duration = 8)
        return(invisible(NULL))
      }
      min_c <- shiny::isolate(input$min_counts) %||% 10
      bulk_obj <- tryCatch(
        assemble_bulk_obj(demo$counts, demo$metadata, min_c, "Bulk_Demo"),
        error = function(e) e
      )
      if (inherits(bulk_obj, "condition")) {
        showNotification(sprintf(.tr("Erreur: %s"), conditionMessage(bulk_obj)), type = "error", duration = 8)
        return(invisible(NULL))
      }
      global_data$bulk_obj <- bulk_obj
      global_data$bulk_obj_epoch <- (global_data$bulk_obj_epoch %||% 0L) + 1L
      .publish_bulk_business_state(global_data$bulk_obj)
      temp_data$is_loaded <- TRUE
      .register_multi_dataset(global_data$bulk_obj)
      .dataset_health_report(global_data$bulk_obj)
      add_log(sprintf(.tr("\u2705 D\u00e9mo Bulk charg\u00e9e : %d g\u00e8nes \u00d7 %d \u00e9chantillons"),
                      nrow(bulk_obj$counts), ncol(bulk_obj$counts)))
      showNotification(
        sprintf(.tr("\u2705 D\u00e9mo Bulk charg\u00e9e : %d g\u00e8nes \u00d7 %d \u00e9chantillons"),
                nrow(bulk_obj$counts), ncol(bulk_obj$counts)),
        type = "message", duration = 5
      )
    })

    # Auto-scan lazy (une seule fois à l'ouverture de l'onglet Import) ; le bouton
    # btn_scan_datasets sert ensuite de bouton Actualiser (Refresh).
    ds_auto_scanned <- FALSE
    .run_dataset_scan <- function(silent = FALSE) {
      bulk_dir <- tryCatch(
        if (exists("ts_datasets_dirs", mode = "function")) {
          ts_datasets_dirs(modality = "bulk")
        } else {
          ts_datasets_dir(modality = "bulk")
        },
        error = function(e) e
      )
      if (inherits(bulk_dir, "condition")) {
        if (!isTRUE(silent)) {
          showNotification(sprintf(.tr("Erreur scan du répertoire : %s"),
                                   conditionMessage(bulk_dir)),
                           type = "error", duration = 10)
        }
        return(invisible(FALSE))
      }
      res <- tryCatch(ts_dataset_dir_scan(datasets_dir = bulk_dir, allow_loose = TRUE), error = function(e) e)
      if (inherits(res, "condition")) {
        if (!isTRUE(silent)) {
          showNotification(sprintf(.tr("Erreur scan du répertoire : %s"),
                                   conditionMessage(res)),
                           type = "error", duration = 10)
        }
        return(invisible(FALSE))
      }
      ds_dir_rv(paste(bulk_dir, collapse = " ; "))
      ds_scan_rv(res)
      # Observateurs « Charger » par dataset (motif lapply + observeEvent
      # dynamique, mod_sc_communication.R:756-760) : les ids ne sont connus
      # qu'APRÈS le scan — le registre ds_seen_ids crée chaque observateur
      # UNE seule fois (re-scan idempotent, pas d'accumulation).
      new_ids <- setdiff(names(res), shiny::isolate(ds_seen_ids()))
      lapply(new_ids, function(id) {
        local({
          idd <- id
          observeEvent(input[[paste0("btn_load_ds_", idd)]], .charger_dataset(idd))
        })
      })
      ds_seen_ids(c(shiny::isolate(ds_seen_ids()), new_ids))
      if (!isTRUE(silent) || length(res) > 0L) {
        add_log(sprintf(.tr("Scan du répertoire des datasets : %d dataset(s)."), length(res)))
      }
      invisible(TRUE)
    }

    observeEvent(input$btn_scan_datasets, {
      .run_dataset_scan(silent = FALSE)
    })

    # ── MULTI-SELECTOR : chargement par LOT des datasets cochés (2026-11-13)
    # Un SEUL observeEvent statique (pas d'observateur dynamique : les ids
    # sont lus au clic). Chaque dataset coché passe par le chemin unitaire
    # EXISTANT (.charger_dataset -> importeur publié — zéro nouveau chemin)
    # puis est enregistré au registre bulk_multi : producer "import" (tag du
    # vocabulaire gelé), label = id de scan (manifest dataset_id),
    # overwrite = TRUE comme « Save current state » (mod_bulk_datasets.R:88-90)
    # — re-batch idempotent au lieu d'un refus duplicate_label. Le moteur est
    # PUR : c'est l'appelant qui assigne global_data$bulk_datasets
    # (bulk_multi.R:7-9). Jeu actif = dernier chargé (conséquence naturelle de
    # global_data$bulk_obj écrasé par l'importeur à chaque passage).
    # Isolation : UN échec (refus serveur, erreur d'import, capacity_exceeded)
    # ne stoppe JAMAIS le lot (motif isolation du scan, dataset_directory.R §5)
    # — chaque échec est collecté puis récapitulé honnêtement au bilan.
    observeEvent(input$btn_load_selected, {
      sc <- shiny::isolate(ds_scan_rv())
      if (is.null(sc) || length(sc) == 0L) return()
      ids <- names(sc)
      sel <- ids[vapply(ids, function(id) isTRUE(input[[paste0("chk_ds_", id)]]),
                        logical(1))]
      if (length(sel) == 0L) {
        showNotification(.tr("Aucun dataset sélectionné — cochez au moins une case."),
                         type = "warning", duration = 6)
        return()
      }
      n_tot <- length(sel)
      n_ok <- 0L
      failures <- character(0)
      for (i in seq_along(sel)) {
        id <- sel[[i]]
        res <- .charger_dataset(id)
        if (!isTRUE(res$ok)) {
          raison <- if (length(res$errors) > 0L) paste(unlist(res$errors), collapse = " ; ")
                    else if (!is.null(res$status)) as.character(res$status)
                    else "erreur"
          failures <- c(failures, sprintf("%s (%s)", id, raison))
          next
        }
        new_ds <- tryCatch(
          bulk_multi_register(global_data$bulk_datasets, id, global_data$bulk_obj,
                              producer = "import", overwrite = TRUE),
          bulk_multi_error = function(e) e)
        if (inherits(new_ds, "bulk_multi_error")) {
          failures <- c(failures, sprintf("%s (%s)", id, new_ds$message))
          next
        }
        global_data$bulk_datasets <- new_ds
        n_ok <- n_ok + 1L
        showNotification(sprintf(.tr("✓ Dataset « %s » chargé (%d/%d)."), id, i, n_tot),
                         type = "message", duration = 5)
      }
      bilan <- sprintf(.tr("%d/%d dataset(s) chargé(s) et enregistré(s) pour la comparaison multi-jeux"),
                       n_ok, n_tot)
      if (length(failures) > 0L) {
        bilan <- paste(bilan, sprintf(.tr("— échecs : %s"),
                                      paste(failures, collapse = ", ")))
        showNotification(bilan, type = "warning", duration = 10)
        add_log(paste("⚠️", bilan))
      } else {
        showNotification(bilan, type = "message", duration = 6)
        add_log(paste("📦", bilan))
      }
    })

    # État du bouton de lot : désactivé tant qu'aucune case n'est cochée,
    # libellé « Charger la sélection (N) » reflétant le compte — motif shinyjs
    # existant (observe + toggleState/html, bloc btn_load ci-dessus).
    observe({
      sc <- ds_scan_rv()
      ids <- if (is.null(sc)) character(0) else names(sc)
      n_sel <- if (length(ids) > 0L) {
        sum(vapply(ids, function(id) isTRUE(input[[paste0("chk_ds_", id)]]),
                   logical(1)))
      } else {
        0L
      }
      shinyjs::toggleState("btn_load_selected", condition = n_sel > 0L)
      shinyjs::html("btn_load_selected",
                    html = if (n_sel > 0L) sprintf(.tr("Charger la sélection (%d)"), n_sel)
                    else .tr("Charger la sélection"))
    })

    output$datasets_dir_txt <- renderUI({
      d <- ds_dir_rv()
      if (is.null(d)) return(NULL)
      tags$span(class = "text-muted small",
                sprintf(.tr("Répertoire : %s"), d))
    })

    output$datasets_table_ui <- renderUI({
      if (!ds_auto_scanned && is.null(shiny::isolate(ds_scan_rv()))) {
        ds_auto_scanned <<- TRUE
        shiny::isolate(.run_dataset_scan(silent = TRUE))
      }
      sc <- ds_scan_rv()
      if (is.null(sc)) return(NULL)
      if (length(sc) == 0L) {
        return(tags$div(class = "text-muted",
                        .tr("Aucun dataset découvert — cliquez sur « Scanner le répertoire ».")))
      }
      sc <- .filter_scanned_datasets(sc, input$ds_filter_query, input$ds_filter_valid_only, include_format = FALSE)
      if (length(sc) == 0L) {
        return(tags$div(class = "text-muted", .tr("Aucun dataset ne correspond au filtre.")))
      }
      rows <- .bulk_datasets_table_rows(sc, ns, .tr)
      shiny::tags$table(
        class = "table table-sm table-hover align-middle mb-0 ts-ds-table",
        shiny::tags$thead(shiny::tags$tr(
          shiny::tags$th(class = "ts-ds-col-chk", ""),
          shiny::tags$th("Dataset"),
          shiny::tags$th(class = "ts-ds-col-status", .tr("Statut")),
          shiny::tags$th(class = "ts-ds-col-action", "")
        )),
        shiny::tags$tbody(lapply(rows, function(r) r$row))
      )
    })

    # N5 dataset-doctor (2026-11-03) : rendu du rapport de santé unifié —
    # bloc additif warn-only à côté de la table « Datasets découverts ».
    # NULL tant qu'aucun rapport n'existe et sur un rapport propre (pas de bruit).
    output$dataset_health_ui <- renderUI({
      .dataset_health_html(ds_health_rv(), tr = .tr)
    })

    observe({
      shinyjs::toggleState("btn_infer_preview", condition = is.null(metadata_file_reactive()))
      shinyjs::toggleState("btn_infer_apply",   condition = is.null(metadata_file_reactive()))
    })
    
    observeEvent(input$btn_infer_preview, {
      req(counts_reactive())
      preview <- tryCatch(
        preview_metadata_split(colnames(counts_reactive()), delimiter = input$infer_delimiter),
        error = function(e) {
          showNotification(sprintf(.tr("Erreur découpage: %s"), conditionMessage(e)), type = "error", duration = 8)
          NULL
        })
      infer_preview_rv(preview)
    })
    
    output$infer_preview_ui <- renderUI({
      preview <- infer_preview_rv()
      if (is.null(preview)) return(NULL)
      seg_mat <- do.call(rbind, lapply(preview$segments, function(s) {
        length(s) <- max(preview$n_seg); s }))
      rownames(seg_mat) <- NULL
      tagList(
        div(class = if (preview$n_seg_consistent) "alert alert-success" else "alert alert-warning",
            style = "font-size:0.78em;padding:6px;margin-top:6px;",
            if (preview$n_seg_consistent) {
              sprintf(.tr("✓ Découpage cohérent : %d segment(s) par échantillon."), preview$n_seg[1])
            } else {
              sprintf(.tr("⚠️ Nombre de segments incohérent (min=%d, max=%d)."),
                      min(preview$n_seg), max(preview$n_seg))
            }),
        renderTable(as.data.frame(seg_mat, stringsAsFactors = FALSE))()
      )
    })
    
    output$infer_colnames_ui <- renderUI({
      preview <- infer_preview_rv()
      req(preview)
      n_seg <- if (preview$n_seg_consistent) preview$n_seg[1] else min(preview$n_seg)
      default_names <- if (n_seg == 2) c("condition", "replicate") else paste0("segment_", seq_len(n_seg))
      tagList(
        h6(.tr("Nom de chaque colonne:"), style = "font-size:0.82em;font-weight:bold;margin-top:8px;"),
        lapply(seq_len(n_seg), function(i) {
          textInput(ns(paste0("seg_name_", i)), NULL, value = default_names[i],
                    placeholder = paste("Segment", i), width = "100%")
        })
      )
    })
    
    observeEvent(input$btn_infer_apply, {
      req(counts_reactive(), infer_preview_rv())
      samples <- colnames(counts_reactive())
      preview <- infer_preview_rv()
      n_seg   <- if (preview$n_seg_consistent) preview$n_seg[1] else min(preview$n_seg)
      col_names <- vapply(seq_len(n_seg), function(i) {
        v <- input[[paste0("seg_name_", i)]]
        if (is.null(v) || !nzchar(trimws(v))) paste0("segment_", i) else trimws(v)
      }, character(1))
      if (length(unique(col_names)) != length(col_names)) {
        showNotification(.tr("⚠️ Les noms de colonnes doivent être uniques."), type = "warning", duration = 6)
        return()
      }
      result <- withCallingHandlers(
        tryCatch(
          infer_metadata_from_names(samples, delimiter = input$infer_delimiter, col_names = col_names),
          error = function(e) {
            showNotification(sprintf(.tr("Erreur: %s"), conditionMessage(e)), type = "error", duration = 8); NULL
          }),
        warning = function(w) {
          showNotification(paste("⚠️", conditionMessage(w)), type = "warning", duration = 8)
          invokeRestart("muffleWarning")
        })
      req(result)
      inferred_metadata(result)
      add_log(sprintf(.tr("✓ Métadonnées inférées: %s"), paste(col_names, collapse = ", ")))
      showNotification(.tr("✓ Métadonnées inférées appliquées."), type = "message", duration = 5)
    })
    
    observeEvent(input$counts_file, {
      infer_preview_rv(NULL); inferred_metadata(NULL); temp_data$is_loaded <- FALSE
      # .rda/.RData/.rds : transfert au composant "Inspect & Select" (ou reset)
      f <- input$counts_file
      if (is.null(f) || !rdata_is_explorable_file(f$datapath)) {
        rdata_counts_rv(NULL); counts_rda_obj(NULL)
      } else {
        counts_rda_obj(NULL)
        rdata_counts_rv(list(datapath = f$datapath, name = f$name, size = f$size))
      }
    })
    observeEvent(input$metadata_file, {
      temp_data$is_loaded <- FALSE
      # .rda/.RData/.rds : transfert au composant "Inspect & Select" (ou reset)
      f <- input$metadata_file
      if (is.null(f) || !rdata_is_explorable_file(f$datapath)) {
        rdata_meta_rv(NULL); metadata_rda_obj(NULL)
      } else {
        metadata_rda_obj(NULL)
        rdata_meta_rv(list(datapath = f$datapath, name = f$name, size = f$size))
      }
    })
    
    output$detected_gene_id_banner <- renderUI({
      df <- counts_reactive(); req(df)
      detected <- tryCatch(detect_gene_id_type(rownames(df)), error = function(e) "unknown")
      if (detected %in% c("symbol", "unknown")) return(NULL)
      label <- switch(detected, ensembl = "Ensembl Gene ID", entrez = "Entrez ID",
                      affy_probe = "Probe Affymetrix", detected)
      div(class = "alert alert-light",
          style = "font-size:0.78em;border-left:3px solid #F39C12;margin-top:6px;",
          bsicons::bs_icon("lightbulb"),
          sprintf(.tr(" Identifiants détectés : %s. Convertissez-les via "), label),
          tags$strong("'0. Mapping IDs'"), .tr(" dans le module d'analyse RNA Bulk."))
    })
    
    output$counts_preview <- renderTable({
      df <- active_counts(); if (is.null(df)) return(NULL)
      head(df[, 1:min(5, ncol(df)), drop = FALSE], 10)
    }, rownames = TRUE)
    
    output$metadata_preview <- renderTable({
      df <- effective_metadata(); if (is.null(df)) return(NULL); head(df, 10)
    }, rownames = TRUE)
    
    # =========================================================================
    # MODE PER_SAMPLE — nouveau
    # =========================================================================
    
    # ── Parse all uploaded files reactively ───────────────────────────────
    ps_raw <- reactive({
      req(identical(input$bulk_import_mode, "per_sample"))
      files <- input$ps_files
      req(files)
      
      lapply(seq_len(nrow(files)), function(i) {
        df <- tryCatch(
          .read_per_sample_file(files$datapath[i], files$name[i]),
          error = function(e) NULL
        )
        s_id <- .infer_sample_id(files$name[i])
        salmon_check <- if (!is.null(df) &&
                            all(c("Name", "Length", "EffectiveLength", "TPM", "NumReads") %in% names(df)) &&
                            exists("ts_validate_salmon_quant", mode = "function")) {
          tryCatch(
            ts_validate_salmon_quant(df, sample_id = s_id),
            error = function(e) NULL
          )
        } else {
          NULL
        }
        list(
          file_index   = i,
          filename     = files$name[i],
          datapath     = files$datapath[i],
          df           = df,
          sample_id    = s_id,
          salmon_check = salmon_check,
          detection    = if (!is.null(df)) .detect_columns_per_sample(df) else list(
            gene_candidates = character(0), count_candidates = character(0),
            auto_gene = NA_character_, auto_count = NA_character_)
        )
      })
    })
    
    # ── Dynamic UI for ambiguous column resolution ─────────────────────────
    output$ps_resolve_ui <- renderUI({
      req(identical(input$bulk_import_mode, "per_sample"))
      parsed <- ps_raw()
      
      blocks <- lapply(parsed, function(x) {
        need_gene  <- is.na(x$detection$auto_gene)  || length(x$detection$gene_candidates)  > 1
        need_count <- is.na(x$detection$auto_count) || length(x$detection$count_candidates) > 1
        
        if (!need_gene && !need_count) return(NULL)
        
        wellPanel(
          tags$strong(x$filename),
          if (need_gene && length(x$detection$gene_candidates) > 0) {
            selectInput(
              ns(paste0("ps_gene_col_", x$file_index)),
              .tr("Colonne Gene ID"),
              choices  = x$detection$gene_candidates,
              selected = x$detection$auto_gene %||% x$detection$gene_candidates[1]
            )
          },
          if (need_count && length(x$detection$count_candidates) > 0) {
            selectInput(
              ns(paste0("ps_count_col_", x$file_index)),
              .tr("Colonne Count"),
              choices  = x$detection$count_candidates,
              selected = x$detection$auto_count %||% x$detection$count_candidates[1]
            )
          }
        )
      })
      
      do.call(tagList, Filter(Negate(is.null), blocks))
    })
    
    # ── Preview table (one row per file) ───────────────────────────────────
    ps_preview <- reactive({
      req(identical(input$bulk_import_mode, "per_sample"))
      parsed <- ps_raw()

      # P0 (mesuré 2026-10-21, GSE52778) : « un dossier = un échantillon »
      # donne N fichiers de MÊME basename (`counts.tsv`), car `fileInput` ne
      # transmet jamais le dossier parent. Sans cette unicité, la garde
      # `anyDuplicated(metadata$sample_id)` refusait l'import sans recours.
      ids <- .unique_sample_ids(vapply(parsed, function(x) x$sample_id,
                                       character(1)))

      rows <- lapply(seq_along(parsed), function(i) {
        x <- parsed[[i]]
        gene_col  <- input[[paste0("ps_gene_col_",  x$file_index)]] %||% x$detection$auto_gene
        count_col <- input[[paste0("ps_count_col_", x$file_index)]] %||% x$detection$auto_count
        
        status <- if (is.null(x$df))               .tr("Erreur de lecture")
        else if (!is.null(x$salmon_check) && !isTRUE(x$salmon_check$ok))
                                          paste0("Salmon: ", x$salmon_check$errors[1L])
        else if (is.na(gene_col))         .tr("Gene column non résolue")
        else if (is.na(count_col))        .tr("Count column non résolue")
        else if (!is.null(x$salmon_check) && length(x$salmon_check$warnings) > 0L)
                                          sprintf("OK (%d warn)", length(x$salmon_check$warnings))
        else                               "OK"
        
        id_type <- if (!is.null(x$df) && !is.na(gene_col) && gene_col %in% names(x$df))
          tryCatch(detect_gene_id_type(x$df[[gene_col]]), error = function(e) "mixed/unknown")
        else "mixed/unknown"
        
        data.frame(
          filename       = x$filename,
          sample_id      = ids[[i]],
          gene_id_column = gene_col  %||% NA_character_,
          count_column   = count_col %||% NA_character_,
          id_type        = id_type,
          status         = status,
          stringsAsFactors = FALSE, check.names = FALSE
        )
      })
      
      prev <- dplyr::bind_rows(rows)
      rv_ps$preview <- prev
      prev
    })
    
    output$ps_preview_table <- DT::renderDT({
      req(identical(input$bulk_import_mode, "per_sample"))
      ts_datatable(
        ps_preview(),
        page_length = 8,
        buttons = FALSE,
        dom = "tip",
        filter = "none"
      )
    })
    
    # ── Optional metadata upload (per_sample) ─────────────────────────────
    # Aligned by ROW ORDER, deliberately: in this mode the basenames are not
    # unique (16 x `counts.tsv`), so no column of the uploaded file can
    # identify a row reliably. The preview table shows filename ↔ sample_id
    # side by side, which is the verification step. A row-count mismatch is
    # reported in the banner and the file is IGNORED (never partially applied).
    ps_metadata_upload <- reactive({
      req(identical(input$bulk_import_mode, "per_sample"))
      f <- input$ps_metadata_file
      if (is.null(f)) return(NULL)
      tryCatch({
        df <- smart_read(f$datapath, TRUE, FALSE)
        df <- as.data.frame(df, check.names = FALSE, stringsAsFactors = FALSE)
        names(df) <- trimws(names(df))
        df
      }, error = function(e) {
        showNotification(sprintf(.tr("Métadonnées illisibles : %s"), conditionMessage(e)),
                         type = "error", duration = 8)
        NULL
      })
    })
    
    # Which uploaded column is the biological condition? EXPLICIT, never
    # guessed: on GSE52778 the condition is named `treatment` while
    # `cell_line` is a blocking factor — a "pick the column with repeated
    # levels" heuristic would have selected `cell_line` and silently produced
    # a paired design with the wrong factor. Defaults to `condition` when the
    # file already uses that name, otherwise nothing is chosen.
    output$ps_meta_condition_ui <- renderUI({
      up <- ps_metadata_upload()
      if (is.null(up)) return(NULL)
      ch  <- names(up)
      sel <- if ("condition" %in% ch) "condition" else ""
      selectInput(ns("ps_meta_condition_col"), .tr("Colonne de condition (métadonnées)"),
                  choices = c(setNames("", .tr("— choisir —")), stats::setNames(ch, ch)),
                  selected = sel)
    })
    
    # ── Auto-generate editable metadata whenever preview changes ──────────
    observe({
      req(identical(input$bulk_import_mode, "per_sample"))
      prev <- ps_preview()
      req(nrow(prev) > 0)
      
      new_md <- data.frame(
        sample_id = prev$sample_id,
        filename  = prev$filename,
        condition = vapply(prev$filename, .infer_condition, character(1)),
        batch     = NA_character_,
        stringsAsFactors = FALSE, check.names = FALSE
      )
      
      # Preserve existing manual edits. ⚠️ P0 MESURÉ 2026-10-21 : la
      # préservation se faisait par `match(filename)`, or `match()` rend le
      # MÊME index pour N fichiers homonymes (`counts.tsv` × 16) ⇒ une édition
      # de la ligne 1 était recopiée sur les 16 lignes (mesuré :
      # unique(sample_id) restait à 1 après édition, la valeur de la ligne 1
      # écrasant les 15 autres). L'ordre des fichiers est stable pour un
      # `fileInput` donné : quand la SÉLECTION est identique, on préserve par
      # RANG, ce qui est la seule clé qui distingue deux lignes homonymes.
      old <- rv_ps$metadata
      if (!is.null(old) && nrow(old) == nrow(new_md) &&
          identical(old$filename, new_md$filename)) {
        new_md$sample_id <- old$sample_id
        new_md$condition <- old$condition
        new_md$batch     <- old$batch
      } else if (!is.null(old) && nrow(old)) {
        # Sélection différente : on ne rapproche que les noms de fichiers qui
        # identifient UNE ligne (jamais les homonymes).
        idx  <- match(new_md$filename, old$filename)
        keep <- !is.na(idx) & !duplicated(old$filename) &
                  !duplicated(new_md$filename)
        new_md$sample_id[keep] <- old$sample_id[idx[keep]]
        new_md$condition[keep] <- old$condition[idx[keep]]
        new_md$batch[keep]     <- old$batch[idx[keep]]
      }
      
      # Uploaded metadata, when present, is AUTHORITATIVE: it replaces both the
      # filename inference and the preserved edits (the user just supplied it).
      # A row-count mismatch is NOT partially applied — the file is ignored and
      # the banner says so; silently pairing 16 rows with 12 would be worse
      # than refusing.
      up <- ps_metadata_upload()
      if (!is.null(up) && nrow(up) == nrow(new_md)) {
        for (cc in setdiff(names(up), c("filename", "condition"))) {
          new_md[[cc]] <- up[[cc]]
        }
        new_md$filename <- prev$filename          # jamais écrasé par l'upload
        cond_col <- input$ps_meta_condition_col
        # Fallback: a file that already names the column `condition` needs no
        # choice. It is written HERE rather than relying on the widget echoing
        # its default, because the observer can run before the browser sends
        # that input back (measured in testServer: `cond_col` was NULL on the
        # first flush and the condition silently stayed NA).
        if ((is.null(cond_col) || !nzchar(cond_col)) && "condition" %in% names(up)) {
          cond_col <- "condition"
        }
        if (!is.null(cond_col) && nzchar(cond_col) && cond_col %in% names(up)) {
          new_md$condition <- as.character(up[[cond_col]])
        }
        new_md$sample_id <- .unique_sample_ids(new_md$sample_id)
      }
      
      rv_ps$metadata <- new_md
    })
    
    output$ps_metadata_dt <- DT::renderDT({
      req(rv_ps$metadata)
      ts_datatable(
        rv_ps$metadata,
        editable = TRUE,
        page_length = 8,
        buttons = FALSE,
        filter = "none"
      )
    })
    
    observeEvent(input$ps_metadata_dt_cell_edit, {
      info <- input$ps_metadata_dt_cell_edit
      x <- rv_ps$metadata; req(x)
      x[info$row, info$col + 1L] <- info$value   # DT éditable 0-indexé côté JS
      rv_ps$metadata <- x
    })
    
    # ── Status / warnings banner ───────────────────────────────────────────
    output$ps_status_banner <- renderUI({
      req(identical(input$bulk_import_mode, "per_sample"))
      msgs <- character(0)
      
      prev <- rv_ps$preview
      if (!is.null(prev) && nrow(prev)) {
        bad_files <- prev$filename[prev$status != "OK" &
                                     !grepl("^OK", prev$status)]
        if (length(bad_files))
          msgs <- c(msgs, sprintf(.tr("Fichiers rejetés: %s"), paste(bad_files, collapse = ", ")))

        # P0 (mesuré 2026-10-21) : le renommage silencieux serait un changement
        # de PROVENANCE. La bannière est persistante (contrairement au toast de
        # la garde d'import), donc l'utilisateur voit toujours pourquoi ses
        # sample_id ne sont pas les noms de fichiers qu'il a choisis.
        dup_names <- unique(prev$filename[duplicated(prev$filename)])
        if (length(dup_names)) {
          msgs <- c(msgs, sprintf(
            .tr("%d fichiers portent le même nom (%s) : sample_id suffixés (_1, _2, …). Éditez les colonnes sample_id et condition avant de charger."),
            sum(prev$filename %in% dup_names), paste(dup_names, collapse = ", ")))
        }
        
        id_types <- unique(prev$id_type[!is.na(prev$id_type) & prev$id_type != "mixed/unknown"])
        if (length(id_types) > 1)
          msgs <- c(msgs, sprintf(.tr("Types d'identifiants mixtes: %s"), paste(id_types, collapse = ", ")))
      }
      
      md <- rv_ps$metadata
      if (!is.null(md) && nrow(md)) {
        cond <- as.character(md$condition)
        cond <- cond[!is.na(cond) & nzchar(trimws(cond))]
        tab  <- table(cond)
        if (length(tab) < 2)
          msgs <- c(msgs, .tr("1 seule condition : QC/PCA actifs, DE/pathway désactivés."))
        else if (any(tab < 2))
          msgs <- c(msgs, .tr("Au moins 1 groupe avec < 2 réplicats : DE/pathway désactivés."))
        if (!is.null(prev) && nrow(prev) > 0) {
          n_entrez <- sum(prev$id_type == "Entrez", na.rm = TRUE)
          if (n_entrez > 0)
            msgs <- c(msgs, sprintf(.tr("%d fichier(s) avec IDs Entrez — conversion possible via '0. Mapping IDs'."),
                                    n_entrez))
        }
      }
      
      if (!length(msgs)) return(NULL)
      div(class = "alert alert-warning", style = "font-size:0.82em;margin-top:6px;",
          lapply(msgs, tags$p))
    })
    
    # =========================================================================
    # BOUTON PERSISTANT : readiness_banner + btn_load
    # =========================================================================
    
    output$readiness_banner <- renderUI({
      if (identical(input$bulk_import_mode %||% "merged_matrix", "merged_matrix")) {
        counts_ok <- !is.null(counts_reactive())
        meta_ok   <- !is.null(effective_metadata())
        div(style = "font-size:0.8em;",
            if (counts_ok) span(.tr("✅ Counts chargés"),     style = "color:#18BC9C;font-weight:bold;")
            else           span(.tr("⚪ Counts manquants"),    style = "color:#999;"),
            " · ",
            if (meta_ok) span(.tr("✅ Métadonnées prêtes"),   style = "color:#18BC9C;font-weight:bold;")
            else         span(.tr("⚪ Métadonnées (optionnel)"), style = "color:#999;"))
      } else {
        files <- input$ps_files
        prev  <- rv_ps$preview
        n_ok  <- if (!is.null(prev)) sum(grepl("^OK", prev$status)) else 0
        n_tot <- if (!is.null(prev)) nrow(prev) else 0
        
        # Uploaded metadata: say WHICH source produced the table, and refuse to
        # call a row-count mismatch "ready" (the file is ignored in that case).
        up <- ps_metadata_upload()
        meta_lbl <- if (is.null(rv_ps$metadata)) {
          .tr("⚪ Métadonnées")
        } else if (is.null(up)) {
          .tr("✅ Métadonnées prêtes")
        } else if (nrow(up) == n_tot) {
          sprintf(.tr("✅ Métadonnées fichier (%d lignes, par ordre)"), nrow(up))
        } else {
          sprintf(.tr("⚠️ Métadonnées ignorées : %d ligne(s) ≠ %d fichier(s)"), nrow(up), n_tot)
        }
        
        div(style = "font-size:0.8em;",
            if (!is.null(files)) span(sprintf(.tr("✅ %d/%d fichiers OK"), n_ok, n_tot),
                                      style = "color:#18BC9C;font-weight:bold;")
            else span(.tr("⚪ Aucun fichier"),       style = "color:#999;"),
            " · ",
            if (!is.null(rv_ps$metadata)) span(meta_lbl, style = "color:#18BC9C;font-weight:bold;")
            else                          span(meta_lbl, style = "color:#999;"))
      }
    })
    
    observe({
      ready <- if (identical(input$bulk_import_mode %||% "merged_matrix", "merged_matrix")) {
        !is.null(counts_reactive())
      } else {
        !is.null(input$ps_files) && !is.null(rv_ps$metadata) && nrow(rv_ps$metadata) > 0
      }
      shinyjs::toggleState("btn_load", condition = ready)
      shinyjs::html("btn_load",
                    html = if (isTRUE(temp_data$is_loaded)) .tr("🔄 Mettre à jour les Données")
                    else .tr("🚀 Charger les Données"))
    })
    
    # =========================================================================
    # BTN_LOAD — dispatch merged_matrix / per_sample
    # =========================================================================
    
    # DRIVE (G2): `drive_trigger` is a `reactive()` on (driver counter, button).
    # Reading it in the trigger position keeps the ORIGINAL click semantics
    # (`ignoreNULL` default) while letting the file-drop poller fire the same
    # body. Nothing else in this observer changed.
    #
    # MEASURED RISK, not yet observed on a live session: on the FIRST flush a
    # `reactive()` can deliver its start value (`list(0L, NULL)`) before the
    # observer has a trigger, so the `req()` below must reject that value.
    # `input$btn_load > 0` is FALSE on NULL *and* the second branch relies on
    # `||` short-circuit, so the start value is rejected — but `x > 0` on a
    # LENGTH-0 `numeric(0)` returns `logical(0)`, which `req()` would also
    # refuse. The guard is therefore safe by two independent paths; it must
    # still be confirmed live (G0/G1 acceptance) rather than assumed.
    observeEvent(drive_trigger(), {
      req(input$btn_load > 0 || shiny::isolate(drive_counter()) > 0)
      
      # ── Branch merged_matrix (code original inchangé) ─────────────────
      if (identical(input$bulk_import_mode %||% "merged_matrix", "merged_matrix")) {
        req(counts_reactive())
        add_log(.tr("🔄 Préparation de l'objet RNA Bulk..."))
        showNotification(.tr("Traitement des données..."), type = "message", duration = NULL, id = ns("progress"))
        
        tryCatch({
          counts   <- counts_reactive()
          metadata <- effective_metadata()
          
          # G3 : l'assemblage est DÉSORMAIS PARTAGÉ avec l'importeur de
          # `import_file` (`assemble_bulk_obj()`, défini plus haut) — les deux
          # chemins produisent donc le même objet, et une correction future ne
          # peut plus n'en atteindre qu'un. Aucune autre ligne ne change ici :
          # le corps extrait a été déplacé tel quel.
          bulk_obj <- assemble_bulk_obj(
            counts, metadata,
            input$min_counts, input$project_name,
            data_type = input$bulk_data_type %||% "rna_counts",
            generic_modality = input$generic_modality %||% "generic",
            generic_log_transform = isTRUE(input$generic_log_transform),
            generic_impute = input$generic_impute %||% "none",
            generic_normalize = input$generic_normalize %||% "none"
          )
          
          global_data$bulk_obj <- bulk_obj
          global_data$bulk_obj_epoch <- (global_data$bulk_obj_epoch %||% 0L) + 1L  # purge résultats partagés (jeu remplacé)
          .publish_bulk_business_state(global_data$bulk_obj)
          temp_data$is_loaded  <- TRUE
          .warn_if_transformed_bulk(global_data$bulk_obj)  # O16 : bannière TPM/FPKM avant analyse
          .dataset_health_report(global_data$bulk_obj)  # N5 dataset-doctor : rapport unifié (warn, jamais bloquant — AC2.4)
          add_log(sprintf(.tr("✅ Import réussi! %d gènes × %d échantillons"), nrow(bulk_obj$counts),
                        ncol(bulk_obj$counts)))
          .register_multi_dataset(global_data$bulk_obj)  # MD-1 (label optionnel)
          removeNotification(id = ns("progress"))
          showNotification(sprintf(.tr("✅ Import réussi: %d échantillons, %d gènes"), ncol(bulk_obj$counts),
                                 nrow(bulk_obj$counts)),
                           type = "message", duration = 5)
          
        }, error = function(e) {
          removeNotification(id = ns("progress"))
          add_log(sprintf(.tr("❌ Erreur lors du chargement: %s"), e$message))
          showNotification(sprintf(.tr("Erreur: %s"), e$message), type = "error", duration = 10)
          temp_data$is_loaded <- FALSE
        })
        
        # ── Branch per_sample ───────────────────────────────────────────────
      } else {
        
        parsed   <- ps_raw()
        prev     <- rv_ps$preview
        metadata <- rv_ps$metadata
        
        req(length(parsed) > 0, nrow(prev) == length(parsed), nrow(metadata) == length(parsed))
        
        if (anyDuplicated(metadata$sample_id)) {
          showNotification(.tr("❌ sample_id dupliqués dans la métadata."), type = "error")
          return(NULL)
        }
        
        add_log(.tr("🔄 Préparation import multi-fichiers bulk..."))
        showNotification(.tr("Traitement des données..."), type = "message",
                         duration = NULL, id = ns("progress"))
        
        result <- tryCatch({
          
          sample_tables <- vector("list", length(parsed))
          int_like_vec  <- logical(length(parsed))
          id_type_vec   <- character(length(parsed))
          
          for (i in seq_along(parsed)) {
            gene_col  <- prev$gene_id_column[i]
            count_col <- prev$count_column[i]
            
            if (is.null(parsed[[i]]$df)) {
              stop(errorCondition(sprintf(.tr("Fichier illisible : %s"), parsed[[i]]$filename), class = "bulk_import_error"))
            }
            if (is.na(gene_col) || !nzchar(gene_col)) {
              stop(errorCondition(sprintf(.tr("Gene column non résolue : %s"), parsed[[i]]$filename), class = "bulk_import_error"))
            }
            if (is.na(count_col) || !nzchar(count_col)) {
              stop(errorCondition(sprintf(.tr("Count column non résolue : %s"), parsed[[i]]$filename), class = "bulk_import_error"))
            }
            
            res <- .prepare_one_sample(
              df            = parsed[[i]]$df,
              sample_id     = metadata$sample_id[i],
              gene_col      = gene_col,
              count_col     = count_col,
              dup_threshold = input$ps_dup_threshold %||% 0.05
            )
            
            if (!isTRUE(res$ok)) stop(errorCondition(sprintf("%s : %s", parsed[[i]]$filename, res$status), class = "bulk_import_error"))
            
            if (!is.null(parsed[[i]]$salmon_check)) {
              sc <- parsed[[i]]$salmon_check
              add_log(if (identical(global_data$language, "en")) sc$summary_en else sc$summary_fr)
              for (msg in c(sc$errors, sc$warnings)) add_log(paste(" ⚠️", msg))
            }
            add_log(paste0(" ✓ ", parsed[[i]]$filename, " (", res$status, ")"))
            sample_tables[[i]] <- res$data
            int_like_vec[i]    <- isTRUE(res$integer_like)
            id_type_vec[i]     <- res$id_type
          }
          
          merged     <- .merge_per_sample_tables(sample_tables)
          count_cols <- setdiff(names(merged), "feature_id")
          has_na     <- anyNA(merged[, count_cols, drop = FALSE])
          
          if (has_na && !isTRUE(input$ps_fill_zero)) {
            stop(errorCondition(.tr("Valeurs manquantes après full join. Cochez la case de confirmation avant d'importer."), class = "bulk_import_error"))
          }
          if (has_na) {
            for (cc in count_cols) merged[[cc]][is.na(merged[[cc]])] <- 0L
            add_log(.tr(" ⚠️ Counts manquants remplacés par 0 (full join)"))
          }
          
          counts_mat <- as.matrix(merged[, count_cols, drop = FALSE])
          rownames(counts_mat) <- merged$feature_id
          storage.mode(counts_mat) <- "double"
          
          # Warn for non-integer (DESeq2 mode)
          if (!all(int_like_vec)) {
            bad_samples <- metadata$sample_id[!int_like_vec]
            add_log(sprintf(.tr(" ⚠️ Counts non entiers : %s"), paste(bad_samples, collapse = ", ")))
            showNotification(sprintf(.tr("⚠️ Counts non entiers pour : %s — DESeq2 nécessite des entiers."),
                                   paste(bad_samples, collapse = ", ")),
                             type = "warning", duration = NULL)
          }
          
          # ID type
          unique_types <- unique(id_type_vec[!is.na(id_type_vec)])
          merged_id_type <- if (length(unique_types) == 1) unique_types else "mixed/unknown"
          if (length(unique_types) > 1)
            showNotification(sprintf(.tr("⚠️ Types d'ID mixtes : %s"), paste(unique_types, collapse = ", ")),
                             type = "warning", duration = NULL)
          
          # Validate design
          meta_for_design <- data.frame(
            sample_id = metadata$sample_id,
            condition = metadata$condition,
            batch     = metadata$batch,
            filename  = metadata$filename,
            stringsAsFactors = FALSE, check.names = FALSE
          )
          validation <- .validate_design(counts_mat, meta_for_design)
          
          if (!validation$ok) stop(errorCondition(paste(validation$messages, collapse = " | "), class = "bulk_import_error"))
          
          # Align metadata rownames to match existing bulk_obj structure
          aligned_meta <- as.data.frame(validation$metadata, stringsAsFactors = FALSE)
          rownames(aligned_meta) <- aligned_meta$sample_id
          
          # Add any extra columns from rv_ps$metadata (e.g. GEO-enriched)
          extra_cols <- setdiff(names(metadata), names(aligned_meta))
          if (length(extra_cols)) {
            idx <- match(aligned_meta$sample_id, metadata$sample_id)
            for (cc in extra_cols) aligned_meta[[cc]] <- metadata[[cc]][idx]
          }
          
          scale_info <- .bulk_detect_matrix_scale(counts_mat)
          list(
            counts_mat    = counts_mat,
            metadata      = aligned_meta,
            id_type       = merged_id_type,
            de_ok         = isTRUE(validation$de_ok) && isTRUE(scale_info$de_allowed),
            matrix_scale  = scale_info,
            val_messages  = validation$messages
          )
        }, error = function(e) {
          removeNotification(id = ns("progress"))
          add_log(paste("❌", e$message))
          showNotification(sprintf(.tr("Erreur: %s"), e$message), type = "error", duration = NULL)
          NULL
        })
        
        if (is.null(result)) { temp_data$is_loaded <- FALSE; return(NULL) }
        
        # ── Commit to global_data (same structure as merged_matrix) ────────
        global_data$bulk_obj <- list(
          counts    = result$counts_mat,
          metadata  = result$metadata,
          project   = input$project_name,
          type      = "bulk",
          timestamp = Sys.time(),
          # Extra slots used by downstream modules
          gene_id_type  = result$id_type,
          de_allowed    = result$de_ok,
          matrix_scale  = result$matrix_scale,
          import_mode   = "per_sample"
        )
        global_data$bulk_obj_epoch <- (global_data$bulk_obj_epoch %||% 0L) + 1L  # purge résultats partagés (jeu remplacé)
        .publish_bulk_business_state(global_data$bulk_obj)

        .register_multi_dataset(global_data$bulk_obj)  # MD-1 (label optionnel)

        temp_data$is_loaded <- TRUE
        removeNotification(id = ns("progress"))
        .warn_if_transformed_bulk(global_data$bulk_obj)  # O16 : bannière TPM/FPKM avant analyse
        .dataset_health_report(global_data$bulk_obj)  # N5 dataset-doctor : rapport unifié (warn, jamais bloquant — AC2.4)
        add_log(sprintf(.tr("✅ Import multi-fichiers réussi — %d gènes × %d échantillons"),
                      nrow(result$counts_mat), ncol(result$counts_mat)))
        
        if (length(result$val_messages)) {
          showNotification(paste(result$val_messages, collapse = " | "),
                           type = "warning", duration = 8)
        } else {
          showNotification(
            sprintf(.tr("✅ Import réussi: %d échantillons, %d gènes"), ncol(result$counts_mat),
                  nrow(result$counts_mat)),
            type = "message", duration = 5)
        }
      }
    })
    
    # ── Outputs info (inchangés) ───────────────────────────────────────────
    # O15 (2026-10-27) — correctif B2-A (formatage compact, pure R) : les
    # grands nombres KPI ne s'enveloppent plus sur deux lignes (« 1308 » / « 6 »).
    output$nb_samples <- renderText({
      if (is.null(global_data$bulk_obj) || is.null(global_data$bulk_obj$counts)) "-"
      else format_kpi_number(ncol(global_data$bulk_obj$counts))
    })
    output$nb_genes <- renderText({
      if (is.null(global_data$bulk_obj) || is.null(global_data$bulk_obj$counts)) "-"
      else format_kpi_number(nrow(global_data$bulk_obj$counts))
    })
    output$nb_metadata_vars <- renderText({
      if (is.null(global_data$bulk_obj) || is.null(global_data$bulk_obj$metadata)) "-"
      else format_kpi_number(ncol(global_data$bulk_obj$metadata))
    })
    output$status_obj <- renderText({
      if (is.null(global_data$bulk_obj)) .tr("⚪ Inactif")
      else sprintf(.tr("🟢 Chargé (%s)"), format(global_data$bulk_obj$timestamp, "%H:%M:%S"))
    })
    output$console_log <- renderText({
      global_data$language
      txt <- logs()
      if (identical(txt, "En attente d'import...")) .tr("En attente d'import...") else txt
    })

    # B3-A (round 5, 2026-10-28) — badge PERSISTANT de concordance
    # counts ↔ métadonnées : résumé PUR de bulk_import_engine.R re-rendu à
    # chaque invalidation de global_data$bulk_obj (l'inverse de la garde
    # éphémère de .validate_design, qui ne parle qu'une fois à l'import).
    # Rien avant le chargement (bulk_obj NULL) : la carte reste vierge.
    output$concordance_badge <- renderUI({
      obj <- global_data$bulk_obj
      req(!is.null(obj), !is.null(obj$counts))
      count_ids <- colnames(obj$counts)
      meta_ids  <- if (is.null(obj$metadata)) character(0) else rownames(obj$metadata)
      conc <- bulk_concordance_summary(count_ids, meta_ids)
      if (isTRUE(conc$ok)) {
        div(class = "text-success",
            sprintf(.tr("✓ Concordance counts ↔ métadonnées : %d/%d échantillons"),
                    conc$n_common, length(count_ids)))
      } else {
        div(class = "text-danger",
            sprintf(.tr("✗ Concordance counts ↔ métadonnées : %d commun(s), %d échantillon(s) sans métadonnée, %d métadonnée(s) orpheline(s)"),
                    conc$n_common, length(conc$counts_only), length(conc$meta_only)))
      }
    })
  })
}