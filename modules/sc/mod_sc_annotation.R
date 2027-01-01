# mod_sc_annotation.R  —  Child 2: SingleR
# Step-3.6: integrated user's working ENSG→Symbol fix (extended for mouse)
#   Standard path now always normalizes first, then auto-remaps if no gene overlap.
# Step-3.7: "Afficher les étiquettes" toggle for the UMAP plot (readability on
#   dense datasets with many fine-grained cell types).

.annot_is_big    <- function(obj) ncol(obj) > 100000L
.annot_is_ondisk <- function(obj) {
  # Step-3.7A: now delegates to the shared sc_backend_status() helper
  # (helpers_sc_bpcells.R) instead of its own inline IterableMatrix/
  # DelayedMatrix check, so every module agrees on what "on-disk" means.
  tryCatch(sc_backend_status(obj) == "disk", error = function(e) FALSE)
}

.load_ref <- function(code) {
  if (exists("ts_require_online", mode = "function")) {
    ts_require_online("celldex_hub", code)
  }
  switch(code,
    hpca      = celldex::HumanPrimaryCellAtlasData(),
    blueprint = celldex::BlueprintEncodeData(),
    immgen    = celldex::ImmGenData(),
    dice      = celldex::DatabaseImmuneCellExpressionData(),
    stop(errorCondition(paste("Unknown reference:", code), class = "sc_annotation_error"))
  )
}

.refcode_to_organism <- function(code) if (code == "immgen") "mouse" else "human"

.run_singler_safe <- function(obj, refcode, labellevel, maxcells = 50000L) {
  label_col <- if (labellevel == "main") "label.main" else "label.fine"

  # Step-3.8A: organism is now detected from the actual gene IDs (Ensembl
  # prefix) rather than inferred solely from the chosen reference — fixes
  # systematic mismatches on mouse data (ENSMUSG... tested against org.Hs.eg.db
  # whenever a non-ImmGen reference is picked). Detected value wins; a warning
  # is raised if it conflicts with what the reference choice implies.
  ref_organism <- .refcode_to_organism(refcode)
  detected     <- detect_organism_from_ids(rownames(obj))
  organism     <- if (!is.na(detected)) detected else ref_organism

  if (!is.na(detected) && !identical(detected, ref_organism)) {
    warning(sprintf(
      paste0("Organisme d\u00e9tect\u00e9 depuis les identifiants g\u00e8nes ('%s') diff\u00e8re de la ",
             "r\u00e9f\u00e9rence choisie ('%s', organisme attendu '%s'). Conversion ID effectu\u00e9e ",
             "avec '%s' \u2014 v\u00e9rifiez que la r\u00e9f\u00e9rence SingleR correspond \u00e0 votre esp\u00e8ce."),
      detected, refcode, ref_organism, organism))
  }

  # ── Standard path ──────────────────────────────────────────────────────────
  if (!.annot_is_big(obj) && !.annot_is_ondisk(obj)) {
    ref <- .load_ref(refcode)

    # Always normalize to ensure logcounts (user-validated fix)
    DefaultAssay(obj) <- "RNA"
    obj <- NormalizeData(obj, verbose = FALSE)
    sce <- as.SingleCellExperiment(obj)

    test_ids <- rownames(sce)
    ref_ids  <- rownames(ref)

    # Auto-remap ENSG → Symbol when no overlap with reference
    if (!any(test_ids %in% ref_ids)) {
      orgdb_pkg <- if (organism == "human") "org.Hs.eg.db" else "org.Mm.eg.db"

      if (requireNamespace("AnnotationDbi", quietly = TRUE) &&
          requireNamespace(orgdb_pkg,       quietly = TRUE)) {

        orgdb <- getExportedValue(orgdb_pkg, orgdb_pkg)
        sym <- tryCatch(
          AnnotationDbi::mapIds(orgdb, keys = test_ids, keytype = "ENSEMBL",
                                column = "SYMBOL", multiVals = "first"),
          error = function(e) NULL
        )

        if (!is.null(sym)) {
          keep <- !is.na(sym) & nchar(sym) > 0
          if (sum(keep) > 0) {
            # D2: subset by `keep` FIRST, then rename — renamer d'abord
            # transformerait chaque NA non-mappe en chaine littérale "NA" que
            # le garde !duplicated() ci-dessous collapserait en UNE seule ligne
            # bogus. Discipline portée depuis map_ensembl_matrix_to_symbol()
            # (R/sc/sc_helpers.R) ; testée par .annot_subset_rename() ci-dessous.
            mat <- .annot_subset_rename(
              SummarizedExperiment::assay(sce, "logcounts"), sym
            )
            sce          <- SingleCellExperiment::SingleCellExperiment(
              assays  = list(logcounts = mat),
              colData = SummarizedExperiment::colData(sce)
            )
            warning(sprintf(
              "SingleR: %d IDs ENSEMBL remappés en Symboles (%s) avant annotation.",
              sum(keep), organism
            ))
          }
        }
      } else {
        # No AnnotationDbi / orgdb → clear actionable error
        stop(errorCondition(sprintf(
          paste0(
            "Aucun chevauchement entre votre objet (ex: %s) et la référence '%s' (attend des Symboles).\n",
            "Solution : installez %s via BiocManager::install('%s') pour la conversion automatique."
          ),
          head(test_ids, 1), refcode, orgdb_pkg, orgdb_pkg
        ), class = "sc_annotation_error"))
      }
    }

    pred <- SingleR::SingleR(test = sce, ref = ref, labels = ref[[label_col]])
    return(list(labels = pred$labels, method = "full", organism = organism))
  }

  # ── Cluster-aggregate path (large / on-disk) ───────────────────────────────
  warning("Large dataset: using cluster-level aggregation for SingleR")
  if (!"seurat_clusters" %in% colnames(obj@meta.data))
    stop(errorCondition("Lancez le clustering (Pipeline) avant l'annotation.", class = "sc_annotation_error"))

  ref      <- .load_ref(refcode)
  clusters <- unique(obj$seurat_clusters)

  cluster_profiles <- lapply(setNames(clusters, as.character(clusters)), function(clust) {
    cells <- Cells(obj)[obj$seurat_clusters == clust]
    if (length(cells) > maxcells) cells <- sample(cells, maxcells)
    tmp   <- subset(obj, cells = cells)
    DefaultAssay(tmp) <- "RNA"
    tmp   <- NormalizeData(tmp, verbose = FALSE)
    # Step-3.8A: GetAssayData(slot=) is DEFUNCT in SeuratObject 5.0 (crashed
    # this exact pseudobulk loop on the 1.3M-neurons dataset) -> LayerData().
    Matrix::rowMeans(SeuratObject::LayerData(tmp, assay = "RNA", layer = "data"))
  })
  profile_matrix <- do.call(cbind, cluster_profiles)

  # Step-3.8A: pseudobulk (per-cluster) ENSEMBL -> Symbol remap, organism
  # auto-detected above (detect_organism_from_ids), not just from `refcode`.
  ref_ids <- rownames(ref)
  if (!any(rownames(profile_matrix) %in% ref_ids)) {
    profile_matrix <- tryCatch(
      map_ensembl_matrix_to_symbol(profile_matrix, organism = organism),
      error = function(e) {
        warning(paste("Conversion ENSEMBL -> Symbol (pseudobulk) impossible :", conditionMessage(e)))
        profile_matrix
      })
  }

  # Step-3.8B: fail loud & actionable BEFORE handing off to SingleR::SingleR(),
  # which otherwise errors with an opaque "no common genes between 'test' and
  # 'ref'" that gives the user nothing to act on.
  n_common <- length(intersect(rownames(profile_matrix), ref_ids))
  if (n_common == 0) {
    test_id_type <- tryCatch(detect_gene_id_type(rownames(profile_matrix)), error = function(e) "unknown")
    ref_id_type  <- tryCatch(detect_gene_id_type(ref_ids), error = function(e) "unknown")
    stop(errorCondition(sprintf(paste0(
      "SingleR (pseudobulk) : 0 gene commun entre le test et la reference '%s'.\n",
      "  Organisme detecte (test) : %s\n",
      "  Type d'ID test (%s)      : %s\n",
      "  Type d'ID reference (%s) : %s\n",
      "  Exemples test : %s\n",
      "  Exemples ref  : %s"
    ), refcode, organism %||% "?",
    test_id_type, paste(head(rownames(profile_matrix), 5), collapse = ", "),
    ref_id_type,  paste(head(ref_ids, 5), collapse = ", "),
    paste(head(rownames(profile_matrix), 5), collapse = ", "),
    paste(head(ref_ids, 5), collapse = ", ")), class = "sc_annotation_error"))
  }

  pred           <- SingleR::SingleR(test=profile_matrix, ref=ref, labels=ref[[label_col]])
  cluster_labels <- setNames(as.character(pred$labels), colnames(profile_matrix))
  cell_labels    <- .annot_cluster_labels_to_cells(cluster_labels, obj)
  list(labels = cell_labels, method = "cluster_aggregate", organism = organism)
}

# D1 : les étiquettes par cluster ne portent que les ids de cluster ("0", "1",
# ...) comme noms — les barcodes sont ré-attachés PAR POSITION depuis
# obj$seurat_clusters (colonne meta.data, donc déjà dans l'ordre colnames(obj)).
# Jamais indexé par les noms : as.character() sur un facteur les perd.
.annot_cluster_labels_to_cells <- function(cluster_labels, obj) {
  cell_labels <- cluster_labels[as.character(obj$seurat_clusters)]
  setNames(unname(cell_labels), colnames(obj))
}

# D2 : subset par `keep` AVANT renommage — l'ordre inverse fabrique des noms
# "NA" littéraux que le garde !duplicated() collapse en une ligne unique
# (perte silencieuse de gènes réellement mappés).
.annot_subset_rename <- function(mat, sym) {
  keep <- !is.na(sym) & nchar(sym) > 0
  mat <- mat[keep, , drop = FALSE]
  rownames(mat) <- unname(sym[keep])
  mat
}

# ── UI ────────────────────────────────────────────────────────────────────────

mod_sc_annotation_ui <- function(id) {
  ns <- NS(id)
  tagList(
    div(class="alert alert-light",style="font-size:0.9em;border-left:3px solid #18BC9C;",
        i18n$t("Utilise SingleR pour annoter automatiquement les clusters."),
        tags$br(),
        tags$small(i18n$t("IDs Ensembl (ENSG…) convertis automatiquement si org.Hs.eg.db disponible."))),
    selectInput(ns("ref_singler"),i18n$t("Référence Cellulaire"),
      choices=setNames(c("hpca","blueprint","immgen","dice"),
                       c(.tr_plain("Human Primary Cell Atlas"), .tr_plain("Blueprint Encode"), .tr_plain("ImmGen (Mouse)"), .tr_plain("DICE Immune")))),
    radioButtons(ns("label_level"),i18n$t("Niveau de Detail"),
      choices=setNames(c("main","fine"),
                       c(.tr_plain("Main (General)"), .tr_plain("Fine (Spécifique)"))), inline=TRUE),
    actionButton(ns("run_annot"),i18n$t("Annoter avec SingleR"),
                 class="btn-warning w-100",icon=icon("user-tag")),
    hr(),
    # ── SE (2026-11-09) : reference mapping MapQuery (fiche §3-SE) ───────────
    # Référence = objet SC annoté DÉJÀ PRÉSENT dans la session (registre
    # sc_datasets) — pas d'Azimuth, pas de téléchargement (non-goals fiche).
    div(class="small text-muted", style="border-left:3px solid #3498db;padding-left:6px;",
        tags$b(i18n$t("Référence mapping (MapQuery)")), tags$br(),
        i18n$t("Transfère les étiquettes d'un objet annoté de la session vers l'objet actif (FindTransferAnchors + MapQuery, voie native Seurat 5).")),
    selectInput(ns("mq_ref"), i18n$t("Objet de référence (session)"), choices = character(0)),
    selectInput(ns("mq_label"), i18n$t("Colonne d'étiquettes"), choices = character(0)),
    numericInput(ns("mq_dims"), i18n$t("Dimensions PCA"), value = 30, min = 2, max = 100),
    actionButton(ns("run_mapquery"), i18n$t("Transférer les étiquettes (MapQuery)"),
                 class="btn-info w-100", icon=icon("diagram-project")),
    div(class="small text-muted", textOutput(ns("mq_status"))),
    hr(),
    # Step-3.7: readability toggle for the UMAP plot (label + repel), independent
    # of re-running SingleR — purely a display setting for output$annot_umap_plot.
    checkboxInput(ns("annot_show_labels"),
                  i18n$t("Afficher les étiquettes de types cellulaires sur l'UMAP"),
                  value = TRUE),
    hr(),
    # ── A-SC-04 (CELLxGENE Annotate): non-destructive manual labeling + CSV auto-save
    div(class = "small text-muted mb-1", style = "border-left:3px solid #2ecc71;padding-left:6px;",
        tags$b(i18n$t("Annotation manuelle & Auto-sauvegarde CSV"))),
    selectInput(ns("manual_cluster"), i18n$t("Cluster à étiqueter"), choices = character(0)),
    textInput(ns("manual_label"), i18n$t("Nouveau type cellulaire"), placeholder = "CD4+ T cell"),
    actionButton(ns("apply_manual_label"), i18n$t("Appliquer (non destructif)"),
                 class = "btn-outline-success w-100 mb-1", icon = icon("pen-to-square")),
    checkboxInput(ns("annot_autosave_enabled"),
                  i18n$t("Auto-sauvegarde CSV non destructive"),
                  value = TRUE),
    div(class = "small text-muted", textOutput(ns("annot_autosave_status"))),
    hr(),
    # ── A-AI-03 (OmicVerse CellVote): multi-annotator consensus + confidence
    div(class = "small text-muted mb-1", style = "border-left:3px solid #9b59b6;padding-left:6px;",
        tags$b(i18n$t("CellVote — Consensus multi-annotateurs"))),
    selectizeInput(ns("cellvote_cols"), i18n$t("Colonnes d'annotation (>= 2)"),
                   choices = character(0), multiple = TRUE,
                   options = list(placeholder = "SingleR_*, predicted.*, cell_type*")),
    textInput(ns("cellvote_weights"), i18n$t("Poids (optionnel, ex: 1,1,2)"),
              placeholder = "1, 1, ..."),
    textAreaInput(ns("cellvote_aliases"), i18n$t("Alias d'étiquettes (optionnel, src=cible)"),
                  rows = 2, placeholder = "CD4 T=CD4+ T cell\nB_cells=B cell"),
    actionButton(ns("run_cellvote"), i18n$t("Calculer le consensus CellVote"),
                 class = "btn-primary w-100 mb-1", icon = icon("check-double")),
    div(class = "small text-muted", textOutput(ns("cellvote_status"))),
    hr(),
    div(class="small text-muted",textOutput(ns("annot_status")))
  )
}

mod_sc_annotation_output_ui <- function(id) {
  ns <- NS(id)
  # FIX UX 2026-11-29 (suite gate visuel) : card_body(fillable) autour du DT —
  # avec des données, le DT à hauteur naturelle re-déborde du card-body
  # verrouillé (672 px mesuré dans 502 px). Le DT gère son scroll interne une
  # fois la chaîne fill ouverte. NB : navset_card_pill() n'accepte PAS
  # fillable= dans cette version de bslib (erreur boot mesurée) — la chaîne
  # passe par les cartes filles uniquement.
  navset_card_pill(
    id = ns("annotation_out_tabs"),
    title = i18n$t("Annotation"),
    nav_panel(
      title = i18n$t("Annotation Automatique (SingleR)"),
      value = "tab_singler",
      div(style = "display:flex;justify-content:flex-end;gap:6px;margin-bottom:8px;",
          downloadButton(ns("dl_annotation"), "Export CSV", class = "btn-sm btn-info"),
          downloadButton(ns("dl_annot_autosave"), i18n$t("Auto-sauvegarde CSV"),
                         class = "btn-sm btn-outline-success")),
      layout_columns(
        col_widths = c(6, 6),
        # FIX UX 2026-11-29 (pane SC verrouillé au viewport) : cartes fill
        # + sorties à hauteur 100 % — le tracé épouse la hauteur disponible
        # au lieu d'un 520 px rigide qui débordait le card-body (scroll
        # imbriqué, même classe de défaut que la card Bulk « UX Flaw »).
        card(fill = TRUE, card_header(i18n$t("UMAP — types cellulaires predits")),
             plotOutput(ns("annot_umap_plot"), height = "100%")),
        card(fill = TRUE, card_header(i18n$t("Table — distribution par cluster")),
             card_body(fillable = TRUE, DTOutput(ns("annot_table"))))
      )
    ),
    nav_panel(
      title = i18n$t("Référence mapping (MapQuery)"),
      value = "tab_mapquery",
      layout_columns(
        col_widths = c(6, 6),
        card(fill = TRUE, card_header(i18n$t("Query projetée sur l'UMAP de référence (ref.umap)")),
             plotOutput(ns("mq_umap_plot"), height = "100%")),
        card(fill = TRUE, card_header(i18n$t("Scores de confiance (max par cellule)")),
             plotOutput(ns("mq_score_plot"), height = "100%"))
      )
    ),
    nav_panel(
      title = i18n$t("Calibration & Ambiguïté"),
      value = "tab_lw5_annot_calib",
      div(class = "small text-muted mb-2",
          i18n$t("Marge delta.next vs score max, flux clusters → types cellulaires et taux élagué.")),
      plotOutput(ns("lw5_annot_calib_plot"), height = "460px")
    ),
    nav_panel(
      title = i18n$t("CellVote (Consensus)"),
      value = "tab_cellvote",
      uiOutput(ns("cellvote_kpis_ui")),
      div(style = "display:flex;justify-content:flex-end;gap:6px;margin-bottom:8px;",
          downloadButton(ns("dl_cellvote_csv"), i18n$t("Exporter consensus CSV"),
                         class = "btn-sm btn-info")),
      layout_columns(
        col_widths = c(6, 6),
        card(fill = TRUE, card_header(i18n$t("Confiance par cluster (CellVote)")),
             plotOutput(ns("cellvote_conf_plot"), height = "320px")),
        card(fill = TRUE, card_header(i18n$t("Accord inter-annotateurs (Kappa de Cohen)")),
             plotOutput(ns("cellvote_agree_plot"), height = "320px"))
      ),
      card(fill = TRUE, card_header(i18n$t("Table consensus par cluster")),
           card_body(fillable = TRUE, DTOutput(ns("cellvote_table"))))
    )
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

mod_sc_annotation_server <- function(id, global_data, shared_rv) {
  moduleServer(id, function(input, output, session) {
    # ── i18n proxy ──────────────────────────────────────────────────────────
    .tr <- function(key) {
      tr <- isolate(global_data$i18n)
      if (is.null(tr)) return(key)
      tryCatch(.strip_i18n_html(tr$t(key)), error = function(e) key)
    }

    observeEvent(global_data$language, {
      updateSelectInput(session, "ref_singler",
        label = .tr("Référence Cellulaire"),
        choices = setNames(
          c("hpca", "blueprint", "immgen", "dice"),
          c(.tr("Human Primary Cell Atlas"), .tr("Blueprint Encode"), .tr("ImmGen (Mouse)"), .tr("DICE Immune"))
        ),
        selected = isolate(input$ref_singler) %||% "hpca"
      )
      updateRadioButtons(session, "label_level",
        label = .tr("Niveau de Detail"),
        choices = setNames(c("main", "fine"), c(.tr("Main (General)"), .tr("Fine (Spécifique)"))),
        selected = isolate(input$label_level) %||% "main"
      )
      updateActionButton(session, "run_annot", label = .tr("Annoter avec SingleR"))
      updateCheckboxInput(session, "annot_show_labels", label = .tr("Afficher les étiquettes de types cellulaires sur l'UMAP"))
      updateSelectInput(session, "manual_cluster", label = .tr("Cluster à étiqueter"))
      updateTextInput(session, "manual_label", label = .tr("Nouveau type cellulaire"))
      updateActionButton(session, "apply_manual_label", label = .tr("Appliquer (non destructif)"))
      updateCheckboxInput(session, "annot_autosave_enabled", label = .tr("Auto-sauvegarde CSV non destructive"))
      updateSelectizeInput(session, "cellvote_cols", label = .tr("Colonnes d'annotation (>= 2)"))
      updateTextInput(session, "cellvote_weights", label = .tr("Poids (optionnel, ex: 1,1,2)"))
      updateTextAreaInput(session, "cellvote_aliases", label = .tr("Alias d'étiquettes (optionnel, src=cible)"))
      updateActionButton(session, "run_cellvote", label = .tr("Calculer le consensus CellVote"))
    }, ignoreInit = TRUE)

    # ── A-SC-04 : session-confined non-destructive CSV auto-save helper ─────
    autosave_dir <- file.path(tempdir(), paste0("biomentat_sc_annot_", session$token %||% "session"))
    autosave_state_rv <- reactiveVal(NULL)
    autosave_status_rv <- reactiveVal("")

    .maybe_autosave_annot <- function(obj, label_col) {
      if (!isTRUE(isolate(input$annot_autosave_enabled))) return(invisible(NULL))
      if (!exists("ts_sc_annotation_autosave_csv", mode = "function")) return(invisible(NULL))
      res <- tryCatch(
        ts_sc_annotation_autosave_csv(
          obj = obj,
          label_col = label_col,
          save_dir = autosave_dir,
          keep_history = TRUE,
          allowed_roots = tempdir()
        ),
        error = function(e) {
          autosave_status_rv(paste("Auto-save:", conditionMessage(e)))
          NULL
        }
      )
      if (!is.null(res) && isTRUE(res$ok)) {
        autosave_state_rv(res)
        sha_short <- if (!is.na(res$sha256) && nzchar(res$sha256)) substr(res$sha256, 1L, 8L) else "ok"
        autosave_status_rv(sprintf("\u2713 CSV: %s (%d cells, %d labels, #%s)",
                                   res$label_col, res$n_cells, res$n_labels, sha_short))
      }
      invisible(res)
    }

    # Tier 2 in-lineage enrichment commit helper (shared by apply_manual_label &
    # run_cellvote; MUST NOT assign global_data$sc_obj_epoch).
    .commit_annot_sc_obj <- function(new_obj) {
      global_data$sc_obj <- new_obj
      invisible(new_obj)
    }

    observeEvent(global_data$sc_obj, {
      obj <- global_data$sc_obj
      if (is.null(obj) || !inherits(obj, "Seurat")) {
        updateSelectInput(session, "manual_cluster", choices = character(0))
        updateSelectizeInput(session, "cellvote_cols", choices = character(0), selected = character(0))
        return()
      }
      meta <- obj@meta.data
      if ("seurat_clusters" %in% colnames(meta)) {
        cls <- sort(unique(as.character(meta$seurat_clusters)))
        updateSelectInput(session, "manual_cluster", choices = cls,
                          selected = if (length(cls) > 0L) cls[1L] else character(0))
      } else {
        updateSelectInput(session, "manual_cluster", choices = character(0))
      }

      cols <- colnames(meta)
      cat_cols <- cols[vapply(cols, function(cn) {
        if (cn %in% c("cell_type_cellvote", "cellvote_confidence", "cellvote_n_sources")) return(FALSE)
        if (grepl("\\.score$", cn)) return(FALSE)
        v <- meta[[cn]]
        if (!(is.character(v) || is.factor(v) || is.logical(v))) return(FALSE)
        n_u <- length(unique(v[!is.na(v)]))
        n_u >= 1L && n_u <= 200L
      }, logical(1L))]

      annot_prio <- cat_cols[grepl("^(SingleR_|predicted\\.|cell_type)", cat_cols)]
      ordered_cols <- unique(c(annot_prio, cat_cols))
      prev_sel <- intersect(isolate(input$cellvote_cols) %||% character(0), ordered_cols)
      sel_cols <- if (length(prev_sel) >= 2L) prev_sel else annot_prio
      updateSelectizeInput(session, "cellvote_cols", choices = ordered_cols, selected = sel_cols)
    }, ignoreInit = FALSE)

    observeEvent(input$apply_manual_label, ignoreInit = TRUE, {
      req(global_data$sc_obj, input$manual_cluster)
      lbl <- trimws(as.character(input$manual_label %||% ""))
      if (!nzchar(lbl)) {
        showNotification(.tr("Saisissez un nom de type cellulaire."), type = "warning", duration = 4)
        return()
      }
      if (!exists("ts_sc_apply_cluster_labels", mode = "function")) return()
      obj <- isolate(global_data$sc_obj)
      cl <- as.character(input$manual_cluster)[1L]
      res <- tryCatch(
        ts_sc_apply_cluster_labels(
          obj = obj,
          cluster_map = stats::setNames(lbl, cl),
          target_col = "cell_type_manual",
          cluster_col = "seurat_clusters"
        ),
        error = function(e) {
          showNotification(paste(.tr("Erreur:"), conditionMessage(e)), type = "error", duration = 8)
          NULL
        }
      )
      if (!is.null(res)) {
        .commit_annot_sc_obj(res$obj)
        .maybe_autosave_annot(res$obj, res$target_col)
        showNotification(
          sprintf("\u2713 Cluster %s -> %s (%d cells, %s)", cl, lbl, res$n_updated, res$target_col),
          type = "message", duration = 5
        )
      }
    })

    # ── A-AI-03 (CellVote) : multi-annotator consensus + confidence ────────
    cellvote_res_rv <- reactiveVal(NULL)
    cellvote_status_rv <- reactiveVal("")

    observeEvent(input$run_cellvote, ignoreInit = TRUE, {
      req(global_data$sc_obj)
      if (!exists("ts_sc_cellvote_consensus", mode = "function")) return()
      obj <- isolate(global_data$sc_obj)
      cols <- unique(as.character(input$cellvote_cols %||% character(0)))
      cols <- cols[nzchar(cols) & cols %in% colnames(obj@meta.data)]
      if (length(cols) < 2L) {
        msg <- .tr("Sélectionnez au moins 2 colonnes d'annotation pour CellVote.")
        cellvote_status_rv(msg)
        showNotification(msg, type = "warning", duration = 5)
        return()
      }

      w_txt <- trimws(as.character(input$cellvote_weights %||% ""))
      w_vec <- NULL
      if (nzchar(w_txt)) {
        tokens <- trimws(unlist(strsplit(w_txt, "[,;]+")))
        tokens <- tokens[nzchar(tokens)]
        w_num <- suppressWarnings(as.numeric(tokens))
        if (length(w_num) != length(cols) || any(!is.finite(w_num)) || any(w_num < 0) || sum(w_num) <= 0) {
          msg <- .tr("Poids invalides : fournissez un nombre par colonne sélectionnée.")
          cellvote_status_rv(msg)
          showNotification(msg, type = "warning", duration = 6)
          return()
        }
        w_vec <- stats::setNames(w_num, cols)
      }

      al_txt <- trimws(as.character(input$cellvote_aliases %||% ""))
      alias_map <- NULL
      if (nzchar(al_txt)) {
        lines <- trimws(unlist(strsplit(al_txt, "[\r\n;]+")))
        lines <- lines[nzchar(lines) & grepl("=", lines, fixed = TRUE)]
        if (length(lines) > 0L) {
          src_k <- trimws(sub("=.*$", "", lines))
          dst_v <- trimws(sub("^[^=]*=", "", lines))
          keep_al <- nzchar(src_k) & nzchar(dst_v)
          if (any(keep_al)) {
            alias_map <- stats::setNames(dst_v[keep_al], src_k[keep_al])
          }
        }
      }

      cl_col <- if ("seurat_clusters" %in% colnames(obj@meta.data)) "seurat_clusters" else NULL
      vote_res <- tryCatch(
        ts_sc_cellvote_consensus(
          meta_df = obj@meta.data,
          source_cols = cols,
          weights = w_vec,
          cluster_col = cl_col,
          alias_map = alias_map
        ),
        error = function(e) {
          cellvote_status_rv(paste(.tr("Erreur:"), conditionMessage(e)))
          showNotification(paste(.tr("Erreur:"), conditionMessage(e)), type = "error", duration = 8)
          NULL
        }
      )
      if (!is.null(vote_res)) {
        cellvote_res_rv(vote_res)
        obj$cell_type_cellvote <- vote_res$cell_table$consensus_label
        obj$cellvote_confidence <- vote_res$cell_table$confidence
        obj$cellvote_n_sources <- vote_res$cell_table$n_valid_sources
        .commit_annot_sc_obj(obj)
        .maybe_autosave_annot(obj, "cell_type_cellvote")
        st_txt <- sprintf(
          "\u2713 CellVote: %d sources, %d clusters, %.1f%% accord (conf. med. %.2f)",
          length(vote_res$source_cols),
          nrow(vote_res$cluster_summary),
          vote_res$global_agreement_pct,
          vote_res$median_confidence
        )
        cellvote_status_rv(st_txt)
        showNotification(st_txt, type = "message", duration = 5)
      }
    })

    output$cellvote_status <- renderText({ cellvote_status_rv() })

    output$cellvote_kpis_ui <- renderUI({
      vr <- cellvote_res_rv()
      if (is.null(vr)) {
        return(div(
          class = "small text-muted mb-2",
          .tr("Sélectionnez >= 2 colonnes d'annotation et cliquez sur 'Calculer le consensus CellVote'.")
        ))
      }
      n_types <- length(setdiff(unique(vr$cell_table$consensus_label), "Unassigned"))
      div(
        class = "d-flex flex-wrap gap-2 mb-2",
        span(class = "badge text-bg-primary fs-6",
             sprintf("%s: %d (%d clusters)", .tr("Consensus"), n_types, nrow(vr$cluster_summary))),
        span(class = "badge text-bg-success fs-6",
             sprintf("%s: %.1f%%", .tr("Accord global %"), vr$global_agreement_pct)),
        span(class = "badge text-bg-info fs-6",
             sprintf("%s: %.2f", .tr("Confiance médiane"), vr$median_confidence))
      )
    })

    output$cellvote_conf_plot <- renderPlot({
      vr <- cellvote_res_rv()
      validate(need(!is.null(vr) && exists("ts_plot_sc_cellvote_confidence", mode = "function"),
                    .tr("Lancez 'Calculer le consensus CellVote' pour afficher les résultats.")))
      ts_plot_sc_cellvote_confidence(vr)
    })

    output$cellvote_agree_plot <- renderPlot({
      vr <- cellvote_res_rv()
      validate(need(!is.null(vr) && exists("ts_plot_sc_cellvote_agreement", mode = "function"),
                    .tr("Lancez 'Calculer le consensus CellVote' pour afficher les résultats.")))
      ts_plot_sc_cellvote_agreement(vr)
    })

    output$cellvote_table <- renderDT({
      vr <- cellvote_res_rv()
      validate(need(!is.null(vr), .tr("Aucun consensus CellVote.")))
      ts_datatable(vr$cluster_summary, page_length = 8L, filename_base = "sc_cellvote_consensus")
    })

    output$dl_cellvote_csv <- downloadHandler(
      filename = function() paste0("sc_cellvote_consensus_", Sys.Date(), ".csv"),
      content = function(file) {
        vr <- cellvote_res_rv()
        validate(need(!is.null(vr), .tr("Aucun consensus CellVote.")))
        utils::write.csv(vr$cell_table, file, row.names = FALSE)
      }
    )

    output$annot_autosave_status <- renderText({ autosave_status_rv() })

    annot_status_rv <- reactiveVal(.tr("En attente de l'annotation..."))

    observeEvent(input$run_annot, ignoreInit=TRUE, {
      req(global_data$sc_obj)
      obj     <- isolate(global_data$sc_obj)
      refcode <- isolate(input$ref_singler)
      lv      <- isolate(input$label_level)

      p <- shiny::Progress$new(); on.exit(p$close())
      p$set(message=.tr("Annotation SingleR..."), value=0.1)

      tryCatch({
        p$set(0.35, .tr("Chargement référence + vérification IDs..."))
        result <- withCallingHandlers(
          .run_singler_safe(obj, refcode, lv),
          warning = function(w) {
            msg <- conditionMessage(w)
            type <- if (grepl("cluster-level|large", msg, ignore.case=TRUE)) "warning"
                    else if (grepl("ENSEMBL|remapp", msg, ignore.case=TRUE)) "message"
                    else "warning"
            showNotification(msg, type=type, duration=7)
            invokeRestart("muffleWarning")
          }
        )

        p$set(0.90, .tr("Mise à jour de l'objet..."))
        col_name        <- paste0("SingleR_", refcode, "_", lv)
        obj[[col_name]] <- result$labels
        Idents(obj)     <- result$labels

        global_data$sc_obj   <- obj
        shared_rv$active_tab <- "tab_viz"
        .maybe_autosave_annot(obj, col_name)

        # Roadmap SC FUNCTION TEST (D1/D2 follow-up) : organisme détecté +
        # référence affichés — un mismatch humain/souris doit être visible
        # sans fouiller les logs.
        annot_status_rv(paste0("✓ [", result$method, "] — ",
                               length(unique(result$labels)), " types cellulaires",
                               " — organisme: ", result$organism %||% "?",
                               " / réf: ", refcode))
        showNotification(paste("✓ Annotation [", result$method, "] —",
                               length(unique(result$labels)), "types",
                               "—", result$organism %||% "?", "/", refcode),
                         type = "message", duration = 5)

      }, error=function(e) {
        annot_status_rv(paste(.tr("Erreur:"), e$message))
        showNotification(paste(.tr_plain("Erreur annotation:"), e$message), type="error", duration=10)
      })
    })

    output$annot_status <- renderText({ annot_status_rv() })

    # ── SE (2026-11-09) : reference mapping MapQuery ────────────────────────
    # Référence = un objet du registre session (global_data$sc_datasets) ;
    # query = l'objet actif (global_data$sc_obj). Le moteur sc_map_query()
    # (sc_helpers.R, rehearsal 2026-11-09) porte les gardes et la mécanique.
    mq_status_rv <- reactiveVal("")

    observeEvent(global_data$sc_datasets, {
      updateSelectInput(session, "mq_ref",
                        choices = names(global_data$sc_datasets %||% list()))
    }, ignoreInit = FALSE)

    observe({
      ref_name <- input$mq_ref
      req(ref_name)
      ref <- global_data$sc_datasets[[ref_name]]
      req(inherits(ref, "Seurat"))
      cols <- colnames(ref@meta.data)
      ok <- vapply(cols, function(cn) {
        v <- ref@meta.data[[cn]]
        if (!(is.character(v) || is.factor(v) || is.logical(v))) return(FALSE)
        n <- length(unique(v[!is.na(v)]))
        n >= 2L && n <= 200L
      }, logical(1))
      updateSelectInput(session, "mq_label", choices = cols[ok])
    })

    .mq_umap_name <- function(obj) {
      cands <- grep("^ref\\..*umap", names(obj@reductions), value = TRUE, ignore.case = TRUE)
      if (length(cands) == 0L) NULL else cands[1]
    }

    observeEvent(input$run_mapquery, ignoreInit = TRUE, {
      req(global_data$sc_obj, input$mq_ref, input$mq_label)
      ref_obj <- global_data$sc_datasets[[input$mq_ref]]
      query_obj <- isolate(global_data$sc_obj)
      if (!inherits(ref_obj, "Seurat")) {
        showNotification(.tr("Erreur: objet de référence introuvable dans la session."), type = "error", duration = 8)
        return()
      }
      if (identical(ref_obj, query_obj)) {
        showNotification(.tr("Erreur: l'objet de référence et l'objet actif sont le même objet — chargez/activez un second dataset."), type = "error", duration = 10)
        return()
      }
      p <- shiny::Progress$new(); on.exit(p$close())
      p$set(message = .tr("Référence mapping (MapQuery)..."), value = 0.1)
      tryCatch({
        p$set(0.4, .tr("Ancres + transfert..."))
        res <- withCallingHandlers(
          sc_map_query(reference = ref_obj, query = query_obj,
                       label_col = input$mq_label,
                       dims = input$mq_dims %||% 30L),
          warning = function(w) {
            showNotification(conditionMessage(w), type = "warning", duration = 8)
            invokeRestart("muffleWarning")
          }
        )
        p$set(0.9, .tr("Mise à jour de l'objet..."))
        global_data$sc_obj <- res$query
        shared_rv$active_tab <- "tab_viz"
        mq_cols_new <- grep("^predicted\\.", colnames(res$query@meta.data), value = TRUE)
        mq_cols_new <- setdiff(mq_cols_new, grep("\\.score$", mq_cols_new, value = TRUE))
        if (length(mq_cols_new) > 0L) {
          .maybe_autosave_annot(res$query, tail(mq_cols_new, 1L))
        }
        mq_status_rv(sprintf("✓ %s ← %s [%s] — %d cellules, %d dims PCA",
                             res$n_query, input$mq_ref, res$label_col,
                             res$n_ref, res$dims_used))
        showNotification(paste("✓ MapQuery :", res$n_query, "cellules annotées depuis",
                               input$mq_ref, "—", res$label_col),
                         type = "message", duration = 6)
      }, error = function(e) {
        mq_status_rv(paste(.tr("Erreur:"), e$message))
        showNotification(paste(.tr_plain("Erreur MapQuery:"), e$message), type = "error", duration = 12)
      })
    })

    mq_umap_name_rv <- reactive({
      req(global_data$sc_obj)
      .mq_umap_name(global_data$sc_obj)
    })

    output$mq_umap_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(inherits(obj, "Seurat"))
      mq_cols <- grep("^predicted\\.", colnames(obj@meta.data), value = TRUE)
      mq_cols <- setdiff(mq_cols, grep("\\.score$", mq_cols))
      umap_name <- .mq_umap_name(obj)
      validate(need(length(mq_cols) > 0 && !is.null(umap_name),
                    .tr("Aucun transfert MapQuery — lancez 'Transférer les étiquettes (MapQuery)'.")))
      col_use <- tail(mq_cols, 1)
      pal_scale <- sc_discrete_scale(shared_rv$sc_palette %||% global_data$global_palette %||% "default", shared_rv$sc_manual_colors)
      p_mq <- DimPlot(obj, reduction = umap_name, group.by = col_use, label = TRUE, repel = TRUE, pt.size = 0.5) +
        labs(title = paste("MapQuery:", col_use)) + ts_theme("minimal") +
        theme(plot.title = element_text(face = "bold", size = 13))
      if (!is.null(pal_scale)) p_mq <- suppressWarnings(p_mq + pal_scale)
      p_mq
    })

    output$mq_score_plot <- renderPlot({
      obj <- global_data$sc_obj
      req(inherits(obj, "Seurat"))
      score_cols <- grep("^predicted\\..*\\.score$", colnames(obj@meta.data), value = TRUE)
      score_cols <- score_cols[vapply(score_cols, function(cn) is.numeric(obj@meta.data[[cn]]), logical(1))]
      validate(need(length(score_cols) > 0,
                    .tr("Aucun score MapQuery — lancez 'Transférer les étiquettes (MapQuery)'.")))
      col_use <- tail(score_cols, 1)
      pal_scale <- sc_discrete_scale(shared_rv$sc_palette %||% global_data$global_palette %||% "default", shared_rv$sc_manual_colors)
      p_sc <- VlnPlot(obj, features = col_use, pt.size = 0) +
        ts_theme("minimal") + labs(title = paste("MapQuery —", col_use)) +
        theme(plot.title = element_text(face = "bold", size = 13))
      if (!is.null(pal_scale)) p_sc <- suppressWarnings(p_sc + pal_scale)
      p_sc
    })

    output$mq_status <- renderText({ mq_status_rv() })

    output$annot_umap_plot <- renderPlot({
      req(global_data$sc_obj)
      obj  <- global_data$sc_obj
      meta <- obj@meta.data
      singler_cols <- grep(.singler_annotation_column_pattern(), colnames(meta), value=TRUE)  # CQF-2 : motif en un point unique (sc_communication_input.R)
      validate(need(length(singler_cols)>0, .tr("Aucune annotation. Lancez 'Annoter avec SingleR'.")))
      col_use <- tail(singler_cols, 1)
      validate(need("umap" %in% names(obj@reductions), .tr("UMAP non calculé.")))
      show_lbl <- isTRUE(input$annot_show_labels)
      pal_scale <- sc_discrete_scale(shared_rv$sc_palette %||% global_data$global_palette %||% "default", shared_rv$sc_manual_colors)
      p_annot <- DimPlot(obj, reduction="umap", group.by=col_use, label=show_lbl, repel=show_lbl, pt.size=0.5) +
        labs(title=paste("SingleR:", col_use)) + ts_theme("minimal") +
        theme(plot.title=element_text(face="bold",size=13))
      if (!is.null(pal_scale)) p_annot <- suppressWarnings(p_annot + pal_scale)
      p_annot
    })

    output$annot_table <- renderDT({
      req(global_data$sc_obj)
      obj  <- global_data$sc_obj
      meta <- obj@meta.data
      singler_cols <- grep(.singler_annotation_column_pattern(), colnames(meta), value=TRUE)  # CQF-2 : motif en un point unique (sc_communication_input.R)
      validate(need(length(singler_cols)>0, "Aucune annotation."))
      col_use <- tail(singler_cols, 1)
      tbl <- as.data.frame(table(Cluster=meta$seurat_clusters, CellType=meta[[col_use]]))
      tbl <- tbl[tbl$Freq > 0, ]
      tbl <- tbl[order(tbl$Cluster, -tbl$Freq), ]
      # FIX UX 2026-11-29 (gate visuel Wave 1) : page_length 15 → 8 — avec
      # données le DT (672 px) débordait le card-body verrouillé (536 px)
      # malgré la chaîne fill (grille layout_columns = min-content). 8 lignes
      # ≈ 450 px tiennent dans le pane ; la pagination gère le reste.
      ts_datatable(tbl, page_length = 8L,
                   filename_base = "sc_annotation_table") %>%
        formatStyle("Freq", background=styleColorBar(range(tbl$Freq),"#18BC9C"),
                    backgroundSize="98% 88%", backgroundRepeat="no-repeat",
                    backgroundPosition="center")
    })

    output$dl_annotation <- downloadHandler(
      filename = function() paste0("annotation_", Sys.Date(), ".csv"),
      content  = function(file) {
        req(global_data$sc_obj)
        meta         <- global_data$sc_obj@meta.data
        singler_cols <- grep(.singler_annotation_column_pattern(), colnames(meta), value=TRUE)  # CQF-2 : motif en un point unique (sc_communication_input.R)
        validate(need(length(singler_cols)>0, "Aucune annotation."))
        write.csv(data.frame(cell_barcode=rownames(meta),
                             seurat_clusters=meta$seurat_clusters,
                             meta[, singler_cols, drop=FALSE],
                             check.names=FALSE),
                  file, row.names=FALSE)
      }
    )

    output$dl_annot_autosave <- downloadHandler(
      filename = function() paste0("sc_annotation_autosave_", Sys.Date(), ".csv"),
      content = function(file) {
        st <- autosave_state_rv()
        if (!is.null(st) && !is.null(st$latest_path) && file.exists(st$latest_path)) {
          file.copy(st$latest_path, file, overwrite = TRUE)
          return(invisible(NULL))
        }
        obj <- global_data$sc_obj
        req(inherits(obj, "Seurat"), exists("ts_sc_annotation_autosave_csv", mode = "function"))
        meta <- obj@meta.data
        cand <- intersect(
          c("cell_type_manual",
            grep(.singler_annotation_column_pattern(), colnames(meta), value = TRUE),
            grep("^predicted\\.", colnames(meta), value = TRUE)),
          colnames(meta)
        )
        lbl_col <- if (length(cand) > 0L) cand[1L] else if ("seurat_clusters" %in% colnames(meta)) "seurat_clusters" else colnames(meta)[1L]
        res <- ts_sc_annotation_autosave_csv(
          obj = obj, label_col = lbl_col, save_dir = autosave_dir,
          keep_history = FALSE, allowed_roots = tempdir()
        )
        file.copy(res$latest_path, file, overwrite = TRUE)
      }
    )

    # M3 / Feature 18: publish sc_annotation export route
    ts_drive_publish_export(global_data, "sc_annotation", function() {
      sc_annotation_export_cell_metadata_csv(shared_rv, global_data)
    })

    # ── LIT-24 : Label-Transfer Calibration & Transition Flow ──────────────
    output$lw5_annot_calib_plot <- renderPlot({
      obj <- global_data$sc_obj
      validate(need(!is.null(obj) && exists("ts_compute_label_transfer_qc", mode = "function"),
                    .tr("Chargez un objet Single-Cell annoté pour voir la calibration.")))
      meta <- obj@meta.data
      sc_cols <- grep(.singler_annotation_column_pattern(), colnames(meta), value = TRUE)
      validate(need(length(sc_cols) > 0L, .tr("Lancez d'abord l'annotation SingleR.")))
      lbl_col <- sc_cols[1L]
      labels <- meta[[lbl_col]]
      clusters <- if ("seurat_clusters" %in% colnames(meta)) meta$seurat_clusters else rep("All", nrow(meta))
      delta_col <- intersect(c("SingleR.delta.next", "delta.next"), colnames(meta))
      score_col <- intersect(c("SingleR.max.score", "predicted.score.max", "prediction.score.max"), colnames(meta))
      res <- ts_compute_label_transfer_qc(
        labels = labels,
        delta_next = if (length(delta_col) > 0L) meta[[delta_col[1L]]] else NULL,
        max_score = if (length(score_col) > 0L) meta[[score_col[1L]]] else NULL,
        clusters = clusters
      )
      ts_plot_label_transfer_qc(res)
    })
  })
}
