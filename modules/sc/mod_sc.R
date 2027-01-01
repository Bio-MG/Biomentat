# =============================================================================
# mod_sc.R  —  Parent Router Module (Step-3.7)
# =============================================================================
# Step-3.6 changes (recap): report_viz_list + traj_reduction in reactiveValues,
# "0. Mapping IDs" panel, saved-viz basket, extended auto-pipeline, pipeline
# status bar + Résumé Pipeline tab.
#
# Step-3.7 changes:
#   [1] Auto-pipeline: secondary t-SNE always computed after UMAP (capped via
#       .AUTO_TSNE_MAX_CELLS, defined in mod_sc_pipeline.R) — same rationale
#       as the standalone "1. Pipeline" module: PCA/UMAP/t-SNE all available
#       in the Viz "Réduction à visualiser" picker without an extra manual run.
#   [2] Auto-pipeline: FindAllMarkers / Gene Correlation steps now run on a
#       RAM-safety-capped subsample (shared_rv$max_cells_heavy, set in
#       "1. Pipeline") instead of always the full object.
#   [3] render_params$traj_genes forwarded to the report (mirrors
#       shared_rv$traj_genes, written live by mod_sc_trajectory.R) so the new
#       "Gènes vs Pseudotemps" report section renders the same genes the user
#       was looking at live.
# =============================================================================

# =============================================================================
# Drive live control — SC auto-pipeline (ONE frozen action)
# =============================================================================
# `sc-btn_auto_pipeline_sc` is NOT drivable: it only calls showModal() (the
# pipeline runs from `sc_ap_confirm` inside that modal, see the observeEvent
# below). The protocol therefore owns its own id — `sc-pipeline-run_auto_pipeline`,
# mirrored in R/core/drive_allowlist.R — dispatched by a counter this module
# publishes. The human modal flow is untouched: zero behaviour change.
#
# These helpers are FILE-LEVEL on purpose. `mod_sc_server()` fans out to ~20
# sibling servers, so `testServer()` on it would need the whole application
# mocked; keeping the logic here lets tests/testthat/test-mod-sc-drive.R drive
# it directly, exactly as test-sc-auto-pipeline.R drives run_sc_auto_pipeline().

.SC_AP_DRIVE_MODULE <- "sc_pipeline"
.SC_AP_DRIVE_BUTTON <- "sc-pipeline-run_auto_pipeline"

# The step vocabulary, CLOSED. `ignored` is not a synonym for `skipped`: a step
# can be SELECTED, attempted, and declined by the pipeline itself (a size guard
# such as .AUTO_TSNE_MAX_CELLS) — that is neither a success nor a failure, and
# collapsing the three would be a lie in either direction.
.SC_AP_DRIVE_STEP_STATES <- c("skipped", "running", "ran", "ignored", "error")

.SC_AP_DRIVE_STEPS <- c("mapping", "qc", "norm", "pca", "clusters", "umap",
                        "tsne", "singler", "markers", "pathway",
                        "correlation", "trajectory")

#' The FROZEN, DECLARED parameter set of the drive action.
#'
#' Equal to the set tests/testthat/test-sc-auto-pipeline.R already runs
#' end-to-end, so the drive path performs a computation the repository has
#' proven rather than a new one. Two choices are deliberate:
#'   * `sc_ap_sketch_preset = "max"` — FULL dataset. The drive must never depend
#'     on a hidden sub-sampling decision.
#'   * `sc_ap_bpcells = FALSE` — the action performs no disk write, so the Drive
#'     channel stays the only thing this path touches outside the session.
#' Every key run_sc_auto_pipeline() reads is present: a missing one would arrive
#' as NULL and silently change a threshold.
.sc_ap_drive_inputs <- function() {
  # M-2 phase 1 (2026-09-30) : DÉLÉGATION au normalisateur pur — les défauts
  # vivent désormais dans R/sc/sc_pipeline.R (une seule source, le canal
  # drive ne garde aucun littéral). Jeu de clés inchangé (22, test figé).
  sc_ap_normalize_params(list())
}

#' Which steps the frozen set asks for. The always-on stages (QC, normalisation,
#' PCA, clustering) have no toggle and are therefore always selected.
.sc_ap_drive_selection <- function() {
  out <- c(
    mapping     = isTRUE(.sc_ap_drive_inputs()$sc_ap_mapping),
    qc          = TRUE,
    norm        = TRUE,
    pca         = TRUE,
    clusters    = TRUE,
    umap        = isTRUE(.sc_ap_drive_inputs()$sc_ap_compute_umap),
    tsne        = isTRUE(.sc_ap_drive_inputs()$sc_ap_compute_umap),
    singler     = isTRUE(.sc_ap_drive_inputs()$sc_ap_singler),
    markers     = isTRUE(.sc_ap_drive_inputs()$sc_ap_markers),
    pathway     = isTRUE(.sc_ap_drive_inputs()$sc_ap_pathway),
    correlation = isTRUE(.sc_ap_drive_inputs()$sc_ap_correlation),
    trajectory  = isTRUE(.sc_ap_drive_inputs()$sc_ap_trajectory)
  )
  out[.SC_AP_DRIVE_STEPS]
}

#' A fresh step recorder.
#'
#' An ENVIRONMENT, never a list: a list is copied on every assignment, so a write
#' from inside a callback would land in a copy and be lost without a warning.
#' (Already paid once on the Spatial pipeline.)
.sc_ap_steps_new <- function(selection) {
  steps <- new.env(parent = emptyenv())
  for (s in .SC_AP_DRIVE_STEPS) {
    assign(s, if (isTRUE(selection[[s]])) "running" else "skipped", envir = steps)
  }
  steps
}

.sc_ap_step_set <- function(steps, step, value) {
  if (!is.character(step) || length(step) != 1L || !step %in% .SC_AP_DRIVE_STEPS) {
    stop("unknown SC auto-pipeline drive step", call. = FALSE)
  }
  if (!is.character(value) || length(value) != 1L ||
      !value %in% .SC_AP_DRIVE_STEP_STATES) {
    stop("unknown SC auto-pipeline drive step state", call. = FALSE)
  }
  assign(step, value, envir = steps)
  invisible(TRUE)
}

.sc_ap_steps_as_list <- function(steps) {
  out <- lapply(.SC_AP_DRIVE_STEPS, function(s) as.character(steps[[s]]))
  names(out) <- .SC_AP_DRIVE_STEPS
  out
}

#' The step record BEFORE any run: nothing has been attempted, so no step may
#' claim work. `.sc_ap_steps_new()` would say `running` for every selected step,
#' which is a lie when no job is in flight; the authoritative "nothing happened
#' yet" signal is the top-level `status = "idle"`, and `skipped` here means "no
#' work was done for this step".
.sc_ap_steps_idle <- function() {
  steps <- new.env(parent = emptyenv())
  for (s in .SC_AP_DRIVE_STEPS) assign(s, "skipped", envir = steps)
  steps
}

#' Derive the per-step outcome from OBSERVABLE state, never from the request.
#'
#' `run_sc_auto_pipeline()` returns nothing and swallows its error (decision B1:
#' the function and its source lock stay untouched), so the only honest record is
#' built from what the session can be seen to hold afterwards. A selected step
#' with no result is reported `error` — the conservative direction: it can never
#' claim a success that cannot be proven. A size guard that fired is `ignored`.
.sc_ap_step_outcomes <- function(obj, selection, produced = list(),
                                 n_genes_before = NA_integer_,
                                 tsne_max = 30000L, traj_max = 100000L) {
  steps  <- .sc_ap_steps_new(selection)
  is_obj <- inherits(obj, "Seurat")
  n_cells <- if (is_obj) ncol(obj) else 0L
  meta <- if (is_obj) obj@meta.data else data.frame()
  reds <- if (is_obj) names(obj@reductions) else character(0)
  has_col <- function(x) is_obj && x %in% colnames(meta)
  mark <- function(step, value) .sc_ap_step_set(steps, step, value)

  nvf <- if (is_obj) {
    length(tryCatch(Seurat::VariableFeatures(obj), error = function(e) character(0)))
  } else 0L

  mark("qc",       if (has_col("percent.mt")) "ran" else "error")
  mark("norm",     if (nvf > 0L) "ran" else "error")
  mark("pca",      if (any(c("pca", "pca.full") %in% reds)) "ran" else "error")
  mark("clusters", if (has_col("seurat_clusters")) "ran" else "error")

  # Mapping rewrites rownames in place; a collapsed duplicate set changes the
  # gene count. An unchanged count means the detector found symbols already, so
  # the step was a deliberate no-op.
  mark("mapping", if (!isTRUE(selection[["mapping"]])) "skipped"
       else if (is_obj && !is.na(n_genes_before) && nrow(obj) != n_genes_before) "ran"
       else "ignored")

  mark("umap", if (!isTRUE(selection[["umap"]])) "skipped"
       else if ("umap" %in% reds) "ran" else "error")
  mark("tsne", if (!isTRUE(selection[["tsne"]])) "skipped"
       else if ("tsne" %in% reds) "ran"
       else if (n_cells > tsne_max) "ignored" else "error")
  mark("singler", if (!isTRUE(selection[["singler"]])) "skipped"
       else if (any(grepl(.singler_annotation_column_pattern(), colnames(meta)))) "ran" else "error")  # CQF-2 : motif en un point unique
  mark("markers", if (!isTRUE(selection[["markers"]])) "skipped"
       else if (isTRUE(produced$markers)) "ran" else "error")
  mark("pathway", if (!isTRUE(selection[["pathway"]])) "skipped"
       else if (isTRUE(produced$pathway)) "ran" else "error")
  mark("correlation", if (!isTRUE(selection[["correlation"]])) "skipped"
       else if (isTRUE(produced$correlation)) "ran" else "error")
  mark("trajectory", if (!isTRUE(selection[["trajectory"]])) "skipped"
       else if (has_col("pseudotime")) "ran"
       else if (n_cells > traj_max) "ignored" else "error")

  .sc_ap_steps_as_list(steps)
}

#' Which optional result slots the shared state holds RIGHT NOW.
#'
#' Presence only — never the content. The gene, cell and sample names these
#' slots carry are exactly what the snapshot disclosure contract forbids, so
#' they are read as booleans and never projected.
.sc_ap_produced <- function(shared_rv) {
  has <- function(slot) {
    !is.null(tryCatch(shiny::isolate(state_get(shared_rv, slot)),
                      error = function(e) NULL))
  }
  list(markers = has("markers_data"),
       pathway = has("pathway_results"),
       correlation = has("correlated_genes"))
}

.sc_ap_count_results <- function(obj, produced) {
  n <- 0L
  if (inherits(obj, "Seurat")) {
    n <- n + sum(c("pca", "pca.full", "umap", "tsne") %in% names(obj@reductions))
    n <- n + sum(c("seurat_clusters", "pseudotime") %in% colnames(obj@meta.data))
  }
  n + sum(vapply(produced, isTRUE, logical(1)))
}

#' The published state, as a CLOSED contract.
#'
#' Eight scalars plus the `steps` slot: nothing here can carry a gene name, a
#' cell id, a coordinate, a cluster label or a path, because nothing here reads
#' one.
 .sc_ap_drive_view <- function(status, elapsed_s = 0, seq = 0L, n_results = 0L,
                                has_data = FALSE, ready = FALSE, steps = NULL,
                                descriptor = NULL, convention = NULL) {
    out <- list(
      module    = .SC_AP_DRIVE_MODULE,
    action    = "run_pipeline",
    status    = as.character(status),
    elapsed_s = as.numeric(elapsed_s),
    seq       = as.integer(seq),
    n_results = as.integer(n_results),
    has_data  = isTRUE(has_data),
    ready     = isTRUE(ready),
      steps     = if (is.null(steps)) {
        .sc_ap_steps_as_list(.sc_ap_steps_idle())
      } else {
        steps
      }
    )
    # See `.sc_markers_drive_view()`. The auto-pipeline counts SEVERAL artefacts,
    # so its convention has to say so, or its number is not comparable with a
    # single-table module's.
    if (!is.null(descriptor)) out$descriptor <- descriptor
    if (!is.null(convention)) out$convention <- as.character(convention)[1L]
    out
  }

#' Run the pipeline for a drive request and report what actually happened.
#'
#' Never throws: the job must reach a terminal state whatever happens, or the
#' agent is left with a `running` job it can never resolve. `close_job` is the
#' module's job-closing callback (it verifies the job id before writing, so a
#' human click can never close an agent's job).
# `inputs` : optionnel — défaut = les défauts drive canoniques. Paramètre de
# test (QW-2) : les fixtures ne survivent pas aux défauts QC canoniques, et un
# scénario drive a toujours le droit de surcharger le QC (contrat des entrées).
.sc_ap_run_drive <- function(global_data, shared_rv, session, sc_log_rv, close_job,
                             inputs = .sc_ap_drive_inputs()) {
  obj_before <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
  n_genes_before <- if (inherits(obj_before, "Seurat")) nrow(obj_before) else NA_integer_
  log_before <- tryCatch(as.character(shiny::isolate(sc_log_rv())),
                         error = function(e) "")

  failed <- FALSE
  tryCatch(
    run_sc_auto_pipeline(inputs, global_data, shared_rv,
                         session, sc_log_rv),
    error = function(e) { ts_log_swallow("mod_sc.sc_ap_run_drive", e); failed <<- TRUE }
  )

  # The swallowed error, recovered from the log. MEASURED in
  # i18n/translation.json: the marker `.tr("\u274c Erreur:")` carries the emoji
  # in BOTH the fr and en values, so it is language-independent — unlike the
  # word that follows it, which is exactly the part a translation may change.
  log_after <- tryCatch(as.character(shiny::isolate(sc_log_rv())),
                        error = function(e) "")
  if (nchar(log_after) > nchar(log_before)) {
    delta <- substr(log_after, nchar(log_before) + 1L, nchar(log_after))
    if (grepl("\u274c", delta, fixed = TRUE)) failed <- TRUE
  }

  obj <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
  produced <- .sc_ap_produced(shared_rv)
  steps <- .sc_ap_step_outcomes(
    obj, .sc_ap_drive_selection(), produced = produced,
    n_genes_before = n_genes_before
  )
  status <- if (isTRUE(failed)) "error" else "done"
  close_job(status,
            if (isTRUE(failed))
              "the SC auto-pipeline reported an error (see the module log)" else NULL)
  list(status = status, steps = steps,
       n_results = .sc_ap_count_results(obj, produced))
}

.SC_ANNOT_DRIVE_MODULE <- "sc_annotation"
.SC_ANNOT_DRIVE_BUTTON <- "sc-annotation-run_annot"

.sc_annot_drive_inputs <- function() {
  list(
    ref_singler = "hpca",
    label_level = "main",
    maxcells = 50000L
  )
}

run_annot <- function(input, global_data, shared_rv, session) {
  obj <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
  if (is.null(obj)) return(list(ok = FALSE, n_results = 0L))
  tryCatch({
    p <- shiny::Progress$new()
    on.exit(p$close(), add = TRUE)
    p$set(message = "Annotation SingleR...", value = 0.1)
    result <- withCallingHandlers(
      .run_singler_safe(obj, input$ref_singler, input$label_level,
                        maxcells = input$maxcells),
      warning = function(w) invokeRestart("muffleWarning")
    )
    col_name <- paste0("SingleR_", input$ref_singler, "_", input$label_level)
    obj[[col_name]] <- result$labels
    Idents(obj) <- result$labels
    global_data$sc_obj <- obj
    shared_rv$active_tab <- "tab_viz"
    list(ok = TRUE,
         n_results = as.integer(length(unique(result$labels))),
         method = as.character(result$method))
  }, error = function(e) list(ok = FALSE, n_results = 0L))
}

 .sc_annot_drive_view <- function(status, elapsed_s = 0, seq = 0L,
                                   n_results = 0L, has_data = FALSE,
                                   ready = FALSE, step = NULL,
                                   descriptor = NULL, convention = NULL) {
    step <- if (is.null(step)) "skipped" else as.character(step)
    if (length(step) != 1L || is.na(step) || !step %in% .SC_AP_DRIVE_STEP_STATES) {
      step <- "error"
    }
    out <- list(
      module = .SC_ANNOT_DRIVE_MODULE,
    action = "run_pipeline",
    status = as.character(status),
    elapsed_s = as.numeric(elapsed_s),
    seq = as.integer(seq),
    n_results = as.integer(n_results),
    has_data = isTRUE(has_data),
    ready = isTRUE(ready),
      steps = list(singler = step)
    )
    # See `.sc_markers_drive_view()`: the descriptor is what gives `n_results` a
    # referent and a convention. ABSENT, never empty, when there is no result.
    if (!is.null(descriptor)) out$descriptor <- descriptor
    if (!is.null(convention)) out$convention <- as.character(convention)[1L]
    out
  }

.sc_annot_drive_ready <- function(global_data) {
  if (is.null(tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL))) {
    return("sc_obj is not loaded")
  }
  TRUE
}

.sc_annot_drive_state <- function(global_data, run_state, last_step = NULL) {
  job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
  pending <- tryCatch(ts_drive_job_pending(), error = function(e) NULL)
  ready <- isTRUE(.sc_annot_drive_ready(global_data))
  obj <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
  n_results <- 0L
  annot_col <- NULL
  if (inherits(obj, "Seurat")) {
    cols <- grep(.singler_annotation_column_pattern(), colnames(obj@meta.data), value = TRUE)  # CQF-2 : motif en un point unique
    if (length(cols)) {
      annot_col <- tail(cols, 1L)
      n_results <- length(unique(obj@meta.data[[annot_col]]))
    }
  }
  current <- if (is.function(run_state)) {
    shiny::isolate(run_state())
  } else {
    as.character(run_state)
  }
  .sc_annot_drive_view(
    status = if (ready) current else "not_ready",
    elapsed_s = if (is.null(pending)) 0 else as.numeric(pending$elapsed_s),
    seq = if (is.null(job)) 0L else as.integer(job$seq),
    n_results = n_results,
    has_data = !is.null(obj),
    ready = ready,
    step = last_step,
    # Annotation has no table, so the referent for its level count is the COLUMN
    # the count came from. NULL when SingleR has not run, and then omitted.
    descriptor = if (is.null(annot_col)) NULL else ts_drive_table_descriptor(
      NULL, kind = "levels", n_levels = n_results, column = annot_col,
      convention = .SC_ANNOT_DRIVE_CONVENTION),
    convention = .SC_ANNOT_DRIVE_CONVENTION
  )
}

.sc_annot_run_drive <- function(global_data, shared_rv, session, close_job) {
  result <- tryCatch(
    run_annot(.sc_annot_drive_inputs(), global_data, shared_rv, session),
    error = function(e) { ts_log_swallow("mod_sc.sc_annot_run_drive", e); list(ok = FALSE, n_results = 0L) }
  )
  ok <- isTRUE(result$ok)
  n_results <- suppressWarnings(as.integer(result$n_results %||% 0L))
  if (length(n_results) != 1L || is.na(n_results) || n_results < 0L) n_results <- 0L
  if (!ok) n_results <- 0L
  status <- if (ok) "done" else "error"
  close_job(status, if (ok) NULL else "the SC annotation action reported an error")
  list(status = status, n_results = n_results,
       step = if (ok) "ran" else "error")
}

.SC_MARKERS_DRIVE_MODULE <- "sc_markers"
.SC_MARKERS_DRIVE_BUTTON <- "sc-markers-run_markers"

.sc_markers_drive_inputs <- function() {
  list(
    marker_test = "wilcox",
    marker_min_pct = 0.10,
    marker_logfc = 0.25,
    group_col = "seurat_clusters",
    max_per_group = 5000L,
    only_pos = TRUE,
    verbose = FALSE
  )
}

run_markers <- function(input, global_data, shared_rv, session) {
  obj <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
  if (is.null(obj)) return(list(ok = FALSE, n_results = 0L))
  tryCatch({
    p <- shiny::Progress$new()
    on.exit(p$close(), add = TRUE)
    p$set(message = "Recherche Marqueurs...", value = 0.3)
    groups <- obj@meta.data[[input$group_col]]
    if (length(unique(groups)) < 2L) {
      stop(errorCondition("Au moins 2 groupes nécessaires",
                          class = "sc_markers_error"))
    }
    Idents(obj) <- as.factor(groups)
    sub_res <- subsample_seurat_for_analysis(
      obj, max_per_group = input$max_per_group,
      group_col = input$group_col
    )
    obj_use <- sub_res$object
    Idents(obj_use) <- as.factor(obj_use@meta.data[[input$group_col]])
    bpc <- tryCatch(optimize_bpcells_for_markers(obj_use), error = function(e) NULL)
    if (!is.null(bpc) && isTRUE(bpc$transposed)) {
      obj_use <- bpc$object
      Idents(obj_use) <- as.factor(obj_use@meta.data[[input$group_col]])
      session$onSessionEnded(function() unlink(bpc$dir, recursive = TRUE))
    }
    p$set(0.6, "FindAllMarkers...")
    markers <- if (exists("sc_fast_find_all_markers", mode = "function")) {
      sc_fast_find_all_markers(
        obj_use,
        test.use = input$marker_test,
        min.pct = input$marker_min_pct,
        logfc.threshold = input$marker_logfc,
        only.pos = input$only_pos,
        verbose = input$verbose
      )
    } else {
      FindAllMarkers(
        obj_use,
        test.use = input$marker_test,
        min.pct = input$marker_min_pct,
        logfc.threshold = input$marker_logfc,
        only.pos = input$only_pos,
        verbose = input$verbose
      )
    }
    if (is.null(markers) || nrow(markers) == 0L) {
      shared_rv$markers_data <- NULL
      return(list(ok = TRUE, n_results = 0L))
    }
    markers <- as.data.frame(markers)
    rownames(markers) <- NULL
    markers <- .normalize_marker_cols(markers)
    markers <- markers[order(markers$p_val_adj, -abs(markers$avg_log2FC)), ]
    shared_rv$markers_data <- markers
    shared_rv$active_tab <- "tab_table"
    list(ok = TRUE, n_results = as.integer(nrow(markers)))
  }, error = function(e) { ts_log_swallow("mod_sc.sc_markers_compute", e); list(ok = FALSE, n_results = 0L) })
}

#' The declared CONVENTION behind each SC module's `n_results`.
#'
#' A FIXED string per module, never derived from the data, so two modules' counts
#' are comparable and an agent can tell what the number means. `bulk_de` already
#' shipped one for its `n_significant` ("padj < 0.05 & |log2FoldChange| > 1"); SC
#' had none, which was the measured gap (2026-09-27) this slice closes.
#'
#' ⚠️ EACH constant lives in the file of the probe that uses it, not here.
#' `.SC_PATHWAYS_DRIVE_CONVENTION` was first declared here and the real pathways
#' state probe then died with "object not found" in three test blocks, because
#' `test-mod-sc-pathways-drive.R` sources `mod_sc_pathways.R` and not this file. A
#' shared block of conventions is the obvious place to put them and the wrong one.
#' @noRd
.SC_MARKERS_DRIVE_CONVENTION   <- "rows of the marker table (one row per gene x cluster)"
.SC_ANNOT_DRIVE_CONVENTION     <- "unique levels of the annotation column named in `column`"
.SC_AP_DRIVE_CONVENTION        <- "number of pipeline artefacts produced (not rows)"

# ── DSTV-1b (§8.4) : lectures SURFACE pour les scalaires business_state ──────
# Le module possède l'objet : lire ncol() et la colonne méta seurat_clusters
# (précédent barre de statut, mod_sc.R:1252-1256) est un accès surface —
# JAMAIS une matrice (pas de GetAssayData/@assays ; clause drive
# tools/_drive/README.md:108-115 : la couche drive, elle, ne voit jamais
# l'objet — les scalaires arrivent publiés, décision §8.4). Chaque lecture
# est défensive : entrée malformée → NULL, jamais une exception (la
# publication ne peut pas casser le run).
.sc_feed_ncol <- function(obj) {
  tryCatch({
    v <- ncol(obj)
    if (is.null(v)) NULL else as.numeric(v)[1]
  }, error = function(e) NULL)
}

.sc_feed_nclusters <- function(obj) {
  tryCatch({
    if (is.null(obj)) return(NULL)
    meta <- obj@meta.data
    if (!"seurat_clusters" %in% colnames(meta)) return(NULL)
    v <- as.numeric(length(unique(meta$seurat_clusters)))[1]
    if (is.finite(v)) v else NULL
  }, error = function(e) NULL)
}
 .sc_markers_drive_view <- function(status, elapsed_s = 0, seq = 0L,                                  n_results = 0L, has_data = FALSE,
                                  ready = FALSE, step = NULL,
                                  descriptor = NULL, convention = NULL) {
  step <- if (is.null(step)) "skipped" else as.character(step)
  if (length(step) != 1L || is.na(step) || !step %in% .SC_AP_DRIVE_STEP_STATES) {
    step <- "error"
  }
  out <- list(
    module = .SC_MARKERS_DRIVE_MODULE,
    action = "run_pipeline",
    status = as.character(status),
    elapsed_s = as.numeric(elapsed_s),
    seq = as.integer(seq),
    n_results = as.integer(n_results),
    has_data = isTRUE(has_data),
    ready = isTRUE(ready),
    steps = list(markers = step)
  )
  # The DESCRIPTOR. Without it `n_results` is a number with no subject: an agent
  # cannot tell WHICH markers, nor interpret the count, nor compare it with another
  # module's. MEASURED gap, 2026-09-27. Bounded by construction (see
  # `ts_drive_table_descriptor()`) and PROJECTED on the wire by
  # `ts_drive_module_states()`, which passes a probe's list WHOLE. Both fields are
  # ABSENT rather than empty when there is no result, so "no descriptor" is never
  # confused with "an empty result".
  if (!is.null(descriptor)) out$descriptor <- descriptor
  if (!is.null(convention)) out$convention <- as.character(convention)[1L]
  out
}

.sc_markers_drive_ready <- function(global_data) {
  if (is.null(tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL))) {
    return("sc_obj is not loaded")
  }
  TRUE
}

.sc_markers_drive_state <- function(global_data, shared_rv, run_state,
                                    last_step = NULL) {
  job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
  pending <- tryCatch(ts_drive_job_pending(), error = function(e) NULL)
  ready <- isTRUE(.sc_markers_drive_ready(global_data))
  obj <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
  markers <- tryCatch(shiny::isolate(shared_rv$markers_data), error = function(e) NULL)
  n_results <- if (is.data.frame(markers)) nrow(markers) else 0L
  current <- if (is.function(run_state)) {
    shiny::isolate(run_state())
  } else {
    as.character(run_state)
  }
  if (length(current) != 1L || is.na(current)) current <- "idle"
    .sc_markers_drive_view(
      status = if (ready) current else "not_ready",
      elapsed_s = if (is.null(pending)) 0 else as.numeric(pending$elapsed_s),
      seq = if (is.null(job)) 0L else as.integer(job$seq),
      n_results = n_results,
      has_data = !is.null(obj),
      ready = ready,
      step = last_step,
      # The schema of the table `n_results` counts, so the number has a referent.
      # NULL when there is no table, which the view then OMITS - a probe that never
      # ran must not publish a "0 rows, 0 columns" descriptor that reads like an
      # empty result.
      descriptor = ts_drive_table_descriptor(
        markers, convention = .SC_MARKERS_DRIVE_CONVENTION),
      convention = .SC_MARKERS_DRIVE_CONVENTION
    )
}

.sc_markers_run_drive <- function(global_data, shared_rv, session, close_job) {
  result <- tryCatch(
    run_markers(.sc_markers_drive_inputs(), global_data, shared_rv, session),
    error = function(e) { ts_log_swallow("mod_sc.sc_markers_run_drive", e); list(ok = FALSE, n_results = 0L) }
  )
  ok <- isTRUE(result$ok)
  n_results <- suppressWarnings(as.integer(result$n_results %||% 0L))
  if (length(n_results) != 1L || is.na(n_results) || n_results < 0L) n_results <- 0L
  if (!ok) n_results <- 0L
  status <- if (ok) "done" else "error"
  close_job(status, if (ok) NULL else "the SC marker action reported an error")
  list(status = status, n_results = n_results,
       step = if (ok) "ran" else "error")
}

# ── 2J (O28) : largeur de la sidebar paramétrable ────────────────────────────
# Constat 2J (packet round-7) : à HEAD la sidebar était figée `width = 420`
# (mod_sc.R:571) — 30,7 % d'un écran 1366 px. La largeur devient PARAMÉTRABLE :
# option globale `ts.sc_sidebar_width` (posée dans global.R/app.R, sans y
# toucher) ou argument `sidebar_width` de mod_sc_ui(), bornée [240, 720] px
# pour écarter toute valeur cassant le layout. ⚠️ Le mécanisme réactif
# complet (toggle ◀/▶ + tiroirs offcanvas) est le constat 2L — batch B4,
# PAS ici ; cette passe rend la valeur paramétrable et validée.
.sc_sidebar_width <- function(x = getOption("ts.sc_sidebar_width", 420)) {
  w <- suppressWarnings(as.integer(x))
  if (length(w) != 1L || is.na(w)) return(420L)
  max(240L, min(720L, w))
}

# ── 2K (O28) : panneaux d'accordéon à replier une fois leurs étapes validées ─
# Constat 2K : à HEAD `git grep accordion_panel_close` sur modules/ + tools/
# renvoyait 0 hit — les panneaux de la sidebar restaient ouverts après
# validation, obligeant à scroller en continu (spéc §2.22). Fonction pure,
# testable headless : état des étapes -> liste (id accordéon -> valeurs de
# panneaux à replier). Les signaux d'état sont ceux de la barre de statut
# pipeline (output$sc_pipeline_status_bar) : percent.mt (QC), VariableFeatures
# (normalisation), seurat_clusters (clustering), markers_data (marqueurs).
.sc_acc_panels_to_close <- function(qc_done, norm_done, cluster_done,
                                    markers_done) {
  close <- list()
  # Panneau « 1. Pipeline » (acc_prep) : tronc QC + Normalisation + Clustering.
  if (isTRUE(qc_done) && isTRUE(norm_done) && isTRUE(cluster_done)) {
    close$acc_prep <- "1_pipeline"
  }
  # Panneau « 4. Marqueurs » (acc_analyse) : résultats FindAllMarkers posés
  # (écrits par le module manuel mod_sc_markers.R:329 OU l'auto-pipeline
  # sc_pipeline.R:661).
  if (isTRUE(markers_done)) {
    close$acc_analyse <- "4_markers"
  }
  close
}

# ── 3A (O28, spéc §2.11) : retour visuel des seuils QC ───────────────────────
# Constat 3A (packet round-7 ; SC-1 + UX-1 du live audit 2026-10-28) : les
# seuils réellement appliqués par le QC ne sont ni dessinés sur les violons
# (aucun hline/abline à HEAD) ni rappelés nulle part dans les résultats, et le
# compte « retirées: » du log est coupé par la largeur de colonne. Trois
# livrables (recommandation §5.1 du live audit) : lignes de seuil sur les
# violons + rappel des seuils + compte complet.
#
# ⚠️ Honnêteté (thème O28) : seules les valeurs RÉELLEMENT APPLIQUÉES par le
# dernier pipeline auto sont tracées. Les sliders du pipeline manuel vivent
# dans mod_sc_pipeline.R (hors périmètre B2) — leurs valeurs ne sont pas
# lisibles d'ici ; un run manuel est donc signalé comme tel, avec un pointeur
# vers le panneau où les seuils sont configurés, JAMAIS avec des chiffres
# supposés. Le moteur (`sc_pipeline_qc`, sc_pipeline.R:237-245) porte le
# snapshot exact (min_genes/max_genes/max_mt + n_removed/n_remaining) — la
# capture est faite aux 4 sites de lancement de mod_sc.R (voir serveur).
.sc_qc_threshold_lines <- function(applied) {
  if (!is.list(applied) || !identical(applied$source, "auto")) return(NULL)
  num <- function(x) suppressWarnings(as.numeric(if (is.null(x)) NA_real_ else x))
  rows <- list()
  add_line <- function(feature, y, label) {
    if (length(y) != 1L || is.na(y) || !is.finite(y)) return(invisible(NULL))
    rows[[length(rows) + 1L]] <<- data.frame(
      feature = feature, y = as.numeric(y), label = label,
      stringsAsFactors = FALSE)
  }
  add_line("nFeature_RNA", num(applied$min_genes), "min")
  add_line("nFeature_RNA", num(applied$max_genes), "max")
  add_line("percent.mt",   num(applied$max_mt),    "max")
  if (!length(rows)) NULL else do.call(rbind, rows)
}

# Violons QC avec seuils tracés : SEULE la présentation change — le rendu
# Seurat (VlnPlot, groupement par identité, pt.size = 0, palette cohérente
# avec l'UMAP — point positif à préserver du live audit §3) est conservé
# feature par feature ; patchwork (déjà requis par Seurat, global.R:73)
# réassemble en une ligne de 3. Une feature absente du meta.data est ignorée
# au lieu de faire échouer le rendu.
.sc_qc_violin_plot <- function(obj, applied, palette = "default", manual_colors = NULL) {
  feats <- intersect(c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                     colnames(obj@meta.data))
  if (!length(feats)) {
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "Aucune métrique QC (nFeature_RNA / nCount_RNA / percent.mt) dans meta.data",
                        size = 4) +
      ggplot2::theme_void())
  }
  lines <- .sc_qc_threshold_lines(applied)
  cols_vec <- NULL
  if (!identical(palette %||% "default", "default") && exists("sc_discrete_colors", mode = "function")) {
    id_lvls <- levels(factor(SeuratObject::Idents(obj)))
    cols_vec <- sc_discrete_colors(id_lvls, palette = palette, manual_colors = manual_colors)
  }
  plots <- lapply(feats, function(f) {
    p <- Seurat::VlnPlot(obj, features = f, pt.size = 0, cols = cols_vec)
    if (!is.null(lines)) {
      lf <- lines[lines$feature == f, , drop = FALSE]
      if (nrow(lf)) {
        p <- p + ggplot2::geom_hline(data = lf,
                                     ggplot2::aes(yintercept = .data$y),
                                     colour = "#C0392B", linetype = "dashed",
                                     linewidth = 0.5)
      }
    }
    p
  })
  if (length(plots) == 1L) return(plots[[1L]])
  patchwork::wrap_plots(plots, ncol = 3L)
}

# Lignes de rappel : forme canonique consommée par le serveur (traduction
# .tr) — pure et testable headless. kind = applied | manual | skipped | none.
.sc_qc_recall_lines <- function(applied) {
  if (is.null(applied)) return(list(kind = "none"))
  if (isTRUE(applied$source == "manual")) return(list(kind = "manual"))
  num <- function(x) suppressWarnings(as.numeric(if (is.null(x)) NA_real_ else x))
  if (is.na(num(applied$min_genes))) return(list(kind = "skipped"))
  list(kind = "applied",
       min_genes = num(applied$min_genes), max_genes = num(applied$max_genes),
       max_mt = num(applied$max_mt),
       n_removed = applied$n_removed, n_remaining = applied$n_remaining)
}

# P3.1 (O28 / UIUX_SINGLECELL_FLAW_TRIAGE RC2): Canonical Step <-> Result Tab
# mapping for Single-Cell workflow unification (Spatial-inspired 1-step-at-a-time).
# P2-ÉTAPE 2 (proposal PROPOSAL_UX_UI_HARMONISATION_WORKFLOW_2026-11-15,
# arbitrage opérateur « you decide ») : numérotation SC alignée sur les MENUS
# de résultats (numérotés 1-5 dans le navset). Chaque étape porte le numéro du
# menu où vit son résultat : 1a-1d (Exploration), 2a-2b (Différentiel & DA),
# 3a-3c (Réseaux & Signalisation — la Communication DÉMÉNAGE du groupe
# Dynamique vers Analyse : son résultat vit dans « 3 · Réseaux »), 4a-4b
# (Dynamique), 5a-5b (Contrôle & Rapports). La préparation (mapping/pipeline/
# métadonnées/datasets) est DÉNUMÉROTÉE — ce sont des outils amont, pas des
# étapes de résultat. Les `value` (0_mapping, 2_annotation, 8b_communication,
# 8_da_merged…) sont INTANGIBLES (pins drive) — seuls les libellés, ce map et
# le groupe d'accordéon de la Communication changent.
.SC_STEP_TAB_MAP <- list(
  "0_autopipeline"      = list(group = "grp_prep",      acc = "acc_prep",      tab = "tab_summary",          label_key = "Pipeline auto (1 clic)"),
  "1_pipeline"          = list(group = "grp_prep",      acc = "acc_prep",      tab = "tab_qc",               label_key = "Pipeline (QC → UMAP)"),
  "2_annotation"        = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_annotation",       label_key = "1a. Annotation"),
  "2b_rarity"           = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_rarity",           label_key = "1b. Rareté par population"),
  "3_viz"               = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_viz",              label_key = "1c. Visualisation"),
  "4_markers"           = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_table",            label_key = "1d. Marqueurs"),
  "5_corr"              = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_correlation",      label_key = "3a. Gene Correlation"),
  "6_pathway"           = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_pathway",          label_key = "3b. Pathway Enrichment"),
  "7_trajectory"        = list(group = "grp_dynamique", acc = "acc_dynamique", tab = "tab_trajectory",       label_key = "4a. Trajectory Analysis"),
  "8_velocity"          = list(group = "grp_dynamique", acc = "acc_dynamique", tab = "tab_velocity",         label_key = "4b. Vélocité ARN — orientation des trajectoires"),
  "8b_communication"    = list(group = "grp_analyse",   acc = "acc_analyse",   tab = "tab_communication",    label_key = "3c. Communication (import)"),
  "4b_pseudobulk"       = list(group = "grp_abondance", acc = "acc_abondance", tab = "tab_pseudobulk",       label_key = "2a. Pseudobulk — agrégation des cellules par échantillon"),
  "8_da_merged"         = list(group = "grp_abondance", acc = "acc_abondance", tab = "tab_da_design",        label_key = "2b. Abondance différentielle — design, méthodes & vues croisées"),
  "9_report"            = list(group = "grp_livrables", acc = "acc_livrables", tab = "tab_report_complete",  label_key = "Rapport Complet"),
  "9b_report_consolide" = list(group = "grp_livrables", acc = "acc_livrables", tab = "tab_report_consolide", label_key = "Rapport consolidé")
)

.SC_STEP_ORDER <- names(.SC_STEP_TAB_MAP)

.sc_breadcrumb_step_index <- function(step, step_order = .SC_STEP_ORDER) {
  if (is.null(step) || !length(step)) return(1L)
  idx <- match(as.character(step[1L]), step_order)
  if (is.na(idx)) 1L else as.integer(idx)
}

.sc_breadcrumb_adjacent_step <- function(step, direction = c("prev", "next"),
                                         step_order = .SC_STEP_ORDER) {
  direction <- match.arg(direction)
  if (is.null(step) || !length(step)) return(NULL)
  idx <- match(as.character(step[1L]), step_order)
  if (is.na(idx)) return(NULL)
  if (identical(direction, "prev")) {
    if (idx > 1L) step_order[idx - 1L] else NULL
  } else {
    if (idx < length(step_order)) step_order[idx + 1L] else NULL
  }
}

.sc_step_lock_reason <- function(step_key, sc_obj = NULL) {
  if (is.null(step_key) || !length(step_key) || is.na(step_key[1L])) return(NULL)
  step_key <- as.character(step_key[1L])
  if (identical(step_key, .SC_STEP_ORDER[1L])) return(NULL)
  if (is.null(sc_obj)) {
    return("Aucun objet Single-Cell chargé.")
  }
  if (identical(step_key, "1_pipeline")) return(NULL)
  meta <- tryCatch(sc_obj@meta.data, error = function(e) NULL)
  reds <- tryCatch(names(sc_obj@reductions), error = function(e) character(0))
  has_reduction <- any(c("pca", "pca.full", "umap", "tsne") %in% reds)
  has_clusters <- is.data.frame(meta) && "seurat_clusters" %in% colnames(meta)
  if (!has_reduction || !has_clusters) {
    return("Réduction non trouvée. Lancez le pipeline d'abord.")
  }
  NULL
}

.sc_breadcrumb_ui_tag <- function(ns, step, tr = function(x) x,
                                  step_order = .SC_STEP_ORDER,
                                  reason_key = NULL) {
  idx <- .sc_breadcrumb_step_index(step, step_order = step_order)
  step_key <- step_order[idx]
  info <- .SC_STEP_TAB_MAP[[step_key]]
  lbl <- tr(info$label_key)
  div(
    class = "ts-sc-step-sync-bar",
    div(
      class = "d-flex align-items-center gap-2 text-truncate",
      span(class = "small text-muted fw-semibold text-truncate", lbl),
      if (!is.null(reason_key)) {
        span(
          class = "badge bg-warning-subtle text-warning-emphasis border border-warning-subtle text-truncate",
          "\U0001F512 ", tr(reason_key)
        )
      }
    ),
    div(
      class = "d-flex align-items-center gap-1 flex-shrink-0",
      actionButton(ns("btn_prev_step"), NULL, icon = icon("chevron-left"),
                   class = paste("btn-sm btn-outline-secondary py-0 px-2",
                                 if (idx <= 1L) "disabled")),
      span(class = "text-muted small px-1", sprintf("%d / %d", idx, length(step_order))),
      actionButton(ns("btn_next_step"), NULL, icon = icon("chevron-right"),
                   class = paste("btn-sm btn-outline-secondary py-0 px-2",
                                 if (idx >= length(step_order)) "disabled")),
      actionButton(ns("sc_sync_open_step"), NULL, icon = icon("sliders"),
                   title = tr("Synchroniser le panneau latéral avec cet onglet"),
                   class = "btn-sm btn-outline-primary py-0 px-2 flex-shrink-0")
    )
  )
}

.sc_step_to_tab_map <- function(step, da_tab = NULL, da_method_tab = NULL) {
  if (is.null(step) || !nzchar(as.character(step[1]))) return(NULL)
  s <- as.character(step[1])
  if (identical(s, "8_da_merged")) {
    if (identical(da_tab, "da_cross")) return("tab_da_cross")
    if (identical(da_tab, "da_methods")) {
      if (identical(da_method_tab, "da_sccoda")) return("tab_da_sccoda")
      return("tab_da_milo")
    }
    return("tab_da_design")
  }
  entry <- .SC_STEP_TAB_MAP[[s]]
  if (is.null(entry)) return(NULL)
  entry$tab
}

.sc_tab_to_step_info <- function(tab) {
  if (is.null(tab) || !nzchar(as.character(tab[1]))) return(NULL)
  t <- as.character(tab[1])
  if (t %in% c("tab_da_design", "tab_da_milo", "tab_da_sccoda", "tab_da_cross")) {
    e <- .SC_STEP_TAB_MAP[["8_da_merged"]]
    return(list(group = e$group, acc = e$acc, panel = "8_da_merged", label_key = e$label_key))
  }
  for (nm in names(.SC_STEP_TAB_MAP)) {
    e <- .SC_STEP_TAB_MAP[[nm]]
    if (identical(e$tab, t)) {
      return(list(group = e$group, acc = e$acc, panel = nm, label_key = e$label_key))
    }
  }
  NULL
}

# Pure helper: compute which sidebar step, accordions, and DA sub-tabs need
# resynchronization when main_tabs changes (including nav_menu dropdown clicks).
.sc_tab_sync_plan <- function(tab, current_step, open_workflow = NULL,
                              open_acc_panel = NULL, da_tab = NULL,
                              da_method_tab = NULL) {
  if (is.null(tab) || length(tab) != 1L || is.na(tab) || !nzchar(tab)) return(NULL)
  info <- .sc_tab_to_step_info(tab)
  if (is.null(info)) return(NULL)

  last_panel <- function(x) {
    if (is.null(x) || !length(x)) return(NULL)
    val <- as.character(utils::tail(x, 1L))
    if (length(val) != 1L || is.na(val) || !nzchar(val)) NULL else val
  }

  need_step <- !identical(info$panel, current_step)
  need_workflow <- !identical(last_panel(open_workflow), info$group)
  need_acc <- !identical(last_panel(open_acc_panel), info$panel)

  target_da_tab <- NULL
  target_da_method_tab <- NULL
  need_da_tab <- FALSE
  need_da_method_tab <- FALSE
  if (identical(info$panel, "8_da_merged")) {
    if (identical(tab, "tab_da_cross")) {
      target_da_tab <- "da_cross"
    } else if (tab %in% c("tab_da_milo", "tab_da_sccoda")) {
      target_da_tab <- "da_methods"
      target_da_method_tab <- if (identical(tab, "tab_da_sccoda")) "da_sccoda" else "da_milo"
      need_da_method_tab <- !identical(da_method_tab, target_da_method_tab)
    } else {
      target_da_tab <- "da_design"
    }
    need_da_tab <- !identical(da_tab, target_da_tab)
  }

  list(
    info = info,
    need_step = need_step,
    need_workflow = need_workflow,
    need_acc = need_acc,
    need_da_tab = need_da_tab,
    target_da_tab = target_da_tab,
    need_da_method_tab = need_da_method_tab,
    target_da_method_tab = target_da_method_tab,
    need_guard = isTRUE(need_step || need_acc || need_da_tab || need_da_method_tab)
  )
}

# Pure helper: H1 anti-ping-pong echo check (0.6s window).
.sc_sync_is_echo <- function(step, guard_step, guard_ts, now_ts, window_s = 0.6) {
  !is.null(guard_step) &&
    identical(step, guard_step) &&
    (now_ts - (guard_ts %||% 0)) < window_s
}

# Pure helper: reactive CSS for workflow_display_mode == "specialise".
# Keeps grp_prep visible in #acc_workflow and only hides sibling items in
# non-prep nested accordions so 0_autopipeline & 0_mapping stay reachable.
.sc_wf_mode_css <- function(ns, step, info) {
  if (is.null(info)) return(NULL)
  css <- sprintf(
    "#%s > .accordion-item:not([data-value='%s']):not([data-value='grp_prep']) { display: none; }",
    ns("acc_workflow"), info$group
  )
  if (!identical(info$acc, "acc_prep")) {
    css <- paste0(
      css, "\n",
      sprintf("#%s > .accordion-item:not([data-value='%s']) { display: none; }",
              ns(info$acc), step)
    )
  }
  css
}

# Pure helper: compact pipeline progress items derived from existing SC
# object / shared_rv completion signals (no Shiny or Seurat dependency).
.sc_pipeline_progress_items <- function(state_list) {
  if (is.null(state_list) || !is.list(state_list)) state_list <- list()
  has_val <- function(x) {
    if (is.null(x)) return(FALSE)
    if (is.data.frame(x) || is.matrix(x)) return(nrow(x) > 0L)
    length(x) > 0L
  }
  meta_cols <- if (is.null(state_list$meta_cols)) character(0) else as.character(state_list$meta_cols)
  red_names <- if (is.null(state_list$reductions)) character(0) else as.character(state_list$reductions)
  mk <- function(code, step, short, label, done, i18n_key = TRUE) {
    done <- isTRUE(done)
    list(
      code     = code,
      step     = step,
      short    = short,
      label    = label,
      done     = done,
      symbol   = if (done) "\u2705" else "\u26aa",
      i18n_key = isTRUE(i18n_key)
    )
  }
  annot_done <- isTRUE(state_list$has_annot)
  if (!annot_done && length(meta_cols) > 0L &&
      exists(".singler_annotation_column_pattern", mode = "function")) {
    annot_done <- any(grepl(.singler_annotation_column_pattern(), meta_cols))
  }
  list(
    mk("qc",      "1a", "QC",    "QC",        isTRUE(state_list$qc_done) || ("percent.mt" %in% meta_cols)),
    mk("norm",    "1b", "Norm",  "Norm",      isTRUE(state_list$has_var_features)),
    mk("cluster", "1c", "Clust", "Cluster",   isTRUE(state_list$cluster_done) || ("seurat_clusters" %in% meta_cols)),
    mk("umap",    "1d", "UMAP",  "UMAP",      isTRUE(state_list$umap_done) || ("umap" %in% red_names)),
    mk("annot",   "2",  "Annot", "Annot",     annot_done),
    mk("markers", "3",  "Marq",  "Marqueurs", has_val(state_list$markers_data))
  )
}

mod_sc_ui <- function(id, sidebar_width = .sc_sidebar_width()) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(
      # 2J (O28) : width paramétrable (voir .sc_sidebar_width ci-dessus) —
      # était figé à 420.
      width = sidebar_width, title = i18n$t("Single-Cell Workflow"),
      # 3A (O28, UX-1) + P3.1 : single scroll owner (.bslib-card > .tab-content > .tab-pane)
      # et repli des lignes <pre> dans les deux panneaux (placés DANS sidebar pour émission DOM).
      tags$style(HTML(paste0(
        ".sc-auto-log-wrap pre, #", ns("acc_workflow"), " pre, .bslib-card:has(#", ns("main_tabs"), ") pre { white-space: pre-wrap; overflow-wrap: anywhere; max-width: 100%; }\n",
        ".bslib-card:has(#", ns("main_tabs"), ") > .tab-content > .tab-pane { overflow-y: auto; overflow-x: hidden; }\n",
        ".bslib-card:has(#", ns("main_tabs"), ") > .tab-content > .tab-pane .card { min-height: min-content; }\n",
        ".bslib-card:has(#", ns("main_tabs"), ") .card-header:has(.card-header-pills) { flex-wrap: wrap; gap: 0.4rem; }\n",
        ".bslib-card:has(#", ns("main_tabs"), ") .card-header-pills { flex-wrap: wrap; max-width: 100%; margin-left: 0; }\n",
        ".ts-sc-step-sync-bar { display: flex; align-items: center; justify-content: space-between; gap: 0.35rem; padding: 0.12rem 0.5rem; min-height: 26px; background: #f8f9fa; border-bottom: 1px solid #e9ecef; font-size: 0.76rem; }\n",
        "#", ns("acc_workflow"), " .accordion-body { padding: 0.5rem 0.65rem; }\n",
        "#", ns("acc_workflow"), " .accordion-button { padding: 0.45rem 0.75rem; }\n",
        ".ts-sc-side-head { position: sticky; top: 0; z-index: 3; background: var(--bs-body-bg, #fff); padding-bottom: 0.35rem; margin-bottom: 0.35rem; }\n",
        ".ts-sc-side-head::after { content: \"\"; display: block; position: absolute; left: -0.5rem; right: -0.5rem; bottom: 0; height: 1px; background: var(--bs-border-color, #dee2e6); }\n",
        paste0("#", ns("annotation"), "-annotation_out_tabs { flex-wrap: wrap; margin-left: 0 !important; max-width: 100%; }")
      ))),
      div(class = "ts-sc-side-head",
          # LOT 1 (V1.x UX): paradigm badge — auto-pipeline exists, manual steps stay optional.
          div(class = "alert alert-success", style = "font-size:0.78rem;padding:5px;margin-bottom:5px;",
              icon("bolt"), " ", i18n$t("Auto-pipeline disponible — les étapes manuelles restent optionnelles")),
          div(class = "alert alert-info", style = "font-size:0.8rem;padding:5px;margin-bottom:4px;",
              bsicons::bs_icon("info-circle"), " ", i18n$t("Étapes séquentielles recommandées.")),
          uiOutput(ns("sc_progress_ribbon_ui"))),
      # Mutualized auto-pipeline paradigm (V1.x UX): in EVERY domain the 1-click
      # auto pipeline is the FIRST accordion panel (0.), manual steps follow.
      accordion(
        id = ns("acc_workflow"), open = "grp_prep", multiple = FALSE,
        # ── LOT 2 (V1.x UX): 5 parent sections replace the flat 17-panel list.
        # Section bodies are nested accordions; every historical panel value is
        # preserved (0_mapping, 1_pipeline, ..., 9b_report_consolide).
        # ── 1. Préparation ────────────────────────────────────────────────
        accordion_panel(i18n$t("Préparation"), icon = icon("layer-group"), value = "grp_prep",
          accordion(id = ns("acc_prep"), open = "1_pipeline", multiple = FALSE,
            # Mutualized paradigm (V1.x UX): auto pipeline first, same panel
            # title/position as Bulk and Spatial (ids unchanged).
            accordion_panel(i18n$t("0. Pipeline auto"), icon = icon("bolt"),
                            value = "0_autopipeline",
                            # P1-9 (fix 2026-11-07, plan post-E2E #9) : le texte
                            # « Lancer Pipeline » matchait 2 boutons — celui-ci
                            # (ouvre une MODAL de paramètres) et le vrai launcher
                            # manuel mod_sc_pipeline.R « Lancer Pipeline » ;
                            # renommé pour lever la collision (automation/drive
                            # matche par texte). Clé i18n nouvelle (append scopé),
                            # l'ancienne reste au fichier (append-only).
                            actionButton(ns("btn_auto_pipeline_sc"), i18n$t("▶ Pipeline guidé (paramètres)"),
                                         class = "btn-outline-success w-100 mb-1"),
                            uiOutput(ns("sc_ap_inline_ui")),
                            shinyjs::hidden(actionButton(
                              ns("btn_cancel_sc_pipeline"),
                              i18n$t("Annuler le calcul"),
                              icon = icon("stop"),
                              class = "btn-outline-danger btn-sm w-100 mb-1"
                            )),
                            # 3A (O28, UX-1) : le compte « retirées: » du log est
                            # la valeur la plus importante du QC — `pre` ne doit
                            # JAMAIS la couper par la largeur de colonne. Le
                            # conteneur force le repli des lignes longues
                            # (white-space: pre-wrap) au lieu de la troncature
                            # mesurée (« ✓ QC : 2698 cellules (retirées: »).
                            div(class = "mt-2", uiOutput(ns("sc_ap_status_ui"))),
                            div(class = "sc-auto-log-wrap",
                                div(class = "bg-light border rounded p-2 mt-1",
                                    style = "max-height:220px; overflow-y:auto; white-space:pre-wrap; font-family:monospace; font-size:0.8rem;",
                                    verbatimTextOutput(ns("sc_auto_log"), placeholder = TRUE)))),
            accordion_panel(i18n$t("0. Mapping IDs (Optionnel)"), icon = icon("arrows-rotate"),
                            value = "0_mapping",
                            mod_sc_mapping_ui(ns("mapping"))),
            accordion_panel(tagList(i18n$t("Pipeline (QC → UMAP)"),
                                    # 2K (O28) : pastille de résumé dans l'en-tête
                                    # — visible panneau replié (spéc §2.22).
                                    uiOutput(ns("acc_pipeline_resume_badge"))),
                            icon = icon("cogs"),
                            value = "1_pipeline",
                            mod_sc_pipeline_ui(ns("pipeline"))),
            accordion_panel(tagList(i18n$t("Performance / RAM"), " · BPCells / GPU",
                                    span(class = "badge text-bg-secondary ms-1", i18n$t("Optionnel"))),
                            icon = icon("microchip"),
                            value = "1b_pipeline_perf",
                            mod_sc_pipeline_perf_ui(ns("pipeline"))),
            accordion_panel(i18n$t("0b. Rapport QC Multi-Échantillons"),
                            icon = icon("clipboard-list"),
                            value = "0b_sc_qc",
                            mod_sc_qc_ui(ns("sc_qc"), i18n)),
            # Audit 2026-09-27 (feature 6×10X) : déclaration du design
            # (condition / réplicat) — sans cette colonne, tout le volet
            # A-vs-B (pseudobulk, Milo/scCODA, plots par condition) est
            # structurellement inaccessible (mod_sc.R:798, da_design:152).
            accordion_panel(tagList(i18n$t("Métadonnées — condition / réplicat"),
                                    span(class = "badge text-bg-secondary ms-1", i18n$t("Optionnel"))),
                            icon = icon("table"),
                            value = "0_metadata",
                            mod_sc_metadata_ui(ns("metadata"))),
            # MD-4 (décision 5) : gestion du conteneur sc_datasets — enregistrer
            # l'objet SC courant (brut ou traité) sous un label avec relation
            # déclarée (mode 1 = paramètres partagés, mode 2 = distincts).
            accordion_panel(tagList(i18n$t("Datasets SC enregistrés (double jeu)"),
                                    span(class = "badge text-bg-secondary ms-1", i18n$t("Optionnel"))),
                            icon = icon("database"),
                            value = "0_sc_datasets",
                            mod_sc_datasets_ui(ns("sc_datasets")))
          ),
          tags$script(HTML(sprintf("
            (function(){
              var acc = document.getElementById('%s');
              if (!acc) return;
              acc.querySelectorAll(':scope > .accordion-item').forEach(function(item){
                var val = item.getAttribute('data-value');
                var btn = item.querySelector(':scope > .accordion-header > .accordion-button');
                var col = item.querySelector(':scope > .accordion-collapse');
                var isOpen = (val === '1_pipeline');
                if (btn) {
                  btn.classList.toggle('collapsed', !isOpen);
                  btn.setAttribute('aria-expanded', isOpen ? 'true' : 'false');
                }
                if (col) col.classList.toggle('show', isOpen);
              });
            })();
          ", ns("acc_prep"))))),
        # ── 2. Analyse ────────────────────────────────────────────────────
        accordion_panel(i18n$t("Analyse"), icon = icon("chart-area"), value = "grp_analyse",
          accordion(id = ns("acc_analyse"), multiple = FALSE,
            # P2-ÉTAPE 2 : titres renumérotés selon les menus de résultats
            # (1 · Exploration, 3 · Réseaux & Signalisation) — cf.
            # .SC_STEP_TAB_MAP. La Communication DÉMÉNAGE dans ce groupe (son
            # résultat vit dans « 3 · Réseaux »), value/pins INTACTS.
            accordion_panel(i18n$t("1a. Annotation"), icon = icon("user-tag"),
                            value = "2_annotation",
                            mod_sc_annotation_ui(ns("annotation"))),
            # CCC 9 (Q1) : rareté par population annotée — DESCRIPTIF et
            # mono-condition. Onglet du panneau SC existant, jamais un nouveau
            # panneau latéral (point de friction UX n°2).
            accordion_panel(i18n$t("1b. Rareté par population"), icon = icon("magnifying-glass-chart"),
                            value = "2b_rarity",
                            mod_sc_rarity_ui(ns("rarity"))),
            accordion_panel(i18n$t("1c. Visualisation"), icon = icon("chart-area"),
                            value = "3_viz",
                            mod_sc_viz_ui(ns("viz"))),
            accordion_panel(i18n$t("1d. Marqueurs"), icon = icon("magnifying-glass-chart"),
                            value = "4_markers",
                            mod_sc_markers_ui(ns("markers"))),
            accordion_panel(i18n$t("3a. Gene Correlation"), icon = icon("project-diagram"),
                            value = "5_corr",
                            mod_sc_corr_ui(ns("corr"))),
            accordion_panel(i18n$t("3b. Pathway Enrichment"), icon = icon("sitemap"),
                            value = "6_pathway",
                            mod_sc_pathways_ui(ns("pathways"))),
            accordion_panel(i18n$t("3c. Communication (import)"), icon = icon("satellite-dish"),
                            value = "8b_communication",
                            mod_sc_communication_ui(ns("communication")))
          )),
        # ── 3. Dynamique ──────────────────────────────────────────────────
        accordion_panel(i18n$t("Dynamique"), icon = icon("route"), value = "grp_dynamique",
          accordion(id = ns("acc_dynamique"), multiple = FALSE,
            accordion_panel(i18n$t("4a. Trajectory Analysis"), icon = icon("route"),
                            value = "7_trajectory",
                            mod_sc_trajectory_ui(ns("trajectory"))),
            # LOT 5 (V1.x UX glossary): dual label — what RNA velocity means.
            accordion_panel(i18n$t("4b. Vélocité ARN — orientation des trajectoires"), icon = icon("wind"),
                            value = "8_velocity",
                            mod_sc_velocity_ui(ns("velocity")))
          )),
        # ── 4. Abondance cellulaire ───────────────────────────────────────
        accordion_panel(i18n$t("Abondance cellulaire"), icon = icon("balance-scale"), value = "grp_abondance",
          accordion(id = ns("acc_abondance"), multiple = FALSE,
            # LOT 5 (V1.x UX glossary): dual label — what "pseudobulk" means.
            # P2-ÉTAPE 2 : étapes renumérotées 2a/2b (menu « 2 · Différentiel & DA »).
            accordion_panel(i18n$t("2a. Pseudobulk — agrégation des cellules par échantillon"), icon = icon("layer-group"),
                            value = "4b_pseudobulk",
                            mod_sc_pseudobulk_ui(ns("pseudobulk"))),
            # LOT 2 (mandatory DA nesting): the four flat panels 8c/8d/8e/8f
            # become ONE accordion panel whose body is an inner navset_pill.
            # A = design gatekeeper (8c); B = methods, Milo & scCODA side by
            # side (8d/8e) — existing UIs nested, NO backend merge; C = cross
            # views (8f). Gating of C stays where it is today: mod_sc_da_cross
            # already req()s both results internally (no new gate invented).
            accordion_panel(i18n$t("2b. Abondance différentielle — design, méthodes & vues croisées"),
                            icon = icon("balance-scale"), value = "8_da_merged",
                            navset_pill(
                              id = ns("da_tabs"),
                              nav_panel(i18n$t("A. Plan expérimental (design)"), value = "da_design",
                                        mod_sc_da_design_ui(ns("da_design"))),
                              nav_panel(i18n$t("B. Méthodes (Milo / scCODA)"), value = "da_methods",
                                        navset_pill(
                                          id = ns("da_methods_tabs"),
                                          # LOT 5 (V1.x UX): tooltips demystify the method names.
                                          nav_panel(tagList("Milo ", bslib::tooltip(icon("circle-info"), i18n$t("Milo — abondance par voisinages de cellules"))),
                                                    value = "da_milo",
                                                    mod_sc_da_milo_ui(ns("da_milo"))),
                                          nav_panel(tagList("scCODA ", bslib::tooltip(icon("circle-info"), i18n$t("scCODA — composition cellulaire (modèle bayésien)"))),
                                                    value = "da_sccoda",
                                                    mod_sc_da_sccoda_ui(ns("da_sccoda")))
                                        )),
                              nav_panel(i18n$t("C. Vues croisées"), value = "da_cross",
                                        mod_sc_da_cross_ui(ns("da_cross")))
                            ))
          )),
        # ── 5. Livrables (LOT 3A: reports are the workflow's outcome) ─────
        accordion_panel(i18n$t("Livrables"), icon = icon("file-export"), value = "grp_livrables",
          accordion(id = ns("acc_livrables"), multiple = FALSE,
            accordion_panel(
              # P2-ÉTAPE 2 : étapes livrables renumérotées 5a/5b (menu
              # « 5 · Contrôle & Rapports ») ; values/pins INTACTS.
              i18n$t("Rapport Complet"), icon = icon("file-export"),
              value = "9_report",
              div(class = "alert alert-light", style = "font-size:0.85em;border-left:3px solid #2C3E50;",
                  i18n$t("Rapport autonome (QC, Réduction, Annotation, Marqueurs, Pathways, Trajectoire).")),
              textInput(ns("report_title"), i18n$t("Titre"), value = .tr_plain("Analyse Single-Cell")),
              textInput(ns("report_subtitle"), i18n$t("Sous-titre (optionnel)")),
              textAreaInput(ns("report_notes"), i18n$t("Notes"), rows = 3),
              checkboxGroupInput(ns("report_sections"), i18n$t("Sections"),
                choices = setNames(
                  c("qc", "dim", "annotation", "rarity", "markers", "correlation", "pathway", "trajectory", "velocity", "communication", "da", "pseudobulk", "datasets", "custom_viz"),
                  c(.tr_plain("QC"), .tr_plain("Réduction Dimensionnelle"), .tr_plain("Annotation"),
                    .tr_plain("Rareté par population"),
                    .tr_plain("Marqueurs"), .tr_plain("Réseau Corrélation"), .tr_plain("Pathway Enrichment"),
                    .tr_plain("Trajectoire"), .tr_plain("Vitesse ARN"), .tr_plain("Communication cellulaire"),
                    .tr_plain("Abondance différentielle"), .tr_plain("Pseudobulk DE"), .tr_plain("Multi-jeux SC"),
                    .tr_plain("Visualisations Sauvegardées"))),
                selected = c("qc", "dim", "annotation", "markers", "pathway", "pseudobulk", "datasets")),
              div(class = "border rounded p-2 mb-2", style = "background:#f8f9fa;",
                  h6(i18n$t("📌 Visualisations sauvegardées"), style = "font-size:0.85em;font-weight:bold;"),
                  uiOutput(ns("saved_viz_list_ui")),
                  actionButton(ns("clear_saved_viz"), i18n$t("🗑️ Vider la liste"),
                               class = "btn-outline-danger btn-sm w-100 mt-1")),
              radioButtons(ns("report_format"), i18n$t("Format"),
                choices = setNames(c("html", "pdf", "both"),
                                   c(.tr_plain("HTML interactif"), .tr_plain("PDF statique"), .tr_plain("Les deux (.zip)"))),
                selected = "html"),
              conditionalPanel(condition = "input.report_format != 'pdf'", ns = ns,
                checkboxInput(ns("report_interactive"), i18n$t("Graphiques interactifs (HTML)"), value = TRUE)),
              div(class = "small text-muted",
                  if (exists("ts_latex_pdf_available", mode = "function") && ts_latex_pdf_available()) {
                    i18n$t("\u2705 LaTeX d\u00e9tect\u00e9 \u2014 export PDF pr\u00eat.")
                  } else {
                    i18n$t("PDF requiert tinytex::install_tinytex().")
                  }),
              downloadButton(ns("dl_report"), i18n$t("📄 Générer le Rapport"), class = "btn-dark w-100 mt-2"),
              hr(),
              div(class = "alert alert-light", style = "font-size:0.82em;border-left:3px solid #18BC9C;",
                  bsicons::bs_icon("code-slash"),
                  i18n$t(" Script R reproductible (.zip) + objet Seurat traité.")),
              downloadButton(ns("dl_sc_r_script"), i18n$t("🧾 Export Script R (.zip)"),
                             class = "btn-outline-secondary w-100"),
              div(class = "small text-muted mt-1", textOutput(ns("report_status"))),
              hr(),
              div(class = "alert alert-light", style = "font-size:0.82em;border-left:3px solid #2980B9;",
                  bsicons::bs_icon("archive"),
                  i18n$t(" Store d'échange S3 (AnnData .h5ad / Zarr / Parquet).")),
              selectInput(ns("sc_s3_format"), i18n$t("Format d'échange (S3)"),
                          choices = c("AnnData + Zarr + Parquet" = "both",
                                      "AnnData (.h5ad) + Parquet" = "h5ad",
                                      "Chunked Zarr (.zarr) + Parquet" = "zarr"),
                          selected = "both"),
              downloadButton(ns("dl_sc_s3_store"), i18n$t("📦 Export AnnData / Zarr (.zip)"),
                             class = "btn-outline-primary w-100 mt-1"),
              actionButton(ns("btn_sc_s3_duckdb_check"), i18n$t("⚡ Aperçu DuckDB (disque)"),
                           class = "btn-outline-info btn-sm w-100 mt-1"),
              uiOutput(ns("sc_s3_duckdb_preview_ui"))
            ),
            # Stage 17 (4F) : rapport consolide — compile l'etat canonique + la
            # provenance (aucune re-execution d'analyse ; le panneau 9 historique
            # reste le rapport Rmd par domaine, inchangé).
            accordion_panel(i18n$t("Rapport consolidé"), icon = icon("clipboard-check"),
                            value = "9b_report_consolide",
                            mod_sc_report_consolidated_ui(ns("report_consolide")))
          ))
      ),
      # P1-ÉTAPE 3 : style réactif du mode d'affichage (cf. serveur) —
      # renderUI survit aux reconnect client.
      uiOutput(ns("wf_mode_style"))
    ),
    # ── 2A (O28, spéc §2.6) : les 17 onglets consécutifs de « Résultats »
    # (wrap 2 lignes à 1920×1080, re-sweep du 2026-10-30 — couche L2 du goulot
    # 2I) sont regroupés en 5 nav_menu thématiques : la barre tient sur UNE
    # ligne. Les `value` sont INCHANGÉS (l'état active_tab de mod_sc_server et
    # les nav_select existants les visent) et les contenus de panneaux sont
    # intacts ; bslib dessine lui-même le caret des menus (pas de « ▾ » dans
    # les libellés).
    navset_card_underline(
      id = ns("main_tabs"), title = NULL,
      header = bslib::card_body(fill = FALSE, class = "p-0",
                                uiOutput(ns("active_step_breadcrumb_ui")),
                                uiOutput(ns("sc_step_sync_bar"))),
      # P2-ÉTAPE 2 : menus numérotés — chaque chiffre = le préfixe des étapes
      # de la sidebar qui l'alimentent (1a-1d → Exploration, 2a-2b → Différentiel
      # & DA, 3a-3c → Réseaux & Signalisation, 4a-4b → Dynamique, 5a-5b →
      # Contrôle & Rapports). `value`/contenus INTACTS.
      nav_menu(i18n$t("1 · Exploration"),
        nav_panel(i18n$t("Graphiques"), value = "tab_viz", mod_sc_viz_output_ui(ns("viz"))),
        # MAJ 2
        nav_panel(i18n$t("Table Marqueurs"), value = "tab_table", mod_sc_markers_output_ui(ns("markers"))),
        nav_panel(i18n$t("Annotation"), value = "tab_annotation", mod_sc_annotation_output_ui(ns("annotation"))),
        nav_panel(i18n$t("Rareté par population"), value = "tab_rarity", mod_sc_rarity_output_ui(ns("rarity"))),
        nav_panel(i18n$t("Résolutions & Stabilité"), value = "tab_clustree",
          card(fill = FALSE, full_screen = TRUE,
            div(class = "card-header bg-light", h5(i18n$t("Résolutions & Stabilité (Clustree / Silhouette)"), class = "card-title mb-0")),
            card_body(fillable = FALSE,
              fluidRow(
                column(7, plotOutput(ns("sc_clustree_plot"), height = "420px")),
                column(5, plotOutput(ns("sc_silhouette_plot"), height = "420px"))
              )
            )))
      ),
      nav_menu(i18n$t("2 · Différentiel & DA"),
        nav_panel(uiOutput(ns("pseudobulk_tab_title")), value = "tab_pseudobulk",
                  uiOutput(ns("pseudobulk_guarded"))),
        nav_panel(i18n$t("DA design"), value = "tab_da_design", mod_sc_da_design_output_ui(ns("da_design"))),
        # 1E (O28, spéc §2.5) : garde contextuelle single-sample — onglet
        # VISIBLE (jamais masqué ni grisé muet), libellé 🔒 dynamique + carte
        # d'état vide actionnable dans le canvas tant que le design validé
        # n'atteste pas ≥ 2 conditions avec ≥ 2 échantillons réels chacune
        # (principe sc_abundance_design.R:6-8 — « aucune pseudoreplication
        # n'est toleree » ; O28(b) : les cellules ne sont pas des réplicats).
        # Les `value` restent INCHANGÉS (verrous drive-watcher + contrats
        # Milo/scCODA/cross) et les serveurs restent montés une fois pour
        # toutes (mod_sc_da_*_server) — seule la PRÉSENTATION est gardée.
        nav_panel(uiOutput(ns("da_milo_tab_title")), value = "tab_da_milo",
                  uiOutput(ns("da_milo_guarded"))),
        nav_panel(uiOutput(ns("da_sccoda_tab_title")), value = "tab_da_sccoda",
                  uiOutput(ns("da_sccoda_guarded"))),
        nav_panel(uiOutput(ns("da_cross_tab_title")), value = "tab_da_cross",
                  uiOutput(ns("da_cross_guarded")))
      ),
      nav_menu(i18n$t("3 · Réseaux & Signalisation"),
        nav_panel(i18n$t("Gènes Corrélés"), value = "tab_correlation", mod_sc_corr_output_ui(ns("corr"))),
        nav_panel(i18n$t("Pathways"), value = "tab_pathway", mod_sc_pathways_output_ui(ns("pathways"))),
        nav_panel(i18n$t("Communication"), value = "tab_communication", mod_sc_communication_output_ui(ns("communication")))
      ),
      nav_menu(i18n$t("4 · Dynamique"),
        nav_panel(i18n$t("Trajectory"), value = "tab_trajectory", mod_sc_trajectory_output_ui(ns("trajectory"))),
        nav_panel(i18n$t("Velocity"), value = "tab_velocity", mod_sc_velocity_output_ui(ns("velocity")))
      ),
      nav_menu(i18n$t("5 · Contrôle & Rapports"),
        nav_panel(i18n$t("QC"), value = "tab_qc",
          card(fill = FALSE, full_screen = TRUE,
            div(class = "card-header bg-light", h5(i18n$t("Contrôle Qualité"), class = "card-title mb-0")),
            card_body(
              fillable = FALSE,
              # 3A (O28) : rappel des seuils RÉELLEMENT appliqués par le dernier
              # QC (UX-1 : « les seuils appliqués ne sont rappelés nulle part »)
              # + violons avec lignes de seuil tracées (SC-1).
              uiOutput(ns("qc_threshold_recall")),
              plotOutput(ns("plot_qc"), height = "650px"),
              # V1.x UX multi-échantillons : sous-panneau léger, visible seulement
              # quand >= 2 échantillons (orig.ident) — barplots méta.data +
              # projections sur réductions EXISTANTES (aucun calcul nouveau).
              uiOutput(ns("multisample_overview_ui"))
            ))),
        nav_panel(i18n$t("Résumé Pipeline"), value = "tab_summary",
          card(card_header(i18n$t("Résumé du Pipeline Single-Cell")),
               uiOutput(ns("pipeline_summary_panel")))),
        nav_panel(i18n$t("Rapport Complet"), value = "tab_report_complete",
          card(card_header(i18n$t("Rapport Complet")),
               uiOutput(ns("report_complete_preview_ui")))),
        nav_panel(i18n$t("Rapport consolidé"), value = "tab_report_consolide", mod_sc_report_consolidated_output_ui(ns("report_consolide"))),
        nav_panel(i18n$t("Fidélité Embedding"), value = "tab_embed_qc",
          card(fill = FALSE, full_screen = TRUE,
            div(class = "card-header bg-light d-flex justify-content-between align-items-center",
                h5(i18n$t("Fidélité Embedding (Sleepwalk / scDEED / Shepard)"), class = "card-title mb-0"),
                numericInput(ns("embed_qc_anchor"), i18n$t("Cellule ancre"), value = 1L, min = 1L, step = 1L, width = "130px")),
            card_body(fillable = FALSE,
              plotOutput(ns("sc_embed_qc_plot"), height = "380px"),
              plotOutput(ns("sc_embed_knn_plot"), height = "220px")
            )))
      )
    )
  )
}


mod_sc_server <- function(id, global_data) {
  moduleServer(id, function(input, output, session) {
    # OBLIGATOIRE : `ns` n'est lie que dans la fonction UI (NS(id)), pas dans le
    # serveur. Sans cette ligne, un renderUI qui appelle ns() leve « impossible
    # de trouver la fonction "ns" » — et seulement quand la branche s'affiche,
    # donc invisible au demarrage. Garde : test-release-hardening.R.
    ns <- session$ns

    .tr <- function(key) { tr <- isolate(global_data$i18n); if (is.null(tr)) return(key); tryCatch(.strip_i18n_html(tr$t(key)), error=function(e) key) }

    shared_rv <- create_sc_shared_state()

    # Lane 3 (2026-11-14) : référence partagée exposée au niveau app — le
    # snapshot de session (app.R, save_session_btn / load_session_file) porte
    # les résultats d'analyse (velocity + communication + registre CC-2 +
    # provenance) qui vivent dans ce reactiveValues.
    global_data$sc_shared <- shared_rv

    # ── Invalidation des résultats quand le JEU DE DONNÉES est remplacé ──────
    # (audit 2026-09-27 §1.5 : sans purge, le rapport mélangeait le jeu B avec
    # les résultats du jeu A). L'epoch n'est incrémentée QUE par les
    # remplacements de dataset (imports mod_import_sc.R, activation future
    # d'un dataset enregistré) — les re-commits de même lignée (pipeline,
    # annotation, mapping, trajectoire) ne purgent PAS, sinon l'auto-pipeline
    # effacerait ses propres résultats au commit final (sc_pipeline.R:402).
    observeEvent(global_data$sc_obj_epoch, {
      sc_purge_shared_results(shared_rv)
      # 3A (O28) : les seuils « appliqués » appartiennent au run purgé —
      # le rappel QC repart de l'état honnête « aucun QC appliqué ».
      qc_applied_rv(NULL)
    }, ignoreInit = TRUE)

    # ── 1E (O28, spéc §2.5) : garde contextuelle DA single-sample ───────────
    # Éligibilité = design VALIDÉ (statut valid / valid_with_warnings,
    # sc_abundance_design.R:131-134) : la validation moteur encadre déjà
    # ≥ 2 conditions et ≥ TS_DA_MIN_REPLICATES_PER_CONDITION réplicats RÉELS
    # par condition (sc_abundance_design.R:375-390) — on ne re-enseigne pas
    # les seuils ici, on consomme le verdict canonique (O28(b) : les cellules
    # ne sont pas des réplicats ; O13 : aucun réplicat fabriqué).
    .da_design_result <- reactive({
      if (is.null(shared_rv)) return(NULL)
      shared_rv$da_design_result
    })
    .da_eligible <- reactive({
      des <- .da_design_result()
      !is.null(des) && isTRUE(tryCatch(da_design_status_is_valid(des$status),
                                       error = function(e) FALSE))
    })
    # Compteurs HONNÊTES affichés sur la carte (mesurés, jamais simulés) :
    # échantillons réels = orig.ident distincts de l'objet courant ;
    # conditions déclarées = lignes du condition_summary du design.
    .sc_da_state_counts <- function() {
      obj <- global_data$sc_obj
      des <- .da_design_result()
      sample_col <- if (!is.null(obj) && "sample_id" %in% colnames(obj@meta.data)) "sample_id" else "orig.ident"
      sample_vals <- if (!is.null(obj) && sample_col %in% colnames(obj@meta.data)) obj@meta.data[[sample_col]] else NULL
      list(
        n_samples = if (is.null(sample_vals)) 0L
          else length(unique(stats::na.omit(as.character(sample_vals)))),
        n_conditions = if (is.null(des) || is.null(des$condition_summary) ||
                           !nrow(des$condition_summary)) 0L
          else nrow(des$condition_summary),
        design_status = if (is.null(des)) NA_character_
          else as.character(des$status %||% NA_character_)
      )
    }
    # Libellé d'onglet dynamique : 🔒 + infobulle tant que non éligible,
    # libellé nu sinon (le badge mensonger une fois débloqué est exclu).
    .sc_da_tab_title <- function(label) {
      if (isTRUE(.da_eligible())) return(label)
      tags$span(style = "opacity:0.6; cursor: not-allowed;", "\U0001F512 ",
                bslib::tooltip(
                  label,
                  .tr("Nécessite au moins 2 conditions expérimentales et des réplicats biologiques — voir la carte dans l'onglet.")))
    }
    # Carte d'état vide actionnable (spéc §2.5 niveau 2) : POURQUOI c'est
    # bloqué (O28(b), non négociable) + LA VOIE RÉELLE EXISTANTE + CTA.
    # Contenu arbitré par l'opérateur (DECISIONS.md row O28 point b) — ne pas
    # édulcorer : ≥ 2 échantillons réels par condition ; les cellules ne sont
    # PAS des réplicats ; la voie = import multi-échantillons
    # (mod_import_sc.R:196-234), parse des conventions A_1/B2
    # (sc_metadata.R:86-124), table design éditable
    # (mod_sc_metadata.R:34,:144-155) — CTA deep-link vers l'import.
    .sc_da_lock_card <- function(module_purpose, pfx) {
      st <- .sc_da_state_counts()
      design_lab <- if (is.na(st$design_status)) .tr("aucun design validé")
        else sprintf(.tr("statut « %s »"), st$design_status)
      card(class = "border-warning my-3",
        card_header(class = "bg-warning-subtle text-warning-emphasis",
          icon("lock"), " ",
          .tr("Analyse non éligible : comparaison multi-échantillons requise")),
        card_body(
          p(module_purpose),
          p(strong(.tr("Pourquoi ce blocage ?")),
            .tr("L'abondance différentielle compare des conditions ENTRE échantillons biologiques : il faut au moins 2 échantillons RÉELS par condition. Les cellules ne sont pas des réplicats — un jeu mono-échantillon, aussi volumineux soit-il, ne peut pas alimenter un test (aucune pseudoreplication tolérée).")),
          tags$ul(class = "small",
            tags$li(sprintf(.tr("Échantillons détectés : %d"), st$n_samples)),
            tags$li(sprintf(.tr("Conditions déclarées dans le design : %d"), st$n_conditions)),
            tags$li(sprintf(.tr("Design expérimental : %s"), design_lab))),
          p(strong(.tr("La voie réelle (existante) :"))),
          tags$ol(class = "small",
            tags$li(.tr("Import multi-échantillons — importez chaque échantillon séparément (➕ Ajouter à la liste, puis 🚀 Charger Tous les Échantillons) ; l'identité d'échantillon est préservée.")),
            tags$li(.tr("Nommez les échantillons selon les conventions A_1 / B2 : condition et réplicat sont déduits automatiquement (« Déduire depuis les noms »), puis corrigez à la main si besoin.")),
            tags$li(.tr("Validez le plan dans « 0.5 Métadonnées — condition / réplicat » (table design éditable) : le design validé débloque les analyses DA de cet onglet."))),
          fluidRow(
            column(6, tags$a(href = "#", class = "btn btn-primary w-100",
                             onclick = .sc_root_tab_js("tab_import_sc"),
                             .tr("📥 Importer des échantillons (multi-échantillons)")),
                   div(class = "small text-muted mt-1",
                       .tr("Ouvre l'onglet « Import Données » → Single-Cell."))),
            column(6, actionButton(ns(paste0(pfx, "_goto_design")),
                                   .tr("⚙️ Ouvrir les Métadonnées (condition / réplicat)"),
                                   class = "btn-outline-primary w-100")))))
    }
    # Saut racine vers l'onglet Import Single-Cell. ⚠️ nav_select("main_nav")
    # est un NO-OP depuis un module : makeScope préfixe sendInputMessage
    # (shiny:::ShinySession$public_methods$makeScope — mesuré), shinyjs n'est
    # PAS activé (aucun useShinyjs dans app.R) et l'ancre bslib est aléatoire
    # par boot — l'activation passe donc par un onclick minimal visant le
    # sélecteur BS5 STABLE `data-value`. 2026-11-27 : le pane import SC porte
    # DÉSORMAIS la value explicite "tab_import_sc" (auto-values bslib
    # tab-XXXX-N aléatoires rendaient le fillable du page_navbar inopérant —
    # mesure app.R). Le CTA design est, lui, IN-MODULE
    # (accordéon de CETTE sidebar) — accordion_panel_open préfixé correctement.
    .sc_root_tab_js <- function(value) {
      sprintf(paste0("var l=document.querySelector('#main_nav [data-value=\"%s\"]');",
                     "if(l){l.click();} return false;"), value)
    }
    lapply(c("da_milo", "da_sccoda", "da_cross"), function(pfx) {
      observeEvent(input[[paste0(pfx, "_goto_design")]], {
        try(accordion_panel_open("acc_workflow", values = "grp_prep", session = session), silent = TRUE)
        try(accordion_panel_open("acc_prep", values = "0_metadata", session = session), silent = TRUE)
      }, ignoreInit = TRUE)
    })
    observeEvent(input$pseudobulk_goto_design, {
      try(accordion_panel_open("acc_workflow", values = "grp_prep", session = session), silent = TRUE)
      try(accordion_panel_open("acc_prep", values = "0_metadata", session = session), silent = TRUE)
    }, ignoreInit = TRUE)
    output$pseudobulk_tab_title <- renderUI({
      global_data$language  # i18n
      .sc_da_tab_title(.tr("Pseudobulk DE"))
    })
    output$pseudobulk_guarded <- renderUI({
      global_data$language  # i18n
      if (isTRUE(.da_eligible())) {
        mod_sc_pseudobulk_output_ui(ns("pseudobulk"))
      } else {
        .sc_da_lock_card(
          .tr("Pseudobulk — agrégation des cellules par échantillon"),
          "pseudobulk"
        )
      }
    })
    # P1-8 (fix 2026-11-07, plan post-E2E ADJUSTMENTS_PLAN.md #8) : boucle for →
    # lapply. La closure renderUI capture `da_pfx` PARESSEUSEMENT (résolu au
    # flush, quand la boucle for a déjà fini) — les 3 onglets DA rendaient donc
    # TOUS le libellé de la dernière itération « DA croisées » (mesuré E2E :
    # Milo DA / scCODA DA affichaient le titre de DA croisées ; le bug touchait
    # aussi les cartes guarded). lapply crée un scope par itération : chaque
    # closure capture son PROPRE da_pfx (idiome R standard anti-capture).
    lapply(c("da_milo", "da_sccoda", "da_cross"), function(da_pfx) {
      output[[paste0(da_pfx, "_tab_title")]] <- renderUI({
        global_data$language  # i18n
        .sc_da_tab_title(switch(da_pfx,
          da_milo = .tr("Milo DA"), da_sccoda = .tr("scCODA DA"),
          da_cross = .tr("DA croisées")))
      })
      output[[paste0(da_pfx, "_guarded")]] <- renderUI({
        global_data$language  # i18n
        if (isTRUE(.da_eligible())) {
          switch(da_pfx,
            da_milo = mod_sc_da_milo_output_ui(ns("da_milo")),
            da_sccoda = mod_sc_da_sccoda_output_ui(ns("da_sccoda")),
            da_cross = mod_sc_da_cross_output_ui(ns("da_cross")))
        } else {
          purpose <- switch(da_pfx,
            da_milo = .tr("Milo DA évalue l'abondance différentielle PAR VOISINAGE entre au moins deux conditions expérimentales."),
            da_sccoda = .tr("scCODA DA modélise la composition cellulaire entre au moins deux conditions expérimentales."),
            da_cross = .tr("Les DA croisées comparent les mêmes voies entre paires de conditions distinctes."))
          # Ids PAR PRÉFIXE : les trois panneaux coexistent dans le DOM
          # (navset) — un id partagé ferait un doublon de binding Shiny.
          .sc_da_lock_card(purpose, da_pfx)
        }
      })
      NULL
    })

    # ── i18n: update report section choices on language switch ──────────────
    observeEvent(global_data$language, {
      updateCheckboxGroupInput(session, "report_sections",
        label = .tr("Sections"),
        choices = stats::setNames(
          c("qc", "dim", "annotation", "rarity", "markers", "correlation", "pathway", "trajectory", "velocity", "communication", "da", "pseudobulk", "datasets", "custom_viz"),
          c(.tr("QC"), .tr("Réduction Dimensionnelle"), .tr("Annotation"),
            .tr("Rareté par population"),
            .tr("Marqueurs"), .tr("Réseau Corrélation"), .tr("Pathway Enrichment"),
            .tr("Trajectoire"), .tr("Vitesse ARN"), .tr("Communication cellulaire"),
            .tr("Abondance différentielle"), .tr("Pseudobulk DE"), .tr("Multi-jeux SC"),
            .tr("Visualisations Sauvegardées"))))

      updateRadioButtons(session, "report_format",
        label = .tr("Format"),
        choices = stats::setNames(c("html", "pdf", "both"),
          c(.tr("HTML interactif"), .tr("PDF statique"), .tr("Les deux (.zip)"))))

      cur_title <- isolate(input$report_title) %||% ""
      new_title <- if (!nzchar(trimws(cur_title)) || cur_title %in% c("Analyse Single-Cell", "Single-Cell Analysis")) {
        .tr("Analyse Single-Cell")
      } else cur_title
      updateTextInput(session, "report_title", label = .tr("Titre"), value = new_title)
      updateTextInput(session, "report_subtitle", label = .tr("Sous-titre (optionnel)"))
      updateTextAreaInput(session, "report_notes", label = .tr("Notes"))
      updateCheckboxInput(session, "report_interactive",
        label = .tr("Graphiques interactifs (HTML)"))
      updateActionButton(session, "dl_report",
        label = paste("📄", .tr("Générer le Rapport")))
    }, ignoreInit = TRUE)

    sc_active_tab_rx <- shiny::reactive(state_get(shared_rv, "active_tab"))
    observeEvent(sc_active_tab_rx(), {
      tab <- sc_active_tab_rx()
      req(tab)
      info <- .sc_tab_to_step_info(tab)
      if (!is.null(info) && !identical(info$panel, isolate(active_sc_step_rv()))) {
        active_sc_step_rv(info$panel)
      }
      if (!identical(tab, isolate(input$main_tabs))) {
        nav_select(id="main_tabs", selected=tab, session=session)
      }
    })

    # P3.1: Spatial-inspired step <-> result tab synchronization
    active_sc_step_rv <- reactiveVal("1_pipeline")
    # H1 anti-ping-pong guard (STATUS.md:23) : suppress accordion_panel_open()
    # client echoes from firing nav_select("main_tabs") back under rapid clicks.
    .sc_sync_guard <- new.env(parent = emptyenv())
    .sc_sync_guard$from_tab_step <- NULL
    .sc_sync_guard$from_tab_ts <- 0
    .sync_sc_step_to_tab <- function(step_val) {
      if (is.null(step_val) || !length(step_val) || !nzchar(as.character(step_val[1]))) return()
      # P1-ÉTAPE 3 (MEASURÉ boot33h) : prendre le DERNIER ouvert, pas le
      # premier — quand l'auto-sync ouvre 8_velocity pendant que
      # 7_trajectory est encore ouvert (aria-expanded double, mesure live),
      # step_val[1] rendait l'ÉTAPE PRÉCÉDENTE active (désynchronisation
      # sidebar↔résultat). Même défense que l'observer spatial (tail).
      s <- as.character(utils::tail(step_val, 1))
      now_s <- proc.time()[["elapsed"]]
      if (.sc_sync_is_echo(s, .sc_sync_guard$from_tab_step, .sc_sync_guard$from_tab_ts, now_s)) {
        return(invisible(NULL))
      }
      .sc_sync_guard$from_tab_step <- NULL
      if (!identical(s, isolate(active_sc_step_rv()))) {
        active_sc_step_rv(s)
      }
      target_tab <- .sc_step_to_tab_map(
        s,
        da_tab = isolate(input$da_tabs),
        da_method_tab = isolate(input$da_methods_tabs)
      )
      if (!is.null(target_tab) && !identical(target_tab, isolate(input$main_tabs))) {
        state_set(shared_rv, "active_tab", target_tab)
        try(nav_select(id = "main_tabs", selected = target_tab, session = session), silent = TRUE)
      }
    }
    lapply(c("acc_prep", "acc_analyse", "acc_dynamique", "acc_abondance", "acc_livrables"), function(acc_id) {
      observeEvent(input[[acc_id]], {
        .sync_sc_step_to_tab(input[[acc_id]])
      }, ignoreInit = TRUE)
    })
    session$onFlushed(function() {
      try(bslib::accordion_panel_close(
        id = "acc_prep",
        values = c("0_mapping", "1b_pipeline_perf", "0b_sc_qc", "0_metadata", "0_sc_datasets"),
        session = session
      ), silent = TRUE)
    }, once = TRUE)
    observeEvent(global_data$sc_obj, {
      try(bslib::accordion_panel_close(
        id = "acc_prep",
        values = c("0_mapping", "1b_pipeline_perf", "0b_sc_qc", "0_metadata", "0_sc_datasets"),
        session = session
      ), silent = TRUE)
    }, once = TRUE)
    observeEvent(list(input$da_tabs, input$da_methods_tabs), {
      if (identical(isolate(active_sc_step_rv()), "8_da_merged")) {
        .sync_sc_step_to_tab("8_da_merged")
      }
    }, ignoreInit = TRUE)

    # ── P1-ÉTAPE 3 (proposal 2026-11-15, défaut SPÉCIALISÉ — arbitrage
    # opérateur) : visibilité du workflow { Spécialisé | Complet }. En
    # Spécialisé, la sidebar n'affiche que le GROUPE de l'étape active
    # (acc_workflow) et, dedans, que l'étape active (l'accordéon interne).
    # MÉCANIQUE : STYLE CSS RÉACTIF (renderUI, re-envoyé à chaque connexion
    # client — les messages shinyjs envoyés avant connect sont perdus,
    # MEASURÉ boot33) sur les .accordion-item[data-value] ; AUCUN value/id
    # changé (garde drive). Source de vérité = active_sc_step_rv (tenue
    # par .sync_sc_step_to_tab, le CTA de la barre de synchro et l'auto-sync
    # résultats ci-dessous) + .SC_STEP_TAB_MAP pour le groupe.
    output$wf_mode_style <- renderUI({
      global_data$wf_mode_version  # re-rendu À CHAQUE émission client du radio (MEASURÉ boot33)
      mode <- global_data$workflow_display_mode %||% "specialise"
      if (identical(mode, "complet")) return(NULL)
      step <- active_sc_step_rv()
      info <- .SC_STEP_TAB_MAP[[step]]
      css <- .sc_wf_mode_css(ns, step, info)
      if (is.null(css)) return(NULL)
      # ⚠️ tags$style(HTML(...)) COMME spatial/bulk : un HTML() NU dans
      # renderUI est rendu ÉCHAPPÉ (texte) — MEASURÉ boot33g (« &gt; » dans
      # le div, aucune règle appliquée) ; le wrapper tag préserve le HTML.
      tags$style(HTML(css))
    })
    # P1-ÉTAPE 3 (MEASURÉ boot34c) : sortie de suspension (cf. mod_spatial.R).
    outputOptions(output, "wf_mode_style", suspendWhenHidden = FALSE)

    # P1-ÉTAPE 3 : en SPÉCIALISÉ, l'onglet de résultats ouvre son groupe et
    # son étape (miroir de la synchro bidirectionnelle spatiale — sc_sync_
    # open_step en est la variante manuelle). COMPLET : comportement
    # historique (aucune ouverture forcée).
    observeEvent(input$main_tabs, {
      tab <- input$main_tabs
      if (identical(tab, "tab_viz")) {
        try(bslib::accordion_panel_open(id = "acc_workflow", values = "grp_analyse", session = session), silent = TRUE)
        try(bslib::accordion_panel_open(id = "acc_analyse", values = "3_viz", session = session), silent = TRUE)
      }
      if (!identical(global_data$workflow_display_mode %||% "specialise", "specialise")) {
        return(invisible(NULL))
      }
      if (is.null(tab) || length(tab) != 1L || is.na(tab) || !nzchar(tab)) return(invisible(NULL))
      info <- .sc_tab_to_step_info(tab)
      if (is.null(info)) return(invisible(NULL))
      plan <- .sc_tab_sync_plan(
        tab = tab,
        current_step = isolate(active_sc_step_rv()),
        open_workflow = isolate(input$acc_workflow),
        open_acc_panel = isolate(input[[info$acc]]),
        da_tab = isolate(input$da_tabs),
        da_method_tab = isolate(input$da_methods_tabs)
      )
      if (is.null(plan)) return(invisible(NULL))
      if (isTRUE(plan$need_guard)) {
        .sc_sync_guard$from_tab_step <- info$panel
        .sc_sync_guard$from_tab_ts <- proc.time()[["elapsed"]]
      }
      if (!identical(info$panel, isolate(active_sc_step_rv()))) {
        active_sc_step_rv(info$panel)
      }
      if (isTRUE(plan$need_workflow)) {
        try(bslib::accordion_panel_open(id = "acc_workflow", values = info$group, session = session), silent = TRUE)
      }
      if (isTRUE(plan$need_acc)) {
        try(bslib::accordion_panel_open(id = info$acc, values = info$panel, session = session), silent = TRUE)
      }
      if (isTRUE(plan$need_da_tab)) {
        try(nav_select(id = "da_tabs", selected = plan$target_da_tab, session = session), silent = TRUE)
      }
      if (isTRUE(plan$need_da_method_tab)) {
        try(nav_select(id = "da_methods_tabs", selected = plan$target_da_method_tab, session = session), silent = TRUE)
      }
      invisible(NULL)
    }, ignoreInit = TRUE)

    .activate_sc_step <- function(step) {
      if (is.null(step) || !step %in% .SC_STEP_ORDER) return(invisible(NULL))
      info <- .SC_STEP_TAB_MAP[[step]]
      if (is.null(info)) return(invisible(NULL))
      .sc_sync_guard$from_tab_step <- step
      .sc_sync_guard$from_tab_ts <- proc.time()[["elapsed"]]
      if (!identical(step, isolate(active_sc_step_rv()))) {
        active_sc_step_rv(step)
      }
      target_tab <- .sc_step_to_tab_map(
        step,
        da_tab = isolate(input$da_tabs),
        da_method_tab = isolate(input$da_methods_tabs)
      )
      if (!is.null(target_tab)) {
        state_set(shared_rv, "active_tab", target_tab)
        if (!identical(target_tab, isolate(input$main_tabs))) {
          try(nav_select(id = "main_tabs", selected = target_tab, session = session), silent = TRUE)
        }
      }
      try(bslib::accordion_panel_open(id = "acc_workflow", values = info$group, session = session), silent = TRUE)
      try(bslib::accordion_panel_open(id = info$acc, values = step, session = session), silent = TRUE)
      invisible(step)
    }

    output$active_step_breadcrumb_ui <- renderUI({
      global_data$language
      cur <- active_sc_step_rv()
      if (is.null(cur) || !cur %in% .SC_STEP_ORDER) {
        cur_tab <- input$main_tabs %||% state_get(shared_rv, "active_tab") %||% "tab_qc"
        tab_info <- .sc_tab_to_step_info(cur_tab)
        if (!is.null(tab_info)) cur <- tab_info$panel
      }
      reason_key <- .sc_step_lock_reason(cur, sc_obj = global_data$sc_obj)
      .sc_breadcrumb_ui_tag(ns, cur, tr = .tr, reason_key = reason_key)
    })

    # Retained as an empty mount for backward-compatible test assertions on
    # uiOutput(ns("sc_step_sync_bar")); active_step_breadcrumb_ui owns the bar.
    output$sc_step_sync_bar <- renderUI({ NULL })

    observeEvent(input$btn_prev_step, {
      cur <- isolate(active_sc_step_rv())
      if (is.null(cur) || !cur %in% .SC_STEP_ORDER) {
        cur_tab <- isolate(input$main_tabs) %||% isolate(state_get(shared_rv, "active_tab")) %||% "tab_qc"
        tab_info <- .sc_tab_to_step_info(cur_tab)
        if (!is.null(tab_info)) cur <- tab_info$panel
      }
      prev_step <- .sc_breadcrumb_adjacent_step(cur, "prev")
      if (!is.null(prev_step)) .activate_sc_step(prev_step)
    }, ignoreInit = TRUE)

    observeEvent(input$btn_next_step, {
      cur <- isolate(active_sc_step_rv())
      if (is.null(cur) || !cur %in% .SC_STEP_ORDER) {
        cur_tab <- isolate(input$main_tabs) %||% isolate(state_get(shared_rv, "active_tab")) %||% "tab_qc"
        tab_info <- .sc_tab_to_step_info(cur_tab)
        if (!is.null(tab_info)) cur <- tab_info$panel
      }
      next_step <- .sc_breadcrumb_adjacent_step(cur, "next")
      if (!is.null(next_step)) .activate_sc_step(next_step)
    }, ignoreInit = TRUE)

    observeEvent(input$sc_sync_open_step, {
      cur_tab <- isolate(input$main_tabs) %||% isolate(state_get(shared_rv, "active_tab")) %||% "tab_qc"
      plan <- .sc_tab_sync_plan(
        tab = cur_tab,
        current_step = isolate(active_sc_step_rv()),
        open_workflow = isolate(input$acc_workflow),
        open_acc_panel = NULL,
        da_tab = isolate(input$da_tabs),
        da_method_tab = isolate(input$da_methods_tabs)
      )
      if (is.null(plan)) return()
      info <- plan$info
      .sc_sync_guard$from_tab_step <- info$panel
      .sc_sync_guard$from_tab_ts <- proc.time()[["elapsed"]]
      active_sc_step_rv(info$panel)
      try(bslib::accordion_panel_open(id = "acc_workflow", values = info$group, session = session), silent = TRUE)
      try(bslib::accordion_panel_open(id = info$acc, values = info$panel, session = session), silent = TRUE)
      if (!is.null(plan$target_da_tab)) {
        try(nav_select(id = "da_tabs", selected = plan$target_da_tab, session = session), silent = TRUE)
      }
      if (!is.null(plan$target_da_method_tab)) {
        try(nav_select(id = "da_methods_tabs", selected = plan$target_da_method_tab, session = session), silent = TRUE)
      }
    }, ignoreInit = TRUE)

    # ── 3A (O28) : seuils QC appliqués — capture, violons tracés, rappel ────
    # État MODULE-LOCAL (aucun champ ad hoc dans shared_rv — règle state.R:19-22,
    # fabrique hors périmètre B2). Forme : list(source = "auto"|"manual",
    # min_genes, max_genes, max_mt, n_removed, n_remaining) ou NULL.
    qc_applied_rv <- reactiveVal(NULL)
    # Capture aux lancements du PIPELINE AUTO : les valeurs passées au moteur
    # (normalisées par sc_ap_normalize_params) SONT celles que sc_pipeline_qc
    # appliquera — le snapshot moteur (res$qc_snapshot) les confirme au
    # retour avec les comptes (n_removed/n_remaining).
    .sc_qc_capture_applied <- function(params) {
      qc_applied_rv(list(
        source     = "auto",
        min_genes  = params$sc_ap_min_gene %||% NA_real_,
        max_genes  = params$sc_ap_max_gene %||% NA_real_,
        max_mt     = params$sc_ap_mt %||% NA_real_,
        n_removed  = NA_integer_, n_remaining = NA_integer_))
    }
    # Run MANUEL détecté par l'écriture du qc_snapshot (data.frame par
    # échantillon — mod_sc_pipeline.R:363) : ses sliders vivent dans ce
    # module-hors-périmètre, leurs valeurs ne sont PAS devinables ici — le
    # rappel pointe vers le panneau, sans chiffres fabriqués.
    sc_qc_snapshot_rx <- shiny::reactive(state_get(shared_rv, "qc_snapshot"))
    observeEvent(sc_qc_snapshot_rx(), {
      if (is.data.frame(sc_qc_snapshot_rx())) {
        qc_applied_rv(list(source = "manual"))
      }
    }, ignoreInit = TRUE)

    output$plot_qc <- renderPlot({
      req(global_data$sc_obj)
      pal <- state_get(shared_rv, "sc_palette") %||% global_data$global_palette %||% "default"
      man <- state_get(shared_rv, "sc_manual_colors")
      .sc_qc_violin_plot(global_data$sc_obj, qc_applied_rv(), palette = pal, manual_colors = man)
    })

    output$qc_threshold_recall <- renderUI({
      if (is.null(global_data$sc_obj)) return(NULL)
      rec <- .sc_qc_recall_lines(qc_applied_rv())
      txt <- switch(rec$kind,
        applied = {
          base <- sprintf(.tr("Seuils QC appliqués (dernier pipeline auto) : nFeature_RNA > %s · nFeature_RNA < %s · %% Mito < %s%%"),
                          format(rec$min_genes), format(rec$max_genes), format(rec$max_mt))
          counts <- if (is.na(as.numeric(rec$n_removed %||% NA_integer_))) ""
            else sprintf(.tr(" — cellules retirées : %s, conservées : %s."),
                         format(rec$n_removed), format(rec$n_remaining))
          paste0(base, counts, " ", .tr("Les lignes rouges pointillées sur les violons matérialisent ces seuils."))
        },
        manual = .tr("Le dernier QC a été lancé depuis le panneau « 1. Pipeline » : ses seuils (Min Gènes / Max Gènes / % Mito Max) y sont configurés et appliqués à cet endroit — ils ne sont pas rappelés chiffrés ici pour ne pas afficher des valeurs supposées."),
        skipped = .tr("QC ignoré par le dernier pipeline (matrice pré-filtrée fournie) : aucun seuil appliqué, aucune ligne tracée."),
        none = .tr("Aucun QC appliqué pour l'instant — lancez le Pipeline (auto ou « 1. Pipeline ») : les seuils appliqués s'afficheront ici et seront tracés sur les violons."))
      div(class = "alert alert-light", style = "font-size:0.82em;padding:6px;",
          icon("ruler-horizontal"), " ", txt)
    })


    # ── V1.x UX multi-échantillons : vue d'ensemble (≥ 2 orig.ident) ─────────
    # Lectures pures de l'état existant : barplots depuis méta.data, projets
    # 2D depuis une réduction DÉJÀ calculée (aucun recalcul, aucune
    # densification). Visible uniquement quand >= 2 échantillons.
    .ms_pick_reduction <- function(obj) {
      for (r in c("umap", "umap_harmony", "tsne", "pca"))
        if (r %in% names(obj@reductions)) return(r)
      NULL
    }
    .ms_dim_plot <- function(obj, group_by, red, title) {
      tryCatch({
        pal <- shared_rv$sc_palette %||% global_data$global_palette %||% "default"
        pal_sc <- if (exists("sc_discrete_scale", mode = "function")) {
          sc_discrete_scale(pal, shared_rv$sc_manual_colors)
        } else NULL
        p <- Seurat::DimPlot(obj, reduction = red, group.by = group_by,
                             raster = ncol(obj) > 50000) +
          ggplot2::ggtitle(title) + ts_theme()
        if (!is.null(pal_sc)) p <- suppressWarnings(p + pal_sc)
        p
      }, error = function(e) { ts_log_swallow("mod_sc.multisample_dimplot", e); NULL })
    }
    output$multisample_overview_ui <- renderUI({
      global_data$language
      obj <- global_data$sc_obj
      if (is.null(obj)) return(NULL)
      scol <- if ("sample_id" %in% colnames(obj@meta.data)) "sample_id" else "orig.ident"
      if (!scol %in% colnames(obj@meta.data) || length(unique(obj@meta.data[[scol]])) < 2) return(NULL)
      has_cond <- "condition" %in% colnames(obj@meta.data)
      red      <- .ms_pick_reduction(obj)
      tagList(
        hr(),
        h5(.tr("Vue d'ensemble multi-échantillons"), class = "mb-1"),
        div(class = "alert alert-light", style = "font-size:0.82em;padding:6px;",
            bsicons::bs_icon("lightbulb"), " ",
            .tr("Séparation forte par échantillon ? Activez Harmony dans le Pipeline.")),
        plotOutput(ns("ms_plot_cells_sample"), height = "280px"),
        if (has_cond) plotOutput(ns("ms_plot_cells_condition"), height = "280px"),
        if (!is.null(red)) {
          tagList(
            plotOutput(ns("ms_plot_dim_sample"), height = "380px"),
            if (has_cond) plotOutput(ns("ms_plot_dim_condition"), height = "380px"))
        } else {
          div(class = "alert alert-warning", style = "font-size:0.82em;padding:6px;",
              .tr("Aucune réduction 2D disponible : lancez le Pipeline pour afficher les projections par échantillon."))
        }
      )
    })
    output$ms_plot_cells_sample <- renderPlot({
      global_data$language
      obj <- global_data$sc_obj
      req(obj, obj$orig.ident)
      tab <- table(obj$orig.ident)
      pal <- shared_rv$sc_palette %||% global_data$global_palette %||% "default"
      cols <- if (exists("sc_discrete_colors", mode = "function")) {
        unname(sc_discrete_colors(names(tab), palette = pal, manual_colors = shared_rv$sc_manual_colors))
      } else "#2C3E50"
      op <- par(mar = c(9, 4, 2, 1)); on.exit(par(op), add = TRUE)
      barplot(tab, las = 2, col = cols,
              main = .tr("Cellules par échantillon"), ylab = "n")
    })
    output$ms_plot_cells_condition <- renderPlot({
      global_data$language
      obj <- global_data$sc_obj
      req(obj)
      req("condition" %in% colnames(obj@meta.data))
      tab <- table(factor(obj@meta.data$condition))
      pal <- shared_rv$sc_palette %||% global_data$global_palette %||% "default"
      cols <- if (exists("sc_discrete_colors", mode = "function")) {
        unname(sc_discrete_colors(names(tab), palette = pal, manual_colors = shared_rv$sc_manual_colors))
      } else "#18BC9C"
      op <- par(mar = c(9, 4, 2, 1)); on.exit(par(op), add = TRUE)
      barplot(tab, las = 2, col = cols,
              main = .tr("Cellules par condition"), ylab = "n")
    })
    output$ms_plot_dim_sample <- renderPlot({
      global_data$language
      obj <- global_data$sc_obj
      req(obj)
      red <- .ms_pick_reduction(obj)
      req(red)
      .ms_dim_plot(obj, "orig.ident", red, .tr("Projection par échantillon"))
    })
    output$ms_plot_dim_condition <- renderPlot({
      global_data$language
      obj <- global_data$sc_obj
      req(obj)
      req("condition" %in% colnames(obj@meta.data))
      red <- .ms_pick_reduction(obj)
      req(red)
      .ms_dim_plot(obj, "condition", red, .tr("Projection par condition"))
    })

    # ── Compact pipeline progress ribbon (sticky head, Part B) ─────────────
    output$sc_progress_ribbon_ui <- renderUI({
      global_data$language
      obj <- global_data$sc_obj
      meta_cols <- if (!is.null(obj)) {
        tryCatch(colnames(obj@meta.data), error = function(e) character(0))
      } else {
        character(0)
      }
      has_var_features <- if (!is.null(obj)) {
        length(tryCatch(VariableFeatures(obj), error = function(e) character(0))) > 0L
      } else {
        FALSE
      }
      red_names <- if (!is.null(obj)) {
        tryCatch(names(obj@reductions), error = function(e) character(0))
      } else {
        character(0)
      }
      has_annot <- length(meta_cols) > 0L &&
        any(grepl(.singler_annotation_column_pattern(), meta_cols))
      items <- .sc_pipeline_progress_items(list(
        meta_cols        = meta_cols,
        has_var_features = has_var_features,
        reductions       = red_names,
        has_annot        = has_annot,
        markers_data     = state_get(shared_rv, "markers_data")
      ))
      div(
        class = "ts-sc-progress-ribbon",
        style = paste0(
          "display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:2px;",
          "font-size:0.67rem;line-height:1.2;background:#f8f9fa;",
          "border:1px solid #e3e6e8;border-radius:6px;padding:2px 4px;margin-top:4px;"
        ),
        lapply(items, function(it) {
          tip_lbl <- if (isTRUE(it$i18n_key)) .tr(it$label) else it$label
          tags$span(
            class = "ts-sc-progress-step",
            `data-step` = it$code,
            `data-done` = if (isTRUE(it$done)) "true" else "false",
            title = paste0(tip_lbl, " : ", it$symbol),
            style = "padding:1px 2px;cursor:default;white-space:nowrap;",
            it$symbol, it$short
          )
        })
      )
    })

    # ── Pipeline status bar ───────────────────────────────────────────────────
    output$sc_pipeline_status_bar <- renderUI({
      obj <- global_data$sc_obj
      if (is.null(obj)) return(NULL)
      meta <- obj@meta.data
      s_qc      <- if ("percent.mt"      %in% colnames(meta))                     "\u2705" else "\u26aa"
      s_norm    <- if (length(tryCatch(VariableFeatures(obj),error=function(e) character(0))) > 0) "\u2705" else "\u26aa"
      s_cluster <- if ("seurat_clusters" %in% colnames(meta))                     "\u2705" else "\u26aa"
      s_umap    <- if ("umap"            %in% names(obj@reductions))              "\u2705" else "\u26aa"
      s_annot   <- if (any(grepl(.singler_annotation_column_pattern(), colnames(meta))))          "\u2705" else "\u26aa"  # CQF-2 : motif unique
      s_markers <- if (!is.null(state_get(shared_rv, "markers_data")))                          "\u2705" else "\u26aa"
      div(style=paste0("display:flex;flex-wrap:wrap;justify-content:space-around;gap:2px;font-size:0.72em;",
                       "background:#f8f9fa;border:1px solid #e3e6e8;border-radius:6px;",
                       "padding:4px 2px;margin-bottom:8px;"),
          tags$span(style="padding:2px 4px;", s_qc,      .tr(" QC")),
          tags$span(style="padding:2px 4px;", s_norm,    .tr(" Norm")),
          tags$span(style="padding:2px 4px;", s_cluster, .tr(" Cluster")),
          tags$span(style="padding:2px 4px;", s_umap,    .tr(" UMAP")),
          tags$span(style="padding:2px 4px;", s_annot,   .tr(" Annot")),
          tags$span(style="padding:2px 4px;", s_markers, .tr(" Marqueurs")))
    })

    # ── 2K (O28) : repliage automatique des panneaux validés ─────────────────
    # Les signaux d'état sont ceux de la barre de statut ci-dessus (mêmes
    # colonnes du même objet) ; la correspondance état -> panneaux vit dans la
    # fonction pure .sc_acc_panels_to_close(). Le repli ne tire qu'au
    # CHANGEMENT de signature d'état : un panneau que l'utilisateur a rouvert
    # n'est jamais refermé derrière son dos tant que l'état du pipeline ne
    # change pas (pas de combat reactif).
    acc_close_signature <- shiny::reactiveVal(NULL)
    observe({
      obj  <- global_data$sc_obj
      meta <- if (!is.null(obj)) tryCatch(obj@meta.data, error = function(e) NULL) else NULL
      qc_done      <- !is.null(meta) && "percent.mt" %in% colnames(meta)
      norm_done    <- !is.null(obj) &&
        length(tryCatch(VariableFeatures(obj), error = function(e) character(0))) > 0L
      cluster_done <- !is.null(meta) && "seurat_clusters" %in% colnames(meta)
      markers_done <- !is.null(state_get(shared_rv, "markers_data"))
      sig <- paste(qc_done, norm_done, cluster_done, markers_done, sep = "|")
      if (identical(sig, acc_close_signature())) return(invisible(NULL))
      acc_close_signature(sig)
      to_close <- .sc_acc_panels_to_close(qc_done, norm_done, cluster_done,
                                          markers_done)
      for (acc_id in names(to_close)) {
        # bslib::accordion_panel_close envoie un message custom au widget —
        # sans effet si le panneau est déjà replié.
        tryCatch(
          bslib::accordion_panel_close(ns(acc_id), values = to_close[[acc_id]]),
          error = function(e) NULL)
      }
    })

    # Pastille de résumé « 1. Pipeline » (2K, spéc §2.22) : dans l'en-tête du
    # panneau, visible même replié ; réactive à la langue et à l'objet.
    output$acc_pipeline_resume_badge <- renderUI({
      global_data$language
      obj <- global_data$sc_obj
      if (is.null(obj)) return(NULL)
      meta <- tryCatch(obj@meta.data, error = function(e) NULL)
      if (is.null(meta) || !"percent.mt" %in% colnames(meta) ||
          !"seurat_clusters" %in% colnames(meta) ||
          length(tryCatch(VariableFeatures(obj),
                          error = function(e) character(0))) == 0L) {
        return(NULL)
      }
      tags$span(class = "badge bg-success ms-1",
                sprintf(.tr("✅ Pipeline validé — %s cellules conservées"),
                        format(ncol(obj), big.mark = ",")))
    })

    # ── Pipeline summary panel ────────────────────────────────────────────────
    output$pipeline_summary_panel <- renderUI({
      global_data$language
      obj <- global_data$sc_obj
      if (is.null(obj))
        return(div(class="alert alert-info m-3", .tr("Aucun objet Single-Cell chargé.")))
      meta         <- obj@meta.data
      singler_cols <- grep(.singler_annotation_column_pattern(), colnames(meta), value=TRUE)  # CQF-2 : motif en un point unique
      reductions   <- names(obj@reductions)
      n_clusters   <- if ("seurat_clusters" %in% colnames(meta))
                        length(levels(factor(meta$seurat_clusters))) else NA
      rows <- list(
        c(.tr("Cellules"),              format(ncol(obj), big.mark=",")),
        c(.tr("Gènes"),                 format(nrow(obj), big.mark=",")),
        c(.tr("Réductions"),            if (length(reductions)) paste(reductions,collapse=", ") else "\u2014"),
        c(.tr("Clusters"),              if (!is.na(n_clusters)) as.character(n_clusters) else .tr("Non calculé")),
        c(.tr("Annotation SingleR"),    if (length(singler_cols)) paste(singler_cols,collapse=", ") else .tr("Non effectuée")),
        c(.tr("Gènes variables"),       if (length(tryCatch(VariableFeatures(obj),error=function(e) character(0))))
                                     format(length(VariableFeatures(obj)),big.mark=",") else "\u2014"),
        c(.tr("Marqueurs calculés"),    if (!is.null(state_get(shared_rv, "markers_data")))
                                     paste(nrow(state_get(shared_rv, "markers_data")),"marqueurs") else .tr("Non calculés")),
        c(.tr("Pathways"),              if (!is.null(state_get(shared_rv, "pathway_results")))
                                     paste(nrow(state_get(shared_rv, "pathway_results")),"pathways") else .tr("Non calculés")),
        c(.tr("Pseudotemps"),           if ("pseudotime" %in% colnames(meta)) .tr("Calculé") else .tr("Non calculé")),
        c(.tr("Backend stockage"),      if (sc_backend_status(obj) == "disk") "\U0001f4bd Disque (BPCells)" else "\U0001f9e0 RAM (standard)"),
        c(.tr("Sous-échant. (marqueurs/corr)"), if (is.finite(state_get(shared_rv, "max_cells_heavy") %||% Inf))
                                     paste0("max ", format(state_get(shared_rv, "max_cells_heavy"), big.mark=","), " ", .tr_plain("cellules/groupe"))
                                   else .tr("désactivé")),
        c(.tr("Viz. sauvegardées"),     paste0(length(state_get(shared_rv, "report_viz_list")), " ", .tr_plain("plot(s) dans le panier")))
      )
      tagList(
        div(class="m-3",
          tags$table(class="table table-sm table-bordered",
            tags$tbody(lapply(rows, function(r) {
              tags$tr(tags$th(style="width:40%;",r[1]), tags$td(r[2]))
            }))),
          div(class="small text-muted", paste(.tr("Mis à jour :"), format(Sys.time(),"%H:%M:%S")))
        )
      )
    })

    # ── Saved viz basket UI ───────────────────────────────────────────────────
    output$saved_viz_list_ui <- renderUI({
      lst <- state_get(shared_rv, "report_viz_list") %||% list()
      if (!length(lst))
        return(div(class="text-muted small", paste0(.tr("Aucune visualisation sauvegardée. "), .tr("Utilisez '📌 Ajouter au Rapport' dans l'onglet Graphiques."))))
      tags$ul(style="font-size:0.8em;margin-bottom:0;",
              lapply(names(lst), function(nm) tags$li(nm)))
    })

    observeEvent(input$clear_saved_viz, {
      state_set(shared_rv, "report_viz_list", list())
      showNotification(.tr("🗑️ Liste de visualisations vidée."), type="message", duration=3)
    })

    # ── Child servers ─────────────────────────────────────────────────────────
    mod_sc_mapping_server(   "mapping",   global_data)
    mod_sc_pipeline_server(  "pipeline",  global_data, shared_rv)
    mod_sc_qc_server(        "sc_qc",     global_data, shared_rv)
    mod_sc_metadata_server(  "metadata", global_data)  # design condition/réplicat (feature 6×10X)
    mod_sc_datasets_server(  "sc_datasets", global_data)  # MD-4 : conteneur sc_datasets (lecture seule de sc_obj)
    mod_sc_annotation_server("annotation",global_data, shared_rv)
    mod_sc_rarity_server("rarity", global_data, shared_rv)
    mod_sc_viz_server(       "viz",       global_data, shared_rv)
    # maj 3
    mod_sc_markers_server(   "markers",   global_data, shared_rv)
    mod_sc_pseudobulk_server("pseudobulk",global_data, shared_rv)
    mod_sc_corr_server(      "corr",      global_data, shared_rv)
    mod_sc_pathways_server(  "pathways",  global_data, shared_rv)
    mod_sc_trajectory_server("trajectory",global_data, shared_rv)
    mod_sc_velocity_server("velocity", global_data, shared_rv)
    mod_sc_communication_server("communication", global_data, shared_rv)
    mod_sc_da_design_server("da_design", global_data, shared_rv)
    mod_sc_da_milo_server("da_milo", global_data, shared_rv)
    mod_sc_da_sccoda_server("da_sccoda", global_data, shared_rv)
    mod_sc_da_cross_server("da_cross", global_data, shared_rv)
    mod_sc_report_consolidated_server("report_consolide", global_data, shared_rv)  # Stage 17 (4F)

    # ── traj_reduction / traj_genes mirrors (written by mod_sc_trajectory_server)

    # =========================================================================
    # AUTO-PIPELINE MODAL
    # =========================================================================
    sc_log_rv <- reactiveVal("")
    sc_ap_status_rv <- reactiveVal("idle")
    output$sc_ap_status_ui <- renderUI({
      global_data$language
      switch(sc_ap_status_rv(),
        "idle"    = tags$span(class = "text-muted small", .tr("En attente.")),
        "running" = tags$span(class = "text-info small", .tr("\u23f3 Pipeline en cours... (voir le journal ci-dessous)")),
        "done"    = tags$span(class = "text-success small", .tr("\u2705 Pipeline termine.")),
        "error"   = tags$span(class = "text-danger small", .tr("\u274c Erreur \u2014 voir le journal ci-dessous.")),
        tags$span(class = "text-muted small", .tr("En attente."))
      )
    })
    output$sc_auto_log <- renderText({
      global_data$language
      txt <- sc_log_rv()
      if (!nzchar(txt)) return(.tr("En attente..."))
      txt
    })

    # ── Step-3.8A: sketch preset hint + PCA-dims sync ──────────────────────
    output$sc_ap_sketch_hint <- renderUI({
      req(global_data$sc_obj, input$sc_ap_sketch_preset)
      n_total <- ncol(global_data$sc_obj)
      params  <- resolve_sketch_preset(input$sc_ap_sketch_preset, n_total,
                                        input$sc_ap_sketch_ncells_custom)
      will_sketch <- params$ncells < n_total
      div(class="small", style=paste0("color:", if (will_sketch) "#18BC9C" else "#666", ";"),
          .t_fmt(.tr("{n} / {total} cellules — npcs suggéré : {npcs} ({sketch})"),
                 n     = format(params$ncells, big.mark = " "),
                 total = format(n_total, big.mark = " "),
                 npcs  = params$npcs,
                 sketch = if (will_sketch) .tr("sketch actif") else .tr("pas de sketch")))
    })

    observeEvent(input$sc_ap_sketch_preset, {
      req(global_data$sc_obj)
      params <- resolve_sketch_preset(input$sc_ap_sketch_preset, ncol(global_data$sc_obj),
                                       input$sc_ap_sketch_ncells_custom)
      updateSliderInput(session, "sc_ap_pca_dim", value = params$npcs)
    }, ignoreInit = TRUE)

    sc_ap_panel_open <- reactiveVal(TRUE)

    observeEvent(input$btn_auto_pipeline_sc, {
      state_set(shared_rv, "population_rarity_result", NULL)
      sc_ap_panel_open(!isTRUE(sc_ap_panel_open()))
    })

    observeEvent(input$sc_ap_cancel, {
      sc_ap_panel_open(FALSE)
    }, ignoreInit = TRUE)

    output$sc_ap_inline_ui <- renderUI({
      global_data$language
      if (!isTRUE(sc_ap_panel_open())) return(NULL)
      ns_m <- session$ns
      has_sc <- !is.null(global_data$sc_obj)
      detected_map_org <- if (has_sc) {
        tryCatch(detect_organism_from_ids(rownames(global_data$sc_obj)),
                 error = function(e) { ts_log_swallow("mod_sc.auto_pipeline_organism_detect", e); NA_character_ })
      } else {
        NA_character_
      }
      mapping_org_selected <- if (!is.na(detected_map_org)) detected_map_org else "human"
      # Variables de batch disponibles (catégorielles de l'objet courant) pour
      # le sélecteur d'intégration Harmony (audit 2026-09-27 §1.3).
      batch_var_choices <- if (has_sc) {
        tryCatch({
          meta <- global_data$sc_obj@meta.data
          mc <- colnames(meta)
          cat_cols <- mc[vapply(mc, function(x) is.factor(meta[[x]]) || is.character(meta[[x]]), logical(1))]
          if (!length(cat_cols)) cat_cols <- "orig.ident"
          stats::setNames(cat_cols, cat_cols)
        }, error = function(e) stats::setNames("orig.ident", "orig.ident"))
      } else {
        stats::setNames("orig.ident", "orig.ident")
      }
      div(
        class = "pt-1 pb-1 small",
        style = "overflow-x: hidden;",
        if (!has_sc) {
          div(class = "alert alert-info py-1 px-2 mb-2", style = "font-size:0.78rem;",
              icon("info-circle"), " ",
              .tr("Chargez d'abord un jeu de données Single-Cell avant de lancer le pipeline."))
        },

        # ── Step 0: Mapping ─────────────────────────────────────────────────
        checkboxInput(ns_m("sc_ap_mapping"),
                      paste("\U0001f504", .tr("Mapping IDs → Symbol (auto-détecté, avant QC)")), value=TRUE),
        conditionalPanel(
          condition=sprintf("input['%s'] == true", ns_m("sc_ap_mapping")),
          selectInput(ns_m("sc_ap_mapping_org"), .tr("Organisme (mapping)"),
                      stats::setNames(c("human","mouse"), c(.tr("Humain"), .tr("Souris"))),
                      selected = mapping_org_selected)),
        checkboxInput(ns_m("sc_ap_bpcells"),
                      .t_fmt(.tr("💽 Backend disque (BPCells) si > {n} cellules"),
                             n = format(.BPCELLS_AUTO_THRESHOLD, big.mark = " ")),
                      value = TRUE),
        hr(),

        # ── Step 1: QC ──────────────────────────────────────────────────────
        fluidRow(
          column(6,
            h6(.tr("QC"), style="font-weight:bold;"),
            numericInput(ns_m("sc_ap_min_gene"), .tr("Min gènes/cellule"),   TS_SC_QC_MIN_GENES, min=0),
            numericInput(ns_m("sc_ap_max_gene"), .tr("Max gènes/cellule"), TS_SC_QC_MAX_GENES, min=0),
            sliderInput(ns_m("sc_ap_mt"), .tr("% Mito max"), 0, 50, TS_SC_QC_MAX_PCT_MT, step=1)
          ),
          column(6,
            h6(.tr("Normalisation & Réduction"), style="font-weight:bold;"),
            radioButtons(ns_m("sc_ap_norm"), .tr("Normalisation"),
                         stats::setNames(c("log","sct"),
                                         c(.tr("LogNormalize"), .tr("SCTransform")))),
            sliderInput(ns_m("sc_ap_pca_dim"), .tr("Dims PCA"), 5, 50, TS_SC_QC_PCA_DIMS),
            numericInput(ns_m("sc_ap_res"), .tr("Résolution clustering"), 0.5, min=0.1, step=0.1),
            selectInput(ns_m("sc_ap_cluster_algo"), .tr("Algorithme de clustering"),
                       choices = stats::setNames(c("1","2","3","4"),
                                                 c(.tr("Louvain (standard)"),
                                                   .tr("Louvain (multilevel refinement)"),
                                                   .tr("SLM (Smart Local Moving)"),
                                                   .tr("Leiden (nécessite reticulate + leidenalg)"))),
                       selected="1")
          )
        ),
        selectInput(ns_m("sc_ap_integration"), .tr("Intégration multi-échantillons"),
                    choices = stats::setNames(c("none","harmony","rpca","cca"),
                                              c(.tr("Aucune (PCA brute)"),
                                                .tr("Harmony (correction de batch avant clustering)"),
                                                .tr("PCA réciproque (v5 natif IntegrateLayers)"),
                                                .tr("CCA (v5 natif IntegrateLayers)"))),
                    selected = "none"),
        conditionalPanel(
          condition = sprintf("input['%s'] != 'none'", ns_m("sc_ap_integration")),
          selectInput(ns_m("sc_ap_batch_var"), .tr("Variable de batch"),
                      choices = batch_var_choices, selected = "orig.ident")),
        helpText(style="font-size:0.78em;color:#666;",
                 .tr("Harmony corrige le batch AVANT le clustering (clusters, marqueurs et DA dérivent de l'espace intégré). Recommandé dès 2 échantillons ; ignoré si < 2 batchs. Les voies natives v5 (PCA réciproque, CCA) splittent les couches par batch puis IntegrateLayers ; les clusters non intégrés restent conservés sous 'unintegrated_clusters'.")),
        checkboxInput(ns_m("sc_ap_compute_umap"),
                     paste("\u2713", .tr("Calculer UMAP (décochez pour PCA seul — bien plus rapide, mode debug)")),
                     value = TRUE),
        div(class="small text-muted mb-2",
            .tr("Si coché : UMAP + t-SNE secondaire (si dataset raisonnable) sont calculés (le plus lent du pipeline). Si décoché : PCA seul — previews/trajectoire se rabattent automatiquement sur PCA, rien ne plante.")),
        hr(),

        # ── Sketch ─────────────────────────────────────────────────────────
        h6(.tr("Sketch — gros datasets"), style="font-weight:bold;"),
        div(class="small text-muted mb-1",
            .tr("PCA/Clustering/UMAP tournent sur un sous-ensemble représentatif (LeverageScore), puis sont projetés sur toutes les cellules. Accélère fortement les gros datasets (ex: 1,3M cellules) sans perdre les clusters rares. Ignoré si SCTransform est choisi.")),
        fluidRow(
          column(7, selectInput(ns_m("sc_ap_sketch_preset"), .tr("Preset sketch"),
            choices = stats::setNames(
              c("fast","light","medium","standard","high","max","custom"),
              c(.tr("Rapide (test, 5 000 cellules)"),
                .tr("Léger (10 000 cellules)"),
                .tr("Moyen (25 000 cellules)"),
                .tr("Standard (50 000 cellules)"),
                .tr("Élevé (100 000 cellules)"),
                .tr("Max (dataset complet)"),
                .tr("Personnalisé"))),
            selected = "standard")),
          column(5, conditionalPanel(
            condition = sprintf("input['%s'] == 'custom'", ns_m("sc_ap_sketch_preset")),
            numericInput(ns_m("sc_ap_sketch_ncells_custom"), .tr("N cellules"),
                         value = 20000, min = 1000, max = 500000, step = 1000)))
        ),
        uiOutput(ns_m("sc_ap_sketch_hint")),
        hr(),

        # ── Steps 2-7 optional ──────────────────────────────────────────────
        h6(.tr("Options supplémentaires"), style="font-weight:bold;"),
        checkboxInput(ns_m("sc_ap_singler"), paste("\U0001f9ec", .tr("Annotation SingleR")), value=FALSE),
        conditionalPanel(
          condition=sprintf("input['%s'] == true", ns_m("sc_ap_singler")),
          fluidRow(
            column(6, selectInput(ns_m("sc_ap_singler_ref"), .tr("Référence"),
                       stats::setNames(c("hpca","blueprint","immgen","dice"),
                                       c(.tr("Human Primary Cell Atlas"), .tr("Blueprint Encode"),
                                         .tr("ImmGen (Mouse)"), .tr("DICE Immune"))))),
            column(6, radioButtons(ns_m("sc_ap_singler_level"), .tr("Niveau"),
                       stats::setNames(c("main","fine"),
                                       c(.tr("Main (General)"), .tr("Fine (Spécifique)"))), inline=TRUE))
          )
        ),
        # ── SF (2026-11-09) : cell cycle OPT-IN (scoring metadata + régression
        # ScaleData optionnelle — défaut CC.Difference, fiche §3-SF) ──────────
        checkboxInput(ns_m("sc_ap_cellcycle"),
                      paste("🧬", .tr("Scores de cycle cellulaire (S/G2M)")), value = FALSE),
        conditionalPanel(
          condition = sprintf("input['%s'] == true", ns_m("sc_ap_cellcycle")),
          radioButtons(ns_m("sc_ap_cellcycle_regress"), .tr("Régression dans ScaleData"),
                       choices = stats::setNames(c("difference", "complete"),
                                                 c(.tr("CC.Difference (S − G2M, préserve le cyclage)"),
                                                   .tr("S.Score + G2M.Score (complète)"))),
                       selected = "difference", inline = TRUE)
        ),
        checkboxInput(ns_m("sc_ap_markers"),
                      paste("\U0001f9ec", .tr("FindAllMarkers après clustering")), value=TRUE),
        checkboxInput(ns_m("sc_ap_pathway"),
                      paste("\U0001f9ec", .tr("Pathway ORA sur top marqueurs")), value=FALSE),
        conditionalPanel(
          condition=sprintf("input['%s'] == true", ns_m("sc_ap_pathway")),
          fluidRow(
            column(6, selectInput(ns_m("sc_ap_pathway_db"), .tr("Base"),
                       stats::setNames(c("GOBP","KEGG","Reactome"),
                                       c(.tr("GO BP"), .tr("KEGG"), .tr("Reactome"))))),
            column(6, selectInput(ns_m("sc_ap_pathway_org"), .tr("Organisme"),
                       stats::setNames(c("human","mouse"),
                                       c(.tr("Humain"), .tr("Souris")))))
          )
        ),
        checkboxInput(ns_m("sc_ap_correlation"),
                      paste("\U0001f9ec", .tr("Gene Correlation (auto: gène le plus significatif)")), value=FALSE),
        helpText(style="font-size:0.78em;color:#666;",
                 .tr("Requiert 'Marqueurs' coché. Corrèle le gène à p-adj minimal avec tous les autres.")),
        checkboxInput(ns_m("sc_ap_trajectory"),
                      paste("\U0001f9ec", .tr("Trajectory / Pseudotemps (UMAP, racine auto)")), value=FALSE),
        checkboxInput(ns_m("sc_ap_population_rarity"),
                      paste("\U0001f9ec", .tr("Rareté par population (descriptif)")), value=FALSE),
        conditionalPanel(
          condition = sprintf("input['%s'] == true", ns_m("sc_ap_population_rarity")),
          fluidRow(
            column(6, selectInput(ns_m("sc_ap_rarity_rule"), .tr("Règle de rareté"),
                       choices = stats::setNames(
                         c("absolute_n_cells", "relative_fraction"),
                         c(.tr("Nombre de cellules sous le seuil"),
                           .tr("Fraction du jeu sous le seuil"))))),
            column(6, numericInput(ns_m("sc_ap_rarity_threshold"), .tr("Seuil déclaré"),
                       value = 20, min = 1))
          )
        ),
        checkboxInput(ns_m("sc_ap_communication"),
                      paste("\U0001f9ec", .tr("Communication cellulaire (CellChat + contextes multi-modaux)")), value=FALSE),

        div(class = "d-flex gap-1 mt-2",
            actionButton(ns_m("sc_ap_cancel"), .tr("Annuler"), class = "btn-sm btn-outline-secondary flex-fill"),
            actionButton(ns_m("sc_ap_confirm"), paste("\u25b6", .tr("Lancer")), class = "btn-sm btn-success flex-fill"))
      )
    })

    # =========================================================================
    # ASYNC SC AUTO-PIPELINE (ExtendedTask + mirai) — Features 15 & 16
    # =========================================================================
    sc_ap_log_file <- tempfile(pattern = "sc_ap_log_", fileext = ".txt")
    sc_task_context <- shiny::reactiveVal(NULL)

    ext_task_cls <- if (exists("ExtendedTask", where = asNamespace("shiny"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("shiny"))
    } else if (exists("ExtendedTask", where = asNamespace("bslib"), inherits = FALSE)) {
      get("ExtendedTask", envir = asNamespace("bslib"))
    } else {
      get0("ExtendedTask", envir = globalenv())
    }

    sc_pipeline_handle <- if (exists("ts_async_handle_new", mode = "function")) ts_async_handle_new() else NULL
    sc_pipeline_task <- if (!is.null(ext_task_cls)) {
      ext_task_cls$new(function(obj, params, log_file) {
        ensure_app_daemons()
        m <- mirai::mirai(
          run_sc_auto_pipeline_core(obj, params, log_file = log_file),
          obj = obj, params = params, log_file = log_file,
          .timeout = TS_SC_AUTO_PIPELINE_TIMEOUT_S * 1000L
        )
        if (exists("ts_async_handle_track", mode = "function")) ts_async_handle_track(sc_pipeline_handle, m) else m
      })
    } else {
      NULL
    }
    if (!is.null(sc_pipeline_task)) {
      tryCatch(bslib::bind_task_button(sc_pipeline_task, "btn_auto_pipeline_sc"), error = function(e) NULL)
      observe({
        shinyjs::toggle("btn_cancel_sc_pipeline", condition = identical(sc_pipeline_task$status(), "running"))
      })
      observeEvent(input$btn_cancel_sc_pipeline, {
        if (exists("ts_async_handle_cancel", mode = "function")) {
          ts_async_handle_cancel(sc_pipeline_handle)
        }
        drive_run_state("idle")
        global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "idle", step = "")
        showNotification(.tr("Calcul annulé."), type = "warning", duration = 5)
      })
    }

    # Reactive log tracker for streaming background daemon log lines
    sc_log_tracker <- create_reactive_tracker(session, sc_ap_log_file, interval_ms = 800)
    observe({
      lines <- sc_log_tracker()
      if (length(lines) > 0) {
        sc_log_rv(paste(lines, collapse = "\n"))
      }
    })

    # =========================================================================
    # DRIVE LIVE CONTROL — the SC auto-pipeline, one frozen action
    # =========================================================================
    drive_counter  <- shiny::reactiveVal(0L)
    drive_run_state <- shiny::reactiveVal("idle")
    drive_last_steps <- new.env(parent = emptyenv())
    drive_last_steps$value <- NULL
    drive_job <- new.env(parent = emptyenv())
    drive_job$id <- NULL

    .sc_ap_drive_ready <- function() {
      if (is.null(tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL))) {
        return("sc_obj is not loaded")
      }
      TRUE
    }

    .sc_ap_drive_state <- function() {
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      pending <- tryCatch(ts_drive_job_pending(), error = function(e) NULL)
      ready <- isTRUE(.sc_ap_drive_ready())
      obj <- tryCatch(shiny::isolate(global_data$sc_obj), error = function(e) NULL)
      .sc_ap_drive_view(
        status = if (ready) drive_run_state() else "not_ready",
        elapsed_s = if (is.null(pending)) 0 else as.numeric(pending$elapsed_s),
        seq = if (is.null(job)) 0L else as.integer(job$seq),
        n_results = .sc_ap_count_results(obj, .sc_ap_produced(shared_rv)),
        has_data = !is.null(obj),
        ready = ready,
        steps = drive_last_steps$value,
        descriptor = ts_drive_table_descriptor(
          data.frame(step = names(.sc_ap_produced(shared_rv)),
                     stringsAsFactors = FALSE),
          convention = .SC_AP_DRIVE_CONVENTION),
        convention = .SC_AP_DRIVE_CONVENTION
      )
    }

    ts_drive_publish_token(global_data, "sc-pipeline-run_auto_pipeline", drive_counter,
      ready = .sc_ap_drive_ready, state = .sc_ap_drive_state, long = TRUE,
      timeout_s = TS_SC_AUTO_PIPELINE_TIMEOUT_S
    )

    .close_sc_ap_drive_job <- function(status, error = NULL) {
      if (is.null(drive_job$id)) return(invisible(FALSE))
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      if (is.null(job) || !identical(job$job_id, drive_job$id)) {
        return(invisible(FALSE))
      }
      ts_drive_job_finish(.SC_AP_DRIVE_BUTTON, status = status, error = error,
                          job_id = drive_job$id)
    }

    if (!is.null(sc_pipeline_task)) {
      observeEvent(sc_pipeline_task$status(), {
      st <- sc_pipeline_task$status()
      ctx <- sc_task_context()
      if (is.null(ctx)) return()

      # DSTV-1b (§8.4) : démarrage effectif de la tâche — le pas gelé
      # « 0_autopipeline » (valeur de panneau, mod_sc.R:714) publié (§8.3 :
      # l'étape ne figure que lorsque le statut EST une étape). Aucun timer :
      # observer réactif existant, pas de nouvelle boucle (contrat §6.4).
      if (identical(st, "running")) {
        sc_ap_status_rv("running")
        global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "step", step = "0_autopipeline")
        return()
      }

      if (identical(st, "success")) {
          if (exists("ts_async_handle_is_cancelled", mode = "function") &&
              isTRUE(ts_async_handle_is_cancelled(sc_pipeline_handle))) {
            return()
          }
          drive_run_state("done")
          sc_ap_status_rv("done")
          res <- tryCatch(sc_pipeline_task$result(), error = function(e) e)
          if (inherits(res, "error")) {
            err_msg <- conditionMessage(res)
            clean_msg <- ts_drive_badge_sanitize(paste0("SC auto-pipeline failed: ", err_msg), 200L)
            ts_drive_record_error(clean_msg, module = "sc_pipeline")
            showNotification(paste(.tr("Erreur Pipeline SC:"), err_msg), type = "error", duration = 10)
            drive_run_state("error")
            sc_ap_status_rv("error")
            # DSTV-1b (§8.4) : terminaison en erreur publiée — même pattern que
            # le canal O18 ci-dessus (le module publie, la couche drive décide).
            .obj_pub <- shiny::isolate(global_data$sc_obj)
            global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "error", step = "")
            global_data$business_state <- ts_drive_feed_business_state(
              has_data = !is.null(.obj_pub), object_class = class(.obj_pub)[1],
              n_elements = .sc_feed_ncol(.obj_pub), n_clusters = .sc_feed_nclusters(.obj_pub),
              deconv_done = FALSE)
            if (!is.null(ctx$job_id)) {
              .close_sc_ap_drive_job("error", error = clean_msg)
            }
          } else {
            # 3A (O28) : confirmation par le snapshot MOTEUR — les valeurs
            # appliquées (sc_pipeline.R:237-245) remplacent la capture du
            # lancement, avec les comptes réels (retirées/conservées). Un QC
            # sauté (matrice pré-filtrée) capture des NA : le rappel affiche
            # alors « aucun seuil appliqué » au lieu d'un chiffre supposé.
            qcs <- res$qc_snapshot
            if (is.list(qcs) && !is.null(qcs$min_genes)) {
              qc_applied_rv(list(
                source = "auto",
                min_genes = qcs$min_genes, max_genes = qcs$max_genes,
                max_mt = qcs$max_mt,
                n_removed = qcs$n_removed %||% NA_integer_,
                n_remaining = qcs$n_remaining %||% NA_integer_))
            } else {
              qc_applied_rv(list(source = "auto", min_genes = NA_real_,
                                 max_genes = NA_real_, max_mt = NA_real_,
                                 n_removed = NA_integer_, n_remaining = NA_integer_))
            }
            if (!is.null(res$obj)) {
              global_data$sc_obj <- res$obj
              if ("pseudotime" %in% colnames(res$obj@meta.data)) {
                meta_red <- if ("traj_computation_reduction" %in% colnames(res$obj@meta.data)) {
                  as.character(res$obj@meta.data$traj_computation_reduction[1])
                } else NA_character_
                traj_red_use <- if (!is.na(meta_red) && nzchar(meta_red) &&
                                    tolower(meta_red) %in% names(res$obj@reductions)) {
                  tolower(meta_red)
                } else if ("umap" %in% names(res$obj@reductions)) "umap" else "pca"
                meta_method <- if ("traj_method" %in% colnames(res$obj@meta.data)) {
                  as.character(res$obj@meta.data$traj_method[1])
                } else NA_character_
                traj_method_use <- if (!is.na(meta_method) && nzchar(meta_method)) meta_method else "exploratory_knn"
                state_set(shared_rv, "traj_reduction", traj_red_use)
                state_set(shared_rv, "traj_method", traj_method_use)
              }
            }
            markers_res <- res$markers_data %||% res$markers
            if (!is.null(markers_res) && is.data.frame(markers_res) && nrow(markers_res) > 0) {
              state_set(shared_rv, "markers_data", markers_res)
            }
            if (!is.null(res$pathway_results)) {
              state_set(shared_rv, "pathway_results", res$pathway_results)
              if (!is.null(ctx$params$sc_ap_pathway_db)) {
                state_set(shared_rv, "pathway_db", ctx$params$sc_ap_pathway_db)
              }
            }
            corr_data <- res$correlated_genes %||% res$correlations
            if (!is.null(corr_data)) {
              state_set(shared_rv, "correlated_genes", corr_data)
              state_set(shared_rv, "correlations", corr_data)
              if (!is.null(markers_res) && nrow(markers_res) > 0) {
                state_set(shared_rv, "corr_target_gene", markers_res$gene[1])
              }
            }
            state_set(shared_rv, "population_rarity_result", res$population_rarity_result)
            state_set(shared_rv, "active_tab", "tab_viz")
            # DSTV-1b (§8.4) : « done » + rafraîchissement business_state —
            # le nouvel objet est en place (global_data$sc_obj <- res$obj),
            # les scalaires surface le reflètent (n_elements, n_clusters).
            .obj_pub <- shiny::isolate(global_data$sc_obj)
            global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "done", step = "")
            global_data$business_state <- ts_drive_feed_business_state(
              has_data = !is.null(.obj_pub), object_class = class(.obj_pub)[1],
              n_elements = .sc_feed_ncol(.obj_pub), n_clusters = .sc_feed_nclusters(.obj_pub),
              deconv_done = FALSE)
            if (is.function(global_data$session_checkpoint_publish)) global_data$session_checkpoint_publish("pipeline_step_complete")  # ASR-WIRING : point de pose (contrat SESSION_CHECKPOINT_RESTORE_CONTRACT.md §3.1)
            showNotification(.tr("✓ Pipeline Single-Cell terminé avec succès."), type = "message", duration = 8)
            if (isTRUE(ctx$run_comm)) {
              state_set(shared_rv, "auto_run_comm_token", paste0("ap_", as.numeric(Sys.time())))
            }
            if (!is.null(ctx$job_id)) {
              produced <- .sc_ap_produced(shared_rv)
              n_genes_before <- if (inherits(ctx$obj_before, "Seurat")) nrow(ctx$obj_before) else NA_integer_
              steps <- .sc_ap_step_outcomes(res$obj, .sc_ap_drive_selection(), produced = produced, n_genes_before = n_genes_before)
              drive_last_steps$value <- steps
              .close_sc_ap_drive_job("done", error = NULL)
            }
          }
          sc_task_context(NULL)
        } else if (identical(st, "error")) {
          drive_run_state("error")
          sc_ap_status_rv("error")
          err <- tryCatch(sc_pipeline_task$result(), error = function(e) e)
          err_msg <- if (inherits(err, "error")) conditionMessage(err) else "SC auto-pipeline failed in daemon"
          clean_msg <- ts_drive_badge_sanitize(paste0("SC auto-pipeline failed: ", err_msg), 200L)
          ts_drive_record_error(clean_msg, module = "sc_pipeline")
          showNotification(paste(.tr("Erreur Pipeline SC:"), err_msg), type = "error", duration = 10)
          # DSTV-1b (§8.4) : terminaison en erreur publiée (tâche morte dans le
          # daemon) — même pattern que le canal O18 ci-dessus.
          .obj_pub <- shiny::isolate(global_data$sc_obj)
          global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "error", step = "")
          global_data$business_state <- ts_drive_feed_business_state(
            has_data = !is.null(.obj_pub), object_class = class(.obj_pub)[1],
            n_elements = .sc_feed_ncol(.obj_pub), n_clusters = .sc_feed_nclusters(.obj_pub),
            deconv_done = FALSE)
          if (!is.null(ctx$job_id)) {
            .close_sc_ap_drive_job("error", error = clean_msg)
          }
          sc_task_context(NULL)
        }
      })
    }

    observeEvent(input$sc_ap_confirm, {
      if (exists("sc_ap_panel_open", inherits = TRUE) && is.function(sc_ap_panel_open)) sc_ap_panel_open(FALSE)
      removeModal()
      if (is.null(shiny::isolate(global_data$sc_obj))) {
        showNotification(
          .tr("Chargez d'abord un jeu de données Single-Cell avant de lancer le pipeline."),
          type = "warning", duration = 6
        )
        return()
      }
      # DSTV-1b (§8.4) : « running » publié au lancement — has_data et les
      # scalaires surface doivent être visibles PENDANT le run (trou T3).
      # Le module publie, la couche drive décide (gap « idle » seulement,
      # drive_watcher.R émetteur : manual ne comble que idle).
      .obj_pub <- shiny::isolate(global_data$sc_obj)
      global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = "running", step = "")
      global_data$business_state <- ts_drive_feed_business_state(
        has_data = !is.null(.obj_pub), object_class = class(.obj_pub)[1],
        n_elements = .sc_feed_ncol(.obj_pub), n_clusters = .sc_feed_nclusters(.obj_pub),
        deconv_done = FALSE)
      pool_ok <- !is.null(sc_pipeline_task) &&
        requireNamespace("mirai", quietly = TRUE) &&
        isTRUE(tryCatch(ensure_app_daemons(), error = function(e) FALSE)) &&
        isTRUE(tryCatch(mirai::daemons_set(), error = function(e) FALSE))

      if (pool_ok) {
        params <- sc_ap_normalize_params(as.list(input))
        # 3A (O28) : capture des seuils réellement passés au moteur.
        .sc_qc_capture_applied(params)
        obj <- shiny::isolate(global_data$sc_obj)
        cat("", file = sc_ap_log_file)
        sc_task_context(list(mode = "ui", job_id = NULL, params = params, obj_before = obj,
                             run_comm = isTRUE(input$sc_ap_communication)))
        drive_run_state("running")
        sc_ap_status_rv("running")
        sc_pipeline_task$invoke(obj, params, sc_ap_log_file)
      } else {
        # 3A (O28) : capture AVANT le run direct (les mêmes normalisations que
        # le moteur — valeurs identiques à celles que sc_pipeline_qc applique).
        .sc_qc_capture_applied(sc_ap_normalize_params(as.list(input)))
        sc_ap_status_rv("running")
        .res_sync <- tryCatch(
          run_sc_auto_pipeline(input, global_data, shared_rv, session, sc_log_rv),
          error = function(e) e
        )
        sc_ap_status_rv(if (inherits(.res_sync, "error")) "error" else "done")
        # DSTV-1b (§8.4) : la voie synchrone n'a pas de task observer —
        # terminaison honnête publiée ici (sinon « running » resterait collé).
        .obj_pub <- shiny::isolate(global_data$sc_obj)
        global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(
          status = if (inherits(.res_sync, "error")) "error" else "done", step = "")
        global_data$business_state <- ts_drive_feed_business_state(
          has_data = !is.null(.obj_pub), object_class = class(.obj_pub)[1],
          n_elements = .sc_feed_ncol(.obj_pub), n_clusters = .sc_feed_nclusters(.obj_pub),
          deconv_done = FALSE)
        if (!inherits(.res_sync, "error") && isTRUE(input$sc_ap_communication)) {
          state_set(shared_rv, "auto_run_comm_token", paste0("ap_", as.numeric(Sys.time())))
        }
      }
    })

    observeEvent(drive_counter(), {
      if (!isTRUE(.sc_ap_drive_ready())) return()
      drive_job$id <- NULL
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      if (!is.null(job) && isTRUE(ts_drive_job_busy()) &&
          identical(job$button, .SC_AP_DRIVE_BUTTON)) {
        drive_job$id <- job$job_id
      }
      drive_run_state("running")

      pool_ok <- requireNamespace("mirai", quietly = TRUE) &&
        isTRUE(tryCatch(ensure_app_daemons(), error = function(e) FALSE)) &&
        isTRUE(tryCatch(mirai::daemons_set(), error = function(e) FALSE))

      if (pool_ok) {
        params <- .sc_ap_drive_inputs()
        # 3A (O28) : capture des seuils du scenario drive (normalisés comme
        # le moteur les consomme).
        .sc_qc_capture_applied(sc_ap_normalize_params(params))
        obj <- shiny::isolate(global_data$sc_obj)
        cat("", file = sc_ap_log_file)
        sc_task_context(list(mode = "drive", job_id = drive_job$id, params = params, obj_before = obj))
        sc_pipeline_task$invoke(obj, params, sc_ap_log_file)
      } else {
        # 3A (O28) : repli synchrone — mêmes garanties que la voie pool. Les
        # entrées drive sont lues UNE fois (capture == exécution, jamais deux
        # lectures d'un scénario qui pourrait différer).
        drive_inputs <- .sc_ap_drive_inputs()
        .sc_qc_capture_applied(sc_ap_normalize_params(drive_inputs))
        res <- .sc_ap_run_drive(global_data, shared_rv, session, sc_log_rv,
                                .close_sc_ap_drive_job, inputs = drive_inputs)
        drive_last_steps$value <- res$steps
        drive_run_state(res$status)
        # DSTV-1b (§8.4) : voie synchrone drive — terminaison publiée depuis
        # res$status (« done »/« error », .sc_ap_run_drive) ; pas de task
        # observer sur ce chemin.
        .obj_pub <- shiny::isolate(global_data$sc_obj)
        global_data$manual_pipeline <- ts_drive_feed_manual_pipeline(status = res$status, step = "")
        global_data$business_state <- ts_drive_feed_business_state(
          has_data = !is.null(.obj_pub), object_class = class(.obj_pub)[1],
          n_elements = .sc_feed_ncol(.obj_pub), n_clusters = .sc_feed_nclusters(.obj_pub),
          deconv_done = FALSE)
      }
    }, ignoreInit = TRUE)

    annot_drive_counter <- shiny::reactiveVal(0L)
    annot_drive_run_state <- shiny::reactiveVal("idle")
    annot_drive_last_step <- new.env(parent = emptyenv())
    annot_drive_last_step$value <- NULL
    annot_drive_job <- new.env(parent = emptyenv())
    annot_drive_job$id <- NULL

    annot_drive_ready <- function() {
      .sc_annot_drive_ready(global_data)
    }

    annot_drive_state <- function() {
      .sc_annot_drive_state(global_data, annot_drive_run_state,
                             annot_drive_last_step$value)
    }

    ts_drive_publish_token(global_data, "sc-annotation-run_annot",
      annot_drive_counter, ready = annot_drive_ready,
      state = annot_drive_state, long = TRUE,
      timeout_s = TS_SC_ANNOTATION_TIMEOUT_S
    )

    close_annot_drive_job <- function(status, error = NULL) {
      if (is.null(annot_drive_job$id)) return(invisible(FALSE))
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      if (is.null(job) || !identical(job$job_id, annot_drive_job$id)) {
        return(invisible(FALSE))
      }
      ts_drive_job_finish(.SC_ANNOT_DRIVE_BUTTON, status = status, error = error,
                          job_id = annot_drive_job$id)
    }

    observeEvent(annot_drive_counter(), {
      if (!isTRUE(annot_drive_ready())) return()
      annot_drive_job$id <- NULL
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      if (!is.null(job) && isTRUE(ts_drive_job_busy()) &&
          identical(job$button, .SC_ANNOT_DRIVE_BUTTON)) {
        annot_drive_job$id <- job$job_id
      }
      annot_drive_run_state("running")
      res <- .sc_annot_run_drive(global_data, shared_rv, session,
                                 close_annot_drive_job)
      annot_drive_last_step$value <- res$step
      annot_drive_run_state(res$status)
    }, ignoreInit = TRUE)

    markers_drive_counter <- shiny::reactiveVal(0L)
    markers_drive_run_state <- shiny::reactiveVal("idle")
    markers_drive_last_step <- new.env(parent = emptyenv())
    markers_drive_last_step$value <- NULL
    markers_drive_job <- new.env(parent = emptyenv())
    markers_drive_job$id <- NULL

    markers_drive_ready <- function() {
      .sc_markers_drive_ready(global_data)
    }

    markers_drive_state <- function() {
      .sc_markers_drive_state(global_data, shared_rv,
                              markers_drive_run_state,
                              markers_drive_last_step$value)
    }

    ts_drive_publish_token(global_data, "sc-markers-run_markers",
      markers_drive_counter, ready = markers_drive_ready,
      state = markers_drive_state, long = TRUE,
      timeout_s = TS_SC_MARKERS_TIMEOUT_S
    )

    close_markers_drive_job <- function(status, error = NULL) {
      if (is.null(markers_drive_job$id)) return(invisible(FALSE))
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      if (is.null(job) || !identical(job$job_id, markers_drive_job$id)) {
        return(invisible(FALSE))
      }
      ts_drive_job_finish(.SC_MARKERS_DRIVE_BUTTON, status = status, error = error,
                          job_id = markers_drive_job$id)
    }

    observeEvent(markers_drive_counter(), {
      if (!isTRUE(markers_drive_ready())) return()
      markers_drive_job$id <- NULL
      job <- tryCatch(ts_drive_job_state(), error = function(e) NULL)
      if (!is.null(job) && isTRUE(ts_drive_job_busy()) &&
          identical(job$button, .SC_MARKERS_DRIVE_BUTTON)) {
        markers_drive_job$id <- job$job_id
      }
      markers_drive_run_state("running")
      res <- .sc_markers_run_drive(global_data, shared_rv, session,
                                   close_markers_drive_job)
      markers_drive_last_step$value <- res$step
      markers_drive_run_state(res$status)
    }, ignoreInit = TRUE)

    # =========================================================================
    # REPORT STATUS
    # =========================================================================
    output$report_status <- renderText({
      if (is.null(global_data$sc_obj)) .tr("Importez et traitez un objet SC.")
      else sprintf(.tr("Prêt — %d viz. sauvegardée(s) dans le panier."),
                   length(state_get(shared_rv, "report_viz_list") %||% list()))
    })

    output$report_complete_preview_ui <- renderUI({
      global_data$language
      obj <- global_data$sc_obj
      if (is.null(obj)) {
        return(div(class = "alert alert-info m-3",
                   .tr("Objet SC requis : importez et traitez un objet d'abord.")))
      }
      lang <- global_data$language %||% "fr"
      secs <- input$report_sections %||% character(0)
      n_viz <- length(state_get(shared_rv, "report_viz_list") %||% list())
      fmt <- toupper(input$report_format %||% "html")
      div(
        class = "p-3",
        div(class = "alert alert-light border-start border-4 border-primary mb-3",
            tags$strong(.tr("Rapport Complet")), " — ",
            .tr("Rapport autonome (QC, Réduction, Annotation, Marqueurs, Pathways, Trajectoire).")),
        tags$ul(
          class = "list-group list-group-flush mb-3",
          tags$li(class = "list-group-item d-flex justify-content-between",
                  tags$span(.tr("Titre")), tags$strong(input$report_title %||% .tr("Analyse Single-Cell"))),
          tags$li(class = "list-group-item d-flex justify-content-between",
                  tags$span(.tr("Format")), tags$span(class = "badge text-bg-dark", fmt)),
          tags$li(class = "list-group-item d-flex justify-content-between",
                  tags$span(.tr("Langue")), tags$span(class = "badge text-bg-info", toupper(lang))),
          tags$li(class = "list-group-item d-flex justify-content-between",
                  tags$span(.tr("Sections")), tags$span(paste(secs, collapse = ", "))),
          tags$li(class = "list-group-item d-flex justify-content-between",
                  tags$span(.tr("Visualisations Sauvegardées")), tags$span(class = "badge text-bg-secondary", n_viz))
        ),
        p(class = "small text-muted mb-0",
          sprintf("%s · %d × %d", .tr("Générer le Rapport"), nrow(obj), ncol(obj)))
      )
    })

    # =========================================================================
    # HTML / PDF REPORT
    # =========================================================================
    output$dl_report <- downloadHandler(
      filename = function() {
        ext <- switch(input$report_format, html="html", pdf="pdf", both="zip")
        lang <- isolate(global_data$language) %||% "fr"
        prefix <- if (identical(lang, "en")) "report_singlecell_" else "rapport_singlecell_"
        paste0(prefix, format(Sys.time(),"%Y%m%d_%H%M%S"), ".", ext)
      },
      content = function(file) {
        req(global_data$sc_obj)
        template_path <- file.path("reports","sc_report_template.Rmd")
        if (!file.exists(template_path)) stop(errorCondition("Template introuvable : reports/sc_report_template.Rmd", class = "mod_sc_error"))
        tmp_rmd <- file.path(tempdir(), "sc_report_template.Rmd")
        file.copy(template_path, tmp_rmd, overwrite=TRUE)

        # NULL-guard corr params
        corr_genes  <- if (!is.null(state_get(shared_rv, "correlated_genes")) &&
                           is.data.frame(state_get(shared_rv, "correlated_genes")) &&
                           nrow(state_get(shared_rv, "correlated_genes")) > 0) state_get(shared_rv, "correlated_genes") else NULL
        corr_target <- if (!is.null(state_get(shared_rv, "corr_target_gene")) &&
                           nchar(state_get(shared_rv, "corr_target_gene") %||% "") > 0) state_get(shared_rv, "corr_target_gene") else NULL

        # i18n Phase 6 : build translation map for report (French keys -> current language)
        lang <- isolate(global_data$language) %||% "fr"
        i18n_strings <- tryCatch({
          json_path <- file.path("i18n", "translation.json")
          if (file.exists(json_path)) {
            j <- jsonlite::fromJSON(json_path, simplifyVector = FALSE)
            trans <- j$translation
            if (!is.null(trans)) {
              s <- setNames(
                vapply(trans, function(x) if (lang == "en") x$en %||% x$fr else x$fr, character(1)),
                vapply(trans, function(x) x$fr, character(1))
              )
              as.list(s)
            } else NULL
          } else NULL
        }, error = function(e) { ts_log_swallow("mod_sc.report_params_parse", e); NULL })

        render_params <- list(
          sc_obj           = global_data$sc_obj,
          markers_data     = state_get(shared_rv, "markers_data"),
          pathway_results  = state_get(shared_rv, "pathway_results"),
          pathway_db       = state_get(shared_rv, "pathway_db"),
          correlated_genes = corr_genes,
          corr_target_gene = corr_target,
          sections         = input$report_sections %||% character(0),
          reduction        = "umap",
          traj_reduction   = state_get(shared_rv, "traj_reduction") %||% "umap",
          traj_method      = state_get(shared_rv, "traj_method"),   # transient fallback; obj@meta.data provenance wins in the report
          traj_genes       = state_get(shared_rv, "traj_genes") %||% character(0),  # Step-3.7
          # Post-V1.0 (mandat utilisateur) : resultats canoniques exposes au
          # rapport Rmd — restitues TELS QUELS (tables, aucune re-execution).
          velocity_result      = state_get(shared_rv, "velocity_result"),
          communication_result = state_get(shared_rv, "communication_result"),
          communication_collection = state_get(shared_rv, "communication_collection"),
          active_communication_sample = state_get(shared_rv, "active_communication_sample"),
          da_design_result     = state_get(shared_rv, "da_design_result"),
          da_milo_result       = state_get(shared_rv, "da_milo_result"),
          da_sccoda_result     = state_get(shared_rv, "da_sccoda_result"),
          # CCC 9 (Q1) : rareté par population — restituée TELLE QUELLE
          # (table descriptive, aucune re-exécution).
          population_rarity_result = state_get(shared_rv, "population_rarity_result"),
          traj_de_result       = state_get(shared_rv, "traj_de_result"),
          traj_glmm_result     = state_get(shared_rv, "traj_glmm_result"),
          pseudobulk_result    = state_get(shared_rv, "pseudobulk_result"),
          pseudobulk_agg_meta  = state_get(shared_rv, "pseudobulk_agg_meta"),
          prop_de_result       = state_get(shared_rv, "prop_de_result"),
          sc_datasets          = global_data$sc_datasets,
          saved_viz_list   = if (length(state_get(shared_rv, "report_viz_list"))) state_get(shared_rv, "report_viz_list") else NULL,
          group_by         = "seurat_clusters",
          sc_palette         = state_get(shared_rv, "sc_palette") %||% "default",
          sc_manual_colors   = state_get(shared_rv, "sc_manual_colors"),
          sc_manual_gradient = state_get(shared_rv, "sc_manual_gradient"),
          report_title     = {
            rt <- input$report_title %||% ""
            if (!nzchar(trimws(rt)) || (identical(lang, "en") && identical(rt, "Analyse Single-Cell"))) {
              .tr("Analyse Single-Cell")
            } else rt
          },
          report_subtitle  = input$report_subtitle %||% "",
          report_notes     = input$report_notes    %||% "",
          interactive      = isTRUE(input$report_interactive) && input$report_format != "pdf",
          i18n_strings     = i18n_strings,
          report_language  = lang
        )

        withProgress(message=.tr_plain("Génération du rapport..."), value=0.2, {
          formats_needed <- switch(input$report_format,
            html="html_document", pdf="pdf_document",
            both=c("html_document","pdf_document"))
          out_files <- character(0)
          for (fmt in formats_needed) {
            incProgress(0.3, detail=paste("Rendu", fmt))
            ext_i    <- if (fmt=="html_document") "html" else "pdf"
            out_path <- tempfile(pattern=paste0("sc_report_",ext_i,"_"),
                                 fileext=paste0(".",ext_i))
            res <- tryCatch(
              rmarkdown::render(input=tmp_rmd, output_format=fmt, output_file=out_path,
                                params=render_params, envir=new.env(parent=globalenv()),
                                quiet=TRUE),
              error=function(e) {
                showNotification(paste0("\u274c ", fmt, ": ", conditionMessage(e)),
                                 type="error", duration=12); NULL })
            if (!is.null(res)) out_files <- c(out_files, res)
          }
          if (!length(out_files)) stop(errorCondition(.tr_plain("Aucun format généré."), class = "mod_sc_error"))
          else if (length(out_files)==1) file.copy(out_files[1], file, overwrite=TRUE)
          else zip::zip(file, files=out_files, mode="cherry-pick")
        })
      }
    )

    # =========================================================================
    # SC REPRODUCIBLE R SCRIPT
    # =========================================================================
    output$dl_sc_r_script <- downloadHandler(
      filename = function() paste0("analyse_sc_", format(Sys.time(),"%Y%m%d_%H%M%S"), ".zip"),
      content  = function(file) {
        req(global_data$sc_obj)
        obj     <- global_data$sc_obj
        tmp_dir <- tempfile("sc_script_"); dir.create(tmp_dir)
        on.exit(unlink(tmp_dir, recursive=TRUE), add=TRUE)
        stamp       <- format(Sys.time(),"%Y%m%d_%H%M%S")
        script_path <- file.path(tmp_dir, paste0("analyse_sc_",stamp,".R"))
        rds_path    <- file.path(tmp_dir, "sc_obj.rds")
        writeLines(sc_r_script_text(obj, shared_rv), script_path)
        saveRDS(obj, rds_path)
        zip::zip(file, files=c(script_path, rds_path), mode="cherry-pick")
        showNotification("\u2713 Script R généré.", type="message", duration=4)
      }
    )

    # =========================================================================
    # S3 ANNDATA / ZARR / PARQUET INTERCHANGE EXPORT
    # =========================================================================
    output$dl_sc_s3_store <- downloadHandler(
      filename = function() paste0("biomentat_s3_store_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
      content = function(file) {
        req(global_data$sc_obj)
        obj <- global_data$sc_obj
        fmt <- input$sc_s3_format %||% "both"
        stage_dir <- tempfile("sc_s3_stage_")
        on.exit(unlink(stage_dir, recursive = TRUE), add = TRUE)
        withProgress(message = .tr_plain("Export S3 AnnData / Zarr..."), value = 0.4, {
          res <- tryCatch(
            ts_export_s3_store(obj, out_dir = stage_dir, format = fmt, include_parquet = TRUE),
            error = function(e) e
          )
          if (inherits(res, "error")) {
            showNotification(paste0("\u2717 ", .tr("Échec export S3 : "), conditionMessage(res)),
                             type = "error", duration = 8)
            stop(conditionMessage(res), call. = FALSE)
          }
          stage_items <- list.files(stage_dir, full.names = TRUE)
          zip::zipr(file, files = stage_items)
          showNotification(paste0("\u2713 ", .tr("Store S3 exporté.")), type = "message", duration = 4)
        })
      }
    )

    # =========================================================================
    # F-07 : DUCKDB 2.0.1 DISK-BACKED PARQUET SQL PREVIEW
    # =========================================================================
    sc_s3_duckdb_rv <- reactiveVal(NULL)
    observeEvent(input$btn_sc_s3_duckdb_check, {
      req(global_data$sc_obj)
      obj <- global_data$sc_obj
      if (!requireNamespace("arrow", quietly = TRUE) ||
          !exists("ts_duckdb_summarize_obs", mode = "function")) {
        sc_s3_duckdb_rv(list(ok = FALSE, error = .tr("DuckDB ou arrow indisponible.")))
        return()
      }
      tmp_pq <- tempfile(fileext = ".parquet")
      on.exit(unlink(tmp_pq), add = TRUE)
      meta_df <- .ts_s3_sanitize_df(obj@meta.data)
      obs_df <- cbind(data.frame(cell_id = rownames(obj@meta.data), stringsAsFactors = FALSE), meta_df)
      arrow::write_parquet(obs_df, tmp_pq)
      res <- tryCatch(ts_duckdb_summarize_obs(tmp_pq), error = function(e) list(ok = FALSE, error = conditionMessage(e)))
      sc_s3_duckdb_rv(res)
    }, ignoreInit = TRUE)

    output$sc_s3_duckdb_preview_ui <- renderUI({
      res <- sc_s3_duckdb_rv()
      if (is.null(res)) return(NULL)
      if (!isTRUE(res$ok)) {
        return(div(class = "alert alert-warning mt-2 mb-0 py-1 px-2 small",
                   res$error %||% .tr("Aperçu DuckDB indisponible.")))
      }
      top_txt <- ""
      if (is.data.frame(res$group_counts) && nrow(res$group_counts) > 0L) {
        top_rows <- utils::head(res$group_counts, 4L)
        top_txt <- paste(sprintf("%s (%s)", top_rows$group_value, top_rows$n_cells), collapse = ", ")
      }
      div(class = "alert alert-info mt-2 mb-0 py-1 px-2", style = "font-size:0.78em;",
          div(tags$strong(sprintf("DuckDB %s (%s)", res$duckdb_version %||% "2.0.1", res$backend)),
              sprintf(" · %s %s · %d %s",
                      format(res$n_cells, big.mark = " "), .tr("cellules"),
                      length(res$columns), .tr("colonnes"))),
          if (nzchar(top_txt)) div(class = "text-muted mt-1",
                                   paste0(res$group_col %||% "group", ": ", top_txt)))
    })

    # ── LIT-07 : Multi-resolution Clustree & Silhouette ───────────────────
    output$sc_clustree_plot <- renderPlot({
      global_data$language
      obj <- req(global_data$sc_obj)
      validate(need(exists("ts_compute_clustree_edges", mode = "function"),
                    "Engine ts_compute_clustree_edges() unavailable."))
      tr_res <- ts_compute_clustree_edges(obj@meta.data)
      ts_plot_clustree_flow(tr_res)
    })

    output$sc_silhouette_plot <- renderPlot({
      global_data$language
      obj <- req(global_data$sc_obj)
      validate(need(exists("ts_compute_approx_silhouette", mode = "function"),
                    "Engine ts_compute_approx_silhouette() unavailable."))
      red_name <- if ("pca" %in% names(obj@reductions)) "pca" else names(obj@reductions)[1L]
      validate(need(!is.null(red_name) && nzchar(red_name), .tr("Aucune réduction disponible.")))
      emb <- Seurat::Embeddings(obj, reduction = red_name)
      emb <- emb[, seq_len(min(15L, ncol(emb))), drop = FALSE]
      cl <- if ("seurat_clusters" %in% names(obj@meta.data)) obj@meta.data$seurat_clusters else Seurat::Idents(obj)
      sil_df <- ts_compute_approx_silhouette(emb, cl)
      ts_plot_approx_silhouette(sil_df)
    })

    # ── LIT-09 : Embedding Distortion Suite (Sleepwalk / scDEED / Shepard) ─
    sc_embed_qc_res <- reactive({
      obj <- req(global_data$sc_obj)
      validate(need(exists("ts_compute_embedding_qc", mode = "function"),
                    "Engine ts_compute_embedding_qc() unavailable."))
      validate(need("pca" %in% names(obj@reductions), .tr("PCA requise pour l'audit d'embedding.")))
      low_name <- if ("umap" %in% names(obj@reductions)) "umap" else if ("tsne" %in% names(obj@reductions)) "tsne" else NULL
      validate(need(!is.null(low_name), .tr("UMAP ou t-SNE requis pour l'audit d'embedding.")))
      h_emb <- Seurat::Embeddings(obj, reduction = "pca")
      h_emb <- h_emb[, seq_len(min(20L, ncol(h_emb))), drop = FALSE]
      l_emb <- Seurat::Embeddings(obj, reduction = low_name)
      ts_compute_embedding_qc(h_emb, l_emb)
    })

    output$sc_embed_qc_plot <- renderPlot({
      global_data$language
      res <- req(sc_embed_qc_res())
      ts_plot_embedding_qc(res, anchor_idx = input$embed_qc_anchor %||% 1L)
    })

    output$sc_embed_knn_plot <- renderPlot({
      global_data$language
      res <- req(sc_embed_qc_res())
      ts_plot_knn_preservation(res$knn_df)
    })

  }) # /moduleServer
}

