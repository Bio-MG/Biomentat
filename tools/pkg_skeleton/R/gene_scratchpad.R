# tools/pkg_skeleton/R/gene_scratchpad.R
# =============================================================================
# BH-28 : Global Gene Scratchpad (Panier transversal de gènes)
#
# Pure, Shiny-free helpers for managing a cross-omics gene basket shared across
# Bulk, Single-Cell, and Spatial modules and persisted in session checkpoints.
#
# State contract (`ts_scratchpad_new()`):
#   list(
#     version      = integer(1),   # monotonically incremented on every mutation
#     genes        = character(),  # deduplicated ordered gene symbols
#     sources      = list(),       # provenance log: list(list(source, label, n_added, at))
#     active_label = character(1) or NULL,
#     updated_at   = POSIXct or character
#   )
# =============================================================================

TS_SCRATCHPAD_MAX_GENES <- 2000L

#' Create a new Global Gene Scratchpad state object
#'
#' @param genes Optional initial character vector of gene symbols.
#' @param source Provenance tag for initial genes (default `"manual"`).
#' @param label Optional human-readable label for the initial batch.
#' @return A canonical scratchpad state list.
ts_scratchpad_new <- function(genes = character(0),
                              source = "manual",
                              label = NULL) {
  clean <- ts_scratchpad_normalize_genes(genes)
  if (length(clean) > TS_SCRATCHPAD_MAX_GENES) {
    clean <- clean[seq_len(TS_SCRATCHPAD_MAX_GENES)]
  }
  now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  sources <- if (length(clean) > 0L) {
    list(list(
      source  = as.character(source %||% "manual")[1L],
      label   = if (!is.null(label) && nzchar(as.character(label)[1L])) as.character(label)[1L] else NULL,
      n_added = length(clean),
      at      = now
    ))
  } else {
    list()
  }
  list(
    version      = 1L,
    genes        = clean,
    clusters     = character(0),
    signatures   = character(0),
    rois         = character(0),
    sources      = sources,
    active_label = if (!is.null(label) && nzchar(as.character(label)[1L])) as.character(label)[1L] else NULL,
    updated_at   = now
  )
}

#' Normalize a character vector of gene symbols (trim, drop NA/empty, deduplicate)
#'
#' @param genes Character vector (or list/factor coercible to character).
#' @return Deduplicated non-empty character vector preserving first-seen order.
ts_scratchpad_normalize_genes <- function(genes) {
  if (is.null(genes) || length(genes) == 0L) return(character(0))
  v <- trimws(as.character(unlist(genes, use.names = FALSE)))
  v <- v[!is.na(v) & nzchar(v)]
  if (length(v) == 0L) return(character(0))
  v[!duplicated(v)]
}

#' Parse free-text gene input (comma, semicolon, whitespace, or R c(...))
#'
#' @param text Scalar character string pasted by the user.
#' @return Deduplicated character vector of gene symbols.
ts_scratchpad_parse <- function(text) {
  if (is.null(text) || length(text) == 0L) return(character(0))
  raw <- paste(as.character(text), collapse = "\n")
  if (!nzchar(trimws(raw))) return(character(0))
  # Strip optional R vector wrapper c(...) and quotes
  cleaned <- gsub("^\\s*c\\s*\\(|\\)\\s*$", "", raw)
  cleaned <- gsub("[\"']", "", cleaned)
  tokens <- unlist(strsplit(cleaned, "[,;[:space:]]+"))
  ts_scratchpad_normalize_genes(tokens)
}

#' Add genes to an existing scratchpad state
#'
#' @param pad Existing scratchpad state (or NULL to initialize).
#' @param genes Character vector of genes to add.
#' @param source Provenance tag (e.g., `"bulk_de"`, `"sc_viz"`, `"spatial_viz"`, `"manual"`).
#' @param label Optional batch label (e.g., contrast name).
#' @return Updated scratchpad state with incremented `version`.
ts_scratchpad_add <- function(pad, genes, source = "manual", label = NULL) {
  if (is.null(pad) || !is.list(pad) || is.null(pad$genes)) {
    pad <- ts_scratchpad_new()
  }
  incoming <- ts_scratchpad_normalize_genes(genes)
  if (length(incoming) == 0L) return(pad)

  existing <- ts_scratchpad_normalize_genes(pad$genes)
  new_only <- setdiff(incoming, existing)
  merged <- c(existing, new_only)
  if (length(merged) > TS_SCRATCHPAD_MAX_GENES) {
    merged <- merged[seq_len(TS_SCRATCHPAD_MAX_GENES)]
  }
  n_added <- max(0L, length(merged) - length(existing))
  now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  src_entry <- list(
    source  = as.character(source %||% "manual")[1L],
    label   = if (!is.null(label) && nzchar(as.character(label)[1L])) as.character(label)[1L] else NULL,
    n_added = n_added,
    at      = now
  )
  sources <- c(pad$sources %||% list(), list(src_entry))
  if (length(sources) > 50L) {
    sources <- utils::tail(sources, 50L)
  }
  list(
    version      = as.integer(pad$version %||% 0L) + 1L,
    genes        = merged,
    clusters     = ts_scratchpad_normalize_genes(pad$clusters %||% character(0)),
    signatures   = ts_scratchpad_normalize_genes(pad$signatures %||% character(0)),
    rois         = ts_scratchpad_normalize_genes(pad$rois %||% character(0)),
    sources      = sources,
    active_label = src_entry$label %||% pad$active_label,
    updated_at   = now
  )
}

#' Remove specific genes from a scratchpad state
#'
#' @param pad Existing scratchpad state.
#' @param genes Character vector of gene symbols to remove.
#' @return Updated scratchpad state.
ts_scratchpad_remove <- function(pad, genes) {
  if (is.null(pad) || !is.list(pad) || is.null(pad$genes)) {
    return(ts_scratchpad_new())
  }
  drop <- ts_scratchpad_normalize_genes(genes)
  if (length(drop) == 0L) return(pad)
  kept <- setdiff(pad$genes, drop)
  if (length(kept) == length(pad$genes)) return(pad)
  list(
    version      = as.integer(pad$version %||% 0L) + 1L,
    genes        = kept,
    clusters     = ts_scratchpad_normalize_genes(pad$clusters %||% character(0)),
    signatures   = ts_scratchpad_normalize_genes(pad$signatures %||% character(0)),
    rois         = ts_scratchpad_normalize_genes(pad$rois %||% character(0)),
    sources      = pad$sources %||% list(),
    active_label = pad$active_label,
    updated_at   = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
}

#' Clear all genes from a scratchpad state
#'
#' @param pad Existing scratchpad state.
#' @return Empty scratchpad state with incremented `version`.
ts_scratchpad_clear <- function(pad) {
  prev_v <- if (is.list(pad) && !is.null(pad$version)) as.integer(pad$version) else 0L
  list(
    version      = prev_v + 1L,
    genes        = character(0),
    clusters     = character(0),
    signatures   = character(0),
    rois         = character(0),
    sources      = list(),
    active_label = NULL,
    updated_at   = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
}

#' Intersect scratchpad genes with an omics object's feature universe
#'
#' @param pad Scratchpad state or character vector of genes.
#' @param universe Character vector of available gene/feature names in target dataset.
#' @param case_insensitive Logical; if TRUE, falls back to case-insensitive match while
#'   returning the target `universe` symbol casing.
#' @param limit Optional integer cap on returned genes (NULL = no cap).
#' @return Character vector of matched genes in `universe` casing, ordered by scratchpad order.
ts_scratchpad_intersect <- function(pad, universe, case_insensitive = TRUE, limit = NULL) {
  genes <- if (is.list(pad)) pad$genes else pad
  genes <- ts_scratchpad_normalize_genes(genes)
  if (length(genes) == 0L || is.null(universe) || length(universe) == 0L) {
    return(character(0))
  }
  univ <- as.character(universe)
  exact <- genes[genes %in% univ]
  if (isTRUE(case_insensitive) && length(exact) < length(genes)) {
    rem <- setdiff(genes, exact)
    univ_low <- tolower(univ)
    idx <- match(tolower(rem), univ_low)
    matched_ci <- univ[idx[!is.na(idx)]]
    out <- ts_scratchpad_normalize_genes(c(exact, matched_ci))
  } else {
    out <- exact
  }
  if (!is.null(limit) && is.finite(limit) && limit > 0L && length(out) > limit) {
    out <- out[seq_len(as.integer(limit))]
  }
  out
}

#' Format scratchpad genes as a copy-ready R character vector literal
#'
#' @param pad Scratchpad state or character vector of genes.
#' @return Scalar string like `c("CD4", "PTPRC")`.
ts_scratchpad_format_r <- function(pad) {
  genes <- if (is.list(pad)) pad$genes else pad
  genes <- ts_scratchpad_normalize_genes(genes)
  if (length(genes) == 0L) return("character(0)")
  quoted <- sprintf('"%s"', gsub('"', '\\"', genes, fixed = TRUE))
  paste0("c(", paste(quoted, collapse = ", "), ")")
}

# ── v1.4 P2.1 : Cross-Omics Study Cart helpers ────────────────────────────────

#' Add pinned items (SC clusters, DE signatures, or Spatial ROIs) to the Study Cart
#'
#' @param pad Existing cart state (or NULL).
#' @param category One of `"clusters"`, `"signatures"`, `"rois"`.
#' @param items Character vector of labels to pin.
#' @return Updated cart state with incremented `version`.
ts_cart_add_item <- function(pad, category = c("clusters", "signatures", "rois"), items) {
  cat_name <- match.arg(category)
  if (is.null(pad) || !is.list(pad)) pad <- ts_scratchpad_new()
  incoming <- ts_scratchpad_normalize_genes(items)
  if (length(incoming) == 0L) return(pad)
  cur <- ts_scratchpad_normalize_genes(pad[[cat_name]] %||% character(0))
  merged <- ts_scratchpad_normalize_genes(c(cur, incoming))
  pad[[cat_name]] <- merged
  pad$version <- as.integer(pad$version %||% 0L) + 1L
  pad$updated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  pad
}

#' Remove pinned items from a Study Cart category
#'
#' @param pad Existing cart state.
#' @param category One of `"clusters"`, `"signatures"`, `"rois"`.
#' @param items Character vector of labels to remove.
#' @return Updated cart state.
ts_cart_remove_item <- function(pad, category = c("clusters", "signatures", "rois"), items) {
  cat_name <- match.arg(category)
  if (is.null(pad) || !is.list(pad)) return(ts_scratchpad_new())
  drop <- ts_scratchpad_normalize_genes(items)
  cur <- ts_scratchpad_normalize_genes(pad[[cat_name]] %||% character(0))
  if (length(drop) == 0L || length(cur) == 0L) return(pad)
  kept <- setdiff(cur, drop)
  if (length(kept) == length(cur)) return(pad)
  pad[[cat_name]] <- kept
  pad$version <- as.integer(pad$version %||% 0L) + 1L
  pad$updated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  pad
}

#' Count total pinned items across Genes, Clusters, Signatures, and ROIs
#'
#' @param pad Study Cart state list.
#' @return Integer scalar total count.
ts_cart_total_count <- function(pad) {
  if (is.null(pad) || !is.list(pad)) return(0L)
  as.integer(
    length(pad$genes %||% character(0)) +
    length(pad$clusters %||% character(0)) +
    length(pad$signatures %||% character(0)) +
    length(pad$rois %||% character(0))
  )
}

.ts_cart_seurat_gene_means <- function(obj, genes) {
  out <- stats::setNames(rep(NA_real_, length(genes)), genes)
  if (is.null(obj) || length(genes) == 0L) return(out)
  univ <- tryCatch(rownames(obj), error = function(e) character(0))
  if (length(univ) == 0L) return(out)
  matched <- ts_scratchpad_intersect(genes, univ, case_insensitive = TRUE)
  if (length(matched) == 0L) return(out)
  mat <- tryCatch(
    SeuratObject::LayerData(obj, layer = "data")[matched, , drop = FALSE],
    error = function(e) tryCatch(
      SeuratObject::LayerData(obj, layer = "counts")[matched, , drop = FALSE],
      error = function(e2) NULL
    )
  )
  if (is.null(mat) || nrow(mat) == 0L) return(out)
  vals <- round(as.numeric(Matrix::rowMeans(mat)), 2L)
  names(vals) <- rownames(mat)
  for (g in genes) {
    hit <- matched[match(tolower(g), tolower(matched))]
    if (!is.na(hit) && hit %in% names(vals)) out[[g]] <- vals[[hit]]
  }
  out
}

#' Compute compact cross-omics concordance mini-preview for Study Cart genes
#'
#' @param genes Character vector of gene symbols.
#' @param sc_obj Optional Seurat Single-Cell object.
#' @param spatial_obj Optional Biomentat spatial list (`$sketch` or `$full`).
#' @param bulk_de Optional Bulk DE data.frame (`log2FoldChange`/`logFC`).
#' @param max_genes Maximum number of genes to summarize (default `6L`).
#' @return Data.frame with columns `gene`, `sc_mean`, `spatial_mean`, `bulk_log2fc`.
ts_cart_concordance_summary <- function(genes, sc_obj = NULL, spatial_obj = NULL,
                                        bulk_de = NULL, max_genes = 6L) {
  g_list <- utils::head(ts_scratchpad_normalize_genes(genes), as.integer(max_genes))
  if (length(g_list) == 0L) {
    return(data.frame(
      gene = character(0), sc_mean = numeric(0),
      spatial_mean = numeric(0), bulk_log2fc = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  sc_means <- .ts_cart_seurat_gene_means(sc_obj, g_list)
  sp_obj <- if (is.list(spatial_obj)) (spatial_obj$sketch %||% spatial_obj$full) else NULL
  sp_means <- .ts_cart_seurat_gene_means(sp_obj, g_list)

  bulk_fc <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  if (is.data.frame(bulk_de) && nrow(bulk_de) > 0L) {
    lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(bulk_de))[1L]
    gene_col <- intersect(c("gene", "Gene", "gene_symbol", "SYMBOL", "feature"), colnames(bulk_de))[1L]
    if (!is.na(lfc_col)) {
      b_genes <- if (!is.na(gene_col)) as.character(bulk_de[[gene_col]]) else rownames(bulk_de)
      b_low <- tolower(as.character(b_genes))
      for (g in g_list) {
        idx <- match(tolower(g), b_low)
        if (!is.na(idx)) bulk_fc[[g]] <- round(as.numeric(bulk_de[[lfc_col]][idx]), 2L)
      }
    }
  }

  data.frame(
    gene = g_list,
    sc_mean = as.numeric(sc_means[g_list]),
    spatial_mean = as.numeric(sp_means[g_list]),
    bulk_log2fc = as.numeric(bulk_fc[g_list]),
    stringsAsFactors = FALSE
  )
}

.ts_cart_chip_group <- function(items, title_lbl, category, remove_input, badge_cls) {
  if (length(items) == 0L) return(NULL)
  shown <- utils::head(items, 25L)
  chips <- lapply(shown, function(val) {
    onclick_js <- if (identical(category, "genes")) {
      sprintf("if(window.Shiny){Shiny.setInputValue('%s', %s, {priority:'event'});}",
              remove_input, jsonlite::toJSON(val, auto_unbox = TRUE))
    } else {
      sprintf("if(window.Shiny){Shiny.setInputValue('%s', {category:%s, value:%s}, {priority:'event'});}",
              remove_input, jsonlite::toJSON(category, auto_unbox = TRUE),
              jsonlite::toJSON(val, auto_unbox = TRUE))
    }
    shiny::tags$span(
      class = paste("badge rounded-pill border d-inline-flex align-items-center gap-1 me-1 mb-1", badge_cls),
      style = "font-size:0.73rem;",
      val,
      shiny::tags$button(
        type = "button",
        class = "btn-close",
        style = "font-size:0.5rem;",
        `aria-label` = paste("Remove", val),
        onclick = onclick_js
      )
    )
  })
  extra <- if (length(items) > 25L) {
    shiny::tags$span(class = "badge rounded-pill text-bg-secondary mb-1", paste0("+", length(items) - 25L))
  }
  shiny::div(
    class = "mb-2",
    shiny::div(class = "text-uppercase text-muted fw-semibold mb-1", style = "font-size:0.68rem;", title_lbl),
    shiny::div(style = "max-height:110px; overflow-y:auto;", chips, extra)
  )
}

#' Render shared Cross-Omics Study Cart UI body (used by dock PiP & SC drawer)
#'
#' @param pad Study Cart state list.
#' @param concordance_df Output of `ts_cart_concordance_summary()`.
#' @param tr_fn Translation function `function(key) -> character(1)`.
#' @param remove_gene_input Shiny input ID for gene removal.
#' @param remove_item_input Shiny input ID for cluster/signature/ROI removal.
#' @param project_input Shiny input ID for 1-click tab projection.
#' @return A `shiny::tagList`.
ts_study_cart_render_body <- function(pad,
                                      concordance_df = NULL,
                                      tr_fn = function(x) x,
                                      remove_gene_input = "scratchpad_remove_gene",
                                      remove_item_input = "scratchpad_remove_item",
                                      project_input = "cart_project_target") {
  pad <- pad %||% ts_scratchpad_new()
  genes <- pad$genes %||% character(0)
  clusters <- pad$clusters %||% character(0)
  sigs <- pad$signatures %||% character(0)
  rois <- pad$rois %||% character(0)
  total_n <- ts_cart_total_count(pad)
  r_vec <- ts_scratchpad_format_r(genes)
  src_txt <- if (length(pad$sources) > 0L) {
    last_s <- pad$sources[[length(pad$sources)]]
    paste0(" · ", last_s$source %||% "manual",
           if (!is.null(last_s$label)) paste0(" (", last_s$label, ")") else "")
  } else ""

  proj_btn <- function(target, label, icon_name) {
    shiny::tags$button(
      type = "button",
      class = "btn btn-outline-primary btn-xs text-start",
      style = "font-size:0.74rem;",
      onclick = sprintf("if(window.Shiny){Shiny.setInputValue('%s', %s, {priority:'event'});}",
                        project_input, jsonlite::toJSON(target, auto_unbox = TRUE)),
      shiny::icon(icon_name), " ", label
    )
  }

  conc_block <- if (is.data.frame(concordance_df) && nrow(concordance_df) > 0L) {
    rows <- lapply(seq_len(nrow(concordance_df)), function(i) {
      r <- concordance_df[i, , drop = FALSE]
      fmt <- function(v) if (is.na(v)) "\u2014" else sprintf("%.2f", v)
      shiny::tags$tr(
        shiny::tags$td(shiny::tags$code(r$gene)),
        shiny::tags$td(class = "text-end", fmt(r$sc_mean)),
        shiny::tags$td(class = "text-end", fmt(r$spatial_mean)),
        shiny::tags$td(class = "text-end", fmt(r$bulk_log2fc))
      )
    })
    shiny::div(
      class = "mt-2 border-top pt-2",
      shiny::div(class = "text-uppercase text-muted fw-semibold mb-1", style = "font-size:0.68rem;",
                 tr_fn("Aperçu concordance Cross-Omics")),
      shiny::tags$table(
        class = "table table-sm table-borderless mb-0",
        style = "font-size:0.74rem;",
        shiny::tags$thead(
          shiny::tags$tr(
            shiny::tags$th(tr_fn("Gène")),
            shiny::tags$th(class = "text-end", "SC"),
            shiny::tags$th(class = "text-end", "Spatial"),
            shiny::tags$th(class = "text-end", "Bulk log2FC")
          )
        ),
        shiny::tags$tbody(rows)
      )
    )
  } else NULL

  shiny::div(
    `data-r-vec` = r_vec,
    shiny::div(class = "small fw-semibold mb-1",
               sprintf(tr_fn("%d élément(s) dans le Panier d'étude%s"), total_n, src_txt)),
    if (total_n == 0L) {
      shiny::div(class = "small text-muted fst-italic",
                 tr_fn("Panier vide — ajoutez des gènes depuis Bulk DE, SC, Spatial ou ci-dessous."))
    } else {
      shiny::tagList(
        .ts_cart_chip_group(genes, tr_fn("Gènes"), "genes", remove_gene_input, "text-bg-light"),
        .ts_cart_chip_group(clusters, tr_fn("Clusters SC"), "clusters", remove_item_input, "text-bg-info-subtle text-dark"),
        .ts_cart_chip_group(sigs, tr_fn("Signatures DE"), "signatures", remove_item_input, "text-bg-warning-subtle text-dark"),
        .ts_cart_chip_group(rois, tr_fn("ROIs Spatiales"), "rois", remove_item_input, "text-bg-success-subtle text-dark")
      )
    },
    conc_block,
    if (length(genes) > 0L) {
      shiny::div(
        class = "mt-2 border-top pt-2",
        shiny::div(class = "text-uppercase text-muted fw-semibold mb-1", style = "font-size:0.68rem;",
                   tr_fn("Projeter en 1 clic")),
        shiny::div(
          class = "d-grid gap-1",
          style = "grid-template-columns: 1fr 1fr;",
          proj_btn("sc_viz", tr_fn("SC UMAP / DotPlot"), "braille"),
          proj_btn("spatial_viz", tr_fn("Carte Spatiale / L-R"), "map"),
          proj_btn("bulk", tr_fn("Bulk Volcano / Survie"), "chart-line"),
          proj_btn("pathways", tr_fn("Pathways (ORA/GSEA)"), "project-diagram")
        ),
        shiny::div(
          class = "d-grid gap-1 mt-1",
          shiny::tags$button(
            type = "button",
            class = "btn btn-primary btn-xs text-center fw-semibold",
            style = "font-size:0.75rem;",
            onclick = sprintf("if(window.Shiny){Shiny.setInputValue('%s', 'concordance', {priority:'event'});}",
                              project_input),
            shiny::icon("layer-group"), " ", tr_fn("Vue Concordance SC \u2194 Spatial \u2194 Bulk")
          )
        )
      )
    } else NULL
  )
}

# ── v1.4 P2.3 : Guided Analysis Tree Atlas (data-aware navigation) ────────────

#' Build data-aware Guided Analysis Tree items mirroring ARCHITECTURE_FEATURE_TREE.md
#'
#' @param has_sc Logical, whether a Single-Cell dataset is loaded.
#' @param has_spatial Logical, whether a Spatial dataset is loaded.
#' @param has_bulk Logical, whether a Bulk RNA dataset is loaded.
#' @param has_ref Logical, whether a Shared SC Reference is prepared for Spatial.
#' @return A list of workflow card specifications.
ts_guided_analysis_atlas <- function(has_sc = FALSE,
                                     has_spatial = FALSE,
                                     has_bulk = FALSE,
                                     has_ref = FALSE) {
  list(
    list(
      id = "sc_explore",
      domain = "Single-Cell",
      title_key = "Exploration SC & 16 modes de visualisation",
      desc_key = "UMAP/t-SNE, FeaturePlot, DotPlot, Violons, Densité 2D, 3D WebGL2 & Marqueurs.",
      target_tab = "tab_sc",
      import_tab = "tab_import_sc",
      ready = isTRUE(has_sc),
      req_label_key = "Requiert : Single-Cell"
    ),
    list(
      id = "sc_da",
      domain = "Single-Cell",
      title_key = "Abondance différentielle & Pseudobulk",
      desc_key = "Audit de design, Milo, scCODA et Pseudobulk DESeq2/edgeR sans pseudo-réplication.",
      target_tab = "tab_sc",
      import_tab = "tab_import_sc",
      ready = isTRUE(has_sc),
      req_label_key = "Requiert : Single-Cell"
    ),
    list(
      id = "spatial_map",
      domain = "Spatial",
      title_key = "Cartographie spatiale, Rideau Split A/B & Hotspots",
      desc_key = "Expression tissulaire, Getis-Ord Gi*, SVGs et segmentation BANKSY/Niches.",
      target_tab = "tab_spatial",
      import_tab = "tab_import_spatial",
      ready = isTRUE(has_spatial),
      req_label_key = "Requiert : Spatial"
    ),
    list(
      id = "spatial_lr",
      domain = "Spatial",
      title_key = "Communication spatiale Ligand-Récepteur (6b)",
      desc_key = "Co-occurrence k-NN avec base CellChatDB / canonique auto-chargée et permutations.",
      target_tab = "tab_spatial",
      import_tab = "tab_import_spatial",
      ready = isTRUE(has_spatial),
      req_label_key = "Requiert : Spatial"
    ),
    list(
      id = "spatial_deconv",
      domain = "Spatial + SC",
      title_key = "Déconvolution spatiale (RCTD / Label Transfer)",
      desc_key = "Projette les types cellulaires de la référence SC partagée sur les spots spatiaux.",
      target_tab = "tab_spatial",
      import_tab = "tab_import_spatial",
      ready = isTRUE(has_spatial) && (isTRUE(has_sc) || isTRUE(has_ref)),
      req_label_key = "Requiert : Spatial + Réf SC"
    ),
    list(
      id = "bulk_de",
      domain = "Bulk RNA",
      title_key = "Analyse différentielle Bulk, WGCNA & Survie",
      desc_key = "DESeq2 / edgeR / limma-voom, Volcano, Heatmap, Cox Forest Plot & Time-ROC.",
      target_tab = "tab_bulk",
      import_tab = "tab_import_bulk",
      ready = isTRUE(has_bulk),
      req_label_key = "Requiert : Bulk RNA"
    ),
    list(
      id = "cross_concordance",
      domain = "Cross-Omics",
      title_key = "Vue Concordance SC \u2194 Spatial \u2194 Bulk",
      desc_key = "Compare un g\u00e8ne ou une signature sur les 3 modalit\u00e9s synchronis\u00e9es + Bundle Publication 1-clic.",
      target_tab = "modal_concordance",
      import_tab = "tab_import_sc",
      ready = isTRUE(has_sc) || isTRUE(has_spatial) || isTRUE(has_bulk),
      req_label_key = "Requiert : 1+ modalit\u00e9 charg\u00e9e"
    )
  )
}

# ── v1.4 P3.1 : Unified SC <-> Spatial <-> Bulk Concordance View ─────────────

.ts_conc_extract_expr <- function(obj, genes) {
  if (is.null(obj) || length(genes) == 0L) return(NULL)
  univ <- tryCatch(rownames(obj), error = function(e) character(0))
  if (length(univ) == 0L) return(NULL)
  matched <- ts_scratchpad_intersect(genes, univ, case_insensitive = TRUE)
  if (length(matched) == 0L) return(NULL)
  mat <- tryCatch(
    SeuratObject::LayerData(obj, layer = "data")[matched, , drop = FALSE],
    error = function(e) tryCatch(
      SeuratObject::LayerData(obj, layer = "counts")[matched, , drop = FALSE],
      error = function(e2) NULL
    )
  )
  if (is.null(mat) || nrow(mat) == 0L) return(NULL)
  scores <- as.numeric(Matrix::colMeans(mat))
  list(scores = scores, matched = matched, cells = colnames(mat))
}

#' Compute per-cluster Single-Cell expression summary for Concordance View
#'
#' @param sc_obj Seurat Single-Cell object (or NULL).
#' @param genes Character vector of 1+ gene symbols (single gene or signature).
#' @param cluster_col Optional metadata column name for clusters/cell types.
#' @return Data.frame with `cluster`, `mean_expr`, `pct_expr`, `n_cells`, or empty df.
ts_concordance_sc_data <- function(sc_obj, genes, cluster_col = NULL) {
  empty <- data.frame(
    cluster = character(0), mean_expr = numeric(0),
    pct_expr = numeric(0), n_cells = integer(0),
    stringsAsFactors = FALSE
  )
  ex <- .ts_conc_extract_expr(sc_obj, genes)
  if (is.null(ex) || length(ex$scores) == 0L) return(empty)

  md <- tryCatch(sc_obj@meta.data, error = function(e) NULL)
  grp <- NULL
  if (is.data.frame(md) && nrow(md) == length(ex$scores)) {
    cand <- c(cluster_col, "cell_type", "celltype", "seurat_clusters", "cluster", "ident")
    cand <- cand[!is.na(cand) & nzchar(as.character(cand))]
    hit <- intersect(cand, colnames(md))[1L]
    if (!is.na(hit)) grp <- as.character(md[[hit]])
  }
  if (is.null(grp)) {
    grp <- tryCatch(as.character(SeuratObject::Idents(sc_obj)), error = function(e) NULL)
  }
  if (is.null(grp) || length(grp) != length(ex$scores)) {
    grp <- rep("All cells", length(ex$scores))
  }
  grp[is.na(grp) | !nzchar(grp)] <- "Unassigned"

  u_grp <- sort(unique(grp))
  rows <- lapply(u_grp, function(g) {
    idx <- which(grp == g)
    vals <- ex$scores[idx]
    data.frame(
      cluster = g,
      mean_expr = round(mean(vals, na.rm = TRUE), 3L),
      pct_expr = round(100 * mean(vals > 0, na.rm = TRUE), 1L),
      n_cells = length(idx),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(-out$mean_expr, out$cluster), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "matched_genes") <- ex$matched
  out
}

#' Compute Spatial tissue coordinates & expression scores for Concordance View
#'
#' @param spatial_obj Biomentat spatial list (`$sketch`/`$full` + `$coords`).
#' @param genes Character vector of 1+ gene symbols.
#' @return Data.frame with `spot`, `x`, `y`, `expr`, `region` (and attributes).
ts_concordance_spatial_data <- function(spatial_obj, genes) {
  empty <- data.frame(
    spot = character(0), x = numeric(0), y = numeric(0),
    expr = numeric(0), region = character(0),
    stringsAsFactors = FALSE
  )
  if (!is.list(spatial_obj)) return(empty)
  sp_obj <- spatial_obj$sketch %||% spatial_obj$full
  ex <- .ts_conc_extract_expr(sp_obj, genes)
  if (is.null(ex) || length(ex$scores) == 0L) return(empty)

  coords <- spatial_obj$coords
  if (!is.data.frame(coords) || nrow(coords) == 0L) {
    coords <- tryCatch(
      SeuratObject::GetTissueCoordinates(sp_obj),
      error = function(e) NULL
    )
  }
  if (!is.data.frame(coords) || nrow(coords) == 0L) return(empty)

  x_col <- intersect(c("x", "imagerow", "imagecol", "pxl_col_in_fullres", "X"), colnames(coords))[1L]
  y_col <- intersect(c("y", "imagecol", "imagerow", "pxl_row_in_fullres", "Y"), colnames(coords))[1L]
  if (is.na(x_col) || is.na(y_col) || identical(x_col, y_col)) {
    num_cols <- colnames(coords)[vapply(coords, is.numeric, logical(1))]
    if (length(num_cols) < 2L) return(empty)
    x_col <- num_cols[1L]
    y_col <- num_cols[2L]
  }

  cell_ids <- ex$cells
  coord_ids <- if (!is.null(rownames(coords))) rownames(coords) else as.character(coords[[1L]])
  common <- intersect(cell_ids, coord_ids)
  if (length(common) > 0L) {
    ci <- match(common, cell_ids)
    ki <- match(common, coord_ids)
    scores <- ex$scores[ci]
    xv <- as.numeric(coords[[x_col]][ki])
    yv <- as.numeric(coords[[y_col]][ki])
    spots <- common
  } else if (nrow(coords) == length(ex$scores)) {
    scores <- ex$scores
    xv <- as.numeric(coords[[x_col]])
    yv <- as.numeric(coords[[y_col]])
    spots <- cell_ids
  } else {
    return(empty)
  }

  md <- tryCatch(sp_obj@meta.data, error = function(e) NULL)
  reg <- rep("Tissue", length(spots))
  if (is.data.frame(md) && nrow(md) > 0L) {
    r_col <- intersect(c("roi_label", "niche_cluster", "seurat_clusters", "region"), colnames(md))[1L]
    if (!is.na(r_col) && all(spots %in% rownames(md))) {
      reg <- as.character(md[spots, r_col])
    }
  }

  out <- data.frame(
    spot = spots, x = xv, y = yv,
    expr = round(scores, 3L),
    region = reg,
    stringsAsFactors = FALSE
  )
  attr(out, "matched_genes") <- ex$matched
  attr(out, "mean_expr") <- round(mean(scores, na.rm = TRUE), 3L)
  attr(out, "pct_pos") <- round(100 * mean(scores > 0, na.rm = TRUE), 1L)
  out
}

#' Compute Bulk RNA DE log2FC and Survival Cox HR summary for Concordance View
#'
#' @param bulk_de Optional Bulk DE data.frame.
#' @param bulk_surv Optional Bulk survival list (`$cox$table`).
#' @param genes Character vector of 1+ gene symbols.
#' @return Data.frame with `gene`, `log2fc`, `padj`, `cox_hr`, `cox_ci_low`, `cox_ci_high`, `cox_p`.
ts_concordance_bulk_data <- function(bulk_de = NULL, bulk_surv = NULL, genes = character(0)) {
  g_list <- ts_scratchpad_normalize_genes(genes)
  empty <- data.frame(
    gene = character(0), log2fc = numeric(0), padj = numeric(0),
    cox_hr = numeric(0), cox_ci_low = numeric(0), cox_ci_high = numeric(0),
    cox_p = numeric(0), stringsAsFactors = FALSE
  )
  if (length(g_list) == 0L) return(empty)

  lfc <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  padj <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  if (is.data.frame(bulk_de) && nrow(bulk_de) > 0L) {
    lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(bulk_de))[1L]
    p_col <- intersect(c("padj", "FDR", "adj.P.Val", "p_val_adj", "pvalue"), colnames(bulk_de))[1L]
    g_col <- intersect(c("gene", "Gene", "gene_symbol", "SYMBOL", "feature"), colnames(bulk_de))[1L]
    b_genes <- if (!is.na(g_col)) as.character(bulk_de[[g_col]]) else rownames(bulk_de)
    b_low <- tolower(as.character(b_genes))
    if (!is.na(lfc_col)) {
      for (g in g_list) {
        idx <- match(tolower(g), b_low)
        if (!is.na(idx)) {
          lfc[[g]] <- round(as.numeric(bulk_de[[lfc_col]][idx]), 3L)
          if (!is.na(p_col)) padj[[g]] <- as.numeric(bulk_de[[p_col]][idx])
        }
      }
    }
  }

  hr <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  ci_lo <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  ci_hi <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  cox_p <- stats::setNames(rep(NA_real_, length(g_list)), g_list)
  cox_tbl <- if (is.list(bulk_surv) && is.list(bulk_surv$cox)) bulk_surv$cox$table else NULL
  if (is.data.frame(cox_tbl) && nrow(cox_tbl) > 0L && "feature" %in% colnames(cox_tbl)) {
    c_low <- tolower(as.character(cox_tbl$feature))
    for (g in g_list) {
      idx <- match(tolower(g), c_low)
      if (!is.na(idx)) {
        hr[[g]] <- if ("hr" %in% colnames(cox_tbl)) as.numeric(cox_tbl$hr[idx]) else NA_real_
        ci_lo[[g]] <- if ("ci_low" %in% colnames(cox_tbl)) as.numeric(cox_tbl$ci_low[idx]) else NA_real_
        ci_hi[[g]] <- if ("ci_high" %in% colnames(cox_tbl)) as.numeric(cox_tbl$ci_high[idx]) else NA_real_
        cox_p[[g]] <- if ("p" %in% colnames(cox_tbl)) as.numeric(cox_tbl$p[idx]) else NA_real_
      }
    }
  }

  data.frame(
    gene = g_list,
    log2fc = as.numeric(lfc[g_list]),
    padj = as.numeric(padj[g_list]),
    cox_hr = as.numeric(hr[g_list]),
    cox_ci_low = as.numeric(ci_lo[g_list]),
    cox_ci_high = as.numeric(ci_hi[g_list]),
    cox_p = as.numeric(cox_p[g_list]),
    stringsAsFactors = FALSE
  )
}

.ts_conc_empty_plot <- function(title_txt, msg_txt, accent = "#64748b") {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg_txt,
                      size = 3.8, color = accent, lineheight = 1.25) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title_txt) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 8)),
      panel.background = ggplot2::element_rect(fill = "#f8fafc", color = "#e2e8f0")
    )
}

#' Render Panel 1 (Single-Cell cluster expression) for Concordance View
ts_concordance_plot_sc <- function(sc_df, feature_label = "Feature",
                                   palette_colors = c("#0072B2", "#E69F00", "#009E73", "#CC79A7")) {
  if (!is.data.frame(sc_df) || nrow(sc_df) == 0L) {
    return(.ts_conc_empty_plot(
      paste0("Single-Cell · ", feature_label),
      "No matching gene in Single-Cell\n(Load SC dataset or check species symbol)"
    ))
  }
  df <- utils::head(sc_df, 14L)
  df$cluster <- factor(df$cluster, levels = rev(df$cluster))
  cols <- rep(palette_colors, length.out = nrow(df))
  names(cols) <- as.character(df$cluster)

  ggplot2::ggplot(df, ggplot2::aes(x = mean_expr, y = cluster, fill = cluster)) +
    ggplot2::geom_col(width = 0.68, alpha = 0.9, show.legend = FALSE) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f (%.0f%%)", mean_expr, pct_expr)),
      hjust = -0.08, size = 3.0, color = "#1e293b"
    ) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.32))) +
    ggplot2::labs(
      title = paste0("Single-Cell · ", feature_label),
      subtitle = sprintf("Mean expression & %% expressing (%d clusters)", nrow(sc_df)),
      x = "Mean expression", y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 11.5),
      plot.subtitle = ggplot2::element_text(color = "#475569", size = 9),
      panel.grid.major.y = ggplot2::element_blank()
    )
}

#' Render Panel 2 (Spatial tissue map) for Concordance View
ts_concordance_plot_spatial <- function(sp_df, feature_label = "Feature",
                                        palette_colors = c("#0072B2", "#E69F00", "#009E73", "#CC79A7")) {
  if (!is.data.frame(sp_df) || nrow(sp_df) == 0L) {
    return(.ts_conc_empty_plot(
      paste0("Spatial · ", feature_label),
      "No matching gene in Spatial\n(Load Spatial dataset or check species symbol)"
    ))
  }
  lo_col <- "#f1f5f9"
  mid_col <- palette_colors[min(2L, length(palette_colors))]
  hi_col <- palette_colors[1L]
  mean_v <- attr(sp_df, "mean_expr") %||% round(mean(sp_df$expr, na.rm = TRUE), 2L)
  pct_v <- attr(sp_df, "pct_pos") %||% round(100 * mean(sp_df$expr > 0, na.rm = TRUE), 1L)

  ggplot2::ggplot(sp_df, ggplot2::aes(x = x, y = y, color = expr)) +
    ggplot2::geom_point(size = 1.9, alpha = 0.92) +
    ggplot2::scale_color_gradientn(colors = c(lo_col, mid_col, hi_col), name = "Expr") +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = paste0("Spatial · ", feature_label),
      subtitle = sprintf("Mean %.2f · %.1f%% positive (%d spots)", mean_v, pct_v, nrow(sp_df)),
      x = NULL, y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 11.5),
      plot.subtitle = ggplot2::element_text(color = "#475569", size = 9),
      axis.text = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "right"
    )
}

#' Render Panel 3 (Bulk DE log2FC & Survival Cox HR) for Concordance View
ts_concordance_plot_bulk <- function(bulk_df, feature_label = "Feature",
                                     palette_colors = c("#0072B2", "#E69F00", "#009E73", "#CC79A7")) {
  if (!is.data.frame(bulk_df) || nrow(bulk_df) == 0L ||
      (all(is.na(bulk_df$log2fc)) && all(is.na(bulk_df$cox_hr)))) {
    return(.ts_conc_empty_plot(
      paste0("Bulk RNA · ", feature_label),
      "No Bulk DE / Survival result for this feature\n(Import Bulk RNA and run DE or Cox Survival)"
    ))
  }
  df <- utils::head(bulk_df[!is.na(bulk_df$log2fc) | !is.na(bulk_df$cox_hr), , drop = FALSE], 12L)
  df$gene <- factor(df$gene, levels = rev(df$gene))
  up_col <- palette_colors[1L]
  dn_col <- palette_colors[min(2L, length(palette_colors))]

  if (any(!is.na(df$log2fc))) {
    df$dir <- ifelse(is.na(df$log2fc), "NA", ifelse(df$log2fc >= 0, "Up", "Down"))
    df$lbl <- vapply(seq_len(nrow(df)), function(i) {
      parts <- character(0)
      if (!is.na(df$log2fc[i])) parts <- c(parts, sprintf("log2FC %.2f", df$log2fc[i]))
      if (!is.na(df$cox_hr[i])) parts <- c(parts, sprintf("HR %.2f", df$cox_hr[i]))
      paste(parts, collapse = " | ")
    }, character(1))
    ggplot2::ggplot(df, ggplot2::aes(x = log2fc, y = gene, fill = dir)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#64748b") +
      ggplot2::geom_col(width = 0.62, alpha = 0.9, show.legend = FALSE) +
      ggplot2::geom_text(ggplot2::aes(label = lbl),
                         hjust = ifelse(df$log2fc >= 0, -0.06, 1.06), size = 2.9, color = "#1e293b") +
      ggplot2::scale_fill_manual(values = c(Up = up_col, Down = dn_col, `NA` = "#94a3b8")) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.28, 0.35))) +
      ggplot2::labs(
        title = paste0("Bulk RNA · ", feature_label),
        subtitle = "DE log2FC (+ Survival Cox HR when available)",
        x = "log2 Fold Change", y = NULL
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 11.5),
        plot.subtitle = ggplot2::element_text(color = "#475569", size = 9),
        panel.grid.major.y = ggplot2::element_blank()
      )
  } else {
    ggplot2::ggplot(df, ggplot2::aes(x = cox_hr, y = gene)) +
      ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "#64748b") +
      ggplot2::geom_point(size = 3.2, color = up_col) +
      ggplot2::geom_errorbarh(ggplot2::aes(xmin = cox_ci_low, xmax = cox_ci_high),
                              height = 0.22, color = up_col, na.rm = TRUE) +
      ggplot2::labs(
        title = paste0("Bulk Survival · ", feature_label),
        subtitle = "Univariate Cox Hazard Ratio (95% CI)",
        x = "Hazard Ratio (HR)", y = NULL
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 11.5),
        plot.subtitle = ggplot2::element_text(color = "#475569", size = 9)
      )
  }
}

# ── v1.4 P3.2 : 1-Click Publication Bundle (Offline HTML + SVG/PDF + R code) ─

#' Generate exact reproducible R script for Cross-Omics Concordance Publication Bundle
ts_publication_repro_script <- function(feature_label, genes, palette_name = "default",
                                        palette_colors = c("#0072B2", "#E69F00", "#009E73", "#CC79A7"),
                                        provenance = list()) {
  gene_vec <- ts_scratchpad_format_r(genes)
  pal_vec <- ts_scratchpad_format_r(palette_colors)
  ts_now <- provenance$generated_at %||% format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  paste(c(
    "# =============================================================================",
    "# Biomentat v1.5 — Reproducible Cross-Omics Publication Script",
    paste0("# Generated: ", ts_now),
    paste0("# Feature / Signature: ", feature_label),
    paste0("# Active PiP Palette: ", palette_name),
    "# =============================================================================",
    "library(ggplot2)",
    "library(SeuratObject)",
    "library(Matrix)",
    "",
    paste0("feature_label  <- ", jsonlite::toJSON(as.character(feature_label)[1L], auto_unbox = TRUE)),
    paste0("target_genes   <- ", gene_vec),
    paste0("palette_name   <- ", jsonlite::toJSON(as.character(palette_name)[1L], auto_unbox = TRUE)),
    paste0("palette_colors <- ", pal_vec),
    "",
    "# Load exported concordance tables (or pass live sc_obj / spatial_obj / bulk_de)",
    "sc_df     <- if (file.exists('tables/concordance_sc.csv')) read.csv('tables/concordance_sc.csv') else data.frame()",
    "sp_df     <- if (file.exists('tables/concordance_spatial.csv')) read.csv('tables/concordance_spatial.csv') else data.frame()",
    "bulk_df   <- if (file.exists('tables/concordance_bulk.csv')) read.csv('tables/concordance_bulk.csv') else data.frame()",
    "",
    "# Regenerate publication figures using Biomentat pure helpers",
    "if (file.exists('tools/pkg_skeleton/R/gene_scratchpad.R')) source('tools/pkg_skeleton/R/gene_scratchpad.R')",
    "p_sc   <- ts_concordance_plot_sc(sc_df, feature_label, palette_colors)",
    "p_sp   <- ts_concordance_plot_spatial(sp_df, feature_label, palette_colors)",
    "p_bulk <- ts_concordance_plot_bulk(bulk_df, feature_label, palette_colors)",
    "",
    "ggsave('panel_sc.pdf', p_sc, width = 6, height = 4.5)",
    "ggsave('panel_spatial.pdf', p_sp, width = 6, height = 4.5)",
    "ggsave('panel_bulk.pdf', p_bulk, width = 6, height = 4.5)",
    "sessionInfo()"
  ), collapse = "\n")
}

.ts_pub_save_plot_assets <- function(plot_obj, dir_fig, stem, width = 6, height = 4.5) {
  svg_path <- file.path(dir_fig, paste0(stem, ".svg"))
  pdf_path <- file.path(dir_fig, paste0(stem, ".pdf"))
  png_path <- file.path(dir_fig, paste0(stem, ".png"))
  ok_svg <- tryCatch({
    grDevices::svg(svg_path, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot_obj)
    TRUE
  }, error = function(e) FALSE)
  ok_pdf <- tryCatch({
    grDevices::pdf(pdf_path, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot_obj)
    TRUE
  }, error = function(e) FALSE)
  b64_uri <- ""
  ok_png <- tryCatch({
    grDevices::png(png_path, width = as.integer(width * 150), height = as.integer(height * 150), res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot_obj)
    TRUE
  }, error = function(e) FALSE)
  if (isTRUE(ok_png) && file.exists(png_path)) {
    raw_b <- readBin(png_path, what = "raw", n = file.info(png_path)$size)
    b64_uri <- paste0("data:image/png;base64,", jsonlite::base64_enc(raw_b))
    unlink(png_path)
  }
  list(svg = if (ok_svg) svg_path else NULL,
       pdf = if (ok_pdf) pdf_path else NULL,
       img_uri = b64_uri)
}

#' Build a 1-Click Publication Bundle (offline HTML + SVG/PDF + CSV + R script + provenance)
#'
#' @param bundle_dir Target output directory.
#' @param feature_label Title of gene or pinned signature.
#' @param genes Character vector of genes.
#' @param sc_df Output of `ts_concordance_sc_data()`.
#' @param sp_df Output of `ts_concordance_spatial_data()`.
#' @param bulk_df Output of `ts_concordance_bulk_data()`.
#' @param palette_name Active PiP palette name.
#' @param palette_colors Hex color vector.
#' @param provenance Optional list of session/dataset provenance fields.
#' @return List with `bundle_dir`, `files`, `html_path`, `script_path`, `provenance_path`.
ts_build_publication_bundle <- function(bundle_dir,
                                        feature_label,
                                        genes,
                                        sc_df = NULL,
                                        sp_df = NULL,
                                        bulk_df = NULL,
                                        palette_name = "default",
                                        palette_colors = c("#0072B2", "#E69F00", "#009E73", "#CC79A7"),
                                        provenance = list()) {
  dir.create(bundle_dir, recursive = TRUE, showWarnings = FALSE)
  fig_dir <- file.path(bundle_dir, "figures")
  tbl_dir <- file.path(bundle_dir, "tables")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

  p_sc <- ts_concordance_plot_sc(sc_df, feature_label, palette_colors)
  p_sp <- ts_concordance_plot_spatial(sp_df, feature_label, palette_colors)
  p_bk <- ts_concordance_plot_bulk(bulk_df, feature_label, palette_colors)

  a_sc <- .ts_pub_save_plot_assets(p_sc, fig_dir, "panel_sc")
  a_sp <- .ts_pub_save_plot_assets(p_sp, fig_dir, "panel_spatial")
  a_bk <- .ts_pub_save_plot_assets(p_bk, fig_dir, "panel_bulk")

  if (is.data.frame(sc_df)) utils::write.csv(sc_df, file.path(tbl_dir, "concordance_sc.csv"), row.names = FALSE)
  if (is.data.frame(sp_df)) utils::write.csv(sp_df, file.path(tbl_dir, "concordance_spatial.csv"), row.names = FALSE)
  if (is.data.frame(bulk_df)) utils::write.csv(bulk_df, file.path(tbl_dir, "concordance_bulk.csv"), row.names = FALSE)

  now_iso <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  prov <- utils::modifyList(list(
    platform = "Biomentat v1.5",
    generated_at = now_iso,
    feature_label = as.character(feature_label)[1L],
    genes = as.character(ts_scratchpad_normalize_genes(genes)),
    palette_name = as.character(palette_name)[1L],
    palette_colors = as.character(palette_colors),
    r_version = R.version.string,
    n_sc_clusters = if (is.data.frame(sc_df)) nrow(sc_df) else 0L,
    n_spatial_spots = if (is.data.frame(sp_df)) nrow(sp_df) else 0L,
    n_bulk_rows = if (is.data.frame(bulk_df)) nrow(bulk_df) else 0L
  ), provenance %||% list())

  prov_path <- file.path(bundle_dir, "provenance.json")
  writeLines(jsonlite::toJSON(prov, pretty = TRUE, auto_unbox = TRUE), prov_path, useBytes = TRUE)

  r_code <- ts_publication_repro_script(feature_label, genes, palette_name, palette_colors, prov)
  script_path <- file.path(bundle_dir, "reproducible_analysis.R")
  writeLines(r_code, script_path, useBytes = TRUE)

  esc <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  img_card <- function(title, uri) {
    body <- if (nzchar(uri)) sprintf('<img src="%s" alt="%s" />', uri, esc(title)) else '<p class="muted">Figure saved in figures/</p>'
    sprintf('<div class="card"><h3>%s</h3>%s</div>', esc(title), body)
  }
  brand_css <- if (exists("ts_brand_css_block", mode = "function")) ts_brand_css_block() else ""
  html_doc <- paste0(
    '<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"/>',
    '<title>Biomentat Publication Bundle — ', esc(feature_label), '</title>',
    '<style>', brand_css,
    'body{font-family:system-ui,-apple-system,sans-serif;margin:24px;color:var(--bm-brand-fg,#0f172a);background:#f8fafc;}',
    'h1{margin:0 0 6px;font-size:1.5rem;color:var(--bm-brand-primary,#0f4c81);} .meta{color:var(--bm-brand-muted,#475569);font-size:0.9rem;margin-bottom:18px;}',
    '.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:16px;margin-bottom:20px;}',
    '.card{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:14px;box-shadow:0 1px 2px rgba(0,0,0,0.04);}',
    '.card h3{margin:0 0 10px;font-size:1rem;} .card img{width:100%;height:auto;border-radius:6px;}',
    'pre{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;overflow-x:auto;font-size:0.82rem;}',
    '.pill{display:inline-block;padding:2px 8px;border-radius:999px;background:#e0f2fe;color:var(--bm-brand-primary,#0369a1);font-size:0.78rem;margin-right:6px;}',
    '</style></head><body>',
    '<h1>Biomentat v1.5 — Cross-Omics Publication Bundle</h1>',
    '<div class="meta"><span class="pill">', esc(feature_label), '</span>',
    '<span class="pill">Palette: ', esc(palette_name), '</span>',
    '<span class="pill">Generated: ', esc(now_iso), '</span></div>',
    '<div class="grid">',
    img_card("Single-Cell Cluster Expression", a_sc$img_uri),
    img_card("Spatial Tissue Map", a_sp$img_uri),
    img_card("Bulk DE & Survival", a_bk$img_uri),
    '</div>',
    '<div class="card"><h3>Reproducible R Script (reproducible_analysis.R)</h3><pre>', esc(r_code), '</pre></div>',
    '<div class="card" style="margin-top:16px;"><h3>Parameter & Session Provenance (provenance.json)</h3><pre>',
    esc(jsonlite::toJSON(prov, pretty = TRUE, auto_unbox = TRUE)), '</pre></div>',
    '</body></html>'
  )
  html_path <- file.path(bundle_dir, "publication_report.html")
  writeLines(html_doc, html_path, useBytes = TRUE)

  all_files <- list.files(bundle_dir, recursive = TRUE)
  list(
    bundle_dir = bundle_dir,
    files = all_files,
    html_path = html_path,
    script_path = script_path,
    provenance_path = prov_path
  )
}

# ── v1.5 H-03 : Cross-Omics Interactive UpSet (Zero-Dep Harvest) ──────────────

.ts_upset_register_display <- function(genes, display_map) {
  genes <- ts_scratchpad_normalize_genes(genes)
  if (length(genes) == 0L) return(list(keys = character(0), map = display_map))
  keys <- toupper(genes)
  keep <- !duplicated(keys)
  keys <- keys[keep]
  vals <- genes[keep]
  new_keys <- setdiff(keys, names(display_map))
  if (length(new_keys) > 0L) {
    idx <- match(new_keys, keys)
    add_map <- stats::setNames(vals[idx], new_keys)
    display_map <- c(display_map, add_map)
  }
  list(keys = keys, map = display_map)
}

.ts_upset_extract_de_genes <- function(df, padj_max = 0.05, lfc_min = 0.5, max_genes = 500L) {
  if (!is.data.frame(df) || nrow(df) == 0L) return(character(0))
  cn <- colnames(df)
  gcol <- intersect(c("gene", "Gene", "symbol", "Symbol", "feature"), cn)[1L]
  g <- if (!is.na(gcol)) as.character(df[[gcol]]) else rownames(df)
  if (is.null(g) || length(g) == 0L) return(character(0))
  pcol <- intersect(c("padj", "p_val_adj", "FDR", "adj.P.Val", "p_val", "pvalue"), cn)[1L]
  lcol <- intersect(c("log2FoldChange", "log2fc", "avg_log2FC", "logFC", "LFC"), cn)[1L]

  pvals <- if (!is.na(pcol)) suppressWarnings(as.numeric(df[[pcol]])) else rep(NA_real_, length(g))
  lfcs <- if (!is.na(lcol)) suppressWarnings(as.numeric(df[[lcol]])) else rep(NA_real_, length(g))

  ok_p <- !is.na(pvals) & pvals <= padj_max
  ok_l <- if (!is.na(lcol)) (!is.na(lfcs) & abs(lfcs) >= lfc_min) else TRUE
  idx <- which(ok_p & ok_l)
  if (length(idx) == 0L && !is.na(pcol)) {
    ord <- order(pvals, na.last = NA)
    idx <- utils::head(ord, min(200L, max_genes))
  } else if (length(idx) == 0L) {
    idx <- utils::head(seq_along(g), min(200L, max_genes))
  } else if (!is.na(pcol)) {
    idx <- idx[order(pvals[idx], na.last = TRUE)]
  }
  ts_scratchpad_normalize_genes(utils::head(g[idx], max_genes))
}

#' Extract Cross-Omics gene sets for UpSet intersection analysis (H-03)
#'
#' @param bulk_de Optional Bulk DE data.frame.
#' @param sc_markers Optional Single-Cell markers data.frame.
#' @param sc_obj Optional Seurat Single-Cell object (fallback to VariableFeatures/rownames).
#' @param spatial_obj Optional Spatial object or list(sketch, full).
#' @param spatial_cache Optional spatial_results_cache list (roi_de / svg).
#' @param tf_genes Optional character vector of TF/regulon genes.
#' @param cart_genes Optional character vector of Study Cart genes.
#' @param padj_max Adjusted p-value cutoff (default 0.05).
#' @param lfc_min Minimum |log2FC| cutoff (default 0.5).
#' @param max_genes Maximum genes per set (default 500L).
#' @return List with `sets` (named list of uppercase gene vectors) and `display_map`.
ts_cross_omics_gene_sets <- function(bulk_de = NULL, sc_markers = NULL, sc_obj = NULL,
                                     spatial_obj = NULL, spatial_cache = NULL,
                                     tf_genes = NULL, cart_genes = NULL,
                                     padj_max = 0.05, lfc_min = 0.5, max_genes = 500L) {
  sets <- list()
  display_map <- stats::setNames(character(0), character(0))

  add_set <- function(name, raw_genes) {
    reg <- .ts_upset_register_display(raw_genes, display_map)
    display_map <<- reg$map
    if (length(reg$keys) > 0L) {
      sets[[name]] <<- utils::head(reg$keys, max_genes)
    }
  }

  if (is.data.frame(bulk_de) && nrow(bulk_de) > 0L) {
    add_set("Bulk DE", .ts_upset_extract_de_genes(bulk_de, padj_max, lfc_min, max_genes))
  }

  if (is.data.frame(sc_markers) && nrow(sc_markers) > 0L) {
    add_set("SC Markers", .ts_upset_extract_de_genes(sc_markers, padj_max, lfc_min, max_genes))
  } else if (!is.null(sc_obj)) {
    vf <- tryCatch(SeuratObject::VariableFeatures(sc_obj), error = function(e) character(0))
    if (length(vf) == 0L) vf <- tryCatch(utils::head(rownames(sc_obj), min(200L, max_genes)), error = function(e) character(0))
    add_set("SC Variable", vf)
  }

  sp_df <- NULL
  if (is.list(spatial_cache)) {
    for (nm in c("roi_de", "svg", "markers")) {
      cand <- spatial_cache[[nm]]
      if (is.data.frame(cand) && nrow(cand) > 0L) {
        sp_df <- cand
        break
      }
    }
  }
  if (!is.null(sp_df)) {
    add_set("Spatial Niche", .ts_upset_extract_de_genes(sp_df, padj_max, lfc_min, max_genes))
  } else if (!is.null(spatial_obj)) {
    sp_o <- if (is.list(spatial_obj)) (spatial_obj$sketch %||% spatial_obj$full) else spatial_obj
    if (!is.null(sp_o)) {
      vf_sp <- tryCatch(SeuratObject::VariableFeatures(sp_o), error = function(e) character(0))
      if (length(vf_sp) == 0L) vf_sp <- tryCatch(utils::head(rownames(sp_o), min(200L, max_genes)), error = function(e) character(0))
      add_set("Spatial Variable", vf_sp)
    }
  }

  if (length(tf_genes %||% character(0)) > 0L) {
    add_set("TF / Regulons", tf_genes)
  }
  if (length(cart_genes %||% character(0)) > 0L) {
    add_set("Study Cart", cart_genes)
  }

  list(sets = sets, display_map = display_map)
}

#' Compute exact exclusive UpSet intersections in pure base R (H-03)
#'
#' @param gene_sets Named list of character vectors, or output of `ts_cross_omics_gene_sets()`.
#' @param max_combos Maximum number of intersection columns to keep (default 20L).
#' @param min_size Minimum intersection size (default 1L).
#' @param display_map Optional named character vector mapping uppercase keys to display symbols.
#' @return List with `sets_df`, `combos_df`, `matrix_df`, `genes_by_combo`, `total_unique`.
ts_upset_compute_intersections <- function(gene_sets, max_combos = 20L, min_size = 1L,
                                           display_map = NULL) {
  if (is.list(gene_sets) && all(c("sets", "display_map") %in% names(gene_sets)) &&
      is.list(gene_sets$sets)) {
    if (is.null(display_map)) display_map <- gene_sets$display_map
    gene_sets <- gene_sets$sets
  }

  empty_res <- list(
    sets_df = data.frame(set = character(0), size = integer(0), stringsAsFactors = FALSE),
    combos_df = data.frame(combo_id = character(0), degree = integer(0),
                           size = integer(0), pct_union = numeric(0), stringsAsFactors = FALSE),
    matrix_df = data.frame(combo_id = character(0), set = character(0),
                           present = logical(0), stringsAsFactors = FALSE),
    genes_by_combo = list(),
    total_unique = 0L
  )
  if (!is.list(gene_sets) || length(gene_sets) == 0L) return(empty_res)

  if (is.null(names(gene_sets))) {
    names(gene_sets) <- paste0("Set_", seq_along(gene_sets))
  }
  if (is.null(display_map)) display_map <- stats::setNames(character(0), character(0))

  norm_sets <- list()
  for (nm in names(gene_sets)) {
    reg <- .ts_upset_register_display(gene_sets[[nm]], display_map)
    display_map <- reg$map
    if (length(reg$keys) > 0L) norm_sets[[nm]] <- reg$keys
  }
  if (length(norm_sets) < 2L) return(empty_res)

  set_names <- names(norm_sets)
  universe <- unique(unlist(norm_sets, use.names = FALSE))
  total_u <- length(universe)
  if (total_u == 0L) return(empty_res)

  mem_mat <- vapply(norm_sets, function(s) universe %in% s, logical(total_u))
  if (is.null(dim(mem_mat))) mem_mat <- matrix(mem_mat, nrow = total_u, ncol = length(norm_sets))
  colnames(mem_mat) <- set_names

  sig <- apply(mem_mat, 1L, function(row) paste(which(row), collapse = "|"))
  groups <- split(universe, sig)

  combo_rows <- lapply(names(groups), function(k) {
    idx <- as.integer(strsplit(k, "|", fixed = TRUE)[[1L]])
    cid <- paste(set_names[idx], collapse = " & ")
    g_keys <- groups[[k]]
    disp <- unname(display_map[g_keys])
    disp[is.na(disp)] <- g_keys[is.na(disp)]
    list(
      combo_id = cid,
      idx = idx,
      degree = length(idx),
      size = length(g_keys),
      genes = sort(unique(disp))
    )
  })
  combo_rows <- Filter(function(x) x$size >= min_size, combo_rows)
  if (length(combo_rows) == 0L) return(empty_res)

  ord <- order(
    vapply(combo_rows, `[[`, integer(1L), "size"),
    vapply(combo_rows, `[[`, integer(1L), "degree"),
    decreasing = TRUE
  )
  combo_rows <- utils::head(combo_rows[ord], max_combos)

  combos_df <- data.frame(
    combo_id = vapply(combo_rows, `[[`, character(1L), "combo_id"),
    degree = vapply(combo_rows, `[[`, integer(1L), "degree"),
    size = vapply(combo_rows, `[[`, integer(1L), "size"),
    pct_union = round(100 * vapply(combo_rows, `[[`, integer(1L), "size") / total_u, 1),
    stringsAsFactors = FALSE
  )

  genes_by_combo <- stats::setNames(
    lapply(combo_rows, `[[`, "genes"),
    combos_df$combo_id
  )

  sets_df <- data.frame(
    set = set_names,
    size = vapply(norm_sets, length, integer(1L)),
    stringsAsFactors = FALSE
  )
  sets_df <- sets_df[order(sets_df$size, decreasing = TRUE), , drop = FALSE]

  mat_list <- lapply(combo_rows, function(cr) {
    data.frame(
      combo_id = rep(cr$combo_id, length(set_names)),
      set = set_names,
      present = set_names %in% set_names[cr$idx],
      stringsAsFactors = FALSE
    )
  })
  matrix_df <- do.call(rbind, mat_list)
  rownames(matrix_df) <- NULL

  list(
    sets_df = sets_df,
    combos_df = combos_df,
    matrix_df = matrix_df,
    genes_by_combo = genes_by_combo,
    total_unique = total_u
  )
}

#' Interactive Plotly UpSet chart for Cross-Omics intersections (H-03)
#'
#' @param upset_res Output of `ts_upset_compute_intersections()`.
#' @param palette_colors Character vector of palette hex colors.
#' @param selected_combo Optional highlighted `combo_id`.
#' @param title Plot title.
#' @return A `plotly` htmlwidget.
ts_upset_plot_plotly <- function(upset_res, palette_colors = NULL, selected_combo = NULL,
                                 title = "Cross-Omics UpSet") {
  cols <- as.character(palette_colors %||% c("#0072B2", "#D55E00", "#009E73"))
  base_col <- cols[1L]
  hi_col <- if (length(cols) >= 2L) cols[2L] else "#D55E00"

  if (!is.list(upset_res) || is.null(upset_res$combos_df) || nrow(upset_res$combos_df) == 0L) {
    return(
      plotly::plot_ly() |>
        plotly::layout(
          title = list(text = title),
          xaxis = list(visible = FALSE),
          yaxis = list(visible = FALSE),
          annotations = list(list(
            text = "At least 2 non-empty omics gene sets are required for UpSet.",
            xref = "paper", yref = "paper", x = 0.5, y = 0.5, showarrow = FALSE,
            font = list(size = 13, color = "#64748b")
          ))
        )
    )
  }

  cdf <- upset_res$combos_df
  mdf <- upset_res$matrix_df
  set_levels <- rev(upset_res$sets_df$set)
  x_pos <- seq_len(nrow(cdf))
  x_map <- stats::setNames(x_pos, cdf$combo_id)

  bar_cols <- ifelse(!is.null(selected_combo) & cdf$combo_id == selected_combo, hi_col, base_col)
  hover_txt <- vapply(seq_len(nrow(cdf)), function(i) {
    cid <- cdf$combo_id[i]
    g <- utils::head(upset_res$genes_by_combo[[cid]] %||% character(0), 8L)
    paste0(
      "<b>", cid, "</b><br>",
      "Genes: ", cdf$size[i], " (", cdf$pct_union[i], "%)<br>",
      "Sets: ", cdf$degree[i],
      if (length(g) > 0L) paste0("<br>Top: ", paste(g, collapse = ", ")) else ""
    )
  }, character(1L))

  p_top <- plotly::plot_ly(
    x = x_pos,
    y = cdf$size,
    type = "bar",
    source = "conc_upset",
    customdata = cdf$combo_id,
    marker = list(color = bar_cols),
    text = cdf$size,
    textposition = "outside",
    hoverinfo = "text",
    hovertext = hover_txt,
    showlegend = FALSE
  ) |>
    plotly::layout(
      yaxis = list(title = "Intersection size", rangemode = "tozero")
    )

  mdf$x <- unname(x_map[mdf$combo_id])
  mdf$y <- match(mdf$set, set_levels)
  off_df <- mdf[!mdf$present, , drop = FALSE]
  on_df <- mdf[mdf$present, , drop = FALSE]

  p_bot <- plotly::plot_ly(source = "conc_upset")
  if (nrow(off_df) > 0L) {
    p_bot <- p_bot |>
      plotly::add_markers(
        data = off_df, x = ~x, y = ~y,
        marker = list(color = "#CBD5E1", size = 9),
        hoverinfo = "skip", showlegend = FALSE
      )
  }
  for (cid in cdf$combo_id) {
    sub_on <- on_df[on_df$combo_id == cid, , drop = FALSE]
    if (nrow(sub_on) >= 2L) {
      seg_col <- if (!is.null(selected_combo) && identical(cid, selected_combo)) hi_col else "#1E293B"
      p_bot <- p_bot |>
        plotly::add_segments(
          x = sub_on$x[1L], xend = sub_on$x[1L],
          y = min(sub_on$y), yend = max(sub_on$y),
          line = list(color = seg_col, width = 2.2),
          hoverinfo = "skip", showlegend = FALSE
        )
    }
  }
  if (nrow(on_df) > 0L) {
    on_cols <- ifelse(!is.null(selected_combo) & on_df$combo_id == selected_combo, hi_col, "#0F172A")
    p_bot <- p_bot |>
      plotly::add_markers(
        data = on_df, x = ~x, y = ~y,
        customdata = ~combo_id,
        marker = list(color = on_cols, size = 11),
        hoverinfo = "text",
        text = ~paste0(combo_id, " (", set, ")"),
        showlegend = FALSE
      )
  }
  p_bot <- p_bot |>
    plotly::layout(
      yaxis = list(
        title = "",
        tickmode = "array",
        tickvals = seq_along(set_levels),
        ticktext = set_levels,
        range = c(0.4, length(set_levels) + 0.6)
      ),
      xaxis = list(
        title = "",
        tickmode = "array",
        tickvals = x_pos,
        ticktext = rep("", length(x_pos)),
        range = c(0.4, max(x_pos) + 0.6)
      )
    )

  plotly::subplot(p_top, p_bot, nrows = 2L, heights = c(0.62, 0.38),
                  shareX = TRUE, titleY = TRUE) |>
    plotly::layout(
      title = list(text = sprintf("%s (%d unique genes)", title, upset_res$total_unique %||% 0L)),
      margin = list(t = 48, b = 16, l = 110, r = 16)
    ) |>
    plotly::event_register("plotly_click")
}

#' Static ggplot2 + patchwork UpSet plot for Cross-Omics intersections (H-03)
#'
#' @param upset_res Output of `ts_upset_compute_intersections()`.
#' @param palette_colors Character vector of palette hex colors.
#' @param title Plot title.
#' @return A `ggplot` / `patchwork` object.
ts_upset_plot_gg <- function(upset_res, palette_colors = NULL, title = "Cross-Omics UpSet") {
  cols <- as.character(palette_colors %||% c("#0072B2", "#D55E00"))
  base_col <- cols[1L]
  if (!is.list(upset_res) || is.null(upset_res$combos_df) || nrow(upset_res$combos_df) == 0L) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = "At least 2 non-empty omics gene sets required",
                          size = 4, color = "grey45") +
        ggplot2::labs(title = title) +
        ggplot2::theme_void()
    )
  }

  cdf <- upset_res$combos_df
  cdf$combo_id <- factor(cdf$combo_id, levels = cdf$combo_id)
  mdf <- upset_res$matrix_df
  mdf$combo_id <- factor(mdf$combo_id, levels = levels(cdf$combo_id))
  mdf$set <- factor(mdf$set, levels = rev(upset_res$sets_df$set))

  p_top <- ggplot2::ggplot(cdf, ggplot2::aes(x = combo_id, y = size)) +
    ggplot2::geom_col(fill = base_col, width = 0.68) +
    ggplot2::geom_text(ggplot2::aes(label = size), vjust = -0.35, size = 3.2) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
    ggplot2::labs(title = sprintf("%s (%d genes)", title, upset_res$total_unique %||% 0L),
                  x = NULL, y = "Intersection") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())

  on_df <- mdf[mdf$present, , drop = FALSE]
  off_df <- mdf[!mdf$present, , drop = FALSE]
  seg_df <- do.call(rbind, lapply(split(on_df, on_df$combo_id), function(sub) {
    if (nrow(sub) < 2L) return(NULL)
    yv <- as.numeric(sub$set)
    data.frame(combo_id = sub$combo_id[1L], ymin = min(yv), ymax = max(yv))
  }))

  p_bot <- ggplot2::ggplot() +
    ggplot2::geom_point(data = off_df, ggplot2::aes(x = combo_id, y = set),
                        color = "#CBD5E1", size = 2.8)
  if (!is.null(seg_df) && nrow(seg_df) > 0L) {
    p_bot <- p_bot +
      ggplot2::geom_segment(data = seg_df,
                            ggplot2::aes(x = combo_id, xend = combo_id, y = ymin, yend = ymax),
                            linewidth = 0.9, color = "#1E293B")
  }
  p_bot <- p_bot +
    ggplot2::geom_point(data = on_df, ggplot2::aes(x = combo_id, y = set),
                        color = "#0F172A", size = 3.3) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank())

  patchwork::wrap_plots(p_top, p_bot, ncol = 1L, heights = c(0.62, 0.38))
}

# ── v1.5 H-14 : Instant .h5ad Metadata Preview via anndataR::read_elem ────────

#' Instant .h5ad metadata preview without loading the X expression matrix (H-14)
#'
#' @param path Path to an existing `.h5ad` file.
#' @param file_name Optional original filename (used for `.h5ad` extension check on Shiny temp paths).
#' @param max_cols Maximum number of `obs` columns to summarize (default 12L).
#' @param max_levels Maximum number of categorical levels to show per column (default 8L).
#' @return List with `ok`, `file_name`, `file_size_mb`, `n_cells`, `n_genes`, `n_obs_cols`,
#'   `obs_cols`, `col_summary`, `head_obs`, `error`.
ts_h5ad_preview_metadata <- function(path, file_name = NULL, max_cols = 12L, max_levels = 8L) {
  disp_name <- file_name %||% if (is.character(path) && length(path) == 1L) basename(path) else ""
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) {
    return(list(ok = FALSE, file_name = disp_name, error = "Fichier .h5ad introuvable."))
  }
  if (!grepl("\\.h5ad$", disp_name, ignore.case = TRUE)) {
    return(list(ok = FALSE, file_name = disp_name, error = "Extension .h5ad requise."))
  }
  if (!requireNamespace("anndataR", quietly = TRUE)) {
    return(list(ok = FALSE, file_name = disp_name, error = "Package 'anndataR' non disponible."))
  }

  obs <- tryCatch(anndataR::read_elem(path, "obs"), error = function(e) e)
  if (inherits(obs, "error") || !is.data.frame(obs)) {
    msg <- if (inherits(obs, "error")) conditionMessage(obs) else "Objet 'obs' invalide."
    return(list(ok = FALSE, file_name = disp_name, error = msg))
  }
  var <- tryCatch(anndataR::read_elem(path, "var"), error = function(e) NULL)
  file_size_mb <- round(as.numeric(file.info(path)$size) / (1024^2), 2)

  cols <- colnames(obs) %||% character(0)
  cols_sub <- utils::head(cols, max_cols)
  sum_rows <- lapply(cols_sub, function(cn) {
    v <- obs[[cn]]
    non_na <- v[!is.na(v)]
    if (is.numeric(v)) {
      tp <- "numeric"
      nu <- length(unique(non_na))
      prev <- if (length(non_na) > 0L) {
        sprintf("%.2g .. %.2g", min(non_na), max(non_na))
      } else "NA"
    } else {
      tp <- if (is.logical(v)) "logical" else "categorical"
      vc <- as.character(non_na)
      nu <- length(unique(vc))
      if (length(vc) > 0L) {
        tb <- sort(table(vc), decreasing = TRUE)
        tb <- utils::head(tb, max_levels)
        prev <- paste(sprintf("%s (%d)", names(tb), as.integer(tb)), collapse = ", ")
      } else {
        prev <- "NA"
      }
    }
    data.frame(
      column = cn,
      type = tp,
      n_unique = as.integer(nu),
      preview = prev,
      stringsAsFactors = FALSE
    )
  })
  col_summary <- if (length(sum_rows) > 0L) {
    do.call(rbind, sum_rows)
  } else {
    data.frame(column = character(0), type = character(0),
               n_unique = integer(0), preview = character(0), stringsAsFactors = FALSE)
  }

  list(
    ok = TRUE,
    path = path,
    file_name = disp_name,
    file_size_mb = file_size_mb,
    n_cells = as.integer(nrow(obs)),
    n_genes = if (is.data.frame(var)) as.integer(nrow(var)) else NA_integer_,
    n_obs_cols = as.integer(ncol(obs)),
    obs_cols = cols,
    col_summary = col_summary,
    head_obs = utils::head(obs, 5L),
    error = NULL
  )
}

# ── v1.5 H-01 : Cross-Omics Alluvial Flow (Bulk -> SC -> Spatial, ggalluvial) ──

.ts_alluvial_lump_strata <- function(vals, prefix, max_strata = 6L) {
  vals <- as.character(vals)
  absent_lbl <- paste0(prefix, " Absent")
  low_lbl <- paste0(prefix, " Low/Zero")
  fixed <- c(absent_lbl, low_lbl)
  non_fixed <- vals[!(vals %in% fixed)]
  if (length(non_fixed) == 0L) return(vals)
  tab <- sort(table(non_fixed), decreasing = TRUE)
  keep <- names(tab)[seq_len(min(length(tab), as.integer(max_strata)))]
  other_lbl <- paste0(prefix, " Other")
  ifelse(vals %in% c(fixed, keep), vals, other_lbl)
}

.ts_alluvial_extract_seurat_states <- function(obj, pool_keys, prefix, max_strata = 6L) {
  absent_lbl <- paste0(prefix, " Absent")
  out <- stats::setNames(rep(absent_lbl, length(pool_keys)), pool_keys)
  if (is.null(obj) || length(pool_keys) == 0L) return(out)

  univ <- tryCatch(rownames(obj), error = function(e) character(0))
  if (length(univ) == 0L) return(out)
  univ_keys <- toupper(univ)
  idx <- match(pool_keys, univ_keys)
  hit <- !is.na(idx)
  if (!any(hit)) return(out)

  matched_univ <- univ[idx[hit]]
  matched_keys <- pool_keys[hit]
  mat <- tryCatch({
    avail <- SeuratObject::Layers(obj)
    lyr <- if ("data" %in% avail) "data" else if ("counts" %in% avail) "counts" else avail[1L]
    if (is.na(lyr) || !nzchar(lyr)) NULL else SeuratObject::LayerData(obj, layer = lyr)[matched_univ, , drop = FALSE]
  }, error = function(e) tryCatch(
    suppressWarnings(SeuratObject::LayerData(obj, layer = "counts")[matched_univ, , drop = FALSE]),
    error = function(e2) NULL
  ))
  if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) return(out)

  md <- tryCatch(obj@meta.data, error = function(e) NULL)
  grp <- NULL
  if (is.data.frame(md) && nrow(md) == ncol(mat)) {
    cand <- c("cell_type", "celltype", "roi_label", "niche_cluster", "seurat_clusters", "cluster", "ident")
    hit_col <- intersect(cand, colnames(md))[1L]
    if (!is.na(hit_col)) grp <- as.character(md[[hit_col]])
  }
  if (is.null(grp)) {
    grp <- tryCatch(as.character(SeuratObject::Idents(obj)), error = function(e) NULL)
  }
  if (is.null(grp) || length(grp) != ncol(mat)) {
    grp <- rep("All", ncol(mat))
  }
  grp[is.na(grp) | !nzchar(grp)] <- "Unassigned"
  u_grp <- sort(unique(grp))

  if (length(u_grp) <= 1L) {
    rm <- as.numeric(Matrix::rowMeans(mat))
    med <- stats::median(rm, na.rm = TRUE)
    st <- ifelse(rm >= med, paste0(prefix, " High"), paste0(prefix, " Low"))
    out[matched_keys] <- st
    return(out)
  }

  cl_mat <- vapply(u_grp, function(cl) {
    as.numeric(Matrix::rowMeans(mat[, grp == cl, drop = FALSE]))
  }, numeric(nrow(mat)))
  if (is.null(dim(cl_mat))) {
    cl_mat <- matrix(cl_mat, nrow = nrow(mat), ncol = length(u_grp))
  }
  max_vals <- apply(cl_mat, 1L, max, na.rm = TRUE)
  best_idx <- max.col(cl_mat, ties.method = "first")
  raw_st <- ifelse(max_vals > 0, paste0(prefix, ": ", u_grp[best_idx]), paste0(prefix, " Low/Zero"))
  out[matched_keys] <- .ts_alluvial_lump_strata(raw_st, prefix = prefix, max_strata = max_strata)
  out
}

#' Compute Cross-Omics Alluvial Flow table across Bulk, Single-Cell, and Spatial (H-01)
#'
#' @param bulk_de Optional Bulk DE data.frame.
#' @param sc_obj Optional Seurat Single-Cell object.
#' @param spatial_obj Optional Spatial object or list(sketch, full).
#' @param genes Optional character vector of target gene symbols (e.g. Study Cart).
#' @param max_genes Maximum number of genes to include (default 250L).
#' @param max_strata Maximum dominant clusters per Seurat modality before lumping (default 6L).
#' @return List with `flows_df`, `gene_table`, `axes`, `n_genes`.
ts_cross_omics_alluvial_data <- function(bulk_de = NULL, sc_obj = NULL, spatial_obj = NULL,
                                         genes = NULL, max_genes = 250L, max_strata = 6L) {
  sp_obj <- if (is.list(spatial_obj) && !inherits(spatial_obj, "Seurat")) {
    spatial_obj$sketch %||% spatial_obj$full
  } else {
    spatial_obj
  }
  has_bulk <- is.data.frame(bulk_de) && nrow(bulk_de) > 0L
  has_sc <- !is.null(sc_obj)
  has_sp <- !is.null(sp_obj)
  axes <- c(if (has_bulk) "Bulk", if (has_sc) "SingleCell", if (has_sp) "Spatial")

  empty <- list(
    flows_df = data.frame(),
    gene_table = data.frame(),
    axes = axes,
    n_genes = 0L
  )
  if (length(axes) < 2L) return(empty)

  display_map <- stats::setNames(character(0), character(0))
  reg <- function(raw_g) {
    res <- .ts_upset_register_display(raw_g, display_map)
    display_map <<- res$map
    res$keys
  }

  pool_keys <- reg(genes %||% character(0))
  if (length(pool_keys) == 0L) {
    bk_keys <- if (has_bulk) reg(.ts_upset_extract_de_genes(bulk_de, padj_max = 0.05, lfc_min = 0.25, max_genes = max_genes)) else character(0)
    sc_keys <- if (has_sc) {
      vf <- tryCatch(SeuratObject::VariableFeatures(sc_obj), error = function(e) character(0))
      if (length(vf) == 0L) vf <- tryCatch(utils::head(rownames(sc_obj), max_genes), error = function(e) character(0))
      reg(vf)
    } else character(0)
    sp_keys <- if (has_sp) {
      vf <- tryCatch(SeuratObject::VariableFeatures(sp_obj), error = function(e) character(0))
      if (length(vf) == 0L) vf <- tryCatch(utils::head(rownames(sp_obj), max_genes), error = function(e) character(0))
      reg(vf)
    } else character(0)

    all_cands <- unique(c(bk_keys, sc_keys, sp_keys))
    if (length(all_cands) == 0L) return(empty)
    counts <- (all_cands %in% bk_keys) + (all_cands %in% sc_keys) + (all_cands %in% sp_keys)
    pool_keys <- utils::head(all_cands[order(counts, decreasing = TRUE)], as.integer(max_genes))
  } else {
    pool_keys <- utils::head(pool_keys, as.integer(max_genes))
  }
  if (length(pool_keys) == 0L) return(empty)

  gene_df <- data.frame(gene = unname(display_map[pool_keys]), stringsAsFactors = FALSE)

  if (has_bulk) {
    lfc_col <- intersect(c("log2FoldChange", "logFC", "avg_log2FC", "log2fc"), colnames(bulk_de))[1L]
    p_col <- intersect(c("padj", "FDR", "adj.P.Val", "p_val_adj", "pvalue"), colnames(bulk_de))[1L]
    g_col <- intersect(c("gene", "Gene", "gene_symbol", "SYMBOL", "feature"), colnames(bulk_de))[1L]
    b_genes <- if (!is.na(g_col)) as.character(bulk_de[[g_col]]) else rownames(bulk_de)
    b_keys <- toupper(trimws(as.character(b_genes)))
    m_idx <- match(pool_keys, b_keys)
    bk_state <- rep("Bulk Absent", length(pool_keys))
    hit_b <- !is.na(m_idx)
    if (any(hit_b) && !is.na(lfc_col)) {
      lfcs <- suppressWarnings(as.numeric(bulk_de[[lfc_col]][m_idx[hit_b]]))
      pvals <- if (!is.na(p_col)) suppressWarnings(as.numeric(bulk_de[[p_col]][m_idx[hit_b]])) else rep(0, sum(hit_b))
      sig <- is.na(pvals) | pvals < 0.05
      bk_state[hit_b] <- ifelse(
        !is.na(lfcs) & lfcs > 0.25 & sig, "Bulk Up",
        ifelse(!is.na(lfcs) & lfcs < -0.25 & sig, "Bulk Down", "Bulk NS")
      )
    } else if (any(hit_b)) {
      bk_state[hit_b] <- "Bulk Present"
    }
    gene_df$Bulk <- bk_state
  }

  if (has_sc) {
    gene_df$SingleCell <- unname(.ts_alluvial_extract_seurat_states(sc_obj, pool_keys, "SC", max_strata = max_strata))
  }
  if (has_sp) {
    gene_df$Spatial <- unname(.ts_alluvial_extract_seurat_states(sp_obj, pool_keys, "Spatial", max_strata = max_strata))
  }

  agg <- stats::aggregate(
    list(Freq = rep(1L, nrow(gene_df))),
    by = gene_df[, axes, drop = FALSE],
    FUN = sum
  )
  agg <- agg[order(agg$Freq, decreasing = TRUE), , drop = FALSE]
  rownames(agg) <- NULL

  list(
    flows_df = agg,
    gene_table = gene_df,
    axes = axes,
    n_genes = nrow(gene_df)
  )
}

#' Plot Cross-Omics Alluvial Flow via ggalluvial (H-01)
#'
#' @param alluvial_res Output of `ts_cross_omics_alluvial_data()`.
#' @param palette_colors Character vector of palette hex colors.
#' @param title Plot title.
#' @return A `ggplot` object.
ts_cross_omics_alluvial_plot <- function(alluvial_res, palette_colors = NULL,
                                         title = "Cross-Omics Alluvial Flow") {
  if (!is.list(alluvial_res) || length(alluvial_res$axes) < 2L ||
      !is.data.frame(alluvial_res$flows_df) || nrow(alluvial_res$flows_df) == 0L) {
    return(.ts_conc_empty_plot(
      title,
      "At least 2 loaded modalities and matching genes required"
    ))
  }

  lodes <- ggalluvial::to_lodes_form(
    alluvial_res$flows_df,
    key = "Modality",
    value = "State",
    id = "FlowID",
    axes = alluvial_res$axes
  )
  lodes$Modality <- factor(lodes$Modality, levels = alluvial_res$axes)
  lodes$State <- as.character(lodes$State)

  u_states <- unique(lodes$State)
  base_cols <- as.character(palette_colors %||% c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00"))
  fill_cols <- if (length(u_states) <= length(base_cols)) {
    base_cols[seq_along(u_states)]
  } else {
    grDevices::colorRampPalette(base_cols)(length(u_states))
  }
  names(fill_cols) <- u_states

  ggplot2::ggplot(
    lodes,
    ggplot2::aes(x = Modality, stratum = State, alluvium = FlowID, y = Freq, fill = State)
  ) +
    ggalluvial::geom_flow(alpha = 0.65, width = 1/3, knot.pos = 0.4) +
    ggalluvial::geom_stratum(width = 1/3, color = "white", linewidth = 0.4) +
    ggplot2::geom_text(
      stat = ggalluvial::StatStratum,
      ggplot2::aes(label = ggplot2::after_stat(stratum)),
      size = 3.0, color = "#0F172A"
    ) +
    ggplot2::scale_fill_manual(values = fill_cols, guide = "none") +
    ggplot2::labs(
      title = sprintf("%s (%d genes)", title, alluvial_res$n_genes %||% 0L),
      subtitle = paste(alluvial_res$axes, collapse = "  \u2192  "),
      x = NULL, y = "Genes"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.major.x = ggplot2::element_blank()
    )
}
