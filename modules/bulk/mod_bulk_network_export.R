# =============================================================================
# mod_bulk_network_export.R — Slice 2.3: the drive export route for the PCSF
# node table
# =============================================================================
# ONE route for ONE artefact: the node table the human `dl_network` handler
# writes (mod_bulk_network.R) via `build_bulk_network_table_export()`
# (tools/pkg_skeleton/R/bulk_network.R) — nodes with their in-subgraph degree, role,
# prize and provenance. The exporter calls the SAME builder, and the builder's
# own `assert_bulk_network_result()` is the canonical-shape verdict — a stored
# non-canonical object becomes an honest `invalid` VERDICT. The full result
# object (edges, prizes, QC, parameters) stays out of the route: one route,
# one table.
#
# Returns a VERDICT, never throws. `status = "invalid"` means "this session
# has nothing to export"; `status = "error"` means the write itself failed.
# =============================================================================

#' The next unused export path under `dir`, derived from what is already there.
#'
#' The `bulk_network` twin of `bulk_de_export_next_path()`:
#' `TS_DRIVE_EXPORT_STEM_BULK_NETWORK` plus an index one above the highest
#' present. Stateless on purpose.
bulk_network_export_next_path <- function(dir) {
  stem <- TS_DRIVE_EXPORT_STEM_BULK_NETWORK
  present <- list.files(dir, pattern = paste0("^", stem, "_[0-9]+\\.csv$"))
  idx <- suppressWarnings(as.integer(sub(paste0("^", stem, "_"), "",
                                         sub("\\.csv$", "", present))))
  idx <- idx[!is.na(idx)]
  n <- if (length(idx)) max(idx) + 1L else 1L
  file.path(dir, sprintf("%s_%d.csv", stem, n))
}

#' Export the PCSF node table through the drive route.
#'
#' @param shared_rv The module's reactive values (read via `isolate()` — the
#'   poller calls this from outside any reactive context).
#' @param global_data The app-wide reactiveValues (unused today, kept for the
#'   exporter signature the seam documents).
#' @param dir Destination override — for TESTS only; the poller never passes it,
#'   and the route then writes into `ts_drive_export_dir()`.
#' @return list(ok, status, errors, descriptor)
bulk_network_export_nodes_csv <- function(shared_rv, global_data, dir = NULL) {
  bad <- function(status, msg) {
    list(ok = FALSE, status = status, errors = msg, descriptor = NULL)
  }
  res <- tryCatch(
    shiny::isolate(shared_rv$network_result),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(bad("invalid",
      paste("this session has produced no network result yet; run",
            "bulk-network-run_network (or the panel's own button) first")))
  }
  # The builder owns the canonical-shape verdict (assert_bulk_network_result).
  df <- tryCatch(build_bulk_network_table_export(res), error = function(e) {
    bad("invalid", paste("the stored network result is not canonical:",
                         conditionMessage(e)))
  })
  if (!is.data.frame(df)) return(df) # the mapped `invalid` verdict
  ts_drive_export_write_table(df, bulk_network_export_next_path, dir)
}

#' Export a canonical PCSF network result as Cytoscape-compatible GraphML.
#'
#' @param result output of `run_bulk_network_pcsf()`.
#' @param file destination `.graphml` path.
#' @return invisible `file`.
write_bulk_network_graphml <- function(result, file) {
  assert_bulk_network_result(result, context = "write_bulk_network_graphml")
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("igraph package is required for GraphML export", call. = FALSE)
  }
  nd <- result$nodes
  ed <- result$edges
  v_attrs <- list(
    name      = as.character(nd$node),
    symbol    = as.character(nd$symbol),
    role      = as.character(nd$role),
    prize     = as.numeric(nd$prize),
    species   = rep(as.character(result$species), nrow(nd)),
    source_db = rep(as.character(result$source_db), nrow(nd))
  )
  if (nrow(ed) == 0L) {
    g <- igraph::make_empty_graph(n = 0L, directed = FALSE)
    if (nrow(nd) > 0L) {
      g <- igraph::add_vertices(g, nv = nrow(nd), attr = v_attrs)
    }
  } else {
    verts <- data.frame(v_attrs, stringsAsFactors = FALSE)
    edges <- data.frame(
      from = as.character(ed$from),
      to   = as.character(ed$to),
      stringsAsFactors = FALSE
    )
    g <- igraph::graph_from_data_frame(d = edges, vertices = verts, directed = FALSE)
  }
  igraph::write_graph(g, file = file, format = "graphml")
  invisible(file)
}

#' Export a canonical PCSF network result as Cytoscape SIF (Simple Interaction Format).
#'
#' Connected edges are written as `<from>\\tco_pathway\\t<to>`, and isolated
#' nodes are appended as single-column node lines per the SIF specification.
#'
#' @param result output of `run_bulk_network_pcsf()`.
#' @param file destination `.sif` path.
#' @return invisible `file`.
write_bulk_network_sif <- function(result, file) {
  assert_bulk_network_result(result, context = "write_bulk_network_sif")
  nd <- result$nodes
  ed <- result$edges
  node_ids <- as.character(nd$node)
  syms <- as.character(nd$symbol)
  disp <- ifelse(!is.na(syms) & nzchar(trimws(syms)), syms, node_ids)
  lbl_map <- stats::setNames(disp, node_ids)

  lines <- character(0)
  if (nrow(ed) > 0L) {
    from_id <- as.character(ed$from)
    to_id   <- as.character(ed$to)
    from_lbl <- unname(ifelse(from_id %in% names(lbl_map), lbl_map[from_id], from_id))
    to_lbl   <- unname(ifelse(to_id %in% names(lbl_map), lbl_map[to_id], to_id))
    lines <- c(lines, paste(from_lbl, "co_pathway", to_lbl, sep = "\t"))
    connected <- unique(c(from_id, to_id))
  } else {
    connected <- character(0)
  }
  iso_ids <- setdiff(node_ids, connected)
  if (length(iso_ids) > 0L) {
    lines <- c(lines, unname(lbl_map[iso_ids]))
  }
  writeLines(enc2utf8(lines), con = file, useBytes = TRUE)
  invisible(file)
}

# =============================================================================
# Wave 3 — Mission 2 Backlog #6 & #7 follow-up:
# Cytoscape GraphML / SIF exporters for Bulk WGCNA & SC Communication +
# shared safe Parquet writer (nanoparquet -> arrow fallback).
# =============================================================================

#' Write a data.frame to Parquet using nanoparquet (preferred) or arrow.
#'
#' @param df data.frame to serialize.
#' @param file destination `.parquet` path.
#' @return invisible `file`.
ts_write_parquet_safe <- function(df, file) {
  if (!is.data.frame(df)) {
    stop("ts_write_parquet_safe requires a data.frame.", call. = FALSE)
  }
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    nanoparquet::write_parquet(df, file)
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    arrow::write_parquet(df, file)
  } else {
    stop("Package 'nanoparquet' or 'arrow' is required for Parquet export.", call. = FALSE)
  }
  invisible(file)
}

.build_wgcna_graph_tables <- function(md, trait_cor = NULL, min_trait_abs_cor = 0.3) {
  if (is.null(md) || !is.list(md) || is.null(md$colors)) {
    stop("Valid WGCNA modules object with 'colors' is required.", call. = FALSE)
  }
  cols <- md$colors
  genes <- names(cols)
  if (is.null(genes) || length(genes) == 0L) {
    genes <- paste0("Gene_", seq_along(cols))
  }
  mods <- paste0("ME", as.character(cols))
  unique_mods <- unique(mods)

  gene_nodes <- data.frame(
    name  = as.character(genes),
    role  = rep("gene", length(genes)),
    color = as.character(cols),
    stringsAsFactors = FALSE
  )
  mod_nodes <- data.frame(
    name  = unique_mods,
    role  = rep("module", length(unique_mods)),
    color = sub("^ME", "", unique_mods),
    stringsAsFactors = FALSE
  )
  edges <- data.frame(
    from     = as.character(genes),
    to       = mods,
    relation = rep("belongs_to", length(genes)),
    weight   = rep(1.0, length(genes)),
    stringsAsFactors = FALSE
  )
  nodes <- rbind(gene_nodes, mod_nodes)

  if (!is.null(trait_cor) && is.list(trait_cor) && is.matrix(trait_cor$cor)) {
    cm <- trait_cor$cor
    r_nms <- rownames(cm)
    c_nms <- colnames(cm)
    if (!is.null(r_nms) && !is.null(c_nms)) {
      trait_nodes <- data.frame(
        name  = paste0("trait:", c_nms),
        role  = rep("trait", length(c_nms)),
        color = rep("#64748b", length(c_nms)),
        stringsAsFactors = FALSE
      )
      t_edges <- list()
      for (ri in seq_len(nrow(cm))) {
        for (ci in seq_len(ncol(cm))) {
          val <- cm[ri, ci]
          if (is.finite(val) && abs(val) >= min_trait_abs_cor) {
            mod_lbl <- r_nms[ri]
            if (!startsWith(mod_lbl, "ME")) mod_lbl <- paste0("ME", mod_lbl)
            t_edges[[length(t_edges) + 1L]] <- data.frame(
              from     = mod_lbl,
              to       = paste0("trait:", c_nms[ci]),
              relation = "correlated_with",
              weight   = as.numeric(val),
              stringsAsFactors = FALSE
            )
          }
        }
      }
      if (length(t_edges) > 0L) {
        te_df <- do.call(rbind, t_edges)
        missing_mods <- setdiff(unique(te_df$from), nodes$name)
        if (length(missing_mods) > 0L) {
          nodes <- rbind(
            nodes,
            data.frame(
              name = missing_mods,
              role = rep("module", length(missing_mods)),
              color = sub("^ME", "", missing_mods),
              stringsAsFactors = FALSE
            )
          )
        }
        nodes <- rbind(nodes, trait_nodes)
        edges <- rbind(edges, te_df)
      }
    }
  }
  nodes <- nodes[!duplicated(nodes$name), , drop = FALSE]
  list(nodes = nodes, edges = edges)
}

#' Export a WGCNA gene-module(-trait) network as Cytoscape GraphML.
write_wgcna_network_graphml <- function(md, file, trait_cor = NULL, min_trait_abs_cor = 0.3) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("igraph package is required for GraphML export", call. = FALSE)
  }
  gt <- .build_wgcna_graph_tables(md, trait_cor = trait_cor, min_trait_abs_cor = min_trait_abs_cor)
  g <- igraph::graph_from_data_frame(d = gt$edges, vertices = gt$nodes, directed = FALSE)
  igraph::write_graph(g, file = file, format = "graphml")
  invisible(file)
}

#' Export a WGCNA gene-module(-trait) network as Cytoscape SIF.
write_wgcna_network_sif <- function(md, file, trait_cor = NULL, min_trait_abs_cor = 0.3) {
  gt <- .build_wgcna_graph_tables(md, trait_cor = trait_cor, min_trait_abs_cor = min_trait_abs_cor)
  ed <- gt$edges
  lines <- if (nrow(ed) > 0L) {
    paste(ed$from, ed$relation, ed$to, sep = "\t")
  } else {
    character(0)
  }
  writeLines(enc2utf8(lines), con = file, useBytes = TRUE)
  invisible(file)
}

.normalize_sc_comm_edges <- function(df) {
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(data.frame(
      from = character(0), to = character(0), interaction = character(0),
      ligand = character(0), receptor = character(0), pathway = character(0),
      score = numeric(0), pval = numeric(0), stringsAsFactors = FALSE
    ))
  }
  req_cols <- c("source", "target")
  if (!all(req_cols %in% colnames(df))) {
    stop("SC communication table must contain 'source' and 'target' columns.", call. = FALSE)
  }
  lig <- if ("ligand" %in% colnames(df)) as.character(df$ligand) else rep("", nrow(df))
  rec <- if ("receptor" %in% colnames(df)) as.character(df$receptor) else rep("", nrow(df))
  pw  <- if ("pathway" %in% colnames(df)) as.character(df$pathway) else rep("", nrow(df))
  sc_col <- intersect(c("score", "prob", "value"), colnames(df))[1L]
  sc_val <- if (!is.na(sc_col)) suppressWarnings(as.numeric(df[[sc_col]])) else rep(NA_real_, nrow(df))
  pv_col <- intersect(c("pval", "p_value", "pvalue", "padj"), colnames(df))[1L]
  pv_val <- if (!is.na(pv_col)) suppressWarnings(as.numeric(df[[pv_col]])) else rep(NA_real_, nrow(df))
  inter <- ifelse(nzchar(lig) | nzchar(rec), paste0(lig, "_", rec), ifelse(nzchar(pw), pw, "interacts_with"))
  data.frame(
    from        = as.character(df$source),
    to          = as.character(df$target),
    interaction = inter,
    ligand      = lig,
    receptor    = rec,
    pathway     = pw,
    score       = sc_val,
    pval        = pv_val,
    stringsAsFactors = FALSE
  )
}

#' Export a canonical or filtered SC cell-cell communication table as directed GraphML.
write_sc_comm_graphml <- function(df, file) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("igraph package is required for GraphML export", call. = FALSE)
  }
  ed <- .normalize_sc_comm_edges(df)
  if (nrow(ed) == 0L) {
    g <- igraph::make_empty_graph(n = 0L, directed = TRUE)
  } else {
    node_nms <- sort(unique(c(ed$from, ed$to)))
    verts <- data.frame(name = node_nms, role = rep("cell_type", length(node_nms)), stringsAsFactors = FALSE)
    g <- igraph::graph_from_data_frame(d = ed, vertices = verts, directed = TRUE)
  }
  igraph::write_graph(g, file = file, format = "graphml")
  invisible(file)
}

#' Export a canonical or filtered SC cell-cell communication table as Cytoscape SIF.
write_sc_comm_sif <- function(df, file) {
  ed <- .normalize_sc_comm_edges(df)
  lines <- if (nrow(ed) > 0L) {
    paste(ed$from, ed$interaction, ed$to, sep = "\t")
  } else {
    character(0)
  }
  writeLines(enc2utf8(lines), con = file, useBytes = TRUE)
  invisible(file)
}

# ==============================================================================
# Wave 4 (Mission 2 Backlog #9): Cross-Omics Chord / Circos Helpers (circlize)
# ==============================================================================

.extract_gene_col <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(character(0))
  gcol <- intersect(c("gene", "symbol", "Gene", "gene_id", "feature"), colnames(df))[1L]
  g <- if (!is.na(gcol)) as.character(df[[gcol]]) else rownames(df)
  if (is.null(g)) return(character(0))
  unique(toupper(trimws(g[!is.na(g) & nzchar(trimws(g))])))
}

#' Build a symmetric cross-omics overlap matrix and link table for Chord plots.
#'
#' @param bulk_de Optional Bulk DE data.frame.
#' @param sc_markers Optional Single-Cell marker table or gene vector.
#' @param spatial_markers Optional Spatial marker table or gene vector.
#' @param padj_thresh Numeric adjusted p-value cutoff for Bulk DE.
#' @param lfc_thresh Numeric absolute log2FC cutoff for Bulk DE.
#' @return List with `matrix` (symmetric integer matrix), `links` (data.frame),
#'   and `sets` (named list of character gene vectors).
ts_cross_omics_chord_matrix <- function(bulk_de = NULL,
                                        sc_markers = NULL,
                                        spatial_markers = NULL,
                                        padj_thresh = 0.05,
                                        lfc_thresh = 0.5) {
  bulk_up <- character(0)
  bulk_down <- character(0)
  if (is.data.frame(bulk_de) && nrow(bulk_de) > 0L) {
    gcol <- intersect(c("gene", "symbol", "Gene", "gene_id"), colnames(bulk_de))[1L]
    genes <- if (!is.na(gcol)) as.character(bulk_de[[gcol]]) else rownames(bulk_de)
    lcol <- intersect(c("log2FoldChange", "logFC", "avg_log2FC"), colnames(bulk_de))[1L]
    pcol <- intersect(c("padj", "adj.P.Val", "FDR", "p_val_adj"), colnames(bulk_de))[1L]
    if (!is.null(genes) && !is.na(lcol)) {
      lfc <- suppressWarnings(as.numeric(bulk_de[[lcol]]))
      pv <- if (!is.na(pcol)) suppressWarnings(as.numeric(bulk_de[[pcol]])) else rep(0, nrow(bulk_de))
      ok_p <- is.na(pv) | pv < padj_thresh
      g_norm <- toupper(trimws(genes))
      bulk_up <- unique(g_norm[!is.na(g_norm) & nzchar(g_norm) & ok_p & !is.na(lfc) & lfc >= lfc_thresh])
      bulk_down <- unique(g_norm[!is.na(g_norm) & nzchar(g_norm) & ok_p & !is.na(lfc) & lfc <= -lfc_thresh])
    }
  }
  sc_genes <- if (is.character(sc_markers)) {
    unique(toupper(trimws(sc_markers[!is.na(sc_markers) & nzchar(trimws(sc_markers))])))
  } else {
    .extract_gene_col(sc_markers)
  }
  sp_genes <- if (is.character(spatial_markers)) {
    unique(toupper(trimws(spatial_markers[!is.na(spatial_markers) & nzchar(trimws(spatial_markers))])))
  } else {
    .extract_gene_col(spatial_markers)
  }

  sets <- list(
    Bulk_Up = bulk_up,
    Bulk_Down = bulk_down,
    SC_Markers = sc_genes,
    Spatial_Markers = sp_genes
  )
  nms <- names(sets)
  k <- length(nms)
  mat <- matrix(0L, nrow = k, ncol = k, dimnames = list(nms, nms))
  link_rows <- list()
  for (i in seq_len(k - 1L)) {
    for (j in seq(i + 1L, k)) {
      shared <- intersect(sets[[i]], sets[[j]])
      n_sh <- as.integer(length(shared))
      mat[i, j] <- n_sh
      mat[j, i] <- n_sh
      if (n_sh > 0L) {
        link_rows[[length(link_rows) + 1L]] <- data.frame(
          from = nms[i],
          to = nms[j],
          shared_genes = n_sh,
          genes_preview = paste(utils::head(sort(shared), 15L), collapse = ", "),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  links <- if (length(link_rows) > 0L) {
    do.call(rbind, link_rows)
  } else {
    data.frame(from = character(0), to = character(0), shared_genes = integer(0),
               genes_preview = character(0), stringsAsFactors = FALSE)
  }
  list(matrix = mat, links = links, sets = sets)
}

#' Render a cross-omics Chord / Circos overlap diagram via `circlize`.
#'
#' @param mat Square symmetric integer matrix from `ts_cross_omics_chord_matrix()`.
#' @param palette Optional character vector of sector colors.
ts_plot_cross_omics_chord <- function(mat, palette = NULL) {
  if (!is.matrix(mat) || nrow(mat) < 2L || sum(mat, na.rm = TRUE) == 0L) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No shared genes across Bulk / SC / Spatial sets.", cex = 1.05, col = "grey35")
    return(invisible(FALSE))
  }
  if (!requireNamespace("circlize", quietly = TRUE)) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "Package 'circlize' is not installed.", cex = 1.05, col = "grey35")
    return(invisible(FALSE))
  }
  default_cols <- c(
    Bulk_Up = "#D55E00",
    Bulk_Down = "#0072B2",
    SC_Markers = "#009E73",
    Spatial_Markers = "#CC79A7"
  )
  nms <- rownames(mat)
  grid_col <- if (!is.null(palette) && length(palette) >= length(nms)) {
    stats::setNames(palette[seq_along(nms)], nms)
  } else {
    stats::setNames(ifelse(nms %in% names(default_cols), default_cols[nms], "#64748B"), nms)
  }
  circlize::circos.clear()
  on.exit(circlize::circos.clear(), add = TRUE)
  circlize::chordDiagram(
    mat,
    grid.col = grid_col,
    transparency = 0.25,
    annotationTrack = c("name", "grid")
  )
  graphics::title("Cross-Omics Gene Overlap (Chord / Circos)", cex.main = 1.05)
  invisible(TRUE)
}

