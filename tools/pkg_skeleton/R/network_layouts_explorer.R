# ==============================================================================
# tools/pkg_skeleton/R/network_layouts_explorer.R
# OUT-4 #16 : Backbone / Stress / Hive Networks + Offline visNetwork HTML Explorer
# Uses tidygraph, ggraph, graphlayouts, visNetwork, igraph, htmlwidgets.
# Pure R (no Shiny calls, no set.seed()).
# ==============================================================================

#' Build an enriched `tidygraph::tbl_graph` with degree and community attributes.
#'
#' @param edges_df Data.frame of edges containing `from_col` and `to_col`.
#' @param nodes_df Optional node metadata data.frame.
#' @param from_col Source node column.
#' @param to_col Target node column.
#' @param weight_col Optional edge weight column.
#' @param min_degree Minimum node degree to retain (default 0L).
#' @return A `tbl_graph` object.
ts_network_build_tbl_graph <- function(edges_df,
                                       nodes_df = NULL,
                                       from_col = "from",
                                       to_col = "to",
                                       weight_col = NULL,
                                       min_degree = 0L) {
  if (!requireNamespace("tidygraph", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE)) {
    stop("tidygraph and igraph are required for ts_network_build_tbl_graph().", call. = FALSE)
  }
  if (!is.data.frame(edges_df) || nrow(edges_df) == 0L) {
    stop("edges_df must be a non-empty data.frame.", call. = FALSE)
  }
  if (!all(c(from_col, to_col) %in% names(edges_df))) {
    stop(sprintf("edges_df must contain '%s' and '%s'.", from_col, to_col), call. = FALSE)
  }

  edf <- data.frame(
    from = as.character(edges_df[[from_col]]),
    to   = as.character(edges_df[[to_col]]),
    stringsAsFactors = FALSE
  )
  if (!is.null(weight_col) && weight_col %in% names(edges_df)) {
    edf$weight <- suppressWarnings(as.numeric(edges_df[[weight_col]]))
  }
  edf <- edf[!is.na(edf$from) & !is.na(edf$to) & nzchar(edf$from) & nzchar(edf$to), , drop = FALSE]
  if (nrow(edf) == 0L) {
    stop("edges_df has no valid edges.", call. = FALSE)
  }

  ig <- igraph::graph_from_data_frame(edf, directed = FALSE, vertices = nodes_df)
  ig <- igraph::simplify(ig, remove.multiple = TRUE, remove.loops = TRUE)

  deg <- igraph::degree(ig)
  if (as.integer(min_degree) > 0L) {
    keep_v <- names(deg[deg >= as.integer(min_degree)])
    if (length(keep_v) > 0L) {
      ig <- igraph::induced_subgraph(ig, keep_v)
      deg <- igraph::degree(ig)
    }
  }

  comm <- tryCatch(
    as.character(igraph::membership(igraph::cluster_louvain(ig))),
    error = function(e) rep("1", igraph::vcount(ig))
  )
  igraph::V(ig)$degree <- as.integer(deg)
  igraph::V(ig)$community <- comm

  tidygraph::as_tbl_graph(ig)
}

#' Plot a network using `ggraph` in "stress", "backbone", or "hive" layout.
#'
#' @param g A `tbl_graph` from `ts_network_build_tbl_graph()`.
#' @param layout Layout choice: `"stress"`, `"backbone"`, or `"hive"`.
#' @param title Optional plot title.
#' @param top_label_n Number of highest-degree nodes to label (default 15L).
#' @return A `ggplot` object.
ts_network_plot_layout <- function(g,
                                   layout = c("stress", "backbone", "hive"),
                                   title = NULL,
                                   top_label_n = 15L) {
  if (!requireNamespace("ggraph", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE)) {
    stop("ggraph, ggplot2, and igraph are required for ts_network_plot_layout().", call. = FALSE)
  }
  lay <- match.arg(layout)
  n_v <- igraph::vcount(g)
  n_comm <- length(unique(igraph::V(g)$community))

  use_lay <- lay
  if (identical(lay, "backbone") && (n_v < 4L || !igraph::is_connected(g))) {
    use_lay <- "stress"
  }
  if (identical(lay, "hive") && n_comm < 2L) {
    use_lay <- "stress"
  }

  ttl <- title %||% sprintf("Network (%s layout, %d nodes)", use_lay, n_v)
  deg_vec <- igraph::V(g)$degree %||% igraph::degree(g)
  lbl_thr <- if (length(deg_vec) > top_label_n) {
    sort(deg_vec, decreasing = TRUE)[top_label_n]
  } else {
    min(deg_vec, na.rm = TRUE)
  }

  p <- tryCatch({
    if (identical(use_lay, "hive")) {
      ggraph::ggraph(g, layout = "hive", axis = community, sort.by = degree) +
        ggraph::geom_edge_hive(alpha = 0.35, colour = "#888888") +
        ggraph::geom_node_point(ggplot2::aes(colour = community, size = degree), alpha = 0.9)
    } else if (identical(use_lay, "backbone")) {
      ggraph::ggraph(g, layout = "backbone", keep = 0.4) +
        ggraph::geom_edge_link(alpha = 0.35, colour = "#888888") +
        ggraph::geom_node_point(ggplot2::aes(colour = community, size = degree), alpha = 0.9)
    } else {
      ggraph::ggraph(g, layout = "stress") +
        ggraph::geom_edge_link(alpha = 0.35, colour = "#888888") +
        ggraph::geom_node_point(ggplot2::aes(colour = community, size = degree), alpha = 0.9)
    }
  }, error = function(e) {
    ggraph::ggraph(g, layout = "fr") +
      ggraph::geom_edge_link(alpha = 0.35, colour = "#888888") +
      ggraph::geom_node_point(ggplot2::aes(colour = community, size = degree), alpha = 0.9)
  })

  p +
    ggraph::geom_node_text(
      ggplot2::aes(label = ifelse(degree >= lbl_thr, name, "")),
      repel = TRUE, size = 2.8, max.overlaps = 20L
    ) +
    ggplot2::labs(title = ttl, colour = "Community", size = "Degree") +
    ggraph::theme_graph(base_size = 10)
}

#' Create an interactive offline `visNetwork` widget from a `tbl_graph`.
#'
#' @param g A `tbl_graph` from `ts_network_build_tbl_graph()`.
#' @param height CSS height string (default `"560px"`).
#' @return A `visNetwork` htmlwidget object.
ts_network_visnetwork_widget <- function(g, height = "560px") {
  if (!requireNamespace("visNetwork", quietly = TRUE) ||
      !requireNamespace("igraph", quietly = TRUE)) {
    stop("visNetwork and igraph are required for ts_network_visnetwork_widget().", call. = FALSE)
  }
  ndf <- igraph::as_data_frame(g, what = "vertices")
  edf <- igraph::as_data_frame(g, what = "edges")

  nodes <- data.frame(
    id    = as.character(ndf$name),
    label = as.character(ndf$name),
    group = as.character(ndf$community %||% "1"),
    value = pmax(1, as.numeric(ndf$degree %||% 1)),
    title = sprintf("<b>%s</b><br>Community: %s<br>Degree: %s",
                    as.character(ndf$name),
                    as.character(ndf$community %||% "1"),
                    as.character(ndf$degree %||% 1)),
    stringsAsFactors = FALSE
  )
  edges <- data.frame(
    from = as.character(edf$from),
    to   = as.character(edf$to),
    stringsAsFactors = FALSE
  )

  visNetwork::visNetwork(nodes, edges, height = height, width = "100%") |>
    visNetwork::visOptions(highlightNearest = list(enabled = TRUE, degree = 1, hover = TRUE),
                           nodesIdSelection = TRUE) |>
    visNetwork::visPhysics(stabilization = TRUE) |>
    visNetwork::visInteraction(navigationButtons = TRUE)
}

#' Export a `visNetwork` widget to an offline HTML file.
#'
#' @param vis_widget Widget returned by `ts_network_visnetwork_widget()`.
#' @param file Output `.html` path.
#' @param selfcontained Logical; defaults to TRUE (falls back to FALSE only if pandoc absent).
#' @return Invisible list with `path`, `selfcontained`, `size_bytes`.
ts_export_visnetwork_html <- function(vis_widget, file, selfcontained = TRUE) {
  if (!requireNamespace("htmlwidgets", quietly = TRUE)) {
    stop("htmlwidgets is required for ts_export_visnetwork_html().", call. = FALSE)
  }
  sc <- isTRUE(selfcontained)
  if (sc && requireNamespace("rmarkdown", quietly = TRUE) && !isTRUE(rmarkdown::pandoc_available())) {
    sc <- FALSE
  }
  parent <- dirname(file)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out_abs <- normalizePath(file, mustWork = FALSE)

  htmlwidgets::saveWidget(vis_widget, file = out_abs, selfcontained = sc)

  invisible(list(
    path          = out_abs,
    selfcontained = sc,
    size_bytes    = as.numeric(file.info(out_abs)$size)
  ))
}
