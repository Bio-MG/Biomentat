# =============================================================================
# scripts/bench_large_n_rendering.R
# =============================================================================
# Benchmark: ggplot2 + ggplotly + toWebGL vs direct plotly scattergl
# at N = 10,000, 50,000, and 100,000 synthetic cells (10 clusters, 2D UMAP).
#
# Usage:
#   Rscript scripts/bench_large_n_rendering.R
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(plotly)
  library(htmlwidgets)
})

N_VALUES <- c(10000L, 50000L, 100000L)
N_CLUSTERS <- 10L
SEED <- 42L

make_synthetic_umap <- function(n, n_clusters = 10L, seed = 42L) {
  set.seed(seed)
  cluster_idx <- sample.int(n_clusters, size = n, replace = TRUE)
  angles <- seq(0, 2 * pi, length.out = n_clusters + 1L)[seq_len(n_clusters)]
  centers_x <- 8 * cos(angles)
  centers_y <- 8 * sin(angles)

  data.frame(
    UMAP_1 = centers_x[cluster_idx] + stats::rnorm(n, mean = 0, sd = 1.2),
    UMAP_2 = centers_y[cluster_idx] + stats::rnorm(n, mean = 0, sd = 1.2),
    cluster = factor(sprintf("Cluster_%02d", cluster_idx),
                     levels = sprintf("Cluster_%02d", seq_len(n_clusters))),
    stringsAsFactors = FALSE
  )
}

extract_trace_info <- function(built_widget) {
  traces <- built_widget$x$data
  if (is.null(traces) || length(traces) == 0L) {
    return(list(
      n_traces = 0L,
      trace_types = "<none>",
      status = "fallback(<none>)"
    ))
  }
  types <- vapply(traces, function(tr) {
    tp <- tr$type
    if (is.null(tp) || !nzchar(as.character(tp))) "<missing>" else as.character(tp)
  }, character(1))
  uniq_types <- unique(types)
  types_str <- paste(uniq_types, collapse = ",")
  is_scattergl <- length(uniq_types) > 0L && all(uniq_types == "scattergl")
  list(
    n_traces = length(traces),
    trace_types = types_str,
    status = if (is_scattergl) "scattergl" else sprintf("fallback(%s)", types_str)
  )
}

measure_serialized_sizes <- function(built_widget, tmp_dir, tag) {
  json_str <- plotly::plotly_json(built_widget, jsonedit = FALSE)
  json_bytes <- nchar(as.character(json_str), type = "bytes")

  html_path <- file.path(tmp_dir, paste0(tag, ".html"))
  htmlwidgets::saveWidget(
    widget = built_widget,
    file = html_path,
    selfcontained = FALSE
  )
  html_bytes <- file.info(html_path)$size

  list(
    json_mb = json_bytes / (1024^2),
    html_mb = html_bytes / (1024^2)
  )
}

build_ggplotly_webgl <- function(df) {
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = UMAP_1, y = UMAP_2, color = cluster)
  ) +
    ggplot2::geom_point(size = 0.8, alpha = 0.7) +
    ggplot2::theme_minimal()

  w <- plotly::toWebGL(plotly::ggplotly(p))
  plotly::plotly_build(w)
}

build_direct_scattergl <- function(df) {
  w <- plotly::plot_ly(
    data = df,
    x = ~UMAP_1,
    y = ~UMAP_2,
    color = ~cluster,
    type = "scattergl",
    mode = "markers",
    marker = list(size = 3, opacity = 0.7)
  )
  plotly::plotly_build(w)
}

run_one_benchmark <- function(df, n, path_label, builder_fn, tmp_dir) {
  gc(FALSE)
  t_start <- proc.time()[["elapsed"]]
  built <- builder_fn(df)
  build_sec <- proc.time()[["elapsed"]] - t_start

  trace_info <- extract_trace_info(built)
  sizes <- measure_serialized_sizes(
    built_widget = built,
    tmp_dir = tmp_dir,
    tag = sprintf("%s_N%d", path_label, n)
  )

  data.frame(
    N = n,
    Path = path_label,
    Build_s = build_sec,
    JSON_MB = sizes$json_mb,
    HTML_MB = sizes$html_mb,
    Traces = trace_info$n_traces,
    Trace_Type = trace_info$status,
    stringsAsFactors = FALSE
  )
}

main <- function() {
  cat(sprintf(
    "== Large-N Rendering Benchmark (%s | plotly %s | ggplot2 %s | htmlwidgets %s) ==\n",
    R.version.string,
    as.character(utils::packageVersion("plotly")),
    as.character(utils::packageVersion("ggplot2")),
    as.character(utils::packageVersion("htmlwidgets"))
  ))

  tmp_dir <- tempfile("bench_large_n_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

  rows <- vector("list", length(N_VALUES) * 2L)
  idx <- 1L

  for (n in N_VALUES) {
    df <- make_synthetic_umap(n = n, n_clusters = N_CLUSTERS, seed = SEED)

    rows[[idx]] <- run_one_benchmark(
      df = df,
      n = n,
      path_label = "ggplot2+ggplotly+toWebGL",
      builder_fn = build_ggplotly_webgl,
      tmp_dir = tmp_dir
    )
    idx <- idx + 1L

    rows[[idx]] <- run_one_benchmark(
      df = df,
      n = n,
      path_label = "plotly_scattergl_direct",
      builder_fn = build_direct_scattergl,
      tmp_dir = tmp_dir
    )
    idx <- idx + 1L
  }

  results <- do.call(rbind, rows)

  cat("\nMeasured Results:\n")
  cat(sprintf(
    "%-8s | %-26s | %9s | %9s | %9s | %6s | %-12s\n",
    "N", "Path", "Build (s)", "JSON (MB)", "HTML (MB)", "Traces", "Trace Type"
  ))
  cat(strrep("-", 92), "\n")
  for (i in seq_len(nrow(results))) {
    r <- results[i, ]
    cat(sprintf(
      "%-8d | %-26s | %9.3f | %9.3f | %9.3f | %6d | %-12s\n",
      r$N, r$Path, r$Build_s, r$JSON_MB, r$HTML_MB, r$Traces, r$Trace_Type
    ))
  }
}

main()
