test_that(".ts_deduplicate_tabset_ids resolves colliding tabsetid without breaking outer/inner links", {
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)
  app_lines <- readLines(file.path(root, "app.R"), encoding = "UTF-8", warn = FALSE)
  start_idx <- grep("^\\.ts_deduplicate_tabset_ids\\s*<-\\s*function", app_lines)[1]
  expect_false(is.na(start_idx))
  end_idx <- grep("^ui_static\\s*<-\\s*\\.ts_deduplicate_tabset_ids", app_lines)[1]
  expect_false(is.na(end_idx))

  env <- new.env(parent = globalenv())
  env$`%||%` <- function(x, y) if (is.null(x)) y else x
  eval(parse(text = app_lines[start_idx:(end_idx - 1L)]), envir = env)
  dedup <- env$.ts_deduplicate_tabset_ids
  expect_true(is.function(dedup))

  # Construct outer tabset (2764) with nested colliding tabset (2764) inside tab_sc
  inner_ul <- htmltools::tags$ul(
    class = "nav nav-tabs",
    `data-tabsetid` = "2764",
    htmltools::tags$li(htmltools::tags$a(href = "#tab-2764-3", `data-value` = "sc_sub_a", "Sub A")),
    htmltools::tags$li(htmltools::tags$a(href = "#tab-2764-4", `data-value` = "sc_sub_b", "Sub B"))
  )
  inner_content <- htmltools::tags$div(
    class = "tab-content",
    `data-tabsetid` = "2764",
    htmltools::tags$div(class = "tab-pane active", id = "tab-2764-3", `data-value` = "sc_sub_a", "SC A"),
    htmltools::tags$div(class = "tab-pane", id = "tab-2764-4", `data-value` = "sc_sub_b", "SC B")
  )
  outer_ul <- htmltools::tags$ul(
    class = "nav navbar-nav",
    `data-tabsetid` = "2764",
    htmltools::tags$li(htmltools::tags$a(href = "#tab-2764-3", `data-value` = "tab_sc", "SC")),
    htmltools::tags$li(htmltools::tags$a(href = "#tab-2764-4", `data-value` = "tab_bulk", "Bulk"))
  )
  outer_content <- htmltools::tags$div(
    class = "tab-content",
    `data-tabsetid` = "2764",
    htmltools::tags$div(
      class = "tab-pane active", id = "tab-2764-3", `data-value` = "tab_sc",
      inner_ul, inner_content
    ),
    htmltools::tags$div(
      class = "tab-pane", id = "tab-2764-4", `data-value` = "tab_bulk",
      "Bulk Content"
    )
  )
  mock_ui <- htmltools::tags$div(outer_ul, outer_content)

  fixed_ui <- dedup(mock_ui)
  html <- as.character(fixed_ui)

  # Zero duplicate tab-XXXX-N IDs
  ids <- regmatches(html, gregexpr('id="tab-[0-9]+-[0-9]+"', html))[[1]]
  expect_equal(length(ids), 4L)
  expect_equal(length(unique(ids)), 4L)

  # Outer tab_bulk link and pane still match #tab-2764-4
  expect_true(grepl('href="#tab-2764-4" data-value="tab_bulk"', html, fixed = TRUE))
  expect_true(grepl('id="tab-2764-4" data-value="tab_bulk"', html, fixed = TRUE))

  # Inner colliding tabset was remapped to 10001 and links/panes match
  expect_true(grepl('href="#tab-10001-3" data-value="sc_sub_a"', html, fixed = TRUE))
  expect_true(grepl('id="tab-10001-3" data-value="sc_sub_a"', html, fixed = TRUE))
  expect_true(grepl('href="#tab-10001-4" data-value="sc_sub_b"', html, fixed = TRUE))
  expect_true(grepl('id="tab-10001-4" data-value="sc_sub_b"', html, fixed = TRUE))
})
