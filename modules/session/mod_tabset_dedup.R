# =============================================================================
# mod_tabset_dedup.R — Deduplicate colliding bslib/shiny tabsetid attributes
# =============================================================================
# bslib/shiny generates random 4-digit tabsetid integers (1000..9999) per tabset;
# with ~42 tabsets in app.R, birthday-paradox collisions occur ~9% of boots.
# This pure UI-tree pass rewrites duplicate data-tabsetid attributes and their
# matching href="#tab-<id>-*" / id="tab-<id>-*" pane links at startup.

.ts_deduplicate_tabset_ids <- function(ui_tag) {
  seen_ids <- character(0)
  pending_remap <- list()
  counter <- 10000L

  next_uid <- function() {
    repeat {
      counter <<- counter + 1L
      cand <- as.character(counter)
      if (!(cand %in% seen_ids)) return(cand)
    }
  }

  rewrite_hrefs <- function(node, old_id, new_id, is_root = TRUE) {
    if (inherits(node, "shiny.tag")) {
      if (!is_root && !is.null(node$attribs[["data-tabsetid"]])) {
        return(node)
      }
      if (identical(node$name, "a") && !is.null(node$attribs$href)) {
        pat <- paste0("^#tab-", old_id, "-")
        if (grepl(pat, node$attribs$href)) {
          node$attribs$href <- sub(pat, paste0("#tab-", new_id, "-"), node$attribs$href)
        }
      }
      if (length(node$children) > 0L) {
        node$children <- lapply(node$children, rewrite_hrefs,
                                old_id = old_id, new_id = new_id, is_root = FALSE)
      }
      return(node)
    }
    if (is.list(node)) {
      cl <- class(node)
      at <- attributes(node)
      res <- lapply(node, rewrite_hrefs, old_id = old_id, new_id = new_id, is_root = FALSE)
      attributes(res) <- at
      class(res) <- cl
      return(res)
    }
    node
  }

  rewrite_pane_ids <- function(children, old_id, new_id) {
    pat <- paste0("^tab-", old_id, "-")
    lapply(children, function(ch) {
      if (inherits(ch, "shiny.tag")) {
        cls <- ch$attribs$class %||% ""
        if (grepl("\\btab-pane\\b", cls) && !is.null(ch$attribs$id) && grepl(pat, ch$attribs$id)) {
          ch$attribs$id <- sub(pat, paste0("tab-", new_id, "-"), ch$attribs$id)
        }
        return(ch)
      }
      if (is.list(ch)) {
        cl <- class(ch)
        at <- attributes(ch)
        res <- rewrite_pane_ids(ch, old_id, new_id)
        attributes(res) <- at
        class(res) <- cl
        return(res)
      }
      ch
    })
  }

  walk <- function(node) {
    if (inherits(node, "shiny.tag")) {
      tid <- node$attribs[["data-tabsetid"]]
      if (!is.null(tid) && nzchar(as.character(tid)[1L])) {
        old_id <- as.character(tid)[1L]
        cls <- node$attribs$class %||% ""
        if (identical(node$name, "ul")) {
          if (grepl("\\bdropdown-menu\\b", cls)) {
            if (!(old_id %in% seen_ids)) seen_ids <<- c(seen_ids, old_id)
          } else if (old_id %in% seen_ids) {
            new_id <- next_uid()
            seen_ids <<- c(seen_ids, new_id)
            stk <- pending_remap[[old_id]] %||% character(0)
            pending_remap[[old_id]] <<- c(stk, new_id)
            node$attribs[["data-tabsetid"]] <- new_id
            node <- rewrite_hrefs(node, old_id, new_id, is_root = TRUE)
          } else {
            seen_ids <<- c(seen_ids, old_id)
            stk <- pending_remap[[old_id]] %||% character(0)
            pending_remap[[old_id]] <<- c(stk, NA_character_)
          }
        } else if (identical(node$name, "div") && grepl("\\btab-content\\b", cls)) {
          stk <- pending_remap[[old_id]]
          if (length(stk) > 0L) {
            new_id <- stk[[length(stk)]]
            pending_remap[[old_id]] <<- if (length(stk) == 1L) character(0) else stk[-length(stk)]
            if (!is.na(new_id)) {
              node$attribs[["data-tabsetid"]] <- new_id
              node$children <- rewrite_pane_ids(node$children, old_id, new_id)
            }
          }
        }
      }
      if (length(node$children) > 0L) {
        node$children <- lapply(node$children, walk)
      }
      return(node)
    }
    if (is.list(node)) {
      cl <- class(node)
      at <- attributes(node)
      res <- lapply(node, walk)
      attributes(res) <- at
      class(res) <- cl
      return(res)
    }
    node
  }

  walk(ui_tag)
}
