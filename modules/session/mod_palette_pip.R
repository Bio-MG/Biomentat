# ==============================================================================
# modules/session/mod_palette_pip.R
# Track 2b Slice 3 — Extracted from app.R server():
#   - PiP Global Palette, hex/gradient/roles editor, pack import & plot params
# ==============================================================================

register_palette_pip_server <- function(input, output, session, global_data,
                                        .tr, .tr_plain = .tr) {
  pip_manual_colors_rv <- reactiveVal(c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00"))
  pip_manual_grad_rv <- reactiveVal(list(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B"))
  pip_manual_roles_rv <- reactiveVal(c(up = "#D73027", down = "#4575B4", ns = "#BDC3C7"))

  .pip_collect_manual_hex <- function() {
    base <- pip_manual_colors_rv()
    vapply(seq_along(base), function(i) {
      v <- input[[paste0("pip_hex_", i)]]
      if (!is.null(v) && grepl("^#[0-9A-Fa-f]{6}$", v)) v else base[i]
    }, character(1))
  }

  .pip_collect_manual_grad <- function() {
    cur <- pip_manual_grad_rv()
    list(
      low  = input$pip_grad_low  %||% cur$low  %||% "#2166AC",
      mid  = input$pip_grad_mid  %||% cur$mid  %||% "#FFFFFF",
      high = input$pip_grad_high %||% cur$high %||% "#B2182B"
    )
  }

  .pip_collect_manual_roles <- function() {
    cur <- pip_manual_roles_rv()
    c(
      up   = input$pip_role_up   %||% cur[["up"]]   %||% "#D73027",
      down = input$pip_role_down %||% cur[["down"]] %||% "#4575B4",
      ns   = input$pip_role_ns   %||% cur[["ns"]]   %||% "#BDC3C7"
    )
  }

  .pip_sync_targets <- function(pal, manual_vec = NULL, manual_grad = NULL, manual_roles = NULL) {
    global_data$global_palette <- pal
    if (!is.null(global_data$sc_shared)) {
      state_set(global_data$sc_shared, "sc_palette", pal)
      if (!is.null(manual_vec))   state_set(global_data$sc_shared, "sc_manual_colors", manual_vec)
      if (!is.null(manual_grad))  state_set(global_data$sc_shared, "sc_manual_gradient", manual_grad)
      if (!is.null(manual_roles)) state_set(global_data$sc_shared, "sc_manual_volcano_colors", manual_roles)
    }
    if (!is.null(global_data$bulk_shared_rv)) {
      global_data$bulk_shared_rv$bulk_palette <- pal
      if (!is.null(manual_vec)) global_data$bulk_shared_rv$pca_manual_colors <- manual_vec
      if (!is.null(manual_roles)) {
        global_data$bulk_shared_rv$manual_role_colors <- c(
          Up = manual_roles[["up"]], Down = manual_roles[["down"]], NS = manual_roles[["ns"]]
        )
      }
    }
    if (!is.null(global_data$spatial_shared_rv)) {
      global_data$spatial_shared_rv$color_palette <- pal
      if (!is.null(manual_vec))  global_data$spatial_shared_rv$manual_discrete <- manual_vec
      if (!is.null(manual_grad)) global_data$spatial_shared_rv$manual_gradient <- manual_grad
      if (!is.null(manual_roles)) {
        global_data$spatial_shared_rv$manual_hotspot <- c(
          "Hotspot (chaud)" = manual_roles[["up"]],
          "Coldspot (froid)" = manual_roles[["down"]],
          "NS" = manual_roles[["ns"]]
        )
        global_data$spatial_shared_rv$manual_ripley <- c(
          "Agregation" = manual_roles[["up"]],
          "Dispersion" = manual_roles[["down"]],
          "NS" = manual_roles[["ns"]]
        )
      }
    }
  }

  .pip_apply_manual_state <- function(cols, grad = NULL, roles = NULL) {
    pip_manual_colors_rv(cols)
    global_data$global_manual_colors <- cols
    if (!is.null(grad))  pip_manual_grad_rv(grad)
    if (!is.null(roles)) pip_manual_roles_rv(roles)
    cur_grad  <- grad  %||% pip_manual_grad_rv()
    global_data$global_manual_gradient <- cur_grad
    cur_roles <- roles %||% pip_manual_roles_rv()
    updateSelectInput(session, "global_palette_select", selected = "manual")
    try(session$sendCustomMessage("ts_pip_sync_inputs", list(
      hex   = unname(as.list(cols)),
      grad  = cur_grad,
      roles = as.list(cur_roles)
    )), silent = TRUE)
    .pip_sync_targets("manual", manual_vec = cols, manual_grad = cur_grad, manual_roles = cur_roles)
  }

  observeEvent(input$pip_add_color, {
    cols <- pip_manual_colors_rv()
    if (length(cols) < 16L) {
      extra <- c("#CC79A7", "#FA8072", "#2A9D8F", "#3C5488", "#8491B4", "#7E6148")
      next_col <- extra[((length(cols)) %% length(extra)) + 1L]
      new_cols <- c(cols, next_col)
      pip_manual_colors_rv(new_cols)
      if (!identical(isolate(input$global_palette_select), "manual")) {
        .pip_apply_manual_state(new_cols)
      }
    }
  })

  observeEvent(input$pip_wheel_hex, {
    hx <- input$pip_wheel_hex
    if (is.null(hx) || !grepl("^#[0-9A-Fa-f]{6}$", hx)) return()
    cols <- pip_manual_colors_rv()
    if (length(cols) < 16L) {
      cols <- c(cols, hx)
    } else {
      cols[length(cols)] <- hx
    }
    pip_manual_colors_rv(cols)
    if (!identical(isolate(input$global_palette_select), "manual")) {
      .pip_apply_manual_state(cols)
    }
  })

  observeEvent(input$pip_rem_color, {
    cols <- pip_manual_colors_rv()
    if (length(cols) > 2L) {
      new_cols <- cols[-length(cols)]
      pip_manual_colors_rv(new_cols)
      if (!identical(isolate(input$global_palette_select), "manual")) {
        .pip_apply_manual_state(new_cols)
      }
    }
  })

  output$pip_manual_hex_ui <- renderUI({
    cols <- pip_manual_colors_rv()
    div(
      class = "d-flex flex-column gap-1",
      lapply(seq_along(cols), function(i) {
        cid <- paste0("pip_hex_", i)
        cur <- sub("^#([0-9A-Fa-f]{6})[0-9A-Fa-f]{2}$", "#\\1", toupper(as.character(cols[i])))
        js_sync <- sprintf(
          "var t=document.getElementById('%s'); if(t){t.value=this.value.toUpperCase();} Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});",
          cid, cid
        )
        js_txt_live <- sprintf(
          "var c=document.getElementById('%s_picker'); if(c && /^#[0-9A-Fa-f]{6}$/.test(this.value)){c.value=this.value; Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});}",
          cid, cid
        )
        js_txt_chg <- sprintf(
          "var c=document.getElementById('%s_picker'); if(c && /^#[0-9A-Fa-f]{6}$/.test(this.value)){c.value=this.value;} Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});",
          cid, cid
        )
        div(
          class = "d-flex align-items-center gap-1",
          tags$label(
            `for` = paste0(cid, "_picker"),
            class = "d-flex align-items-center mb-0",
            style = "flex:1 1 52%;min-width:60px;cursor:pointer;",
            title = "Click to pick color",
            tags$input(
              id = paste0(cid, "_picker"),
              type = "color",
              value = cur,
              title = "Click to pick color",
              style = "width:100%;height:26px;border:1px solid #ccc;border-radius:4px;padding:1px;cursor:pointer;",
              oninput = js_sync,
              onchange = js_sync
            )
          ),
          tags$input(
            id = cid,
            type = "text",
            class = "form-control form-control-sm",
            value = cur,
            style = "flex:1 1 48%;font-family:monospace;font-size:0.78rem;height:26px;",
            oninput = js_txt_live,
            onchange = js_txt_chg
          )
        )
      })
    )
  })

  output$global_palette_swatches <- renderUI({
    pal <- input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) {
      base <- pip_manual_colors_rv()
      vapply(seq_along(base), function(i) {
        v <- input[[paste0("pip_hex_", i)]]
        if (!is.null(v) && grepl("^#[0-9A-Fa-f]{6}$", v)) v else base[i]
      }, character(1))
    } else if (exists("sc_discrete_colors", mode = "function")) {
      sc_discrete_colors(seq_len(8L), palette = pal)
    } else {
      c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
    }
    div(
      class = "d-flex flex-wrap gap-2 mt-2 mb-1",
      lapply(cols, function(col) {
        span(style = sprintf("display:inline-block;width:24px;height:24px;border-radius:6px;border:1px solid rgba(0,0,0,0.15);background:%s;", col), title = col)
      })
    )
  })

  .pip_all_palette_choices <- function(pks = global_data$packs %||% list()) {
    base_ch <- ts_palette_choices(.tr_plain, include_manual = TRUE)
    if (exists("packs_palette_choices", mode = "function")) {
      pk <- packs_palette_choices(pks)
      if (length(pk) > 0L) {
        pk_select <- stats::setNames(names(pk), unname(pk))
        return(c(base_ch, pk_select))
      }
    }
    base_ch
  }

  observe({
    pks <- global_data$packs %||% list()
    ch <- .pip_all_palette_choices(pks)
    try(updateSelectInput(session, "global_palette_select",
                          choices = ch,
                          selected = isolate(input$global_palette_select) %||% "default"), silent = TRUE)
  })

  .pip_color_chip <- function(id, val, lbl, upper = TRUE) {
    val <- if (isTRUE(upper)) {
      sub("^#([0-9A-Fa-f]{6})[0-9A-Fa-f]{2}$", "#\\1", toupper(as.character(val)))
    } else {
      as.character(val)
    }
    pick_val <- if (isTRUE(upper)) "this.value.toUpperCase()" else "this.value"
    js_pick <- sprintf(
      "var t=document.getElementById('%s_txt'); if(t){t.value=%s;} Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});",
      id, pick_val, id
    )
    js_txt <- sprintf(
      "var c=document.getElementById('%s_picker'); if(c && /^#[0-9A-Fa-f]{6}$/.test(this.value)){c.value=this.value; Shiny.setInputValue('%s', this.value, {priority:'event'}); Shiny.setInputValue('pip_user_edited_color', Date.now(), {priority:'event'});}",
      id, id
    )
    div(
      class = "d-flex flex-column align-items-center gap-1",
      tags$label(
        `for` = paste0(id, "_picker"),
        class = "d-flex align-items-center gap-1 mb-0",
        style = "cursor:pointer;",
        tags$input(
          id = paste0(id, "_picker"),
          type = "color", value = val,
          style = "width:24px;height:20px;border:1px solid #ccc;border-radius:4px;padding:0;cursor:pointer;",
          oninput = js_pick,
          onchange = js_pick
        ),
        span(class = "small text-muted", style = "font-size:0.7rem;", lbl)
      ),
      tags$input(
        id = paste0(id, "_txt"),
        type = "text",
        class = "form-control form-control-sm",
        value = val,
        style = "width:66px;font-family:monospace;font-size:0.68rem;height:20px;padding:1px 3px;",
        oninput = js_txt,
        onchange = js_txt
      )
    )
  }

  output$pip_manual_grad_ui <- renderUI({
    gr  <- pip_manual_grad_rv()
    lo  <- gr$low  %||% "#2166AC"
    mid <- gr$mid  %||% "#FFFFFF"
    hi  <- gr$high %||% "#B2182B"
    div(
      class = "d-flex align-items-center justify-content-between gap-1",
      .pip_color_chip("pip_grad_low",  lo,  "Min", upper = TRUE),
      span(class = "small text-muted", "→"),
      .pip_color_chip("pip_grad_mid",  mid, "Mid", upper = TRUE),
      span(class = "small text-muted", "→"),
      .pip_color_chip("pip_grad_high", hi,  "Max", upper = TRUE)
    )
  })

  output$pip_manual_roles_ui <- renderUI({
    rl <- pip_manual_roles_rv()
    v_up <- rl[["up"]]   %||% "#D73027"
    v_dn <- rl[["down"]] %||% "#4575B4"
    v_ns <- rl[["ns"]]   %||% "#BDC3C7"
    div(
      class = "d-flex align-items-center justify-content-between gap-1",
      .pip_color_chip("pip_role_up",   v_up, "Up/+",   upper = FALSE),
      .pip_color_chip("pip_role_down", v_dn, "Down/-", upper = FALSE),
      .pip_color_chip("pip_role_ns",   v_ns, "NS",     upper = FALSE)
    )
  })

  # Pre-populate custom editor whenever a non-manual preset palette is selected
  observeEvent(input$global_palette_select, {
    pal <- input$global_palette_select %||% "default"
    if (identical(pal, "manual")) return()
    cols <- if (exists("sc_discrete_colors", mode = "function")) {
      unname(as.character(sc_discrete_colors(as.character(1:8), palette = pal, manual_colors = pip_manual_colors_rv())))
    } else {
      c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
    }
    ramp_cols <- if (exists(".ts_extra_palettes") && pal %in% names(.ts_extra_palettes)) {
      .ts_extra_palettes[[pal]]
    } else cols
    mid_idx <- max(1L, ceiling(length(ramp_cols) / 2L))
    grad <- list(low = ramp_cols[1L], mid = ramp_cols[mid_idx], high = ramp_cols[length(ramp_cols)])
    role_base <- if (exists("bulk_role_colors", mode = "function")) bulk_role_colors(pal) else c(Up = "#D73027", Down = "#4575B4", NS = "#BDC3C7")
    roles <- c(up = unname(role_base[["Up"]]), down = unname(role_base[["Down"]]), ns = unname(role_base[["NS"]]))
    pip_manual_colors_rv(cols)
    pip_manual_grad_rv(grad)
    pip_manual_roles_rv(roles)
    try(session$sendCustomMessage("ts_pip_sync_inputs", list(
      hex   = unname(as.list(cols)),
      grad  = grad,
      roles = as.list(roles)
    )), silent = TRUE)
  }, ignoreInit = FALSE)

  # Auto-switch to "manual" when any color is edited while a preset is active
  observeEvent(input$pip_user_edited_color, {
    pal <- isolate(input$global_palette_select %||% "default")
    cols <- .pip_collect_manual_hex()
    grad <- .pip_collect_manual_grad()
    roles <- .pip_collect_manual_roles()
    pip_manual_colors_rv(cols)
    pip_manual_grad_rv(grad)
    pip_manual_roles_rv(roles)
    global_data$global_manual_colors <- cols
    global_data$global_manual_gradient <- grad
    if (!identical(pal, "manual")) {
      updateSelectInput(session, "global_palette_select", selected = "manual")
    }
    .pip_sync_targets("manual", manual_vec = cols, manual_grad = grad, manual_roles = roles)
  }, ignoreInit = TRUE)

  observeEvent(input$pip_reverse_btn, {
    pal <- input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) .pip_collect_manual_hex() else {
      sc_discrete_colors(as.character(1:8), palette = pal, manual_colors = pip_manual_colors_rv())
    }
    rev_cols <- rev(unname(as.character(cols)))
    mid_idx <- max(1L, ceiling(length(rev_cols) / 2L))
    .pip_apply_manual_state(rev_cols, grad = list(low = rev_cols[1L], mid = rev_cols[mid_idx], high = rev_cols[length(rev_cols)]))
  })

  observeEvent(input$pip_shuffle_btn, {
    pal <- input$global_palette_select %||% "default"
    cols <- if (identical(pal, "manual")) .pip_collect_manual_hex() else {
      sc_discrete_colors(as.character(1:8), palette = pal, manual_colors = pip_manual_colors_rv())
    }
    shuf_cols <- sample(unname(as.character(cols)))
    .pip_apply_manual_state(shuf_cols)
  })

  observeEvent(input$pip_save_pal_btn, {
    cols <- .pip_collect_manual_hex()
    nm <- trimws(input$pip_save_pal_name %||% "")
    if (!nzchar(nm)) nm <- paste0("Custom_", format(Sys.time(), "%H%M%S"))
    m_path <- tryCatch(
      ts_save_palette_pack(
        pack_id = paste0("usr_", nm),
        name = nm,
        palettes = stats::setNames(list(cols), nm),
        attribution = "User Custom Palette",
        license = "CC0-1.0",
        source = "pip_studio"
      ),
      error = function(e) e
    )
    if (inherits(m_path, "error")) {
      showNotification(conditionMessage(m_path), type = "error", duration = 4)
      return(invisible())
    }
    rescanned <- ts_rescan_packs()
    if (!is.null(rescanned)) global_data$packs <- rescanned
    pack_slug <- basename(dirname(m_path))
    choice_id <- paste0(pack_slug, "::", nm)
    ch <- .pip_all_palette_choices(global_data$packs %||% list())
    try(updateSelectInput(session, "global_palette_select", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "sc-viz-sc_palette", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "bulk-filter-palette_choice", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "spatial-viz-color_palette", choices = ch, selected = choice_id), silent = TRUE)
    updateTextInput(session, "pip_save_pal_name", value = "")
    showNotification(sprintf(.tr("💾 Palette sauvegardée : %s"), nm), type = "message", duration = 3)
  })

  observeEvent(input$apply_global_palette, {
    pal <- input$global_palette_select %||% "default"
    manual_vec <- NULL
    manual_grad <- NULL
    manual_roles <- NULL
    if (identical(pal, "manual")) {
      manual_vec <- .pip_collect_manual_hex()
      pip_manual_colors_rv(manual_vec)
      global_data$global_manual_colors <- manual_vec
      manual_grad <- .pip_collect_manual_grad()
      pip_manual_grad_rv(manual_grad)
      global_data$global_manual_gradient <- manual_grad
      manual_roles <- .pip_collect_manual_roles()
      pip_manual_roles_rv(manual_roles)
      try(session$sendCustomMessage("ts_pip_sync_inputs", list(grad = manual_grad)), silent = TRUE)
    }
    .pip_sync_targets(pal, manual_vec = manual_vec, manual_grad = manual_grad, manual_roles = manual_roles)
    try(updateSelectInput(session, "sc-viz-sc_palette", selected = pal), silent = TRUE)
    try(updateSelectInput(session, "bulk-filter-palette_choice", selected = pal), silent = TRUE)
    try(updateSelectInput(session, "spatial-viz-color_palette", selected = pal), silent = TRUE)
    showNotification(sprintf(.tr("🎨 Palette appliquée : %s"), pal), type = "message", duration = 3)
  })

  observeEvent(input$apply_global_plot_params, {
    p_params <- list(
      active = TRUE,
      theme = input$global_plot_theme %||% "minimal",
      base_size = as.numeric(input$global_plot_base_size %||% 12),
      legend_pos = input$global_plot_legend_pos %||% "right"
    )
    global_data$plot_params <- p_params
    options(TS_GLOBAL_PLOT_PARAMS = p_params)
    showNotification(.tr("Paramètres graphiques appliqués."), type = "message", duration = 3)
  })


  observeEvent(input$pip_import_palette_btn, {
    mode <- input$pip_import_mode %||% "catalogue"
    custom_nm <- trimws(input$pip_import_name %||% "")
    res_obj <- tryCatch({
      if (identical(mode, "catalogue")) {
        spec <- input$pip_catalogue_choice %||% ""
        cat_res <- ts_resolve_catalogue_palette(spec, n = 8L)
        pal_nm <- if (nzchar(custom_nm)) custom_nm else cat_res$name
        pals <- stats::setNames(list(cat_res$hex), pal_nm)
        list(id = paste0("cat_", cat_res$name), name = pal_nm, palettes = pals,
             attribution = cat_res$attribution, license = cat_res$license, source = cat_res$source)
      } else if (identical(mode, "hex")) {
        pals <- ts_parse_hex_palette(input$pip_hex_input %||% "")
        if (nzchar(custom_nm) && length(pals) == 1L) names(pals) <- custom_nm
        pal_nm <- if (nzchar(custom_nm)) custom_nm else names(pals)[1L]
        list(id = paste0("ext_", pal_nm), name = pal_nm, palettes = pals,
             attribution = "External Hex / Coolors", license = "CC0-1.0", source = "user_input")
      } else if (identical(mode, "image")) {
        pals <- ts_parse_hex_palette(input$pip_extracted_hex %||% "")
        if (nzchar(custom_nm) && length(pals) == 1L) names(pals) <- custom_nm
        pal_nm <- if (nzchar(custom_nm)) custom_nm else "ImagePalette"
        names(pals) <- pal_nm
        list(id = paste0("img_", pal_nm), name = pal_nm, palettes = pals,
             attribution = "Extracted from Figure / Image", license = "CC0-1.0", source = "image_kmeans")
      } else {
        f <- input$pip_import_file
        if (is.null(f) || !file.exists(f$datapath)) {
          stop(errorCondition("Aucun fichier sélectionné.", class = "pathway_error"))
        }
        txt <- paste(readLines(f$datapath, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
        pals <- ts_parse_hex_palette(txt)
        if (nzchar(custom_nm) && length(pals) == 1L) names(pals) <- custom_nm
        pal_nm <- if (nzchar(custom_nm)) custom_nm else tools::file_path_sans_ext(f$name)
        list(id = paste0("file_", pal_nm), name = pal_nm, palettes = pals,
             attribution = paste("Imported file:", f$name), license = "CC0-1.0", source = f$name)
      }
    }, error = function(e) e)

    if (inherits(res_obj, "error")) {
      showNotification(conditionMessage(res_obj), type = "error", duration = 5)
      return(invisible())
    }

    m_path <- tryCatch(
      ts_save_palette_pack(
        pack_id = res_obj$id,
        name = res_obj$name,
        palettes = res_obj$palettes,
        attribution = res_obj$attribution,
        license = res_obj$license,
        source = res_obj$source
      ),
      error = function(e) e
    )
    if (inherits(m_path, "error")) {
      showNotification(conditionMessage(m_path), type = "error", duration = 5)
      return(invisible())
    }

    rescanned <- ts_rescan_packs()
    if (!is.null(rescanned)) {
      global_data$packs <- rescanned
    }
    pack_slug <- basename(dirname(m_path))
    choice_id <- paste0(pack_slug, "::", names(res_obj$palettes)[1L])
    ch <- .pip_all_palette_choices(global_data$packs %||% list())
    global_data$global_palette <- choice_id
    if (!is.null(global_data$sc_shared)) state_set(global_data$sc_shared, "sc_palette", choice_id)
    if (!is.null(global_data$bulk_shared_rv)) global_data$bulk_shared_rv$bulk_palette <- choice_id
    if (!is.null(global_data$spatial_shared_rv)) global_data$spatial_shared_rv$color_palette <- choice_id
    try(updateSelectInput(session, "global_palette_select", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "sc-viz-sc_palette", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "bulk-filter-palette_choice", choices = ch, selected = choice_id), silent = TRUE)
    try(updateSelectInput(session, "spatial-viz-color_palette", choices = ch, selected = choice_id), silent = TRUE)
    showNotification(sprintf(.tr("🎨 Palette importée et appliquée : %s"), choice_id), type = "message", duration = 4)
  })

  invisible(list(
    pip_manual_colors_rv = pip_manual_colors_rv,
    pip_manual_grad_rv   = pip_manual_grad_rv,
    pip_manual_roles_rv  = pip_manual_roles_rv
  ))
}
