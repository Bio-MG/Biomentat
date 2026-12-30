# ==============================================================================
# modules/session/mod_palette_pip.R
# Track 2b Slice 3 — Extracted from app.R server():
#   - PiP Global Palette, hex/gradient/roles editor, pack import & plot params
# ==============================================================================

palette_pip_ui <- function(i18n, .tr_plain) {
  div(
    id = "global_palette_pip",
    class = "card shadow-lg border-primary",
    style = "display:none; position:fixed; bottom:58px; right:18px; width:355px; max-height:78vh; overflow:hidden; z-index:1045;",
    if (exists("ts_cvd_svg_filter_defs", mode = "function")) ts_cvd_svg_filter_defs(),
    div(
      id = "global_palette_pip_header",
      class = "card-header bg-primary text-white d-flex justify-content-between align-items-center py-2 px-3",
      style = "cursor:move; user-select:none; position:sticky; top:0; z-index:5;",
      span(class = "small fw-bold", i18n$t("🎨 Palette de couleurs partagée")),
      div(
        class = "d-flex align-items-center gap-1",
        tags$button(
          type = "button",
          id = "pip_minimize_btn",
          class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
          style = "font-size:0.95rem;line-height:1;",
          title = "Réduire dans le dock",
          onclick = "if(window.__tsDock){window.__tsDock.minimize('global_palette_pip','ts_dock_pill_palette');}",
          "—"
        ),
        tags$button(
          type = "button",
          class = "btn btn-link text-white p-0 px-1 text-decoration-none fw-bold",
          style = "font-size:1.15rem;line-height:1;color:#ffffff !important;",
          `aria-label` = "Close",
          onclick = "document.getElementById('global_palette_pip').style.display='none'; var dp=document.getElementById('ts_dock_pill_palette'); if(dp){dp.classList.add('d-none');dp.classList.remove('d-inline-flex');}",
          "\u00d7"
        )
      )
    ),
    div(
      class = "card-body p-2",
      style = "max-height:calc(78vh - 38px); overflow-y:auto;",
      div(
        class = "nav nav-pills nav-fill gap-1 mb-2 small",
        role = "tablist",
        tags$button(type = "button", class = "nav-link active py-1 px-2 pip-tab-btn", `data-target` = "pip_tab_palettes", i18n$t("🎨 Palettes")),
        tags$button(type = "button", class = "nav-link py-1 px-2 pip-tab-btn", `data-target` = "pip_tab_import", i18n$t("📥 Importer")),
        tags$button(type = "button", class = "nav-link py-1 px-2 pip-tab-btn", `data-target` = "pip_tab_plots", i18n$t("⚙️ Plots"))
      ),
      div(
        id = "pip_tab_palettes",
        class = "pip-tab-pane",
        p(class = "small text-muted mb-2",
          i18n$t("Applique une palette cohérente aux graphiques Single-Cell (Visualisation, Gene Correlation, Annotation, Trajectoire, Pathways) et Bulk/Spatial.")),
        selectInput("global_palette_select", i18n$t("Palette active"),
                    choices = ts_palette_choices(.tr_plain, include_manual = TRUE),
                    selected = "default", width = "100%"),
        uiOutput("global_palette_swatches"),
        div(
          id = "pip_cvd_bar",
          class = "mt-2",
          div(
            class = "btn-group btn-group-sm w-100",
            role = "group",
            tags$button(type = "button", class = "btn btn-outline-secondary active py-0 px-1 pip-cvd-btn", `data-cvd` = "normal", style = "font-size:0.7rem;", "Normal"),
            tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "deutan", style = "font-size:0.7rem;", "Deutan"),
            tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "protan", style = "font-size:0.7rem;", "Protan"),
            tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "tritan", style = "font-size:0.7rem;", "Tritan"),
            tags$button(type = "button", class = "btn btn-outline-secondary py-0 px-1 pip-cvd-btn", `data-cvd` = "gray",   style = "font-size:0.7rem;", "Gray")
          ),
          div(id = "pip_cvd_warn", class = "text-warning mt-1", style = "font-size:0.72rem;display:none;")
        ),
        div(
          class = "d-flex gap-1 mt-2",
          actionButton("pip_reverse_btn", i18n$t("⇄ Inverser"), class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.75rem;"),
          actionButton("pip_shuffle_btn", i18n$t("🔀 Mélanger"), class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.75rem;"),
          tags$button(
            type = "button",
            id = "pip_copy_r_btn",
            class = "btn btn-outline-secondary btn-sm flex-fill py-0",
            style = "font-size:0.75rem;",
            onclick = "if(window.__tsCopyPaletteR){window.__tsCopyPaletteR(this);}",
            i18n$t("📋 Copier R")
          )
        ),
        div(
          id = "pip_custom_editor_box",
          class = "border rounded p-2 mt-2 bg-body-tertiary",
          div(
            class = "d-flex justify-content-between align-items-center mb-1",
            span(class = "small fw-bold", i18n$t("Couleurs personnalisées (hex)")),
            div(
              class = "btn-group btn-group-sm",
              actionButton("pip_add_color", "+", class = "btn btn-outline-secondary btn-xs"),
              actionButton("pip_rem_color", "-", class = "btn btn-outline-secondary btn-xs")
            )
          ),
          div(
            class = "text-center mb-2",
            tags$canvas(
              id = "pip_chroma_wheel",
              width = "120",
              height = "120",
              style = "border-radius:50%;cursor:crosshair;border:1px solid rgba(0,0,0,0.15);"
            ),
            div(class = "text-muted", style = "font-size:0.7rem;",
                i18n$t("Cliquez sur la roue pour ajouter une couleur"))
          ),
          uiOutput("pip_manual_hex_ui"),
          div(
            class = "mt-2 pt-2 border-top",
            span(class = "small fw-semibold d-block mb-1", i18n$t("Gradient continu (Bas → Milieu → Haut)")),
            uiOutput("pip_manual_grad_ui")
          ),
          div(
            class = "mt-2 pt-2 border-top",
            span(class = "small fw-semibold d-block mb-1", i18n$t("Couleurs sémantiques (+ / - / NS)")),
            uiOutput("pip_manual_roles_ui")
          ),
          div(
            class = "d-flex gap-1 mt-2 pt-2 border-top align-items-center",
            div(class = "flex-fill",
                textInput("pip_save_pal_name", NULL,
                          placeholder = .tr_plain("Nom de la palette..."), width = "100%")),
            actionButton("pip_save_pal_btn", "💾",
                         title = i18n$t("Sauvegarder cette palette"),
                         class = "btn btn-outline-primary btn-sm",
                         style = "height:31px;margin-bottom:15px;")
          )
        ),
        actionButton("apply_global_palette", i18n$t("Appliquer"), class = "btn-primary btn-sm w-100 mt-2")
      ),
      div(
        id = "pip_tab_import",
        class = "pip-tab-pane",
        style = "display:none;",
        radioButtons(
          "pip_import_mode", NULL,
          choices = stats::setNames(
            c("hex", "catalogue", "file", "image"),
            c(.tr_plain("Hex / R / Coolors / GitHub URL"),
              .tr_plain("Catalogue (RColorBrewer / HCL / paletteer)"),
              .tr_plain("Fichier (.json / .txt / .csv)"),
              .tr_plain("Image / Capture (Ctrl+V)"))
          ),
          selected = "hex"
        ),
        conditionalPanel(
          condition = "input.pip_import_mode == 'hex'",
          textAreaInput("pip_hex_input", NULL, rows = 3, width = "100%",
                        placeholder = '## [1] "#cd3122" "#f4c623" ... or https://coolors.co/... or https://github.com/...')
        ),
        conditionalPanel(
          condition = "input.pip_import_mode == 'catalogue'",
          selectInput("pip_catalogue_choice", NULL,
                      choices = ts_catalogue_palette_choices(.tr_plain),
                      width = "100%")
        ),
        conditionalPanel(
          condition = "input.pip_import_mode == 'file'",
          fileInput("pip_import_file", NULL, accept = c(".json", ".txt", ".csv", ".R"), width = "100%")
        ),
        conditionalPanel(
          condition = "input.pip_import_mode == 'image'",
          div(
            id = "pip_img_dropzone",
            tabindex = "0",
            class = "border border-dashed rounded p-2 text-center bg-body-tertiary mb-2",
            style = "cursor:pointer; font-size:0.78rem;",
            i18n$t("Collez une capture (Ctrl+V) ou choisissez une image"),
            tags$input(id = "pip_img_file", type = "file", accept = "image/*", class = "form-control form-control-sm mt-1")
          ),
          div(
            class = "d-flex align-items-center gap-2 mb-2 small",
            span("K :"),
            tags$input(id = "pip_img_k", type = "range", min = "4", max = "12", value = "7", class = "form-range flex-fill"),
            span(id = "pip_img_k_val", "7")
          ),
          div(id = "pip_img_preview_swatches", class = "d-flex flex-wrap gap-1 mb-2")
        ),
        textInput("pip_import_name", NULL, width = "100%",
                  placeholder = .tr_plain("Nom de la palette (optionnel)")),
        actionButton("pip_import_palette_btn", i18n$t("Importer & Appliquer"),
                     class = "btn-primary btn-sm w-100")
      ),
      div(
        id = "pip_tab_plots",
        class = "pip-tab-pane",
        style = "display:none;",
        div(
          class = "d-flex gap-1 mb-2",
          tags$button(type = "button", class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.72rem;",
                      onclick = "if(window.__tsPlotPreset){window.__tsPlotPreset('bw',9,'right');}", "Nature 9pt"),
          tags$button(type = "button", class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.72rem;",
                      onclick = "if(window.__tsPlotPreset){window.__tsPlotPreset('classic',11,'right');}", "Cell 11pt"),
          tags$button(type = "button", class = "btn btn-outline-secondary btn-sm flex-fill py-0", style = "font-size:0.72rem;",
                      onclick = "if(window.__tsPlotPreset){window.__tsPlotPreset('minimal',16,'bottom');}", "Slide 16pt")
        ),
        selectInput("global_plot_theme", i18n$t("Thème ggplot"),
                    choices = c("minimal", "classic", "bw", "light", "void"),
                    selected = "minimal", width = "100%"),
        sliderInput("global_plot_base_size", i18n$t("Taille police"),
                    min = 9, max = 18, value = 12, step = 1, width = "100%"),
        selectInput("global_plot_legend_pos", i18n$t("Position légende"),
                    choices = c("right", "bottom", "top", "none"),
                    selected = "right", width = "100%"),
        actionButton("apply_global_plot_params", i18n$t("Appliquer aux graphiques"),
                     class = "btn-primary btn-sm w-100 mt-1")
      ),
      tags$script(HTML("
        (function(){
          var pip = document.getElementById('global_palette_pip');
          if (!pip) return;
          pip.querySelectorAll('.pip-tab-btn').forEach(function(btn){
            btn.addEventListener('click', function(){
              pip.querySelectorAll('.pip-tab-btn').forEach(function(b){ b.classList.remove('active'); });
              pip.querySelectorAll('.pip-tab-pane').forEach(function(p){ p.style.display = 'none'; });
              btn.classList.add('active');
              var tgt = document.getElementById(btn.getAttribute('data-target'));
              if (tgt) tgt.style.display = 'block';
            });
          });
          window.__tsPopoutPalette = async function() {
            if (!('documentPictureInPicture' in window)) {
              alert('Document Picture-in-Picture requires Chrome/Edge 116+.');
              return;
            }
            try {
              var pipWin = await window.documentPictureInPicture.requestWindow({ width: 380, height: 560 });
              document.querySelectorAll('link[rel=\"stylesheet\"], style').forEach(function(node){
                pipWin.document.head.appendChild(node.cloneNode(true));
              });
              var parentNode = pip.parentNode;
              pip.style.position = 'static';
              pip.style.width = '100%';
              pip.style.maxHeight = 'none';
              pip.style.display = 'block';
              pipWin.document.body.style.margin = '0';
              pipWin.document.body.appendChild(pip);
              pipWin.addEventListener('pagehide', function(){
                pip.style.position = 'fixed';
                pip.style.bottom = '18px';
                pip.style.right = '18px';
                pip.style.width = '355px';
                pip.style.maxHeight = '82vh';
                if (parentNode) parentNode.appendChild(pip);
              });
            } catch(e) { console.warn('PiP popout failed:', e); }
          };
          window.__tsDock = {
            minimize: function(panelId, pillId) {
              var p = document.getElementById(panelId), dp = document.getElementById(pillId);
              if (p) p.style.display = 'none';
              if (dp) { dp.classList.remove('d-none'); dp.classList.add('d-inline-flex'); }
              try { localStorage.setItem('ts_dock_' + panelId, 'docked'); } catch(e){}
              if (window.__tsSyncDockDots) window.__tsSyncDockDots();
            },
            restore: function(panelId, pillId) {
              var p = document.getElementById(panelId), dp = document.getElementById(pillId);
              if (p) {
                p.style.display = 'block';
                var bd = p.querySelector('.card-body');
                if (bd) bd.style.display = 'block';
              }
              if (dp) { dp.classList.add('d-none'); dp.classList.remove('d-inline-flex'); }
              try { localStorage.setItem('ts_dock_' + panelId, 'open'); } catch(e){}
            },
            toggleShade: function(panelId) {
              var p = document.getElementById(panelId);
              if (!p) return;
              var bd = p.querySelector('.card-body');
              var btn = p.querySelector('.ts-shade-btn') || p.querySelector('#pip_shade_btn');
              if (!bd) return;
              var hidden = (bd.style.display === 'none');
              bd.style.display = hidden ? 'block' : 'none';
              if (btn) btn.textContent = hidden ? '▾' : '▸';
            }
          };
          window.__tsSyncDockDots = function() {
            var dots = document.getElementById('ts_dock_dots_palette');
            var sw = document.getElementById('global_palette_swatches');
            if (!dots || !sw) return;
            var spans = sw.querySelectorAll('span');
            dots.innerHTML = '';
            for (var i = 0; i < Math.min(5, spans.length); i++) {
              var c = spans[i].getAttribute('data-orig-bg') || spans[i].style.backgroundColor;
              var d = document.createElement('span');
              d.style.cssText = 'display:inline-block;width:8px;height:8px;border-radius:50%;border:1px solid rgba(255,255,255,0.65);background:' + c + ';';
              dots.appendChild(d);
            }
          };
          var _cvdMats = {
            normal: [1,0,0, 0,1,0, 0,0,1],
            deutan: [0.625,0.375,0, 0.70,0.30,0, 0,0.30,0.70],
            protan: [0.567,0.433,0, 0.558,0.442,0, 0,0.242,0.758],
            tritan: [0.95,0.05,0, 0,0.433,0.567, 0,0.475,0.525],
            gray:   [0.299,0.587,0.114, 0.299,0.587,0.114, 0.299,0.587,0.114]
          };
          function _parseRgb(s) {
            if (!s) return [128,128,128];
            if (s.charAt(0) === '#') {
              return [parseInt(s.slice(1,3),16), parseInt(s.slice(3,5),16), parseInt(s.slice(5,7),16)];
            }
            var m = s.match(/\\d+/g);
            return m ? [parseInt(m[0],10), parseInt(m[1],10), parseInt(m[2],10)] : [128,128,128];
          }
          window.__tsApplyCvd = function(mode) {
            var sw = document.getElementById('global_palette_swatches');
            var warn = document.getElementById('pip_cvd_warn');
            if (!sw) return;
            var m = _cvdMats[mode] || _cvdMats.normal;
            var spans = sw.querySelectorAll('span');
            var rgbs = [];
            spans.forEach(function(sp){
              var orig = sp.getAttribute('data-orig-bg');
              if (!orig) { orig = sp.style.backgroundColor || sp.getAttribute('title') || '#888888'; sp.setAttribute('data-orig-bg', orig); }
              var c = _parseRgb(orig);
              var r = Math.min(255, Math.max(0, Math.round(m[0]*c[0] + m[1]*c[1] + m[2]*c[2])));
              var g = Math.min(255, Math.max(0, Math.round(m[3]*c[0] + m[4]*c[1] + m[5]*c[2])));
              var b = Math.min(255, Math.max(0, Math.round(m[6]*c[0] + m[7]*c[1] + m[8]*c[2])));
              sp.style.backgroundColor = 'rgb(' + r + ',' + g + ',' + b + ')';
              rgbs.push([r,g,b]);
            });
            if (warn) {
              var minD = 999;
              for (var i = 0; i < rgbs.length; i++) {
                for (var j = i + 1; j < rgbs.length; j++) {
                  var dr = rgbs[i][0]-rgbs[j][0], dg = rgbs[i][1]-rgbs[j][1], db = rgbs[i][2]-rgbs[j][2];
                  var dist = Math.sqrt(dr*dr + dg*dg + db*db);
                  if (dist < minD) minD = dist;
                }
              }
              if (mode !== 'normal' && rgbs.length >= 2 && minD < 32) {
                warn.textContent = '⚠ Contraste faible sous ' + mode + ' (Δ=' + Math.round(minD) + ')';
                warn.style.display = 'block';
              } else {
                warn.style.display = 'none';
              }
            }
            // LIT-41: Live Machado-2009 linearRGB SVG <feColorMatrix> lens on all plots
            var filterVal = (mode && mode !== 'normal') ? 'url(#ts-cvd-' + mode + ')' : '';
            document.querySelectorAll('.shiny-plot-output, .plotly.html-widget, .girafe_container_std').forEach(function(el){
              el.style.filter = filterVal;
            });
          };
          pip.querySelectorAll('.pip-cvd-btn').forEach(function(btn){
            btn.addEventListener('click', function(){
              pip.querySelectorAll('.pip-cvd-btn').forEach(function(b){ b.classList.remove('active'); });
              btn.classList.add('active');
              window.__tsApplyCvd(btn.getAttribute('data-cvd'));
            });
          });
          window.__tsCopyPaletteR = function(btn) {
            var sw = document.getElementById('global_palette_swatches');
            if (!sw) return;
            var cols = Array.from(sw.querySelectorAll('span')).map(function(s){
              return '\"' + (s.getAttribute('title') || '#888888') + '\"';
            });
            var txt = 'c(' + cols.join(', ') + ')';
            if (navigator.clipboard && navigator.clipboard.writeText) {
              navigator.clipboard.writeText(txt).catch(function(){});
            }
            var old = btn.textContent;
            btn.textContent = '✓ Copié !';
            setTimeout(function(){ btn.textContent = old; }, 1400);
          };
          window.__tsPlotPreset = function(th, sz, leg) {
            if (window.Shiny && Shiny.setInputValue) {
              Shiny.setInputValue('global_plot_theme', th);
              Shiny.setInputValue('global_plot_base_size', sz);
              Shiny.setInputValue('global_plot_legend_pos', leg);
            }
            var thEl = document.getElementById('global_plot_theme'); if (thEl) thEl.value = th;
            var lgEl = document.getElementById('global_plot_legend_pos'); if (lgEl) lgEl.value = leg;
            setTimeout(function(){
              var applyBtn = document.getElementById('apply_global_plot_params');
              if (applyBtn) applyBtn.click();
            }, 80);
          };
          function _extractKMeans(imgEl, k) {
            var cvs = document.createElement('canvas');
            var w = 72, h = Math.max(1, Math.round(72 * (imgEl.height / Math.max(1, imgEl.width))));
            cvs.width = w; cvs.height = h;
            var ctx = cvs.getContext('2d');
            ctx.drawImage(imgEl, 0, 0, w, h);
            var data = ctx.getImageData(0, 0, w, h).data;
            var pts = [];
            for (var i = 0; i < data.length; i += 4) {
              if (data[i+3] < 128) continue;
              var r = data[i], g = data[i+1], b = data[i+2];
              if ((r > 242 && g > 242 && b > 242) || (r < 14 && g < 14 && b < 14)) continue;
              pts.push([r, g, b]);
            }
            if (!pts.length) return [];
            var cents = [], step = Math.max(1, Math.floor(pts.length / k));
            for (var c = 0; c < k; c++) cents.push(pts[(c * step) % pts.length].slice());
            for (var it = 0; it < 8; it++) {
              var sums = cents.map(function(){ return [0,0,0,0]; });
              for (var p = 0; p < pts.length; p++) {
                var best = 0, bd = 1e9;
                for (var c = 0; c < cents.length; c++) {
                  var dr = pts[p][0]-cents[c][0], dg = pts[p][1]-cents[c][1], db = pts[p][2]-cents[c][2];
                  var d = dr*dr + dg*dg + db*db;
                  if (d < bd) { bd = d; best = c; }
                }
                sums[best][0] += pts[p][0]; sums[best][1] += pts[p][1]; sums[best][2] += pts[p][2]; sums[best][3]++;
              }
              for (var c = 0; c < cents.length; c++) {
                if (sums[c][3] > 0) cents[c] = [sums[c][0]/sums[c][3], sums[c][1]/sums[c][3], sums[c][2]/sums[c][3]];
              }
            }
            return cents.map(function(c){
              return '#' + c.map(function(v){ return ('0' + Math.round(v).toString(16)).slice(-2); }).join('');
            });
          }
          var _lastImg = null;
          function _runImgExtract() {
            if (!_lastImg) return;
            var kEl = document.getElementById('pip_img_k');
            var k = kEl ? parseInt(kEl.value, 10) : 7;
            var hexes = _extractKMeans(_lastImg, k);
            var pv = document.getElementById('pip_img_preview_swatches');
            if (pv) {
              pv.innerHTML = hexes.map(function(h){
                return '<span title=\"'+h+'\" style=\"display:inline-block;width:20px;height:20px;border-radius:4px;border:1px solid rgba(0,0,0,0.2);background:'+h+';\"></span>';
              }).join('');
            }
            if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('pip_extracted_hex', hexes.join(','));
          }
          var imgFile = document.getElementById('pip_img_file');
          var imgK = document.getElementById('pip_img_k');
          var dropz = document.getElementById('pip_img_dropzone');
          if (imgK) imgK.addEventListener('input', function(){
            var kv = document.getElementById('pip_img_k_val'); if (kv) kv.textContent = imgK.value;
            _runImgExtract();
          });
          function _loadImgFile(f) {
            if (!f) return;
            var rd = new FileReader();
            rd.onload = function(ev){
              var im = new Image();
              im.onload = function(){ _lastImg = im; _runImgExtract(); };
              im.src = ev.target.result;
            };
            rd.readAsDataURL(f);
          }
          if (imgFile) imgFile.addEventListener('change', function(e){ _loadImgFile(e.target.files[0]); });
          if (dropz) dropz.addEventListener('paste', function(e){
            var items = (e.clipboardData || {}).items || [];
            for (var i = 0; i < items.length; i++) {
              if (items[i].type && items[i].type.indexOf('image') === 0) {
                _loadImgFile(items[i].getAsFile()); break;
              }
            }
          });
          var swObs = new MutationObserver(function(){
            var activeCvd = pip.querySelector('.pip-cvd-btn.active');
            if (activeCvd) window.__tsApplyCvd(activeCvd.getAttribute('data-cvd'));
            if (window.__tsSyncDockDots) window.__tsSyncDockDots();
          });
          var swEl = document.getElementById('global_palette_swatches');
          if (swEl) swObs.observe(swEl, { childList: true, subtree: true });
        })();
      "))
    ),
    tags$script(HTML("
      (function(){
        var el = document.getElementById('global_palette_pip');
        var hdr = document.getElementById('global_palette_pip_header');
        if (!el || !hdr) return;
        var dx = 0, dy = 0, sx = 0, sy = 0;
        hdr.onmousedown = function(e) {
          if (e.target.closest('button')) return;
          e.preventDefault();
          sx = e.clientX; sy = e.clientY;
          document.onmouseup = function() { document.onmouseup = null; document.onmousemove = null; };
          document.onmousemove = function(ev) {
            dx = sx - ev.clientX; dy = sy - ev.clientY;
            sx = ev.clientX; sy = ev.clientY;
            el.style.right = 'auto'; el.style.bottom = 'auto';
            el.style.top = Math.max(8, el.offsetTop - dy) + 'px';
            el.style.left = Math.max(8, el.offsetLeft - dx) + 'px';
          };
        };
        var cvs = document.getElementById('pip_chroma_wheel');
        if (cvs && cvs.getContext) {
          var ctx = cvs.getContext('2d');
          var r = cvs.width / 2;
          var cx = r, cy = r;
          var img = ctx.createImageData(cvs.width, cvs.height);
          for (var y = 0; y < cvs.height; y++) {
            for (var x = 0; x < cvs.width; x++) {
              var dx0 = x - cx, dy0 = y - cy;
              var dist = Math.sqrt(dx0*dx0 + dy0*dy0);
              var idx = (y * cvs.width + x) * 4;
              if (dist <= r) {
                var hue = (Math.atan2(dy0, dx0) * 180 / Math.PI + 360) % 360;
                var sat = dist / r;
                var c = sat, h6 = hue / 60, xval = c * (1 - Math.abs(h6 % 2 - 1));
                var r1=0, g1=0, b1=0;
                if (h6 < 1) { r1=c; g1=xval; }
                else if (h6 < 2) { r1=xval; g1=c; }
                else if (h6 < 3) { g1=c; b1=xval; }
                else if (h6 < 4) { g1=xval; b1=c; }
                else if (h6 < 5) { r1=xval; b1=c; }
                else { r1=c; b1=xval; }
                var m = 1 - c;
                img.data[idx] = Math.round((r1+m)*255);
                img.data[idx+1] = Math.round((g1+m)*255);
                img.data[idx+2] = Math.round((b1+m)*255);
                img.data[idx+3] = 255;
              }
            }
          }
          ctx.putImageData(img, 0, 0);
          cvs.addEventListener('click', function(ev) {
            var rect = cvs.getBoundingClientRect();
            var px = Math.floor(ev.clientX - rect.left);
            var py = Math.floor(ev.clientY - rect.top);
            var d = ctx.getImageData(px, py, 1, 1).data;
            if (d[3] === 0) return;
            var hex = '#' + [d[0], d[1], d[2]].map(function(v){
              var s = v.toString(16).toUpperCase();
              return s.length < 2 ? '0' + s : s;
            }).join('');
            if (window.Shiny) Shiny.setInputValue('pip_wheel_hex', hex, {priority: 'event'});
          });
        }
        if (window.Shiny && !window.__tsPipSyncReg) {
          window.__tsPipSyncReg = true;
          Shiny.addCustomMessageHandler('ts_pip_sync_inputs', function(msg) {
            if (!msg || !window.Shiny) return;
            var normHex = function(h) {
              if (!h || typeof h !== 'string') return h;
              return /^#[0-9A-Fa-f]{8}$/.test(h) ? h.slice(0, 7).toUpperCase() : h.toUpperCase();
            };
            if (Array.isArray(msg.hex)) {
              msg.hex.forEach(function(hx, idx) {
                var nh = normHex(hx);
                var hid = 'pip_hex_' + (idx + 1);
                var p = document.getElementById(hid + '_picker');
                var t = document.getElementById(hid);
                if (p) p.value = nh;
                if (t) t.value = nh;
                Shiny.setInputValue(hid, nh, {priority: 'event'});
              });
            }
            if (msg.grad) {
              ['low', 'mid', 'high'].forEach(function(k) {
                if (msg.grad[k]) {
                  var nh = normHex(msg.grad[k]);
                  var gid = 'pip_grad_' + k;
                  var p = document.getElementById(gid + '_picker');
                  var t = document.getElementById(gid + '_txt');
                  if (p) p.value = nh;
                  if (t) t.value = nh;
                  Shiny.setInputValue(gid, nh, {priority: 'event'});
                  var scId = 'sc-viz-sc_grad_' + k;
                  var el = document.getElementById(scId);
                  if (el) el.value = nh;
                  Shiny.setInputValue(scId, nh, {priority: 'event'});
                }
              });
            }
            if (msg.roles) {
              ['up', 'down', 'ns'].forEach(function(k) {
                if (msg.roles[k]) {
                  var nh = normHex(msg.roles[k]);
                  var rid = 'pip_role_' + k;
                  var p = document.getElementById(rid + '_picker');
                  var t = document.getElementById(rid + '_txt');
                  if (p) p.value = nh;
                  if (t) t.value = nh;
                  Shiny.setInputValue(rid, nh, {priority: 'event'});
                }
              });
            }
          });
        }
      })();
    "))
  )
}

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
