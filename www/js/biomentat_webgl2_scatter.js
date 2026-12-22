// =============================================================================
// www/js/biomentat_webgl2_scatter.js — Track 3 (D2 + S1) 60 FPS WebGL2 Viewer
// =============================================================================
// Decodes BMNT binary Float32Array payloads (magic "BMNT", uint32 n, float32 x[n],
// float32 y[n], float32 val[n], float32 vmin, float32 vmax) and renders up to 1M+
// cells via WebGL2 gl.POINTS with wheel zoom, drag pan, double-click reset,
// theme-aware canvas, category isolation (u_highlightCat), O(1) spatial grid
// picking, and floating glassmorphic HUD (toolbar, interactive legend, inspector).
// =============================================================================
(function () {
  "use strict";

  const instances = new Map();
  const GRID_RES = 64;
  let cameraLinkEnabled = true;
  let syncingCamera = false;
  let keptViewSeq = 0;

  function broadcastCamera(sourceInst) {
    if (!cameraLinkEnabled || syncingCamera || !sourceInst) return;
    syncingCamera = true;
    try {
      instances.forEach(function (inst) {
        if (!inst || inst === sourceInst || !inst.canvas || !inst.canvas.isConnected) return;
        inst.centerX = sourceInst.centerX;
        inst.centerY = sourceInst.centerY;
        inst.zoom = sourceInst.zoom;
        if (typeof inst.updateInspector === "function") inst.updateInspector();
        if (typeof inst.draw === "function") requestAnimationFrame(inst.draw);
      });
    } finally {
      syncingCamera = false;
    }
  }

  function toggleLinkCameras() {
    cameraLinkEnabled = !cameraLinkEnabled;
    instances.forEach(function (inst) {
      if (inst && typeof inst.updateToolbar === "function") inst.updateToolbar();
    });
  }

  function decodeBase64ToBytes(b64) {
    const bin = window.atob(b64);
    const len = bin.length;
    const bytes = new Uint8Array(len);
    for (let i = 0; i < len; i++) bytes[i] = bin.charCodeAt(i);
    return bytes;
  }

  function parseBmntPayload(b64) {
    const bytes = decodeBase64ToBytes(b64);
    if (bytes.byteLength < 16) throw new Error("BMNT payload too short");
    const magic = String.fromCharCode(bytes[0], bytes[1], bytes[2], bytes[3]);
    if (magic !== "BMNT") throw new Error("Invalid BMNT magic: " + magic);
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const n = view.getUint32(4, true);
    const vmin = view.getFloat32(8, true);
    const vmax = view.getFloat32(12, true);
    const expected = 16 + n * 12;
    if (bytes.byteLength < expected) {
      throw new Error("BMNT length mismatch: expected " + expected + ", got " + bytes.byteLength);
    }
    const floats = new Float32Array(bytes.buffer, bytes.byteOffset + 16, n * 3);
    const x = floats.subarray(0, n);
    const y = floats.subarray(n, n * 2);
    const val = floats.subarray(n * 2, n * 3);
    return { n, vmin, vmax, x, y, val };
  }

  function isDarkMode() {
    try {
      const root = document.documentElement;
      const theme = (root.getAttribute("data-bs-theme") || (document.body && document.body.getAttribute("data-bs-theme")) || "").toLowerCase();
      if (theme === "dark") return true;
      if (theme === "light") return false;
      const bg = window.getComputedStyle(document.body || root).backgroundColor || "";
      const m = bg.match(/rgba?\((\d+),\s*(\d+),\s*(\d+)/);
      if (m) {
        const lum = 0.2126 * Number(m[1]) + 0.7152 * Number(m[2]) + 0.0722 * Number(m[3]);
        return lum < 128;
      }
    } catch (e) {}
    return false;
  }

  function escapeHtml(str) {
    return String(str == null ? "" : str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function buildSpatialGrid(x, y, n, xmin, xmax, ymin, ymax) {
    const head = new Int32Array(GRID_RES * GRID_RES);
    head.fill(-1);
    const next = new Int32Array(n);
    const dx = Math.max(xmax - xmin, 1e-6);
    const dy = Math.max(ymax - ymin, 1e-6);
    const invDx = (GRID_RES - 1) / dx;
    const invDy = (GRID_RES - 1) / dy;
    for (let i = 0; i < n; i++) {
      let cx = Math.floor((x[i] - xmin) * invDx);
      let cy = Math.floor((y[i] - ymin) * invDy);
      if (cx < 0) cx = 0; else if (cx >= GRID_RES) cx = GRID_RES - 1;
      if (cy < 0) cy = 0; else if (cy >= GRID_RES) cy = GRID_RES - 1;
      const bucket = cy * GRID_RES + cx;
      next[i] = head[bucket];
      head[bucket] = i;
    }
    return { head, next, xmin, xmax, ymin, ymax, invDx, invDy };
  }

  function pickNearestCell(state, clientX, clientY) {
    const grid = state.grid;
    const canvas = state.canvas;
    if (!grid || !canvas || state.n === 0) return -1;
    const rect = canvas.getBoundingClientRect();
    const w = rect.width || canvas.width || 1;
    const h = rect.height || canvas.height || 1;
    const px = clientX - rect.left;
    const py = clientY - rect.top;
    const scale = state.baseScale * state.zoom;
    const ndcX = (px / w) * 2.0 - 1.0;
    const ndcY = 1.0 - (py / h) * 2.0;
    const worldX = state.centerX + ndcX / scale;
    const worldY = state.centerY + ndcY / scale;
    const radiusPx = 10.0;
    const worldRadX = (radiusPx * 2.0) / (w * scale);
    const worldRadY = (radiusPx * 2.0) / (h * scale);

    let cxMin = Math.floor((worldX - worldRadX - grid.xmin) * grid.invDx);
    let cxMax = Math.floor((worldX + worldRadX - grid.xmin) * grid.invDx);
    let cyMin = Math.floor((worldY - worldRadY - grid.ymin) * grid.invDy);
    let cyMax = Math.floor((worldY + worldRadY - grid.ymin) * grid.invDy);
    if (cxMax < 0 || cxMin >= GRID_RES || cyMax < 0 || cyMin >= GRID_RES) return -1;
    cxMin = Math.max(0, cxMin);
    cxMax = Math.min(GRID_RES - 1, cxMax);
    cyMin = Math.max(0, cyMin);
    cyMax = Math.min(GRID_RES - 1, cyMax);

    const maxDist2 = radiusPx * radiusPx;
    let bestIdx = -1;
    let bestDist2 = maxDist2;
    const xArr = state.x;
    const yArr = state.y;

    for (let cy = cyMin; cy <= cyMax; cy++) {
      const rowOff = cy * GRID_RES;
      for (let cx = cxMin; cx <= cxMax; cx++) {
        let idx = grid.head[rowOff + cx];
        let guard = 0;
        while (idx !== -1 && guard < 4096) {
          const sx = ((xArr[idx] - state.centerX) * scale + 1.0) * 0.5 * w;
          const sy = (1.0 - (yArr[idx] - state.centerY) * scale) * 0.5 * h;
          const ddx = sx - px;
          const ddy = sy - py;
          const d2 = ddx * ddx + ddy * ddy;
          if (d2 < bestDist2) {
            bestDist2 = d2;
            bestIdx = idx;
          }
          idx = grid.next[idx];
          guard++;
        }
      }
    }
    return bestIdx;
  }

  function decodeCategoryIndex(state, val) {
    const k = state.paletteSize || 1;
    if (k <= 1) return 0;
    const span = Math.max(state.vmax - state.vmin, 1e-6);
    const norm = Math.max(0, Math.min(1, (val - state.vmin) / span));
    return Math.round(norm * Math.max(k - 1, 0));
  }

  function ensureHudStyles() {
    if (document.getElementById("bmnt-webgl2-hud-style")) return;
    const style = document.createElement("style");
    style.id = "bmnt-webgl2-hud-style";
    style.textContent = `
      .bmnt-hud-pill {
        position: absolute;
        z-index: 10;
        font-family: system-ui, -apple-system, "Segoe UI", Roboto, sans-serif;
        font-size: 11.5px;
        line-height: 1.35;
        backdrop-filter: blur(10px);
        -webkit-backdrop-filter: blur(10px);
        border-radius: 10px;
        border: 1px solid rgba(15, 23, 42, 0.12);
        background: rgba(255, 255, 255, 0.78);
        color: #1e293b;
        box-shadow: 0 4px 16px rgba(15, 23, 42, 0.08);
        transition: opacity 150ms ease, background 150ms ease;
      }
      .bmnt-hud-dark {
        border-color: rgba(255, 255, 255, 0.14);
        background: rgba(17, 19, 24, 0.80);
        color: #e2e8f0;
        box-shadow: 0 4px 18px rgba(0, 0, 0, 0.35);
      }
      .bmnt-hud-toolbar {
        top: 10px;
        left: 10px;
        right: 214px;
        padding: 4px 8px;
        display: flex;
        flex-wrap: wrap;
        align-items: center;
        gap: 4px 6px;
      }
      .bmnt-hud-btn {
        border: 1px solid rgba(100, 116, 139, 0.28);
        background: rgba(148, 163, 184, 0.12);
        color: inherit;
        border-radius: 6px;
        padding: 2px 7px;
        font-size: 11px;
        cursor: pointer;
        line-height: 1.3;
      }
      .bmnt-hud-btn:hover {
        background: rgba(59, 130, 246, 0.18);
        border-color: rgba(59, 130, 246, 0.45);
      }
      .bmnt-hud-btn.bmnt-active {
        background: rgba(59, 130, 246, 0.28);
        border-color: rgba(59, 130, 246, 0.65);
        font-weight: 600;
      }
      .bmnt-hud-legend {
        top: 10px;
        right: 10px;
        width: 196px;
        max-height: calc(100% - 24px);
        overflow-y: auto;
        padding: 8px 10px;
      }
      .bmnt-hud-legend-row {
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 6px;
        padding: 2px 4px;
        border-radius: 5px;
        cursor: pointer;
        font-size: 11px;
      }
      .bmnt-hud-legend-row:hover {
        background: rgba(59, 130, 246, 0.14);
      }
      .bmnt-hud-legend-row.bmnt-active {
        background: rgba(59, 130, 246, 0.22);
        font-weight: 600;
      }
      .bmnt-hud-legend-row.bmnt-dim {
        opacity: 0.42;
      }
      .bmnt-hud-swatch {
        width: 9px;
        height: 9px;
        border-radius: 50%;
        flex: 0 0 9px;
      }
      .bmnt-hud-inspector {
        bottom: 10px;
        left: 10px;
        padding: 5px 10px;
        max-width: 340px;
        pointer-events: auto;
      }
      .bmnt-hud-grad {
        height: 10px;
        border-radius: 4px;
        width: 100%;
        margin: 5px 0 3px 0;
        border: 1px solid rgba(100, 116, 139, 0.25);
      }
      .bmnt-multiview-tray {
        display: flex;
        flex-wrap: wrap;
        gap: 10px;
        margin-top: 8px;
      }
      .bmnt-mv-card {
        position: relative;
        flex: 1 1 280px;
        min-height: 240px;
        height: 260px;
        border-radius: 10px;
        overflow: hidden;
        border: 1px solid rgba(100, 116, 139, 0.25);
        background: rgba(15, 23, 42, 0.04);
      }
      .bmnt-mv-header {
        position: absolute;
        top: 6px;
        left: 6px;
        right: 6px;
        z-index: 12;
        display: flex;
        align-items: center;
        justify-content: space-between;
        padding: 2px 7px;
        font-size: 11px;
        border-radius: 7px;
        backdrop-filter: blur(8px);
        -webkit-backdrop-filter: blur(8px);
        background: rgba(255, 255, 255, 0.78);
        color: #1e293b;
        border: 1px solid rgba(15, 23, 42, 0.12);
      }
      .bmnt-hud-dark.bmnt-mv-header {
        background: rgba(17, 19, 24, 0.80);
        color: #e2e8f0;
        border-color: rgba(255, 255, 255, 0.14);
      }
    `;
    document.head.appendChild(style);
  }

  function compileShader(gl, type, src) {
    const sh = gl.createShader(type);
    gl.shaderSource(sh, src);
    gl.compileShader(sh);
    if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) {
      throw new Error(gl.getShaderInfoLog(sh) || "Shader compile error");
    }
    return sh;
  }

  function initWebGL2(canvas) {
    const gl = canvas.getContext("webgl2", { antialias: false, preserveDrawingBuffer: true });
    if (!gl) return null;

    const vsSrc = `#version 300 es
      in vec2 a_pos;
      in float a_val;
      in float a_selected;
      uniform vec2 u_center;
      uniform float u_scale;
      uniform float u_pointSize;
      uniform float u_vmin;
      uniform float u_vmax;
      out float v_norm;
      out float v_selected;
      void main() {
        vec2 p = (a_pos - u_center) * u_scale;
        gl_Position = vec4(p, 0.0, 1.0);
        gl_PointSize = u_pointSize;
        float span = max(u_vmax - u_vmin, 1e-6);
        v_norm = clamp((a_val - u_vmin) / span, 0.0, 1.0);
        v_selected = a_selected;
      }`;

    const fsSrc = `#version 300 es
      precision mediump float;
      in float v_norm;
      in float v_selected;
      uniform sampler2D u_paletteTex;
      uniform float u_hasPalette;
      uniform float u_isDiscrete;
      uniform float u_paletteSize;
      uniform float u_highlightCat;
      uniform float u_densityMode;
      out vec4 outColor;
      vec3 viridis(float t) {
        vec3 c0 = vec3(0.267, 0.005, 0.329);
        vec3 c1 = vec3(0.128, 0.566, 0.551);
        vec3 c2 = vec3(0.993, 0.906, 0.144);
        return (t < 0.5) ? mix(c0, c1, t * 2.0) : mix(c1, c2, (t - 0.5) * 2.0);
      }
      void main() {
        vec2 d = gl_PointCoord - vec2(0.5);
        float r2 = dot(d, d);
        if (r2 > 0.25) discard;
        vec3 col;
        float alpha = 0.85;
        if (u_hasPalette > 0.5 && u_paletteSize > 0.5) {
          float u = v_norm;
          if (u_isDiscrete > 0.5) {
            float idx = floor(v_norm * max(u_paletteSize - 1.0, 0.0) + 0.5);
            u = (idx + 0.5) / u_paletteSize;
            if (u_highlightCat >= 0.0 && abs(idx - u_highlightCat) > 0.25) {
              alpha = 0.10;
            }
          }
          col = texture(u_paletteTex, vec2(clamp(u, 0.0, 1.0), 0.5)).rgb;
        } else {
          col = viridis(v_norm);
        }
        if (u_densityMode > 0.5) {
          float g = exp(-r2 * 4.0);
          alpha = (alpha < 0.2) ? 0.06 * g : 0.36 * g;
        }
        alpha *= clamp(v_selected, 0.0, 1.0);
        outColor = vec4(col, alpha);
      }`;

    const prog = gl.createProgram();
    gl.attachShader(prog, compileShader(gl, gl.VERTEX_SHADER, vsSrc));
    gl.attachShader(prog, compileShader(gl, gl.FRAGMENT_SHADER, fsSrc));
    gl.linkProgram(prog);
    if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) {
      throw new Error(gl.getProgramInfoLog(prog) || "Program link error");
    }

    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);

    const posBuf = gl.createBuffer();
    const valBuf = gl.createBuffer();
    const selBuf = gl.createBuffer();
    const palTex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, palTex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array([68, 1, 84, 255]));

    const state = {
      gl, prog, posBuf, valBuf, selBuf, palTex, canvas,
      hasPalette: 0, isDiscrete: 0, paletteSize: 1,
      highlightCat: -1,
      densityMode: false,
      lassoMode: false,
      lassoOverlay: null,
      lassoPoly: [],
      lassoActive: false,
      selectedIndices: null,
      highlightPages: [],
      activePageId: null,
      nextPageNum: 1,
      overlay: null,
      flowOverlay: null,
      pagaVisible: false,
      flowVisible: false,
      flowParticles: [],
      flowRafId: null,
      reducedMotion: Boolean(window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches),
      isKeptView: false,
      n: 0, vmin: 0, vmax: 1,
      x: null, y: null, val: null, grid: null,
      colorLabel: "", categoryLabels: [], paletteColors: [],
      reductionName: "EMBEDDING", nTotalCells: 0,
      centerX: 0, centerY: 0, baseScale: 1, zoom: 1,
      initCenterX: 0, initCenterY: 0,
      legendOpen: true, pinnedIdx: -1, hoverIdx: -1,
      hud: null
    };

    function syncTheme() {
      const dark = isDarkMode();
      if (state.hud) {
        [state.hud.toolbar, state.hud.legend, state.hud.inspector, state.hud.pages].forEach(function (el) {
          if (!el) return;
          el.classList.toggle("bmnt-hud-dark", dark);
        });
      }
      return dark;
    }

    function pointInPoly(px, py, poly) {
      let inside = false;
      for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
        const xi = poly[i][0], yi = poly[i][1];
        const xj = poly[j][0], yj = poly[j][1];
        const intersect = ((yi > py) !== (yj > py)) &&
          (px < (xj - xi) * (py - yi) / ((yj - yi) || 1e-12) + xi);
        if (intersect) inside = !inside;
      }
      return inside;
    }

    function uploadSelectionMask(selectedIndices) {
      if (!state.n) return;
      const mask = new Float32Array(state.n);
      if (!selectedIndices || selectedIndices.length === 0) {
        mask.fill(1.0);
      } else {
        mask.fill(0.15);
        for (let i = 0; i < selectedIndices.length; i++) {
          const idx = selectedIndices[i];
          if (idx >= 0 && idx < state.n) mask[idx] = 1.0;
        }
      }
      gl.useProgram(prog);
      gl.bindBuffer(gl.ARRAY_BUFFER, selBuf);
      gl.bufferData(gl.ARRAY_BUFFER, mask, gl.DYNAMIC_DRAW);
      const selLoc = gl.getAttribLocation(prog, "a_selected");
      if (selLoc >= 0) {
        gl.enableVertexAttribArray(selLoc);
        gl.vertexAttribPointer(selLoc, 1, gl.FLOAT, false, 0, 0);
      }
    }

    function emitSelectionToShiny(indices, pageLabel) {
      if (window.Shiny && typeof window.Shiny.setInputValue === "function" && canvas.id) {
        const capped = (indices || []).slice(0, 50000);
        const indices1 = capped.map(function (idx) { return idx + 1; });
        window.Shiny.setInputValue(canvas.id + "_lasso_selection", {
          count: indices ? indices.length : 0,
          indices_1based: indices1,
          page: pageLabel || null
        }, { priority: "event" });
      }
    }

    function updateLassoOverlay() {
      const ov = state.lassoOverlay;
      if (!ov) return;
      const w = canvas.clientWidth || canvas.width || 640;
      const h = canvas.clientHeight || canvas.height || 480;
      if (ov.width !== w || ov.height !== h) {
        ov.width = w;
        ov.height = h;
      }
      const ctx = ov.getContext("2d");
      if (!ctx) return;
      ctx.clearRect(0, 0, ov.width, ov.height);
      if (state.lassoPoly.length >= 2) {
        ctx.save();
        ctx.beginPath();
        ctx.moveTo(state.lassoPoly[0][0], state.lassoPoly[0][1]);
        for (let i = 1; i < state.lassoPoly.length; i++) {
          ctx.lineTo(state.lassoPoly[i][0], state.lassoPoly[i][1]);
        }
        ctx.closePath();
        ctx.fillStyle = "rgba(59, 130, 246, 0.14)";
        ctx.strokeStyle = "rgba(59, 130, 246, 0.85)";
        ctx.lineWidth = 1.5;
        ctx.fill();
        ctx.stroke();
        ctx.restore();
      }
    }

    function updatePagesStrip() {
      if (!state.hud || !state.hud.pages) return;
      const hasSel = Array.isArray(state.selectedIndices) && state.selectedIndices.length > 0;
      const hasPages = state.highlightPages.length > 0;
      state.hud.pages.style.display = (hasSel || hasPages) ? "flex" : "none";
      if (!hasSel && !hasPages) return;
      let html = "";
      if (hasSel) {
        html += '<span style="opacity:0.8;font-weight:600;">Sel: ' + state.selectedIndices.length.toLocaleString() + '</span>';
        html += '<button type="button" class="bmnt-hud-btn" data-bmnt-save-page="1">Save Page</button>';
      }
      state.highlightPages.forEach(function (pg) {
        const cls = (state.activePageId === pg.id) ? "bmnt-hud-btn bmnt-active" : "bmnt-hud-btn";
        html += '<button type="button" class="' + cls + '" data-bmnt-page="' + escapeHtml(pg.id) + '">' + escapeHtml(pg.label) + '</button>';
      });
      html += '<button type="button" class="bmnt-hud-btn" data-bmnt-clear-sel="1">Clear</button>';
      state.hud.pages.innerHTML = html;
    }

    function updateInspector() {
      if (!state.hud || !state.hud.inspector) return;
      const idx = state.pinnedIdx >= 0 ? state.pinnedIdx : state.hoverIdx;
      const zoomStr = state.zoom.toFixed(1) + "x";
      if (idx < 0 || idx >= state.n || !state.x) {
        state.hud.inspector.innerHTML =
          '<span style="opacity:0.75;">Zoom ' + escapeHtml(zoomStr) + '</span>' +
          ' <span style="opacity:0.55;">· Hover or click a cell</span>';
        return;
      }
      const xv = state.x[idx];
      const yv = state.y[idx];
      const vv = state.val[idx];
      const labelTitle = state.colorLabel ? escapeHtml(state.colorLabel) + ": " : "";
      let valText;
      if (state.isDiscrete && state.categoryLabels && state.categoryLabels.length > 0) {
        const cat = decodeCategoryIndex(state, vv);
        valText = escapeHtml(state.categoryLabels[cat] != null ? state.categoryLabels[cat] : ("Cat " + cat));
      } else {
        valText = escapeHtml(Number(vv).toFixed(3));
      }
      const pinBadge = state.pinnedIdx >= 0
        ? ' <span style="background:rgba(59,130,246,0.22);padding:1px 5px;border-radius:4px;font-size:10px;font-weight:600;">PIN</span>' +
          ' <button type="button" class="bmnt-hud-btn" data-bmnt-unpin="1" style="margin-left:2px;padding:0 5px;">&times;</button>'
        : "";
      state.hud.inspector.innerHTML =
        '<b>#' + idx.toLocaleString() + '</b>' + pinBadge +
        ' <span style="opacity:0.75;">(' + xv.toFixed(2) + ', ' + yv.toFixed(2) + ')</span>' +
        ' · ' + labelTitle + '<b>' + valText + '</b>' +
        ' <span style="opacity:0.6;">(' + escapeHtml(zoomStr) + ')</span>';
    }

    function updateLegend() {
      if (!state.hud || !state.hud.legend) return;
      state.hud.legend.style.display = state.legendOpen ? "block" : "none";
      if (state.hud.toolbar) {
        state.hud.toolbar.style.right = state.legendOpen ? "214px" : "10px";
      }
      if (!state.legendOpen) return;

      const title = state.colorLabel ? escapeHtml(state.colorLabel) : "Value";
      let html = '<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:5px;gap:6px;">' +
        '<b style="font-size:11px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;">' + title + '</b>';
      if (state.isDiscrete && state.highlightCat >= 0) {
        html += '<button type="button" class="bmnt-hud-btn" data-bmnt-showall="1">Show all</button>';
      }
      html += '</div>';

      if (state.isDiscrete && state.paletteColors.length > 0 && state.val) {
        const k = state.paletteColors.length;
        const counts = new Int32Array(k);
        for (let i = 0; i < state.n; i++) {
          const ci = decodeCategoryIndex(state, state.val[i]);
          if (ci >= 0 && ci < k) counts[ci]++;
        }
        for (let i = 0; i < k; i++) {
          const lbl = state.categoryLabels[i] != null ? state.categoryLabels[i] : ("Cat " + i);
          const col = state.paletteColors[i] || "#888888";
          const cls = state.highlightCat >= 0
            ? (state.highlightCat === i ? "bmnt-hud-legend-row bmnt-active" : "bmnt-hud-legend-row bmnt-dim")
            : "bmnt-hud-legend-row";
          html += '<div class="' + cls + '" data-bmnt-cat="' + i + '">' +
            '<span style="display:flex;align-items:center;gap:6px;min-width:0;">' +
              '<span class="bmnt-hud-swatch" style="background:' + escapeHtml(col) + ';"></span>' +
              '<span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;">' + escapeHtml(lbl) + '</span>' +
            '</span>' +
            '<span style="opacity:0.65;font-variant-numeric:tabular-nums;">' + counts[i].toLocaleString() + '</span>' +
          '</div>';
        }
      } else {
        const cols = (state.paletteColors && state.paletteColors.length > 0)
          ? state.paletteColors
          : ["#440154", "#21908C", "#FDE725"];
        const grad = "linear-gradient(90deg, " + cols.join(", ") + ")";
        html += '<div class="bmnt-hud-grad" style="background:' + grad + ';"></div>' +
          '<div style="display:flex;justify-content:space-between;font-size:10.5px;opacity:0.78;font-variant-numeric:tabular-nums;">' +
            '<span>' + Number(state.vmin).toFixed(2) + '</span>' +
            '<span>' + Number(state.vmax).toFixed(2) + '</span>' +
          '</div>';
      }
      state.hud.legend.innerHTML = html;
    }

    function updateToolbar() {
      if (!state.hud || !state.hud.toolbar) return;
      const countText = state.nTotalCells && state.nTotalCells > state.n
        ? state.n.toLocaleString() + " / " + state.nTotalCells.toLocaleString()
        : state.n.toLocaleString();
      const hasPaga = Boolean(state.overlay && Array.isArray(state.overlay.paga_nodes) && state.overlay.paga_nodes.length > 0);
      const hasFlow = Boolean(state.overlay && state.overlay.velocity_vectors && Array.isArray(state.overlay.velocity_vectors.x) && state.overlay.velocity_vectors.x.length > 0);
      state.hud.toolbar.innerHTML =
        '<span style="font-weight:600;letter-spacing:0.01em;">' + escapeHtml(state.reductionName || "EMBEDDING") + '</span>' +
        '<span style="opacity:0.65;">· ' + escapeHtml(countText) + ' cells · WebGL2</span>' +
        '<button type="button" class="bmnt-hud-btn" data-bmnt-reset="1" title="Reset view (R)">Reset (R)</button>' +
        '<button type="button" class="bmnt-hud-btn" data-bmnt-legend="1" title="Toggle legend (L)">Legend (L)</button>' +
        '<button type="button" class="bmnt-hud-btn' + (state.densityMode ? ' bmnt-active' : '') + '" data-bmnt-density="1" title="Toggle density ink mode (D)">Density (D)</button>' +
        '<button type="button" class="bmnt-hud-btn' + (state.lassoMode ? ' bmnt-active' : '') + '" data-bmnt-lasso="1" title="Toggle lasso selection (S)">Lasso (S)</button>' +
        '<button type="button" class="bmnt-hud-btn" data-bmnt-keep-view="1" title="Keep live view side-by-side (K)">Keep (K)</button>' +
        '<button type="button" class="bmnt-hud-btn' + (cameraLinkEnabled ? ' bmnt-active' : '') + '" data-bmnt-link-cam="1" title="Link cameras across views (C)">Link (C)</button>' +
        (hasPaga ? '<button type="button" class="bmnt-hud-btn' + (state.pagaVisible ? ' bmnt-active' : '') + '" data-bmnt-paga="1" title="Toggle PAGA cluster graph overlay">PAGA</button>' : '') +
        (hasFlow ? '<button type="button" class="bmnt-hud-btn' + (state.flowVisible ? ' bmnt-active' : '') + '" data-bmnt-flow="1" title="Toggle RNA velocity flow overlay">Flow</button>' : '');
    }

    function ensureFlowParticles(vv, budget) {
      const nVec = vv.x.length;
      if (state.flowParticles.length === budget) return;
      state.flowParticles = [];
      for (let i = 0; i < budget; i++) {
        const idx = Math.floor((i / budget) * nVec) % nVec;
        state.flowParticles.push({
          idx: idx,
          t: (i * 0.6180339887) % 1.0,
          speed: 0.012 + (i % 7) * 0.0025
        });
      }
    }

    function drawFlowOverlay() {
      const fov = state.flowOverlay;
      if (!fov) return;
      const w = canvas.clientWidth || canvas.width || 640;
      const h = canvas.clientHeight || canvas.height || 480;
      if (fov.width !== w || fov.height !== h) {
        fov.width = w;
        fov.height = h;
      }
      const ctx = fov.getContext("2d");
      if (!ctx) return;
      ctx.clearRect(0, 0, fov.width, fov.height);
      if (!state.overlay || (!state.pagaVisible && !state.flowVisible)) {
        if (state.flowRafId) {
          cancelAnimationFrame(state.flowRafId);
          state.flowRafId = null;
        }
        return;
      }
      const dark = isDarkMode();
      const scale = state.baseScale * state.zoom;
      function toScreenX(wx) { return ((wx - state.centerX) * scale + 1.0) * 0.5 * w; }
      function toScreenY(wy) { return (1.0 - (wy - state.centerY) * scale) * 0.5 * h; }

      // RNA Velocity flow layer (Sync with LOD + prefers-reduced-motion fallback)
      if (state.flowVisible && state.overlay.velocity_vectors && state.overlay.velocity_vectors.x) {
        const vv = state.overlay.velocity_vectors;
        const nVec = vv.x.length;
        if (nVec > 0) {
          const syncLod = state.overlay.sync_with_lod !== false;
          const budget = syncLod
            ? Math.min(1500, Math.max(120, Math.round(nVec * Math.min(1, 0.35 * Math.sqrt(state.zoom)))))
            : Math.min(1500, nVec);
          ctx.save();
          if (state.reducedMotion) {
            // Static directional arrows when prefers-reduced-motion is active
            ctx.strokeStyle = dark ? "rgba(226,232,240,0.68)" : "rgba(15,23,42,0.62)";
            ctx.lineWidth = 1.1;
            const step = Math.max(1, Math.floor(nVec / budget));
            for (let i = 0; i < nVec; i += step) {
              const sx = toScreenX(vv.x[i]);
              const sy = toScreenY(vv.y[i]);
              const ex = toScreenX(vv.x[i] + vv.vx[i]);
              const ey = toScreenY(vv.y[i] + vv.vy[i]);
              if (sx < -20 || sx > w + 20 || sy < -20 || sy > h + 20) continue;
              const dx = ex - sx, dy = ey - sy;
              const len = Math.hypot(dx, dy);
              if (len < 1.5) continue;
              const maxLen = 22;
              const f = len > maxLen ? maxLen / len : 1;
              const tx = sx + dx * f, ty = sy + dy * f;
              ctx.beginPath();
              ctx.moveTo(sx, sy);
              ctx.lineTo(tx, ty);
              const ang = Math.atan2(ty - sy, tx - sx);
              ctx.lineTo(tx - 4 * Math.cos(ang - 0.5), ty - 4 * Math.sin(ang - 0.5));
              ctx.moveTo(tx, ty);
              ctx.lineTo(tx - 4 * Math.cos(ang + 0.5), ty - 4 * Math.sin(ang + 0.5));
              ctx.stroke();
            }
            if (state.flowRafId) {
              cancelAnimationFrame(state.flowRafId);
              state.flowRafId = null;
            }
          } else {
            ensureFlowParticles(vv, budget);
            ctx.lineWidth = 1.4;
            for (let i = 0; i < state.flowParticles.length; i++) {
              const p = state.flowParticles[i];
              p.t += p.speed;
              if (p.t >= 1.0) p.t = 0.0;
              const idx = p.idx;
              const t0 = Math.max(0, p.t - 0.22);
              const x0 = toScreenX(vv.x[idx] + vv.vx[idx] * t0);
              const y0 = toScreenY(vv.y[idx] + vv.vy[idx] * t0);
              const x1 = toScreenX(vv.x[idx] + vv.vx[idx] * p.t);
              const y1 = toScreenY(vv.y[idx] + vv.vy[idx] * p.t);
              if (x1 < -20 || x1 > w + 20 || y1 < -20 || y1 > h + 20) continue;
              const fade = Math.sin(p.t * Math.PI);
              ctx.strokeStyle = dark
                ? "rgba(96, 165, 250, " + (0.75 * fade).toFixed(2) + ")"
                : "rgba(37, 99, 235, " + (0.68 * fade).toFixed(2) + ")";
              ctx.beginPath();
              ctx.moveTo(x0, y0);
              ctx.lineTo(x1, y1);
              ctx.stroke();
            }
            if (state.flowVisible && !state.reducedMotion && canvas.offsetParent !== null) {
              if (!state.flowRafId) {
                state.flowRafId = requestAnimationFrame(function () {
                  state.flowRafId = null;
                  drawFlowOverlay();
                });
              }
            }
          }
          ctx.restore();
        }
      }

      // PAGA cluster graph overlay
      if (state.pagaVisible && Array.isArray(state.overlay.paga_nodes) && state.overlay.paga_nodes.length > 0) {
        const nodes = state.overlay.paga_nodes;
        const edges = Array.isArray(state.overlay.paga_edges) ? state.overlay.paga_edges : [];
        const nodeById = new Map();
        nodes.forEach(function (nd) { nodeById.set(nd.id, nd); });

        ctx.save();
        edges.forEach(function (ed) {
          const a = nodeById.get(ed.source);
          const b = nodeById.get(ed.target);
          if (!a || !b) return;
          const wt = Math.max(0.05, Math.min(1, Number(ed.weight) || 0.1));
          ctx.strokeStyle = dark ? "rgba(226,232,240," + (0.25 + wt * 0.55).toFixed(2) + ")" : "rgba(15,23,42," + (0.22 + wt * 0.55).toFixed(2) + ")";
          ctx.lineWidth = 1.0 + wt * 3.5;
          ctx.beginPath();
          ctx.moveTo(toScreenX(a.x), toScreenY(a.y));
          ctx.lineTo(toScreenX(b.x), toScreenY(b.y));
          ctx.stroke();
        });

        ctx.font = "600 11px system-ui, -apple-system, sans-serif";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        nodes.forEach(function (nd) {
          const sx = toScreenX(nd.x);
          const sy = toScreenY(nd.y);
          const rad = Math.max(5, Math.min(16, 3.5 + Math.sqrt(Math.max(1, nd.n || 1)) * 0.35));
          ctx.beginPath();
          ctx.arc(sx, sy, rad, 0, Math.PI * 2);
          ctx.fillStyle = dark ? "rgba(59,130,246,0.85)" : "rgba(37,99,235,0.85)";
          ctx.fill();
          ctx.lineWidth = 1.5;
          ctx.strokeStyle = dark ? "#0f172a" : "#ffffff";
          ctx.stroke();
          const label = String(nd.label || nd.id);
          ctx.lineWidth = 3;
          ctx.strokeStyle = dark ? "rgba(15,23,42,0.88)" : "rgba(255,255,255,0.92)";
          ctx.strokeText(label, sx, sy - rad - 8);
          ctx.fillStyle = dark ? "#f8fafc" : "#0f172a";
          ctx.fillText(label, sx, sy - rad - 8);
        });
        ctx.restore();
      }
    }

    function keepCurrentView() {
      if (!state.x || !state.y || !state.val || state.n === 0 || state.isKeptView) return;
      const parent = canvas.parentElement;
      if (!parent || !parent.parentElement) return;
      let tray = parent.parentElement.querySelector(".bmnt-multiview-tray");
      if (!tray) {
        tray = document.createElement("div");
        tray.className = "bmnt-multiview-tray";
        parent.parentElement.insertBefore(tray, parent.nextSibling);
      }
      // Cap at 2 kept views
      const existing = tray.querySelectorAll(".bmnt-mv-card");
      if (existing.length >= 2) {
        const oldest = existing[0];
        const oldKey = oldest.getAttribute("data-bmnt-mv-key");
        if (oldKey) instances.delete(oldKey);
        oldest.remove();
      }
      keptViewSeq += 1;
      const mvKey = "bmnt_kept_view_" + keptViewSeq;
      const card = document.createElement("div");
      card.className = "bmnt-mv-card";
      card.setAttribute("data-bmnt-mv-key", mvKey);
      const header = document.createElement("div");
      header.className = "bmnt-mv-header" + (isDarkMode() ? " bmnt-hud-dark" : "");
      header.innerHTML =
        '<span><b>' + escapeHtml(state.reductionName || "VIEW") + '</b> · ' + escapeHtml(state.colorLabel || "Value") + '</span>' +
        '<button type="button" class="bmnt-hud-btn" data-bmnt-mv-close="1" title="Close kept view">&times;</button>';
      const cloneCanvas = document.createElement("canvas");
      cloneCanvas.id = mvKey;
      cloneCanvas.style.cssText = "width:100%;height:100%;display:block;cursor:grab;";
      card.appendChild(header);
      card.appendChild(cloneCanvas);
      tray.appendChild(card);

      header.addEventListener("click", function (e) {
        if (e.target && e.target.closest("[data-bmnt-mv-close]")) {
          instances.delete(mvKey);
          card.remove();
          if (tray.querySelectorAll(".bmnt-mv-card").length === 0) {
            tray.remove();
          }
        }
      });

      const clone = initWebGL2(cloneCanvas);
      if (!clone) {
        card.remove();
        return;
      }
      clone.isKeptView = true;
      const { gl: cgl, prog: cprog, posBuf: cpos, valBuf: cval } = clone;
      const inter = new Float32Array(state.n * 2);
      for (let i = 0; i < state.n; i++) {
        inter[i * 2] = state.x[i];
        inter[i * 2 + 1] = state.y[i];
      }
      cgl.useProgram(cprog);
      cgl.bindBuffer(cgl.ARRAY_BUFFER, cpos);
      cgl.bufferData(cgl.ARRAY_BUFFER, inter, cgl.STATIC_DRAW);
      const posLoc = cgl.getAttribLocation(cprog, "a_pos");
      cgl.enableVertexAttribArray(posLoc);
      cgl.vertexAttribPointer(posLoc, 2, cgl.FLOAT, false, 0, 0);

      cgl.bindBuffer(cgl.ARRAY_BUFFER, cval);
      cgl.bufferData(cgl.ARRAY_BUFFER, new Float32Array(state.val), cgl.STATIC_DRAW);
      const valLoc = cgl.getAttribLocation(cprog, "a_val");
      cgl.enableVertexAttribArray(valLoc);
      cgl.vertexAttribPointer(valLoc, 1, cgl.FLOAT, false, 0, 0);

      clone.n = state.n;
      clone.uploadSelectionMask(null);
      if (state.hasPalette && state.paletteColors.length > 0) {
        const k = state.paletteColors.length;
        const rgba = new Uint8Array(k * 4);
        for (let i = 0; i < k; i++) {
          const hex = String(state.paletteColors[i] || "#888888").replace("#", "");
          rgba[i * 4] = parseInt(hex.slice(0, 2), 16) || 0;
          rgba[i * 4 + 1] = parseInt(hex.slice(2, 4), 16) || 0;
          rgba[i * 4 + 2] = parseInt(hex.slice(4, 6), 16) || 0;
          rgba[i * 4 + 3] = 255;
        }
        cgl.bindTexture(cgl.TEXTURE_2D, clone.palTex);
        const filt = state.isDiscrete ? cgl.NEAREST : cgl.LINEAR;
        cgl.texParameteri(cgl.TEXTURE_2D, cgl.TEXTURE_MIN_FILTER, filt);
        cgl.texParameteri(cgl.TEXTURE_2D, cgl.TEXTURE_MAG_FILTER, filt);
        cgl.texImage2D(cgl.TEXTURE_2D, 0, cgl.RGBA, k, 1, 0, cgl.RGBA, cgl.UNSIGNED_BYTE, rgba);
        clone.hasPalette = 1;
        clone.isDiscrete = state.isDiscrete;
        clone.paletteSize = k;
        clone.paletteColors = state.paletteColors.slice();
      }
      clone.vmin = state.vmin;
      clone.vmax = state.vmax;
      clone.x = new Float32Array(state.x);
      clone.y = new Float32Array(state.y);
      clone.val = new Float32Array(state.val);
      clone.colorLabel = state.colorLabel;
      clone.categoryLabels = state.categoryLabels.slice();
      clone.reductionName = state.reductionName;
      clone.initCenterX = state.initCenterX;
      clone.initCenterY = state.initCenterY;
      clone.centerX = state.centerX;
      clone.centerY = state.centerY;
      clone.baseScale = state.baseScale;
      clone.zoom = state.zoom;
      clone.densityMode = state.densityMode;
      instances.set(mvKey, clone);
      clone.draw();
    }

    function ensureHud() {
      const parent = canvas.parentElement;
      if (!parent) return;
      ensureHudStyles();
      let toolbar = parent.querySelector('[data-bmnt-hud="toolbar"]');
      let legend = parent.querySelector('[data-bmnt-hud="legend"]');
      let inspector = parent.querySelector('[data-bmnt-hud="inspector"]');
      let pages = parent.querySelector('[data-bmnt-hud="pages"]');
      let overlay = parent.querySelector('[data-bmnt-lasso-overlay="1"]');
      if (!overlay) {
        overlay = document.createElement("canvas");
        overlay.setAttribute("data-bmnt-lasso-overlay", "1");
        overlay.style.cssText = "position:absolute;inset:0;width:100%;height:100%;pointer-events:none;z-index:8;";
        parent.appendChild(overlay);
      }
      state.lassoOverlay = overlay;
      let flowOverlay = parent.querySelector('[data-bmnt-flow-overlay="1"]');
      if (!flowOverlay) {
        flowOverlay = document.createElement("canvas");
        flowOverlay.setAttribute("data-bmnt-flow-overlay", "1");
        flowOverlay.style.cssText = "position:absolute;inset:0;width:100%;height:100%;pointer-events:none;z-index:7;";
        parent.appendChild(flowOverlay);
      }
      state.flowOverlay = flowOverlay;
      if (!toolbar) {
        toolbar = document.createElement("div");
        toolbar.setAttribute("data-bmnt-hud", "toolbar");
        toolbar.className = "bmnt-hud-pill bmnt-hud-toolbar";
        parent.appendChild(toolbar);
        toolbar.addEventListener("click", function (e) {
          if (e.target && e.target.closest("[data-bmnt-reset]")) {
            resetView();
          } else if (e.target && e.target.closest("[data-bmnt-legend]")) {
            toggleLegend();
          } else if (e.target && e.target.closest("[data-bmnt-density]")) {
            toggleDensity();
          } else if (e.target && e.target.closest("[data-bmnt-lasso]")) {
            toggleLasso();
          } else if (e.target && e.target.closest("[data-bmnt-keep-view]")) {
            keepCurrentView();
          } else if (e.target && e.target.closest("[data-bmnt-link-cam]")) {
            toggleLinkCameras();
          } else if (e.target && e.target.closest("[data-bmnt-paga]")) {
            state.pagaVisible = !state.pagaVisible;
            updateToolbar();
            drawFlowOverlay();
          } else if (e.target && e.target.closest("[data-bmnt-flow]")) {
            state.flowVisible = !state.flowVisible;
            updateToolbar();
            drawFlowOverlay();
          }
        });
      }
      if (!pages) {
        pages = document.createElement("div");
        pages.setAttribute("data-bmnt-hud", "pages");
        pages.className = "bmnt-hud-pill";
        pages.style.cssText = "bottom:10px;right:10px;padding:4px 8px;display:none;align-items:center;gap:5px;flex-wrap:wrap;max-width:420px;";
        parent.appendChild(pages);
        pages.addEventListener("click", function (e) {
          if (e.target && e.target.closest("[data-bmnt-save-page]")) {
            if (Array.isArray(state.selectedIndices) && state.selectedIndices.length > 0) {
              const id = "page_" + state.nextPageNum;
              const label = "Page " + state.nextPageNum + " (" + state.selectedIndices.length + ")";
              state.nextPageNum += 1;
              state.highlightPages.push({ id: id, label: label, indices: state.selectedIndices.slice() });
              state.activePageId = id;
              updatePagesStrip();
              emitSelectionToShiny(state.selectedIndices, label);
            }
            return;
          }
          if (e.target && e.target.closest("[data-bmnt-clear-sel]")) {
            state.selectedIndices = null;
            state.activePageId = null;
            uploadSelectionMask(null);
            updatePagesStrip();
            emitSelectionToShiny([], null);
            requestAnimationFrame(draw);
            return;
          }
          const pgBtn = e.target && e.target.closest("[data-bmnt-page]");
          if (pgBtn) {
            const pid = pgBtn.getAttribute("data-bmnt-page");
            const found = state.highlightPages.find(function (p) { return p.id === pid; });
            if (found) {
              state.activePageId = found.id;
              state.selectedIndices = found.indices.slice();
              uploadSelectionMask(state.selectedIndices);
              updatePagesStrip();
              emitSelectionToShiny(state.selectedIndices, found.label);
              requestAnimationFrame(draw);
            }
          }
        });
      }
      if (!legend) {
        legend = document.createElement("div");
        legend.setAttribute("data-bmnt-hud", "legend");
        legend.className = "bmnt-hud-pill bmnt-hud-legend";
        parent.appendChild(legend);
        legend.addEventListener("click", function (e) {
          if (e.target && e.target.closest("[data-bmnt-showall]")) {
            state.highlightCat = -1;
            updateLegend();
            requestAnimationFrame(draw);
            return;
          }
          const row = e.target && e.target.closest("[data-bmnt-cat]");
          if (row) {
            const cat = parseInt(row.getAttribute("data-bmnt-cat"), 10);
            state.highlightCat = (state.highlightCat === cat) ? -1 : cat;
            updateLegend();
            requestAnimationFrame(draw);
          }
        });
      }
      if (!inspector) {
        inspector = document.createElement("div");
        inspector.setAttribute("data-bmnt-hud", "inspector");
        inspector.className = "bmnt-hud-pill bmnt-hud-inspector";
        parent.appendChild(inspector);
        inspector.addEventListener("click", function (e) {
          if (e.target && e.target.closest("[data-bmnt-unpin]")) {
            state.pinnedIdx = -1;
            updateInspector();
          }
        });
      }
      state.hud = { toolbar, legend, inspector, pages };
      syncTheme();
      updatePagesStrip();
    }

    function draw() {
      const w = canvas.clientWidth || 640;
      const h = canvas.clientHeight || 480;
      if (canvas.width !== w || canvas.height !== h) {
        canvas.width = w;
        canvas.height = h;
      }
      const dark = syncTheme();
      gl.viewport(0, 0, canvas.width, canvas.height);
      if (dark) {
        gl.clearColor(0.067, 0.075, 0.094, 1.0); // #111318
      } else {
        gl.clearColor(0.98, 0.98, 0.988, 1.0);   // #FAFAFC
      }
      gl.clear(gl.COLOR_BUFFER_BIT);
      if (state.n === 0) return;

      gl.useProgram(prog);
      gl.activeTexture(gl.TEXTURE0);
      gl.bindTexture(gl.TEXTURE_2D, state.palTex);
      gl.uniform1i(gl.getUniformLocation(prog, "u_paletteTex"), 0);
      gl.uniform1f(gl.getUniformLocation(prog, "u_hasPalette"), state.hasPalette);
      gl.uniform1f(gl.getUniformLocation(prog, "u_isDiscrete"), state.isDiscrete);
      gl.uniform1f(gl.getUniformLocation(prog, "u_paletteSize"), state.paletteSize);
      if (state.densityMode) {
        gl.blendFunc(gl.SRC_ALPHA, dark ? gl.ONE : gl.ONE_MINUS_SRC_ALPHA);
      } else {
        gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      }
      gl.uniform1f(gl.getUniformLocation(prog, "u_highlightCat"), state.highlightCat);
      gl.uniform1f(gl.getUniformLocation(prog, "u_densityMode"), state.densityMode ? 1.0 : 0.0);
      gl.uniform2f(gl.getUniformLocation(prog, "u_center"), state.centerX, state.centerY);
      gl.uniform1f(gl.getUniformLocation(prog, "u_scale"), state.baseScale * state.zoom);
      gl.uniform1f(gl.getUniformLocation(prog, "u_pointSize"), Math.max(1.5, Math.min(6.0, 2.0 * Math.sqrt(state.zoom))));
      gl.uniform1f(gl.getUniformLocation(prog, "u_vmin"), state.vmin);
      gl.uniform1f(gl.getUniformLocation(prog, "u_vmax"), state.vmax);
      gl.drawArrays(gl.POINTS, 0, state.n);
      drawFlowOverlay();
    }

    function resetView() {
      state.centerX = state.initCenterX;
      state.centerY = state.initCenterY;
      state.zoom = 1;
      state.highlightCat = -1;
      updateLegend();
      updateInspector();
      requestAnimationFrame(draw);
      broadcastCamera(state);
    }

    function toggleLegend() {
      state.legendOpen = !state.legendOpen;
      updateLegend();
    }

    function toggleDensity() {
      state.densityMode = !state.densityMode;
      updateToolbar();
      requestAnimationFrame(draw);
    }

    function toggleLasso() {
      state.lassoMode = !state.lassoMode;
      state.lassoActive = false;
      state.lassoPoly = [];
      canvas.style.cursor = state.lassoMode ? "crosshair" : "grab";
      updateLassoOverlay();
      updateToolbar();
    }

    let dragging = false, movedDist = 0, lastX = 0, lastY = 0, hoverPending = false, lastMoveEvent = null;
    canvas.addEventListener("mousedown", (e) => {
      if (state.lassoMode) {
        const rect = canvas.getBoundingClientRect();
        state.lassoActive = true;
        state.lassoPoly = [[e.clientX - rect.left, e.clientY - rect.top]];
        movedDist = 0;
        updateLassoOverlay();
        return;
      }
      dragging = true;
      movedDist = 0;
      lastX = e.clientX;
      lastY = e.clientY;
    });
    window.addEventListener("mouseup", () => {
      if (state.lassoActive) {
        state.lassoActive = false;
        const polyPx = state.lassoPoly.slice();
        state.lassoPoly = [];
        updateLassoOverlay();
        if (polyPx.length >= 3 && state.n > 0 && state.x && state.y) {
          const rect = canvas.getBoundingClientRect();
          const w = rect.width || canvas.width || 1;
          const h = rect.height || canvas.height || 1;
          const scale = state.baseScale * state.zoom;
          const polyData = polyPx.map(function (pt) {
            const ndcX = (pt[0] / w) * 2.0 - 1.0;
            const ndcY = 1.0 - (pt[1] / h) * 2.0;
            return [state.centerX + ndcX / scale, state.centerY + ndcY / scale];
          });
          const sel = [];
          for (let i = 0; i < state.n; i++) {
            if (pointInPoly(state.x[i], state.y[i], polyData)) {
              sel.push(i);
            }
          }
          state.selectedIndices = sel.length > 0 ? sel : null;
          state.activePageId = null;
          uploadSelectionMask(state.selectedIndices);
          updatePagesStrip();
          emitSelectionToShiny(state.selectedIndices || [], null);
          requestAnimationFrame(draw);
        }
      }
      dragging = false;
    });
    window.addEventListener("mousemove", (e) => {
      if (state.lassoActive) {
        const rect = canvas.getBoundingClientRect();
        state.lassoPoly.push([e.clientX - rect.left, e.clientY - rect.top]);
        movedDist += 5;
        updateLassoOverlay();
        return;
      }
      if (!dragging) return;
      const dxPx = e.clientX - lastX;
      const dyPx = e.clientY - lastY;
      movedDist += Math.abs(dxPx) + Math.abs(dyPx);
      const dx = dxPx / (canvas.width * 0.5 * state.baseScale * state.zoom);
      const dy = -dyPx / (canvas.height * 0.5 * state.baseScale * state.zoom);
      state.centerX -= dx;
      state.centerY -= dy;
      lastX = e.clientX;
      lastY = e.clientY;
      requestAnimationFrame(draw);
      broadcastCamera(state);
    });
    canvas.addEventListener("mousemove", (e) => {
      if (dragging) return;
      lastMoveEvent = e;
      if (hoverPending) return;
      hoverPending = true;
      requestAnimationFrame(() => {
        hoverPending = false;
        if (!lastMoveEvent || dragging) return;
        const idx = pickNearestCell(state, lastMoveEvent.clientX, lastMoveEvent.clientY);
        if (idx !== state.hoverIdx) {
          state.hoverIdx = idx;
          updateInspector();
        }
      });
    });
    canvas.addEventListener("click", (e) => {
      if (movedDist > 3) return;
      const idx = pickNearestCell(state, e.clientX, e.clientY);
      if (idx >= 0) {
        state.pinnedIdx = (state.pinnedIdx === idx) ? -1 : idx;
      } else {
        state.pinnedIdx = -1;
      }
      updateInspector();
    });
    canvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      const factor = e.deltaY < 0 ? 1.15 : 1 / 1.15;
      state.zoom = Math.max(0.2, Math.min(100, state.zoom * factor));
      updateInspector();
      requestAnimationFrame(draw);
      broadcastCamera(state);
    }, { passive: false });
    canvas.addEventListener("dblclick", resetView);

    state.draw = draw;
    state.ensureHud = ensureHud;
    state.updateToolbar = updateToolbar;
    state.updateLegend = updateLegend;
    state.updateInspector = updateInspector;
    state.resetView = resetView;
    state.toggleLegend = toggleLegend;
    state.toggleDensity = toggleDensity;
    state.toggleLasso = toggleLasso;
    state.keepCurrentView = keepCurrentView;
    state.drawFlowOverlay = drawFlowOverlay;
    state.uploadSelectionMask = uploadSelectionMask;
    state.updatePagesStrip = updatePagesStrip;
    return state;
  }

  window.addEventListener("biomentat:keep-view", function () {
    instances.forEach(function (inst) {
      if (inst && !inst.isKeptView && inst.canvas && inst.canvas.offsetParent !== null) {
        inst.keepCurrentView();
      }
    });
  });

  window.addEventListener("biomentat:toggle-link-cameras", function () {
    toggleLinkCameras();
  });

  window.addEventListener("biomentat:toggle-lasso", function () {
    instances.forEach(function (inst) {
      if (inst && inst.canvas && inst.canvas.offsetParent !== null) {
        inst.toggleLasso();
      }
    });
  });

  window.addEventListener("biomentat:toggle-density", function () {
    instances.forEach(function (inst) {
      if (inst && inst.canvas && inst.canvas.offsetParent !== null) {
        inst.toggleDensity();
      }
    });
  });

  window.addEventListener("biomentat:reset-view", function () {
    instances.forEach(function (inst) {
      if (inst && inst.canvas && inst.canvas.offsetParent !== null) {
        inst.resetView();
      }
    });
  });

  window.addEventListener("biomentat:toggle-legend", function () {
    instances.forEach(function (inst) {
      if (inst && inst.canvas && inst.canvas.offsetParent !== null) {
        inst.toggleLegend();
      }
    });
  });

  if (window.Shiny && window.Shiny.addCustomMessageHandler) {
    const pendingPayloads = new Map();

    function renderMessage(msg, attempt) {
      const el = document.getElementById(msg.targetId);
      if (!el) {
        pendingPayloads.set(msg.targetId, msg);
        if (attempt < 10) {
          requestAnimationFrame(function () {
            const latest = pendingPayloads.get(msg.targetId);
            if (latest) renderMessage(latest, attempt + 1);
          });
        }
        return;
      }
      pendingPayloads.delete(msg.targetId);
      let inst = instances.get(msg.targetId);
      if (!inst || inst.canvas !== el) {
        inst = initWebGL2(el);
        if (!inst) {
          el.title = "WebGL2 unavailable — fallback to scattermore PNG";
          if (msg.fallbackInputId && window.Shiny.setInputValue) {
            window.Shiny.setInputValue(msg.fallbackInputId, true, { priority: "event" });
          }
          return;
        }
        inst.canvas = el;
        instances.set(msg.targetId, inst);
      }

      const parsed = parseBmntPayload(msg.payload_b64);
      const { gl, prog, posBuf, valBuf } = inst;
      const inter = new Float32Array(parsed.n * 2);
      let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
      for (let i = 0; i < parsed.n; i++) {
        const xv = parsed.x[i], yv = parsed.y[i];
        inter[i * 2] = xv;
        inter[i * 2 + 1] = yv;
        if (xv < xmin) xmin = xv; if (xv > xmax) xmax = xv;
        if (yv < ymin) ymin = yv; if (yv > ymax) ymax = yv;
      }

      gl.useProgram(prog);
      gl.bindBuffer(gl.ARRAY_BUFFER, posBuf);
      gl.bufferData(gl.ARRAY_BUFFER, inter, gl.STATIC_DRAW);
      const posLoc = gl.getAttribLocation(prog, "a_pos");
      gl.enableVertexAttribArray(posLoc);
      gl.vertexAttribPointer(posLoc, 2, gl.FLOAT, false, 0, 0);

      gl.bindBuffer(gl.ARRAY_BUFFER, valBuf);
      gl.bufferData(gl.ARRAY_BUFFER, parsed.val, gl.STATIC_DRAW);
      const valLoc = gl.getAttribLocation(prog, "a_val");
      gl.enableVertexAttribArray(valLoc);
      gl.vertexAttribPointer(valLoc, 1, gl.FLOAT, false, 0, 0);

      inst.selectedIndices = null;
      inst.activePageId = null;
      inst.n = parsed.n;
      inst.uploadSelectionMask(null);

      if (Array.isArray(msg.paletteColors) && msg.paletteColors.length > 0) {
        const k = msg.paletteColors.length;
        const rgba = new Uint8Array(k * 4);
        for (let i = 0; i < k; i++) {
          const hex = String(msg.paletteColors[i] || "#888888").replace("#", "");
          const r = parseInt(hex.slice(0, 2), 16) || 0;
          const g = parseInt(hex.slice(2, 4), 16) || 0;
          const b = parseInt(hex.slice(4, 6), 16) || 0;
          rgba[i * 4] = r; rgba[i * 4 + 1] = g; rgba[i * 4 + 2] = b; rgba[i * 4 + 3] = 255;
        }
        gl.bindTexture(gl.TEXTURE_2D, inst.palTex);
        const filt = msg.isDiscrete ? gl.NEAREST : gl.LINEAR;
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, filt);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, filt);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, k, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, rgba);
        inst.hasPalette = 1;
        inst.isDiscrete = msg.isDiscrete ? 1 : 0;
        inst.paletteSize = k;
        inst.paletteColors = msg.paletteColors.slice();
      } else {
        inst.hasPalette = 0;
        inst.isDiscrete = 0;
        inst.paletteSize = 1;
        inst.paletteColors = [];
      }

      inst.n = parsed.n;
      inst.vmin = parsed.vmin;
      inst.vmax = parsed.vmax;
      inst.x = parsed.x;
      inst.y = parsed.y;
      inst.val = parsed.val;
      inst.grid = buildSpatialGrid(parsed.x, parsed.y, parsed.n, xmin, xmax, ymin, ymax);
      inst.colorLabel = msg.colorLabel || "";
      inst.categoryLabels = Array.isArray(msg.categoryLabels) ? msg.categoryLabels : [];
      inst.reductionName = msg.reductionName || "EMBEDDING";
      inst.nTotalCells = msg.nTotalCells || parsed.n;
      inst.overlay = msg.overlay || null;
      inst.flowParticles = [];
      if (inst.flowRafId) {
        cancelAnimationFrame(inst.flowRafId);
        inst.flowRafId = null;
      }
      inst.highlightCat = -1;
      inst.pinnedIdx = -1;
      inst.hoverIdx = -1;
      inst.initCenterX = (xmin + xmax) * 0.5;
      inst.initCenterY = (ymin + ymax) * 0.5;
      inst.centerX = inst.initCenterX;
      inst.centerY = inst.initCenterY;
      const span = Math.max(xmax - xmin, ymax - ymin, 1e-6);
      inst.baseScale = 1.8 / span;
      inst.zoom = 1;
      el.dataset.nCells = String(parsed.n);
      el.title = "WebGL2 60 FPS (" + parsed.n.toLocaleString() + " cells) — drag: pan, wheel: zoom, double-click/R: reset";
      inst.ensureHud();
      inst.updateToolbar();
      inst.updateLegend();
      inst.updateInspector();
      inst.draw();
    }

    function flushPending() {
      if (!pendingPayloads.size) return;
      pendingPayloads.forEach(function (msg, targetId) {
        if (document.getElementById(targetId)) {
          renderMessage(msg, 0);
        }
      });
    }

    function attachObserver() {
      if (typeof MutationObserver !== "undefined" && document.body) {
        const mo = new MutationObserver(flushPending);
        mo.observe(document.body, { childList: true, subtree: true });
      }
      flushPending();
    }

    if (document.body) {
      attachObserver();
    } else {
      document.addEventListener("DOMContentLoaded", attachObserver, { once: true });
    }
    document.addEventListener("shown.bs.tab", function () {
      requestAnimationFrame(flushPending);
    });
    document.addEventListener("shiny:value", function () {
      requestAnimationFrame(flushPending);
    });

    window.Shiny.addCustomMessageHandler("biomentat_webgl2_scatter", function (msg) {
      renderMessage(msg, 0);
    });
  }
})();
