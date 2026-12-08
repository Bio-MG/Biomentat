// =============================================================================
// www/js/biomentat_webgl2_scatter.js — Track 3 (D2 + S1) 60 FPS WebGL2 Viewer
// =============================================================================
// Decodes BMNT binary Float32Array payloads (magic "BMNT", uint32 n, float32 x[n],
// float32 y[n], float32 val[n], float32 vmin, float32 vmax) and renders up to 1M+
// cells via WebGL2 gl.POINTS with wheel zoom, drag pan, and double-click reset.
// =============================================================================
(function () {
  "use strict";

  const instances = new Map();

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
      uniform vec2 u_center;
      uniform float u_scale;
      uniform float u_pointSize;
      uniform float u_vmin;
      uniform float u_vmax;
      out float v_norm;
      void main() {
        vec2 p = (a_pos - u_center) * u_scale;
        gl_Position = vec4(p, 0.0, 1.0);
        gl_PointSize = u_pointSize;
        float span = max(u_vmax - u_vmin, 1e-6);
        v_norm = clamp((a_val - u_vmin) / span, 0.0, 1.0);
      }`;

    const fsSrc = `#version 300 es
      precision mediump float;
      in float v_norm;
      uniform sampler2D u_paletteTex;
      uniform float u_hasPalette;
      uniform float u_isDiscrete;
      uniform float u_paletteSize;
      out vec4 outColor;
      vec3 viridis(float t) {
        vec3 c0 = vec3(0.267, 0.005, 0.329);
        vec3 c1 = vec3(0.128, 0.566, 0.551);
        vec3 c2 = vec3(0.993, 0.906, 0.144);
        return (t < 0.5) ? mix(c0, c1, t * 2.0) : mix(c1, c2, (t - 0.5) * 2.0);
      }
      void main() {
        vec2 d = gl_PointCoord - vec2(0.5);
        if (dot(d, d) > 0.25) discard;
        vec3 col;
        if (u_hasPalette > 0.5 && u_paletteSize > 0.5) {
          float u = v_norm;
          if (u_isDiscrete > 0.5) {
            float idx = floor(v_norm * max(u_paletteSize - 1.0, 0.0) + 0.5);
            u = (idx + 0.5) / u_paletteSize;
          }
          col = texture(u_paletteTex, vec2(clamp(u, 0.0, 1.0), 0.5)).rgb;
        } else {
          col = viridis(v_norm);
        }
        outColor = vec4(col, 0.85);
      }`;

    const prog = gl.createProgram();
    gl.attachShader(prog, compileShader(gl, gl.VERTEX_SHADER, vsSrc));
    gl.attachShader(prog, compileShader(gl, gl.FRAGMENT_SHADER, fsSrc));
    gl.linkProgram(prog);
    if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) {
      throw new Error(gl.getProgramInfoLog(prog) || "Program link error");
    }

    const posBuf = gl.createBuffer();
    const valBuf = gl.createBuffer();
    const palTex = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, palTex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array([68, 1, 84, 255]));
    const state = {
      gl, prog, posBuf, valBuf, palTex,
      hasPalette: 0, isDiscrete: 0, paletteSize: 1,
      n: 0, vmin: 0, vmax: 1,
      centerX: 0, centerY: 0, baseScale: 1, zoom: 1,
      initCenterX: 0, initCenterY: 0
    };

    function draw() {
      const w = canvas.clientWidth || 640;
      const h = canvas.clientHeight || 480;
      if (canvas.width !== w || canvas.height !== h) {
        canvas.width = w;
        canvas.height = h;
      }
      gl.viewport(0, 0, canvas.width, canvas.height);
      gl.clearColor(0.98, 0.98, 0.99, 1.0);
      gl.clear(gl.COLOR_BUFFER_BIT);
      if (state.n === 0) return;

      gl.useProgram(prog);
      gl.activeTexture(gl.TEXTURE0);
      gl.bindTexture(gl.TEXTURE_2D, state.palTex);
      gl.uniform1i(gl.getUniformLocation(prog, "u_paletteTex"), 0);
      gl.uniform1f(gl.getUniformLocation(prog, "u_hasPalette"), state.hasPalette);
      gl.uniform1f(gl.getUniformLocation(prog, "u_isDiscrete"), state.isDiscrete);
      gl.uniform1f(gl.getUniformLocation(prog, "u_paletteSize"), state.paletteSize);
      gl.uniform2f(gl.getUniformLocation(prog, "u_center"), state.centerX, state.centerY);
      gl.uniform1f(gl.getUniformLocation(prog, "u_scale"), state.baseScale * state.zoom);
      gl.uniform1f(gl.getUniformLocation(prog, "u_pointSize"), Math.max(1.5, Math.min(6.0, 2.0 * Math.sqrt(state.zoom))));
      gl.uniform1f(gl.getUniformLocation(prog, "u_vmin"), state.vmin);
      gl.uniform1f(gl.getUniformLocation(prog, "u_vmax"), state.vmax);
      gl.drawArrays(gl.POINTS, 0, state.n);
    }

    let dragging = false, lastX = 0, lastY = 0;
    canvas.addEventListener("mousedown", (e) => { dragging = true; lastX = e.clientX; lastY = e.clientY; });
    window.addEventListener("mouseup", () => { dragging = false; });
    window.addEventListener("mousemove", (e) => {
      if (!dragging) return;
      const dx = (e.clientX - lastX) / (canvas.width * 0.5 * state.baseScale * state.zoom);
      const dy = -(e.clientY - lastY) / (canvas.height * 0.5 * state.baseScale * state.zoom);
      state.centerX -= dx;
      state.centerY -= dy;
      lastX = e.clientX;
      lastY = e.clientY;
      requestAnimationFrame(draw);
    });
    canvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      const factor = e.deltaY < 0 ? 1.15 : 1 / 1.15;
      state.zoom = Math.max(0.2, Math.min(100, state.zoom * factor));
      requestAnimationFrame(draw);
    }, { passive: false });
    canvas.addEventListener("dblclick", () => {
      state.centerX = state.initCenterX;
      state.centerY = state.initCenterY;
      state.zoom = 1;
      requestAnimationFrame(draw);
    });

    state.draw = draw;
    return state;
  }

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
      } else {
        inst.hasPalette = 0;
      }

      inst.n = parsed.n;
      inst.vmin = parsed.vmin;
      inst.vmax = parsed.vmax;
      inst.initCenterX = (xmin + xmax) * 0.5;
      inst.initCenterY = (ymin + ymax) * 0.5;
      inst.centerX = inst.initCenterX;
      inst.centerY = inst.initCenterY;
      const span = Math.max(xmax - xmin, ymax - ymin, 1e-6);
      inst.baseScale = 1.8 / span;
      inst.zoom = 1;
      el.dataset.nCells = String(parsed.n);
      el.title = "WebGL2 60 FPS (" + parsed.n.toLocaleString() + " cells) — drag: pan, wheel: zoom, double-click: reset";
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
