# benchmarks/bench_gate13_webgl2_1m.R
# Gate #13: Live 1,000,000-point WebGL2 benchmark on www/js/biomentat_webgl2_scatter.js

suppressPackageStartupMessages({
  library(chromote)
  library(jsonlite)
})

n_pts <- 1000000L
set.seed(42)

t0 <- proc.time()[["elapsed"]]
x <- stats::rnorm(n_pts, sd = 5)
y <- stats::rnorm(n_pts, sd = 5)
val <- sqrt(x^2 + y^2)
vmin <- min(val)
vmax <- max(val)

con <- rawConnection(raw(0), "wb")
writeChar("BMNT", con, eos = NULL)
writeBin(as.integer(n_pts), con, size = 4L, endian = "little")
writeBin(as.numeric(c(vmin, vmax)), con, size = 4L, endian = "little")
writeBin(as.numeric(c(x, y, val)), con, size = 4L, endian = "little")
raw_bytes <- rawConnectionValue(con)
close(con)
b64 <- gsub("[\r\n]", "", jsonlite::base64_enc(raw_bytes), perl = TRUE)
encode_ms <- round((proc.time()[["elapsed"]] - t0) * 1000, 2)

js_code <- paste(readLines("www/js/biomentat_webgl2_scatter.js", warn = FALSE), collapse = "\n")

b <- ChromoteSession$new()
on.exit(try(b$close(), silent = TRUE), add = TRUE)

b$Page$navigate("about:blank")
b$Runtime$evaluate(sprintf("
  document.body.innerHTML = '<canvas id=\"gl_bench\" width=\"1280\" height=\"800\" style=\"width:1280px;height:800px\"></canvas>';
  window.__handlers = {};
  window.Shiny = { addCustomMessageHandler: function(name, fn) { window.__handlers[name] = fn; } };
"))
b$Runtime$evaluate(js_code)

msg_json <- jsonlite::toJSON(list(
  targetId = "gl_bench",
  payload_b64 = b64,
  pointSize = 2.0,
  paletteColors = list("#440154", "#3b528b", "#21918c", "#5ec962", "#fde725"),
  isDiscrete = FALSE
), auto_unbox = TRUE)

res_upload <- b$Runtime$evaluate(sprintf("
  (function() {
    try {
      var msg = %s;
      var t0 = performance.now();
      window.__handlers['biomentat_webgl2_scatter'](msg);
      var t1 = performance.now();
      var c = document.getElementById('gl_bench');
      var gl = c.getContext('webgl2');
      var dbg = gl ? gl.getExtension('WEBGL_debug_renderer_info') : null;
      var renderer = (gl && dbg) ? gl.getParameter(dbg.UNMASKED_RENDERER_WEBGL) : (gl ? gl.getParameter(gl.RENDERER) : 'none');
      return {
        parse_upload_draw_ms: +(t1 - t0).toFixed(2),
        nCells: c.dataset.nCells || '0',
        renderer: renderer
      };
    } catch (e) {
      return { error: String(e && e.stack ? e.stack : e) + ' len=' + (msg && msg.b64 ? msg.b64.length : -1), nCells: '0', parse_upload_draw_ms: -1, renderer: 'error' };
    }
  })()
", msg_json), returnByValue = TRUE)

# Measure 60 wheel-zoom/pan redraw frames in live WebGL2
res_fps <- b$Runtime$evaluate("
  new Promise(function(resolve) {
    var c = document.getElementById('gl_bench');
    var frames = 0;
    var tStart = performance.now();
    function step() {
      c.dispatchEvent(new WheelEvent('wheel', { deltaY: (frames % 2 === 0 ? -20 : 20), clientX: 640, clientY: 400 }));
      frames++;
      if (frames < 60) {
        requestAnimationFrame(step);
      } else {
        var elapsed = performance.now() - tStart;
        resolve({
          frames: frames,
          total_ms: +elapsed.toFixed(2),
          fps: +(frames * 1000 / Math.max(elapsed, 1)).toFixed(2)
        });
      }
    }
    requestAnimationFrame(step);
  })
", awaitPromise = TRUE, returnByValue = TRUE)

up <- res_upload$result$value
if (!is.null(up$error)) cat("JS UPLOAD ERROR:", up$error, "\n")
fp <- res_fps$result$value

out <- list(
  gate = "Gate #13",
  timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  n_points = n_pts,
  payload_bytes = length(raw_bytes),
  r_encode_base64_ms = encode_ms,
  js_parse_upload_first_draw_ms = up$parse_upload_draw_ms,
  rendered_cells = as.integer(up$nCells),
  webgl2_renderer = up$renderer,
  pan_zoom_60frames_ms = fp$total_ms,
  pan_zoom_fps = fp$fps,
  plotomics_version = as.character(utils::packageVersion("plotomics")),
  status = if (as.integer(up$nCells) == n_pts && fp$fps >= 20) "PASS" else "PARTIAL"
)

out_path <- "benchmarks/bench_gate13_webgl2_1m_2026-12-08.json"
jsonlite::write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = TRUE), "\n")
