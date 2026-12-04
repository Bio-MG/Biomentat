(function() {
  "use strict";

  window.__biomentatOsdViewers = window.__biomentatOsdViewers || {};

  function initOsdViewer(msg, attempt) {
    if (!msg || !msg.containerId) return;
    var el = document.getElementById(msg.containerId);
    if (!el) {
      if (attempt < 10) {
        window.setTimeout(function() {
          initOsdViewer(msg, attempt + 1);
        }, 50);
      }
      return;
    }

    if (typeof window.OpenSeadragon !== "function") {
      el.innerHTML = "<div class='p-2 small text-danger'>OpenSeadragon library not loaded.</div>";
      return;
    }

    var existing = window.__biomentatOsdViewers[msg.containerId];
    if (existing && typeof existing.destroy === "function") {
      try {
        existing.destroy();
      } catch (e) {
        // Ignore cleanup errors on stale DOM nodes
      }
      delete window.__biomentatOsdViewers[msg.containerId];
    }

    var tileSize = Number(msg.tileSize) || 256;
    var width = Number(msg.width) || 4096;
    var height = Number(msg.height) || 4096;
    var minLevel = Number(msg.minLevel) || 0;
    var maxLevel = Number(msg.maxLevel) || 0;
    var endpoint = String(msg.tileEndpoint || "");

    var viewer = window.OpenSeadragon({
      id: msg.containerId,
      showNavigationControl: true,
      prefixUrl: "",
      tileSources: {
        width: width,
        height: height,
        tileSize: tileSize,
        minLevel: minLevel,
        maxLevel: maxLevel,
        getTileUrl: function(level, x, y) {
          var sep = endpoint.indexOf("?") >= 0 ? "&" : "?";
          return endpoint + sep + "level=" + encodeURIComponent(level) +
            "&x=" + encodeURIComponent(x) +
            "&y=" + encodeURIComponent(y);
        }
      }
    });

    window.__biomentatOsdViewers[msg.containerId] = viewer;
  }

  if (window.Shiny && typeof window.Shiny.addCustomMessageHandler === "function") {
    window.Shiny.addCustomMessageHandler("biomentat_osd_init", function(msg) {
      initOsdViewer(msg, 0);
    });
  }
})();
