// =============================================================================
// www/js/biomentat_shortcuts.js — Global Keyboard Shortcut Palette
// =============================================================================
// Provides keyboard-first navigation (?, R, L, H, /, Esc) with a glassmorphic
// shortcut overlay modal. Never interferes with typing inside form fields or
// browser/OS modifier combos (Ctrl/Meta/Alt).
// =============================================================================
(function () {
  "use strict";

  const MODAL_ID = "biomentat-shortcuts-modal";

  const SHORTCUTS = [
    { key: "?", desc: "Show or hide this shortcuts palette" },
    { key: "R", desc: "Reset active WebGL2 view & clear category isolation" },
    { key: "L", desc: "Toggle interactive WebGL2 legend" },
    { key: "D", desc: "Toggle WebGL2 density ink mode" },
    { key: "S", desc: "Toggle WebGL2 lasso selection" },
    { key: "K", desc: "Keep live WebGL2 view for side-by-side comparison" },
    { key: "C", desc: "Toggle linked cameras across WebGL2 views" },
    { key: "H", desc: "Toggle active sidebar" },
    { key: "/", desc: "Focus nearest visible search / filter input" },
    { key: "Esc", desc: "Close open shortcuts modal or menu" }
  ];

  function isDarkMode() {
    try {
      const root = document.documentElement;
      const theme = (root.getAttribute("data-bs-theme") || (document.body && document.body.getAttribute("data-bs-theme")) || "").toLowerCase();
      if (theme === "dark") return true;
      if (theme === "light") return false;
      const bg = window.getComputedStyle(document.body || root).backgroundColor || "";
      const m = bg.match(/rgba?\((\d+),\s*(\d+),\s*(\d+)/);
      if (m) {
        return (0.2126 * Number(m[1]) + 0.7152 * Number(m[2]) + 0.0722 * Number(m[3])) < 128;
      }
    } catch (e) {}
    return false;
  }

  function isEditableTarget(el) {
    if (!el || typeof el.tagName !== "string") return false;
    const tag = el.tagName.toUpperCase();
    if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") return true;
    return Boolean(el.isContentEditable);
  }

  function closeModal() {
    const existing = document.getElementById(MODAL_ID);
    if (existing) existing.remove();
  }

  function toggleModal() {
    if (document.getElementById(MODAL_ID)) {
      closeModal();
      return;
    }
    const dark = isDarkMode();
    const overlay = document.createElement("div");
    overlay.id = MODAL_ID;
    overlay.setAttribute("role", "dialog");
    overlay.setAttribute("aria-modal", "true");
    overlay.setAttribute("aria-label", "Keyboard Shortcuts");
    overlay.style.cssText = [
      "position:fixed", "inset:0", "z-index:9999",
      "display:flex", "align-items:center", "justify-content:center",
      "background:rgba(15,23,42,0.42)",
      "backdrop-filter:blur(6px)", "-webkit-backdrop-filter:blur(6px)"
    ].join(";");

    const panelBg = dark ? "rgba(17,19,24,0.92)" : "rgba(255,255,255,0.92)";
    const panelBorder = dark ? "rgba(255,255,255,0.14)" : "rgba(15,23,42,0.12)";
    const panelFg = dark ? "#f1f5f9" : "#0f172a";
    const kbdBg = dark ? "rgba(148,163,184,0.18)" : "rgba(15,23,42,0.07)";
    const kbdBorder = dark ? "rgba(255,255,255,0.18)" : "rgba(15,23,42,0.18)";

    const rowsHtml = SHORTCUTS.map(function (s) {
      return '<div style="display:flex;align-items:center;justify-content:space-between;gap:16px;padding:7px 2px;border-bottom:1px solid ' + panelBorder + ';">' +
        '<span style="font-size:13px;opacity:0.92;">' + s.desc + '</span>' +
        '<kbd style="font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:11.5px;font-weight:600;padding:2px 8px;border-radius:6px;background:' + kbdBg + ';border:1px solid ' + kbdBorder + ';color:' + panelFg + ';white-space:nowrap;">' + s.key + '</kbd>' +
      '</div>';
    }).join("");

    overlay.innerHTML =
      '<div style="width:min(440px,92vw);padding:18px 20px;border-radius:14px;background:' + panelBg + ';color:' + panelFg + ';border:1px solid ' + panelBorder + ';box-shadow:0 20px 50px rgba(0,0,0,0.28);font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;">' +
        '<div style="display:flex;align-items:center;justify-content:space-between;margin-bottom:10px;">' +
          '<h6 style="margin:0;font-size:15px;font-weight:600;">Keyboard Shortcuts</h6>' +
          '<button type="button" data-bmnt-close="1" aria-label="Close" style="border:none;background:transparent;color:inherit;font-size:20px;line-height:1;cursor:pointer;opacity:0.75;">&times;</button>' +
        '</div>' +
        rowsHtml +
        '<div style="margin-top:10px;font-size:11px;opacity:0.6;">Press ? or Esc to close</div>' +
      '</div>';

    overlay.addEventListener("click", function (e) {
      if (e.target === overlay || (e.target && e.target.closest("[data-bmnt-close]"))) {
        closeModal();
      }
    });
    document.body.appendChild(overlay);
  }

  function focusNearestSearch() {
    const scope = document.querySelector(".tab-pane.active") || document;
    const candidates = scope.querySelectorAll('input[type="search"], .dataTables_filter input, .selectize-input input');
    for (let i = 0; i < candidates.length; i++) {
      const el = candidates[i];
      if (el.offsetParent !== null && !el.disabled) {
        el.focus();
        if (typeof el.select === "function") el.select();
        return;
      }
    }
  }

  function toggleNearestSidebar() {
    const scope = document.querySelector(".tab-pane.active") || document;
    let toggles = scope.querySelectorAll(".collapse-toggle");
    if (!toggles.length) toggles = document.querySelectorAll(".collapse-toggle");
    for (let i = 0; i < toggles.length; i++) {
      const btn = toggles[i];
      if (btn.offsetParent !== null) {
        btn.click();
        return;
      }
    }
  }

  document.addEventListener("keydown", function (e) {
    if (e.key === "Escape" || e.key === "Esc") {
      if (document.getElementById(MODAL_ID)) {
        closeModal();
      }
      return;
    }
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    if (isEditableTarget(e.target)) return;

    if (e.key === "?") {
      e.preventDefault();
      toggleModal();
    } else if (e.key === "r" || e.key === "R") {
      window.dispatchEvent(new CustomEvent("biomentat:reset-view"));
    } else if (e.key === "l" || e.key === "L") {
      window.dispatchEvent(new CustomEvent("biomentat:toggle-legend"));
    } else if (e.key === "d" || e.key === "D") {
      window.dispatchEvent(new CustomEvent("biomentat:toggle-density"));
    } else if (e.key === "s" || e.key === "S") {
      window.dispatchEvent(new CustomEvent("biomentat:toggle-lasso"));
    } else if (e.key === "k" || e.key === "K") {
      window.dispatchEvent(new CustomEvent("biomentat:keep-view"));
    } else if (e.key === "c" || e.key === "C") {
      window.dispatchEvent(new CustomEvent("biomentat:toggle-link-cameras"));
    } else if (e.key === "h" || e.key === "H") {
      toggleNearestSidebar();
    } else if (e.key === "/") {
      e.preventDefault();
      focusNearestSearch();
    }
  });
})();
