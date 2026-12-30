/* Biomentat app-level UX helpers (extracted from app.R) */

// UX-01 / UX-03: auto-collapse global System sidebar on narrow viewports (<1280px)
// and when entering multi-sidebar analysis modules on laptops (<1600px).
(function(){
  var collapsedOnce = false;
  var heavyTabs = { 'tab_sc': true, 'tab_bulk': true, 'tab_spatial': true };
  function getSysToggleOpen(){
    return document.querySelector('button.collapse-toggle[aria-controls="sys_sidebar"][aria-expanded="true"], .bslib-page-navbar > .bslib-sidebar-layout > button.collapse-toggle[aria-expanded="true"]');
  }
  function maybeCollapseSys(){
    if (window.innerWidth < 1280 && !collapsedOnce) {
      var btn = getSysToggleOpen();
      if (btn) { btn.click(); collapsedOnce = true; }
    }
  }
  document.addEventListener('DOMContentLoaded', function(){ setTimeout(maybeCollapseSys, 300); });
  window.addEventListener('resize', function(){
    if (window.innerWidth >= 1280) { collapsedOnce = false; }
    else { maybeCollapseSys(); }
  });
  document.addEventListener('shown.bs.tab', function(ev){
    if (window.innerWidth >= 1600) return;
    var target = ev.target && (ev.target.getAttribute('data-value') || '');
    if (heavyTabs[target]) {
      var btn = getSysToggleOpen();
      if (btn) btn.click();
    }
  });
})();

// Chantier 6: auto-expire persistent info/message notifications after 15s (keep error/warning).
(function(){
  var TTL = 15000;
  setInterval(function(){
    var panel = document.getElementById('shiny-notification-panel');
    if (!panel) return;
    var now = Date.now();
    panel.querySelectorAll('.shiny-notification').forEach(function(n){
      if (n.classList.contains('shiny-notification-error') || n.classList.contains('shiny-notification-warning')) {
        return;
      }
      if (!n.dataset.tsSeen) { n.dataset.tsSeen = String(now); return; }
      if (now - parseInt(n.dataset.tsSeen, 10) >= TTL) {
        var btn = n.querySelector('.shiny-notification-close');
        if (btn) btn.click();
      }
    });
  }, 1000);
})();

// W1.2 #3b: close open nav_menu Bootstrap dropdowns on Escape or outside click.
(function(){
  function closeOpenNavDropdowns(){
    document.querySelectorAll('.nav-item.dropdown [data-bs-toggle="dropdown"][aria-expanded="true"], .nav-item.dropdown .dropdown-toggle.show').forEach(function(toggle){
      try {
        if (window.bootstrap && window.bootstrap.Dropdown) {
          var inst = window.bootstrap.Dropdown.getInstance(toggle) || window.bootstrap.Dropdown.getOrCreateInstance(toggle);
          if (inst && typeof inst.hide === 'function') inst.hide();
        }
      } catch (e) {}
      toggle.classList.remove('show');
      toggle.setAttribute('aria-expanded', 'false');
    });
    document.querySelectorAll('.nav-item.dropdown .dropdown-menu.show').forEach(function(menu){
      menu.classList.remove('show');
    });
  }
  document.addEventListener('keydown', function(e){
    if (e.key === 'Escape' || e.key === 'Esc') closeOpenNavDropdowns();
  });
  document.addEventListener('click', function(e){
    if (e.target && typeof e.target.closest === 'function' && e.target.closest('.nav-item.dropdown')) return;
    closeOpenNavDropdowns();
  });
})();
