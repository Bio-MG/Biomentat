/* UX-25: freely slidable bottom utility dock (Chrome-tab style, extracted from app.R) */
(function(){
  var SIDE_KEY = 'biomentat_dock_side';
  var X_KEY = 'biomentat_dock_x';
  var suppressedClick = false;
  function clampX(dock, x){
    var maxW = Math.max(8, window.innerWidth - (dock.offsetWidth || 160) - 8);
    return Math.max(8, Math.min(maxW, Math.round(x)));
  }
  function applyPopupSide(isLeft){
    var dock = document.getElementById('ts-utility-dock');
    if (!dock) return;
    dock.classList.toggle('ts-dock-left', isLeft);
    document.body.classList.toggle('ts-dock-left', isLeft);
    try { localStorage.setItem(SIDE_KEY, isLeft ? 'left' : 'right'); } catch(e){}
  }
  function applyX(x, persist){
    var dock = document.getElementById('ts-utility-dock');
    if (!dock) return;
    var cx = clampX(dock, x);
    dock.style.left = cx + 'px';
    dock.style.right = 'auto';
    var center = cx + (dock.offsetWidth || 160) / 2;
    applyPopupSide(center < (window.innerWidth / 2));
    if (persist) {
      try { localStorage.setItem(X_KEY, String(cx)); } catch(e){}
    }
  }
  function applySide(side){
    var dock = document.getElementById('ts-utility-dock');
    if (!dock) return;
    var isLeft = (side === 'left');
    dock.style.left = isLeft ? '18px' : 'auto';
    dock.style.right = isLeft ? 'auto' : '18px';
    applyPopupSide(isLeft);
    try { localStorage.removeItem(X_KEY); } catch(e){}
  }
  window.__tsDockMove = {
    toggle: function(){
      var dock = document.getElementById('ts-utility-dock');
      applySide(dock && dock.classList.contains('ts-dock-left') ? 'right' : 'left');
    },
    set: applySide,
    setX: function(x){ applyX(x, true); },
    justDragged: function(){ return suppressedClick; }
  };
  document.addEventListener('DOMContentLoaded', function(){
    var dock = document.getElementById('ts-utility-dock');
    if (!dock) return;
    var savedX = null;
    try { savedX = localStorage.getItem(X_KEY); } catch(e){}
    if (savedX !== null && savedX !== '' && isFinite(Number(savedX))) {
      applyX(Number(savedX), false);
    } else {
      var saved = 'right';
      try { saved = localStorage.getItem(SIDE_KEY) || 'right'; } catch(e){}
      applySide(saved);
    }
    window.addEventListener('resize', function(){
      var xStr = null;
      try { xStr = localStorage.getItem(X_KEY); } catch(e){}
      if (xStr !== null && xStr !== '' && isFinite(Number(xStr))) {
        applyX(Number(xStr), false);
      }
    });
    var startX = 0, originLeft = 0, dragging = false;
    var DRAG_PX = 6;
    dock.addEventListener('pointerdown', function(ev){
      if (ev.button !== 0) return;
      var rect = dock.getBoundingClientRect();
      startX = ev.clientX;
      originLeft = rect.left;
      dragging = false;
      suppressedClick = false;
      function onMove(mv){
        var dx = mv.clientX - startX;
        if (!dragging && Math.abs(dx) >= DRAG_PX) {
          dragging = true;
          dock.classList.add('ts-dock-dragging');
        }
        if (dragging) {
          mv.preventDefault();
          applyX(originLeft + dx, false);
        }
      }
      function onUp(up){
        window.removeEventListener('pointermove', onMove);
        window.removeEventListener('pointerup', onUp);
        if (dragging) {
          dock.classList.remove('ts-dock-dragging');
          applyX(originLeft + (up.clientX - startX), true);
          suppressedClick = true;
          setTimeout(function(){ suppressedClick = false; }, 120);
        }
      }
      window.addEventListener('pointermove', onMove);
      window.addEventListener('pointerup', onUp);
    });
  });
})();
