/* ==========================================================================
 * www/dance-plot-style.js -- "Plot style": legacy (default) or restyled
 *
 * DISPLAY ONLY. With "Restyled" chosen, every interactive (plotly) plot is
 * drawn with the app's soft look: the same colours softened by the rule in
 * dance_soften_color() (server/02b_helpers_palette.R; the two must agree),
 * the app's fonts, light grid lines and a transparent ground. Nothing the
 * server sent is changed: the restyled figure is a copy, the original is kept,
 * and "Legacy" puts it back exactly. The choice is remembered in this browser.
 * ========================================================================== */
(function () {
  var KEY = 'dance.plotStyle';
  var INK = '#363b57', INK_SOFT = '#6c7192', GRID = '#eeebf7', LINE = '#dcd8ee';
  var SANS = 'Nunito, Segoe UI, Helvetica Neue, Arial, sans-serif';
  var DISPLAY = 'Quicksand, Nunito, Segoe UI, Helvetica Neue, Arial, sans-serif';

  function style() { return document.body.classList.contains('dance-plots-restyled') ? 'restyled' : 'legacy'; }

  // ---- colours -------------------------------------------------------------
  var ctx = document.createElement('canvas').getContext('2d');
  var cache = {};
  function parse(c) {
    if (typeof c !== 'string') return null;
    var s = c.trim().toLowerCase();
    if (!s || s === 'transparent' || s === 'none') return null;
    var m = s.match(/^rgba?\(([^)]+)\)$/);
    if (!m) {
      if (/^#[0-9a-f]{8}$/.test(s)) {
        return { r: parseInt(s.substr(1, 2), 16), g: parseInt(s.substr(3, 2), 16),
                 b: parseInt(s.substr(5, 2), 16), a: parseInt(s.substr(7, 2), 16) / 255 };
      }
      ctx.fillStyle = '#010203'; ctx.fillStyle = s;          // any CSS colour name
      var n = ctx.fillStyle;
      if (n === '#010203' && s !== '#010203') return null;   // not a colour
      if (n.charAt(0) === '#') {
        return { r: parseInt(n.substr(1, 2), 16), g: parseInt(n.substr(3, 2), 16), b: parseInt(n.substr(5, 2), 16), a: 1 };
      }
      m = n.match(/^rgba?\(([^)]+)\)$/);
      if (!m) return null;
    }
    var p = m[1].split(',').map(function (x) { return parseFloat(x); });
    return { r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1 };
  }
  function soften(c) {
    if (typeof c !== 'string') return c;
    if (cache.hasOwnProperty(c)) return cache[c];
    var p = parse(c);
    if (!p) return (cache[c] = c);
    var r = p.r / 255, g = p.g / 255, b = p.b / 255;
    if (r >= 0.98 && g >= 0.98 && b >= 0.98) return (cache[c] = c);
    var mx = Math.max(r, g, b), mn = Math.min(r, g, b), l = (mx + mn) / 2, d = mx - mn;
    var s = d === 0 ? 0 : d / (1 - Math.abs(2 * l - 1));
    var h = d === 0 ? 0 : mx === r ? 60 * ((((g - b) / d) % 6 + 6) % 6) : mx === g ? 60 * ((b - r) / d + 2) : 60 * ((r - g) / d + 4);
    if (s < 0.12) {
      if (l < 0.35) { h = 232; s = 0.20; l = 0.36; } else { h = 245; s = 0.14; l = Math.min(0.85, 0.35 + 0.6 * l); }
    } else if (l > 0.82) {
      s = Math.min(s, 0.6);
    } else {
      s = Math.min(0.62, Math.max(0.42, 0.75 * s)); l = Math.min(0.68, Math.max(0.56, l + 0.12));
    }
    var cc = (1 - Math.abs(2 * l - 1)) * s, x = cc * (1 - Math.abs((h / 60) % 2 - 1)), m0 = l - cc / 2;
    var k = Math.floor(h / 60) % 6;
    var t = [[cc, x, 0], [x, cc, 0], [0, cc, x], [0, x, cc], [x, 0, cc], [cc, 0, x]][k];
    var out = 'rgba(' + Math.round((t[0] + m0) * 255) + ',' + Math.round((t[1] + m0) * 255) + ',' +
              Math.round((t[2] + m0) * 255) + ',' + p.a + ')';
    return (cache[c] = out);
  }
  function softenAny(v) {
    if (typeof v === 'string') return soften(v);
    if (Array.isArray(v)) {
      // a colorscale: [[0, colour], [1, colour]]
      if (v.length && Array.isArray(v[0]) && v[0].length === 2 && typeof v[0][1] === 'string')
        return v.map(function (st) { return [st[0], soften(st[1])]; });
      return v.map(function (e) { return typeof e === 'string' ? soften(e) : e; });
    }
    return v;
  }
  function withColours(obj, keys) {
    if (!obj || typeof obj !== 'object') return obj;
    var o = Object.assign({}, obj);
    keys.forEach(function (k) { if (o[k] !== undefined) o[k] = softenAny(o[k]); });
    return o;
  }

  // ---- one figure ---------------------------------------------------------
  function restyleTrace(tr) {
    var t = Object.assign({}, tr);
    if (t.line) t.line = withColours(t.line, ['color']);
    if (t.marker) {
      t.marker = withColours(t.marker, ['color', 'colors', 'colorscale']);
      if (t.marker.line) t.marker.line = withColours(t.marker.line, ['color']);
    }
    ['fillcolor', 'colorscale'].forEach(function (k) { if (t[k] !== undefined) t[k] = softenAny(t[k]); });
    if (t.error_x) t.error_x = withColours(t.error_x, ['color']);
    if (t.error_y) t.error_y = withColours(t.error_y, ['color']);
    if (t.textfont) t.textfont = withColours(t.textfont, ['color']);
    return t;
  }
  function axis(a) {
    a = Object.assign({}, a || {});
    a.gridcolor = GRID; a.zerolinecolor = LINE; a.linecolor = LINE;
    a.tickfont = Object.assign({}, a.tickfont || {}, { family: SANS, color: INK_SOFT });
    if (a.title && typeof a.title === 'object')
      a.title = Object.assign({}, a.title, { font: Object.assign({}, a.title.font || {}, { family: SANS, color: INK }) });
    return a;
  }
  function restyleLayout(lay) {
    var L = Object.assign({}, lay);
    L.font = Object.assign({}, L.font || {}, { family: SANS, color: INK });
    L.paper_bgcolor = 'rgba(0,0,0,0)';
    L.plot_bgcolor = 'rgba(0,0,0,0)';
    if (L.title && typeof L.title === 'object')
      L.title = Object.assign({}, L.title, { font: Object.assign({}, L.title.font || {}, { family: DISPLAY, color: INK }) });
    Object.keys(L).forEach(function (k) { if (/^[xy]axis\d*$/.test(k)) L[k] = axis(L[k]); });
    if (!L.xaxis) L.xaxis = axis({});
    if (!L.yaxis) L.yaxis = axis({});
    if (L.polar) {
      L.polar = Object.assign({}, L.polar, { bgcolor: 'rgba(0,0,0,0)' });
      L.polar.angularaxis = Object.assign({}, L.polar.angularaxis || {}, { gridcolor: GRID, linecolor: LINE });
      L.polar.radialaxis = Object.assign({}, L.polar.radialaxis || {}, { gridcolor: GRID, linecolor: LINE });
    }
    L.legend = Object.assign({}, L.legend || {}, { bgcolor: 'rgba(0,0,0,0)', font: Object.assign({}, (L.legend || {}).font || {}, { family: SANS, color: INK }) });
    L.hoverlabel = Object.assign({}, L.hoverlabel || {}, { bgcolor: '#ffffff', bordercolor: '#d6d0f6',
                                                          font: { family: SANS, color: INK } });
    if (Array.isArray(L.shapes)) L.shapes = L.shapes.map(function (s) {
      s = withColours(s, ['fillcolor']); if (s.line) s.line = withColours(s.line, ['color']); return s; });
    if (Array.isArray(L.annotations)) L.annotations = L.annotations.map(function (a) {
      a = withColours(a, ['arrowcolor', 'bgcolor', 'bordercolor']);
      if (a.font) a.font = withColours(a.font, ['color']);
      return a; });
    if (Array.isArray(L.colorway)) L.colorway = L.colorway.map(soften);
    return L;
  }

  function apply(gd) {
    if (!window.Plotly || !gd || !gd.data || gd._danceBusy) return;
    var want = style();
    var styled = gd._danceStyled && gd.data === gd._danceStyled;
    if (want === 'restyled' && !styled) {
      gd._danceOrig = { data: gd.data, layout: gd.layout };    // what the server sent
      var data = gd.data.map(restyleTrace), layout = restyleLayout(gd.layout);
      gd._danceBusy = true;
      Plotly.react(gd, data, layout, gd._context).then(function () {
        gd._danceStyled = gd.data; gd._danceBusy = false;
      }, function () { gd._danceBusy = false; });
    } else if (want === 'legacy' && styled && gd._danceOrig) {
      var o = gd._danceOrig;
      gd._danceBusy = true;
      Plotly.react(gd, o.data, o.layout, gd._context).then(function () {
        gd._danceStyled = null; gd._danceOrig = null; gd._danceBusy = false;
      }, function () { gd._danceBusy = false; });
    }
  }
  function hook(gd) {
    if (!gd || gd._danceHooked || !gd.on) return;
    gd._danceHooked = true;
    // a new render from the server arrives as a fresh data array: restyle it
    gd.on('plotly_afterplot', function () { if (!gd._danceBusy) setTimeout(function () { apply(gd); }, 0); });
    apply(gd);
  }
  function scan() { document.querySelectorAll('.js-plotly-plot').forEach(hook); }

  // ---- the control --------------------------------------------------------
  function setStyle(s, tell) {
    document.body.classList.toggle('dance-plots-restyled', s === 'restyled');
    try { localStorage.setItem(KEY, s); } catch (e) {}
    if (tell && window.Shiny && Shiny.setInputValue) Shiny.setInputValue('plot_style', s);
    document.querySelectorAll('.js-plotly-plot').forEach(function (gd) { hook(gd); apply(gd); });
  }
  function start() {
    var saved = 'legacy';
    try { saved = localStorage.getItem(KEY) || 'legacy'; } catch (e) {}
    if (saved === 'restyled') {
      document.body.classList.add('dance-plots-restyled');
      var r = document.querySelector('input[name=plot_style][value=restyled]');
      if (r) r.checked = true;
    }
    if (window.jQuery) {
      jQuery(document).on('change', 'input[name=plot_style]', function () { setStyle(this.value, false); });
      jQuery(document).on('shiny:connected', function () {
        var s = style();
        if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('plot_style', s);
      });
      jQuery(document).on('shiny:value', function () { setTimeout(scan, 0); });
      jQuery(document).on('shown.bs.tab', function () { setTimeout(scan, 50); });
    }
    scan();
  }
  if (document.readyState !== 'loading') start(); else document.addEventListener('DOMContentLoaded', start);
  window.dancePlotStyle = { soften: soften, set: function (s) { setStyle(s, true); } };
})();

/* The macOS app's "Quit DANCE" (app.R): say so, and close the window when the
   browser allows it (an app window opened by the launcher does). */
(function () {
  function hook() {
    if (!window.Shiny || !Shiny.addCustomMessageHandler) return false;
    Shiny.addCustomMessageHandler('dance_quit', function (msg) {   // Shiny requires the one argument
      document.body.innerHTML = '<div style="font-family:Nunito,sans-serif;color:#363b57;text-align:center;' +
        'margin-top:20vh;font-size:20px">DANCE has stopped. You can close this window.</div>';
      setTimeout(function () { try { window.close(); } catch (e) {} }, 300);
    });
    return true;
  }
  if (!hook()) document.addEventListener('DOMContentLoaded', hook);
})();
