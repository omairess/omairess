/* ==========================================================================
 * www/dance-plot-axes.js -- tick spacing on every plot; clock times on hover
 *
 * DISPLAY ONLY: nothing the server computed is changed, and the exported
 * script, report and tables are not affected.
 *
 * 1. TICK SPACING. Every interactive (plotly) plot gets a small "Ticks" button
 *    (top left, shown when the pointer is over the plot). It sets the spacing
 *    of the x ticks, the y ticks and, on a polar plot, the radial ticks. On a
 *    time axis labelled in clock time the x spacing is in hours and the labels
 *    stay in clock time (HH:MM, "(+1d)" on the next day). "Use for every plot"
 *    makes the choice the default for all plots (remembered in this browser);
 *    otherwise it holds for that plot until the page is reloaded. "Reset"
 *    puts back the plot's own ticks.
 *
 * 2. CLOCK TIMES ON HOVER. When a plot's time axis is labelled in clock time,
 *    the time in its hover label (which plotly prints as the raw axis number,
 *    e.g. 12.47799) is shown as HH:MM. The clock time of a position is read
 *    off the axis's own labels (linear between two labelled ticks), so the
 *    hover and the axis cannot disagree.
 * ========================================================================== */
(function () {
  var KEY = 'dance.axisTicks';
  var perPlot = {};                       // plot id -> settings, for this page
  var all = null;                         // the "every plot" default, remembered
  try { all = JSON.parse(localStorage.getItem(KEY) || 'null'); } catch (e) { all = null; }

  function pad(n) { return (n < 10 ? '0' : '') + n; }
  function isAxisKey(k, xy) { return new RegExp('^' + xy + 'axis\\d*$').test(k); }

  // ---- clock axes ---------------------------------------------------------
  // An axis is a clock axis when every tick label reads HH:MM, optionally
  // followed by "(+Nd)". Midnight crossings without a day suffix are unwrapped.
  var CLOCK = /^\s*(\d{1,2}):(\d{2})(?:\s*\(([+-]?\d+)d\))?\s*$/;
  function clockMap(ax) {
    var tv = ax && ax.tickvals, tt = ax && ax.ticktext;
    if (!Array.isArray(tv) || !Array.isArray(tt) || tv.length < 2 || tv.length !== tt.length) return null;
    var pts = [];
    for (var i = 0; i < tv.length; i++) {
      var m = CLOCK.exec(String(tt[i]).replace(/<[^>]*>/g, ' '));
      var x = Number(tv[i]);
      if (!m || !isFinite(x)) return null;
      pts.push({ x: x, c: +m[1] + (+m[2]) / 60 + 24 * (m[3] ? +m[3] : 0) });
    }
    pts.sort(function (a, b) { return a.x - b.x; });
    for (i = 1; i < pts.length; i++) {
      while (pts[i].c <= pts[i - 1].c) pts[i].c += 24;
      if (!(pts[i].x > pts[i - 1].x)) return null;
    }
    var xs = pts.map(function (p) { return p.x; }), cs = pts.map(function (p) { return p.c; });
    return { xs: xs, cs: cs, day0: Math.floor(cs[0] / 24) };
  }
  function lin(a, b, v) {                 // piecewise linear a -> b, extended at both ends
    var n = a.length, i = 1;
    while (i < n - 1 && v > a[i]) i++;
    return b[i - 1] + (b[i] - b[i - 1]) * (v - a[i - 1]) / (a[i] - a[i - 1]);
  }
  function fmtClock(c, day0) {
    var tot = Math.round(c * 60), day = Math.floor(tot / 1440), mm = tot - day * 1440;
    var s = pad(Math.floor(mm / 60)) + ':' + pad(mm % 60), d = day - day0;
    return d ? s + ' (' + (d > 0 ? '+' : '') + d + 'd)' : s;
  }

  // ---- the plot's own ticks, captured from each render ---------------------
  var KEEP = ['tickmode', 'tickvals', 'ticktext', 'dtick', 'tick0'];
  function capture(gd) {
    var L = gd.layout, orig = {}, clock = {};
    Object.keys(L).forEach(function (k) {
      if (isAxisKey(k, 'x') || isAxisKey(k, 'y')) {
        var o = {}; KEEP.forEach(function (p) { o[p] = L[k][p]; }); orig[k] = o;
        if (isAxisKey(k, 'x')) { var m = clockMap(L[k]); if (m) clock[k] = m; }
      } else if (/^polar\d*$/.test(k) && L[k] && L[k].radialaxis) {
        var r = {}; KEEP.forEach(function (p) { r[p] = L[k].radialaxis[p]; }); orig[k] = r;
      }
    });
    gd._danceAxOrig = orig; gd._danceClock = clock;
  }
  // This plot's own choice, else the "every plot" default. A default is only
  // applied to an axis it suits (2 to 100 ticks over the axis): a y spacing of
  // 10 chosen on one plot would leave a single tick on an axis from 0 to 0.3.
  function settings(gd) {
    if (gd.id && perPlot[gd.id]) return { s: perPlot[gd.id], shared: false };
    return { s: all, shared: true };
  }
  function suits(ax, step) {
    var r = ax && ax.range, n = r ? Math.abs(Number(r[1]) - Number(r[0])) / step : NaN;
    return isFinite(n) && n >= 2 && n <= 100;
  }

  function update(gd, cfg) {
    var s = cfg.s;
    var FL = gd._fullLayout || {}, orig = gd._danceAxOrig || {}, upd = {};
    function restore(prefix, o) { KEEP.forEach(function (p) { upd[prefix + '.' + p] = o && o[p] !== undefined ? o[p] : null; }); }
    Object.keys(FL).forEach(function (k) {
      var isx = isAxisKey(k, 'x'), isy = isAxisKey(k, 'y'), ax = FL[k];
      if (!isx && !isy) {
        if (/^polar\d*$/.test(k)) {
          if (s && s.r > 0 && (!cfg.shared || suits(FL[k].radialaxis, s.r))) { upd[k + '.radialaxis.tickmode'] = 'linear'; upd[k + '.radialaxis.dtick'] = s.r; upd[k + '.radialaxis.tick0'] = 0; }
          else restore(k + '.radialaxis', orig[k]);
        }
        return;
      }
      if (!ax || ax.type === 'category' || ax.type === 'multicategory' || ax.type === 'date' || ax.type === 'log') return;
      var map = isx && gd._danceClock && gd._danceClock[k];
      var step = s ? (map ? s.xc : isx ? s.x : s.y) : null;
      if (!(step > 0) || (cfg.shared && !map && !suits(ax, step))) { restore(k, orig[k]); return; }
      if (map) {
        // clock ticks every `step` hours over the axis range and the plot's own ticks
        var r = (ax.range || []).slice(), ends = map.xs.concat(r).filter(isFinite);
        var lo = lin(map.xs, map.cs, Math.min.apply(null, ends)), hi = lin(map.xs, map.cs, Math.max.apply(null, ends));
        var vals = [], text = [];
        for (var c = Math.ceil(lo / step - 1e-9) * step; c <= hi + 1e-9 && vals.length < 500; c += step) {
          vals.push(lin(map.cs, map.xs, c)); text.push(fmtClock(c, map.day0));
        }
        upd[k + '.tickmode'] = 'array'; upd[k + '.tickvals'] = vals; upd[k + '.ticktext'] = text;
        upd[k + '.dtick'] = null; upd[k + '.tick0'] = null;
      } else {
        upd[k + '.tickmode'] = 'linear'; upd[k + '.dtick'] = step; upd[k + '.tick0'] = 0;
        upd[k + '.tickvals'] = null; upd[k + '.ticktext'] = null;
      }
    });
    return upd;
  }

  function sync(gd) {
    if (!window.Plotly || !gd || !gd.layout || !gd._fullLayout || gd._danceBusy || gd._danceAxBusy) return;
    if (!gd.layout._danceAxMark) {        // a new figure from the server
      capture(gd);
      gd.layout._danceAxMark = true; gd.layout._danceAxSig = '';
    }
    ensureButton(gd); observeHover(gd);
    var cfg = settings(gd), sig = JSON.stringify(cfg);
    if (gd.layout._danceAxSig === sig) return;
    var upd = update(gd, cfg);
    gd.layout._danceAxSig = sig;
    if (!Object.keys(upd).length) return;
    gd._danceAxBusy = true;
    Plotly.relayout(gd, upd).then(function () { gd._danceAxBusy = false; }, function () { gd._danceAxBusy = false; });
  }

  // ---- clock times in the hover labels -----------------------------------
  var NUM = /(^|[^\w:.])(-?\d+(?:\.\d+)?)(?![\w:.])/g;
  function relabel(gd) {
    var hl = gd.querySelector('.hoverlayer'), pts = gd._hoverdata, clock = gd._danceClock;
    if (!hl || !pts || !pts.length || !clock) return;
    var xs = [];
    pts.forEach(function (p) {
      var k = p.xaxis && p.xaxis._name;
      if (k && clock[k] && typeof p.x === 'number' && isFinite(p.x)) xs.push({ x: p.x, map: clock[k] });
    });
    if (!xs.length) return;
    var changed = false;
    hl.querySelectorAll('text, tspan').forEach(function (el) {
      if (el.getAttribute('data-dance-clock') || el.children.length) return;
      var s = el.textContent, out = s.replace(NUM, function (all, pre, tok) {
        var dec = (tok.split('.')[1] || '').length, v = parseFloat(tok);
        var tol = 0.5 * Math.pow(10, -dec) * 1.0001 + 1e-9 * Math.abs(v);
        for (var i = 0; i < xs.length; i++)
          if (Math.abs(v - xs[i].x) <= tol) return pre + fmtClock(lin(xs[i].map.xs, xs[i].map.cs, xs[i].x), xs[i].map.day0);
        return all;
      });
      el.setAttribute('data-dance-clock', '1');
      if (out !== s) { el.textContent = out; changed = true; }
    });
    if (!changed) return;
    // a unified hover box is sized to its old text: widen it if needed
    var lg = hl.querySelector('.legend'), bg = lg && lg.querySelector('rect.bg'), sb = lg && lg.querySelector('.scrollbox');
    if (bg && sb && sb.getBBox) {
      var b = sb.getBBox(), need = b.x + b.width + 8, w = parseFloat(bg.getAttribute('width')) || 0;
      if (need > w) bg.setAttribute('width', need);
    }
  }

  // ---- the "Ticks" button and its panel ------------------------------------
  var X_STEPS = [['', 'auto'], ['0.25', '15 min'], ['0.5', '30 min'], ['1', '1 h'], ['2', '2 h'], ['3', '3 h'],
                 ['4', '4 h'], ['6', '6 h'], ['8', '8 h'], ['12', '12 h'], ['24', '24 h']];
  function ensureButton(gd) {
    if (gd.querySelector(':scope > .dance-ticks-btn')) return;
    var b = document.createElement('button');
    b.type = 'button'; b.className = 'dance-ticks-btn'; b.textContent = 'Ticks';
    b.title = 'Tick spacing of this plot\'s axes';
    b.addEventListener('click', function (e) { e.stopPropagation(); togglePanel(gd); });
    gd.appendChild(b);
  }
  function field(label, html) { return '<label>' + label + html + '</label>'; }
  function togglePanel(gd) {
    var old = gd.querySelector(':scope > .dance-ticks-panel');
    if (old) { old.remove(); return; }
    var FL = gd._fullLayout || {}, keys = Object.keys(FL);
    var hasX = keys.some(function (k) { return isAxisKey(k, 'x') && FL[k] && FL[k].visible !== false && gd._danceAxOrig && gd._danceAxOrig[k]; });
    var hasY = keys.some(function (k) { return isAxisKey(k, 'y') && FL[k] && FL[k].visible !== false && gd._danceAxOrig && gd._danceAxOrig[k]; });
    var hasR = keys.some(function (k) { return /^polar\d*$/.test(k); });
    var clockX = gd._danceClock && Object.keys(gd._danceClock).length > 0;
    var cur = settings(gd), s = cur.s || {};
    var p = document.createElement('div');
    p.className = 'dance-ticks-panel';
    var html = '<div class="dance-ticks-title">Tick spacing</div>';
    if (hasX) html += clockX
      ? field('X axis (time)', '<select data-k="xc">' + X_STEPS.map(function (o) {
          return '<option value="' + o[0] + '"' + (String(s.xc || '') === o[0] ? ' selected' : '') + '>' + o[1] + '</option>'; }).join('') + '</select>')
      : field('X axis, every', '<input data-k="x" type="number" min="0" step="any" placeholder="auto" value="' + (s.x || '') + '">');
    if (hasY) html += field('Y axis, every', '<input data-k="y" type="number" min="0" step="any" placeholder="auto" value="' + (s.y || '') + '">');
    if (hasR) html += field('Radius, every', '<input data-k="r" type="number" min="0" step="any" placeholder="auto" value="' + (s.r || '') + '">');
    html += '<label class="dance-ticks-all"><input type="checkbox" data-k="all"' + (cur.shared && all ? ' checked' : '') +
            '> Use for every plot</label>' +
            '<div class="dance-ticks-actions"><button type="button" data-a="reset">Reset</button>' +
            '<button type="button" data-a="apply" class="primary">Apply</button></div>' +
            '<div class="dance-ticks-note">Empty = the plot\'s own ticks. Every plot: hours on time axes; ' +
            'other spacings only where they give 2 to 100 ticks.</div>';
    p.innerHTML = html;
    p.addEventListener('click', function (e) {
      e.stopPropagation();
      var a = e.target.getAttribute && e.target.getAttribute('data-a');
      if (!a) return;
      var every = p.querySelector('[data-k=all]').checked;
      if (a === 'reset') {
        if (every) { all = null; if (gd.id) delete perPlot[gd.id]; save(); refreshAll(); }
        else if (gd.id) perPlot[gd.id] = { none: true };
      } else {
        var v = {};
        ['xc', 'x', 'y', 'r'].forEach(function (k) { var el = p.querySelector('[data-k=' + k + ']'); var n = el ? parseFloat(el.value) : NaN; if (n > 0) v[k] = n; });
        if (!Object.keys(v).length) v = null;
        if (every) { all = v; if (gd.id) delete perPlot[gd.id]; save(); refreshAll(); }
        else if (gd.id) perPlot[gd.id] = v || { none: true };
      }
      p.remove();
      sync(gd);
    });
    ['mousedown', 'pointerdown', 'wheel', 'keydown'].forEach(function (ev) { p.addEventListener(ev, function (e) { e.stopPropagation(); }); });
    gd.appendChild(p);
  }
  function save() { try { localStorage.setItem(KEY, JSON.stringify(all)); } catch (e) {} }
  function refreshAll() { document.querySelectorAll('.js-plotly-plot').forEach(sync); }
  document.addEventListener('click', function () {
    document.querySelectorAll('.dance-ticks-panel').forEach(function (p) { p.remove(); });
  });

  // ---- hook every plot -----------------------------------------------------
  function hook(gd) {
    if (!gd || !gd.on) return;
    if (!gd._danceAxHooked) {
      gd._danceAxHooked = true;
      gd.on('plotly_afterplot', function () { setTimeout(function () { sync(gd); }, 30); });
    }
    sync(gd);
  }
  // the hover layer can be rebuilt by a new render: watch the current one
  function observeHover(gd) {
    var hl = gd.querySelector('.hoverlayer');
    if (!hl || gd._danceHoverEl === hl || !window.MutationObserver) return;
    if (gd._danceHoverObs) gd._danceHoverObs.disconnect();
    gd._danceHoverEl = hl;
    gd._danceHoverObs = new MutationObserver(function () { relabel(gd); });
    gd._danceHoverObs.observe(hl, { childList: true, subtree: true });
  }
  function scan() { document.querySelectorAll('.js-plotly-plot').forEach(hook); }
  function start() {
    if (window.jQuery) {
      jQuery(document).on('shiny:value', function () { setTimeout(scan, 60); });
      jQuery(document).on('shown.bs.tab', function () { setTimeout(scan, 80); });
    }
    scan();
  }
  if (document.readyState !== 'loading') start(); else document.addEventListener('DOMContentLoaded', start);
  window.danceAxes = { clockMap: clockMap, fmtClock: fmtClock, lin: lin };
})();
