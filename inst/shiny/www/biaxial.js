// biaxial.js
//
// Interactive biaxial plot of the Review page. The server sends two channels
// of a random subsample of events (message "as-biaxial"); the browser draws
// their density on a logicle scale per channel and redraws as the scales are
// dragged.
//
// Logicle (Parks, Roederer and Moore 2006): linear near zero and logarithmic
// further out. T is the top of the scale, M its decades, W the width of the
// near-linear region in decades and A extra negative decades (0 here). The
// display position y in [0, 1] maps to the data value S(y) for y >= x1 and
// -S(2 x1 - y) below, with S(y) = a e^(b y) - c e^(-d y) + f; the constants
// follow from T, W, M and A. Data values are placed on the scale through a
// table of that map.
//
// Dragging an axis, as in Honeychrome: in the half of the axis nearest zero
// it changes W (outwards widens the linear region); in the far half it
// rescales T (outwards stretches the data). Double-clicking an axis resets
// it. Each channel keeps its scale while the page is open, and every plot
// showing that channel (the two comparison plots of the Spectral correction
// page) is redrawn with it.
//
// The axis labels are the channels' labels (the marker and the channel, as
// "CD4 BV421-A") when the server sends them. When it also sends `choices`
// and `axisInput`, clicking an axis label opens a list of the channels, and
// the one chosen is reported to the Shiny input `axisInput` as
// { axis: "x" or "y", value: channel }; the server then sends the new plot.

(function () {
  'use strict';

  const DEFAULT_W = 0.5, DEFAULT_M = 4.5, DEFAULT_A = 0;
  const W_PER_PX = 0.004, T_PX_PER_E = 120;
  const MARGIN = { left: 78, right: 18, top: 34, bottom: 66 };
  const BIN_PX = 2, TABLE_N = 2048;
  const LABEL_PX = 30;   // depth of the axis label strips (below x, left of y)
  const SUPERSCRIPT = { '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴',
                        '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹', '-': '⁻' };

  const scales = {};   // per channel name: { T, W }
  const plots = {};    // per element id: data and drag state

  function logicle(T, W, M, A) {
    const w = W / (M + A), x2 = A / (M + A), x1 = x2 + w, x0 = x2 + 2 * w;
    const b = (M + A) * Math.LN10;
    let d = b;
    if (w > 0) {
      let lo = 0, hi = b;
      for (let i = 0; i < 80; i++) {
        const mid = 0.5 * (lo + hi);
        if (2 * (Math.log(mid) - Math.log(b)) + w * (b + mid) > 0) hi = mid; else lo = mid;
      }
      d = 0.5 * (lo + hi);
    }
    const ca = Math.exp(x0 * (b + d));
    const mfa = Math.exp(b * x1) - ca * Math.exp(-d * x1);
    const a = T / (Math.exp(b) - mfa - ca * Math.exp(-d));
    const c = ca * a, f = -mfa * a;
    const S = (y) => a * Math.exp(b * y) - c * Math.exp(-d * y) + f;
    const inverse = (y) => (y >= x1 ? S(y) : -S(2 * x1 - y));
    const table = new Float64Array(TABLE_N);
    for (let i = 0; i < TABLE_N; i++) table[i] = inverse(i / (TABLE_N - 1));
    // data value to display position; NaN off the scale
    function forward(v) {
      if (!(v >= table[0]) || v > table[TABLE_N - 1]) return NaN;
      let lo = 0, hi = TABLE_N - 1;
      while (hi - lo > 1) {
        const mid = (lo + hi) >> 1;
        if (table[mid] <= v) lo = mid; else hi = mid;
      }
      const span = table[hi] - table[lo];
      return (lo + (span > 0 ? (v - table[lo]) / span : 0)) / (TABLE_N - 1);
    }
    return { forward, bottom: table[0], top: T };
  }

  function turbo(t) {
    const r = 0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943))));
    const g = 0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604))));
    const b = 0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973))));
    const c = (v) => Math.max(0, Math.min(255, Math.round(255 * v)));
    return [c(r), c(g), c(b)];
  }

  function decadeLabel(v) {
    if (v === 0) return '0';
    const k = Math.round(Math.log10(Math.abs(v)));
    const exp = String(k).split('').map((ch) => SUPERSCRIPT[ch]).join('');
    return (v < 0 ? '−' : '') + '10' + exp;
  }

  // Major ticks (0 and the decades) and minor ticks (2 to 9 times each decade)
  // inside the scale.
  function ticks(scale) {
    const major = [0], minor = [];
    const topK = Math.ceil(Math.log10(scale.top));
    for (let k = 1; k <= topK; k++) {
      for (const s of [1, -1]) {
        const v = s * Math.pow(10, k);
        if (v >= scale.bottom && v <= scale.top) major.push(v);
        for (let m = 2; m < 10; m++) {
          const u = s * m * Math.pow(10, k - 1);
          if (k > 1 && u >= scale.bottom && u <= scale.top) minor.push(u);
        }
      }
    }
    return { major, minor };
  }

  function scaleOf(name, top) {
    if (!scales[name]) scales[name] = { T: top, W: DEFAULT_W };
    return scales[name];
  }

  function labelOf(axis) { return axis.label || axis.name; }

  // A small downward triangle after a label that can be clicked.
  function chooserMark(ctx, x, y) {
    ctx.beginPath();
    ctx.moveTo(x, y - 3); ctx.lineTo(x + 8, y - 3); ctx.lineTo(x + 4, y + 2);
    ctx.closePath();
    ctx.fill();
  }

  function render(id) {
    const p = plots[id];
    if (!p || !p.data) return;
    const canvas = p.canvas, ctx = canvas.getContext('2d');
    const W = canvas.width, H = canvas.height;
    const pw = W - MARGIN.left - MARGIN.right, ph = H - MARGIN.top - MARGIN.bottom;
    const sx = scaleOf(p.data.x.name, p.data.top), sy = scaleOf(p.data.y.name, p.data.top);
    const lx = logicle(sx.T, sx.W, DEFAULT_M, DEFAULT_A), ly = logicle(sy.T, sy.W, DEFAULT_M, DEFAULT_A);

    ctx.clearRect(0, 0, W, H);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, W, H);

    // density on a grid of BIN_PX pixels
    const nx = Math.floor(pw / BIN_PX), ny = Math.floor(ph / BIN_PX);
    const counts = new Float32Array(nx * ny);
    const xs = p.data.x.values, ys = p.data.y.values;
    let off = 0, maxCount = 0;
    for (let i = 0; i < xs.length; i++) {
      const u = lx.forward(xs[i]), v = ly.forward(ys[i]);
      if (isNaN(u) || isNaN(v)) { off++; continue; }
      const bx = Math.min(nx - 1, Math.floor(u * nx)), by = Math.min(ny - 1, Math.floor((1 - v) * ny));
      const k = by * nx + bx;
      counts[k] += 1;
      if (counts[k] > maxCount) maxCount = counts[k];
    }
    const img = new ImageData(nx, ny);
    const norm = Math.log(1 + Math.max(1, maxCount));
    for (let k = 0; k < counts.length; k++) {
      if (!counts[k]) continue;
      const t = 0.12 + 0.88 * Math.log(1 + counts[k]) / norm;
      const rgb = turbo(t);
      img.data[4 * k] = rgb[0]; img.data[4 * k + 1] = rgb[1]; img.data[4 * k + 2] = rgb[2]; img.data[4 * k + 3] = 255;
    }
    const tmp = document.createElement('canvas');
    tmp.width = nx; tmp.height = ny;
    tmp.getContext('2d').putImageData(img, 0, 0);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(tmp, MARGIN.left, MARGIN.top, nx * BIN_PX, ny * BIN_PX);

    // frame, ticks and labels
    ctx.strokeStyle = '#1f2d3d';
    ctx.lineWidth = 1;
    ctx.strokeRect(MARGIN.left + 0.5, MARGIN.top + 0.5, pw, ph);
    ctx.font = '12px "DM Sans", sans-serif';
    ctx.fillStyle = '#1f2d3d';
    const drawTicks = (scale, isX) => {
      const t = ticks(scale);
      const place = (v) => (isX ? MARGIN.left + scale.forward(v) * pw : MARGIN.top + (1 - scale.forward(v)) * ph);
      // minor ticks, leaving out any within 3 px of another tick (they crowd near zero)
      const taken = t.major.map(place);
      ctx.beginPath();
      for (const v of t.minor) {
        const q = place(v);
        if (taken.some((u) => Math.abs(u - q) < 3)) continue;
        taken.push(q);
        if (isX) { ctx.moveTo(q, MARGIN.top + ph); ctx.lineTo(q, MARGIN.top + ph + 3); }
        else { ctx.moveTo(MARGIN.left, q); ctx.lineTo(MARGIN.left - 3, q); }
      }
      ctx.stroke();
      const majors = t.major.slice().sort((a, b) => a - b);
      ctx.beginPath();
      for (const v of majors) {
        const q = place(v);
        if (isX) { ctx.moveTo(q, MARGIN.top + ph); ctx.lineTo(q, MARGIN.top + ph + 6); }
        else { ctx.moveTo(MARGIN.left, q); ctx.lineTo(MARGIN.left - 6, q); }
      }
      ctx.stroke();
      // labels, skipping any too close to the previous one (0 first)
      const order = [0].concat(majors.filter((v) => v !== 0).sort((a, b) => Math.abs(a) - Math.abs(b)));
      const used = [];
      for (const v of order) {
        const q = place(v);
        if (used.some((u) => Math.abs(u - q) < (isX ? 30 : 16))) continue;
        used.push(q);
        const label = decadeLabel(v);
        if (isX) { ctx.textAlign = 'center'; ctx.textBaseline = 'top'; ctx.fillText(label, q, MARGIN.top + ph + 8); }
        else { ctx.textAlign = 'right'; ctx.textBaseline = 'middle'; ctx.fillText(label, MARGIN.left - 9, q); }
      }
    };
    drawTicks(lx, true);
    drawTicks(ly, false);

    ctx.font = '600 13px "DM Sans", sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'bottom';
    const choosable = !!(p.data.choices && p.data.axisInput);
    const xLabel = labelOf(p.data.x), yLabel = labelOf(p.data.y);
    ctx.fillText(xLabel, MARGIN.left + pw / 2, H - 8);
    if (choosable) chooserMark(ctx, MARGIN.left + pw / 2 + ctx.measureText(xLabel).width / 2 + 6, H - 14);
    ctx.save();
    ctx.translate(16, MARGIN.top + ph / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = 'top';
    ctx.fillText(yLabel, 0, 0);
    if (choosable) chooserMark(ctx, ctx.measureText(yLabel).width / 2 + 6, 6);
    ctx.restore();
    ctx.textAlign = 'left';
    ctx.textBaseline = 'alphabetic';
    ctx.font = '12px "DM Sans", sans-serif';
    ctx.fillText(p.data.title, MARGIN.left, MARGIN.top - 12);

    const info = document.getElementById(p.data.info);
    if (info) {
      const fmt = (s) => 'T ' + s.T.toExponential(2) + ', W ' + s.W.toFixed(2);
      info.textContent = labelOf(p.data.x) + ': ' + fmt(sx) + '   ·   ' + labelOf(p.data.y) + ': ' + fmt(sy) +
        '   ·   ' + off.toLocaleString() + ' of ' + xs.length.toLocaleString() + ' events off scale';
    }
  }

  // Which axis strip a point is in, and the position along that axis
  // (0 at the low end, 1 at the top of the scale). The outer strips holding
  // the axis labels are reported as { axis, label: true }.
  function hit(p, ev) {
    const r = p.canvas.getBoundingClientRect();
    const mx = (ev.clientX - r.left) * p.canvas.width / r.width;
    const my = (ev.clientY - r.top) * p.canvas.height / r.height;
    const pw = p.canvas.width - MARGIN.left - MARGIN.right, ph = p.canvas.height - MARGIN.top - MARGIN.bottom;
    if (mx >= MARGIN.left && mx <= MARGIN.left + pw && my > p.canvas.height - LABEL_PX && my <= p.canvas.height)
      return { axis: 'x', label: true };
    if (my >= MARGIN.top && my <= MARGIN.top + ph && mx >= 0 && mx < LABEL_PX)
      return { axis: 'y', label: true };
    if (mx >= MARGIN.left && mx <= MARGIN.left + pw && my > MARGIN.top + ph && my <= p.canvas.height)
      return { axis: 'x', pos: (mx - MARGIN.left) / pw };
    if (my >= MARGIN.top && my <= MARGIN.top + ph && mx < MARGIN.left && mx >= 0)
      return { axis: 'y', pos: 1 - (my - MARGIN.top) / ph };
    return null;
  }

  // Redraws every other plot that shows the channel `name`.
  function redrawOthers(id, name) {
    for (const other of Object.keys(plots)) {
      const q = plots[other];
      if (other !== id && q.data && (q.data.x.name === name || q.data.y.name === name)) render(other);
    }
  }

  // The list of channels opened by a click on an axis label.
  let menu = null;
  function closeMenu() {
    if (menu) { menu.remove(); menu = null; }
  }
  function openMenu(p, axis, ev) {
    closeMenu();
    const current = axis === 'x' ? p.data.x.name : p.data.y.name;
    const sel = document.createElement('select');
    sel.className = 'as-axis-menu';
    sel.size = Math.min(12, p.data.choices.length);
    for (const c of p.data.choices) {
      const o = document.createElement('option');
      o.value = c.value;
      o.textContent = c.label;
      if (c.value === current) o.selected = true;
      sel.appendChild(o);
    }
    sel.style.position = 'fixed';
    sel.style.left = Math.max(4, Math.min(ev.clientX - 90, window.innerWidth - 240)) + 'px';
    sel.style.top = Math.max(4, Math.min(ev.clientY - 20, window.innerHeight - 260)) + 'px';
    sel.style.zIndex = 2000;
    const choose = () => {
      const value = sel.value;
      closeMenu();
      if (value && value !== current && window.Shiny)
        Shiny.setInputValue(p.data.axisInput, { axis, value }, { priority: 'event' });
    };
    sel.addEventListener('click', choose);
    sel.addEventListener('keydown', (e) => {
      if (e.key === 'Enter') choose();
      if (e.key === 'Escape') closeMenu();
    });
    sel.addEventListener('blur', () => window.setTimeout(closeMenu, 150));
    document.body.appendChild(sel);
    menu = sel;
    sel.focus();
  }

  function attach(id) {
    const el = document.getElementById(id);
    if (!el) return null;
    const canvas = el.querySelector('canvas');
    const p = { canvas, data: null, drag: null };
    plots[id] = p;
    let pending = false;
    const redraw = () => {
      if (pending) return;
      pending = true;
      window.requestAnimationFrame(() => { pending = false; render(id); });
    };
    canvas.addEventListener('mousemove', (ev) => {
      if (p.drag) return;
      const h = hit(p, ev);
      const choosable = p.data && p.data.choices && p.data.axisInput;
      canvas.style.cursor = !h ? 'default' : h.label ? (choosable ? 'pointer' : 'default') :
        (h.axis === 'x' ? 'ew-resize' : 'ns-resize');
    });
    canvas.addEventListener('mousedown', (ev) => {
      if (!p.data) return;
      const h = hit(p, ev);
      if (!h) return;
      if (h.label) {
        if (p.data.choices && p.data.axisInput) { openMenu(p, h.axis, ev); ev.preventDefault(); }
        return;
      }
      const name = h.axis === 'x' ? p.data.x.name : p.data.y.name;
      const s = scaleOf(name, p.data.top);
      p.drag = { axis: h.axis, name, zone: h.pos < 0.5 ? 'W' : 'T', x: ev.clientX, y: ev.clientY, T: s.T, W: s.W };
      ev.preventDefault();
    });
    window.addEventListener('mousemove', (ev) => {
      if (!p.drag) return;
      const delta = p.drag.axis === 'x' ? ev.clientX - p.drag.x : p.drag.y - ev.clientY;
      const s = scales[p.drag.name];
      if (p.drag.zone === 'W') s.W = Math.max(0, Math.min(DEFAULT_M / 2, p.drag.W + delta * W_PER_PX));
      else s.T = Math.max(100, Math.min(1e10, p.drag.T * Math.exp(-delta / T_PX_PER_E)));
      redraw();
      redrawOthers(id, p.drag.name);
    });
    window.addEventListener('mouseup', () => { p.drag = null; });
    canvas.addEventListener('dblclick', (ev) => {
      if (!p.data) return;
      const h = hit(p, ev);
      if (!h || h.label) return;
      const name = h.axis === 'x' ? p.data.x.name : p.data.y.name;
      scales[name] = { T: p.data.top, W: DEFAULT_W };
      redraw();
      redrawOthers(id, name);
    });
    return p;
  }

  if (window.Shiny) {
    Shiny.addCustomMessageHandler('as-biaxial', (msg) => {
      const p = plots[msg.id] || attach(msg.id);
      if (!p) return;
      msg.x.values = Float64Array.from(msg.x.values, (v) => (v === null ? NaN : v));
      msg.y.values = Float64Array.from(msg.y.values, (v) => (v === null ? NaN : v));
      p.data = msg;
      render(msg.id);
    });
  }

  window.AutoSpectralBiaxial = { logicle, render, scales, plots };
})();
