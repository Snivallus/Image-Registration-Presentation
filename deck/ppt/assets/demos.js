/* Deck interactions (deck/ppt).
   Each demo is a self-contained block inside one slide: the markup carries
   nothing but `data-demo="<name>"`, and this file builds the SVG and wires the
   pointer events.  No ids are used, because the overview grid clones every
   slide (O key) and duplicate ids would make the clones hijack the real
   handlers.  Everything reads colours from CSS custom properties, so a theme
   switch repaints the demo without reloading it.

   Keyboard: the deck's build-step handler runs in the capture phase and eats
   ArrowRight while a page still has hidden steps.  Slides that host a demo are
   handled there with `if (e.target.closest('.demo')) return;` — see
   index.html — so a focused slider or handle keeps its arrow keys. */
(function () {
  'use strict';

  var NS = 'http://www.w3.org/2000/svg';

  function el(name, attrs, parent) {
    var n = document.createElementNS(NS, name);
    if (attrs) for (var k in attrs) n.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(n);
    return n;
  }

  function text(parent, x, y, str, cls) {
    var t = el('text', { x: x, y: y, class: cls || 'demo-label' }, parent);
    t.textContent = str;
    return t;
  }

  /* ---------- cubic uniform B-spline basis on [0,1] ---------- */
  function basis(t) {
    var u = 1 - t, tt = t * t, ttt = tt * t;
    return [
      (u * u * u) / 6,
      (3 * ttt - 6 * tt + 4) / 6,
      (-3 * ttt + 3 * tt + 3 * t + 1) / 6,
      ttt / 6,
    ];
  }

  function fmt(v, d) { return (v >= 0 ? '+' : '−') + Math.abs(v).toFixed(d); }

  /* ============================================================
     DEMO: lattice — drag one control point, watch its 4x4 support
     ============================================================ */
  function initLattice(root) {
    var NX = 6, NY = 6;                    // control points per axis
    var X0 = 70, Y0 = 70, DX = 148, DY = 96;
    var probe = { x: 440, y: 310 };  // cell centre: the 4x4 box then looks symmetric
    var off = [];                          // c[i][j] = {x,y}
    var active = [];
    var i, j;
    for (i = 0; i < NX; i++) {
      off.push([]); active.push([]);
      for (j = 0; j < NY; j++) { off[i].push({ x: 0, y: 0 }); active[i].push(true); }
    }

    var svg = el('svg', {
      viewBox: '0 0 900 600', class: 'demo-svg',
      role: 'img', 'aria-label': '拖动控制点观察 4x4 邻域权重与探测点位移',
    }, root.querySelector('.demo-stage') || root);

    var gGrid = el('g', { class: 'demo-grid' }, svg);
    var gSupport = el('g', { class: 'demo-support' }, svg);
    var gPoints = el('g', { class: 'demo-points' }, svg);
    var gArrow = el('g', { class: 'demo-arrow' }, svg);
    var gProbe = el('g', { class: 'demo-probe' }, svg);

    /* cell index and local coordinates of the probe */
    var px = (probe.x - X0) / DX, ix = Math.floor(px), s = px - ix;
    var py = (probe.y - Y0) / DY, iy = Math.floor(py), t = py - iy;
    var Bs = basis(s), Bt = basis(t);
    var ids = [];
    for (var l = 0; l < 4; l++) for (var m = 0; m < 4; m++) {
      ids.push({ i: ix - 1 + l, j: iy - 1 + m, w: Bs[l] * Bt[m] });
    }

    function anchor(i, j) { return { x: X0 + i * DX, y: Y0 + j * DY }; }

    function render() {
      /* Only active points contribute: switching one off must remove its share
         from both the displacement and the effective weight sum. */
      var u = { x: 0, y: 0 }, wsum = 0;
      ids.forEach(function (p) {
        if (!active[p.i][p.j]) return;
        u.x += p.w * off[p.i][p.j].x;
        u.y += p.w * off[p.i][p.j].y;
        wsum += p.w;
      });

      gGrid.textContent = '';
      gPoints.textContent = '';
      gSupport.textContent = '';
      gArrow.textContent = '';

      /* image domain */
      el('rect', { x: X0, y: Y0, width: (NX - 1) * DX, height: (NY - 1) * DY, class: 'demo-domain' }, gGrid);

      /* grid through the deformed anchors */
      for (var jj = 0; jj < NY; jj++) {
        var pts = [];
        for (var ii = 0; ii < NX; ii++) {
          var a = anchor(ii, jj);
          pts.push(a.x + off[ii][jj].x, a.y + off[ii][jj].y);
        }
        el('polyline', { points: pts.join(' '), class: 'demo-line' }, gGrid);
      }
      for (var ii2 = 0; ii2 < NX; ii2++) {
        var pts2 = [];
        for (var jj2 = 0; jj2 < NY; jj2++) {
          var b = anchor(ii2, jj2);
          pts2.push(b.x + off[ii2][jj2].x, b.y + off[ii2][jj2].y);
        }
        el('polyline', { points: pts2.join(' '), class: 'demo-line' }, gGrid);
      }

      /* support: a faint box round the 4x4 block, spokes, weight-sized circles */
      var bx0 = Infinity, by0 = Infinity, bx1 = -Infinity, by1 = -Infinity;
      ids.forEach(function (p) {
        var a = anchor(p.i, p.j);
        bx0 = Math.min(bx0, a.x + off[p.i][p.j].x - 22);
        by0 = Math.min(by0, a.y + off[p.i][p.j].y - 22);
        bx1 = Math.max(bx1, a.x + off[p.i][p.j].x + 22);
        by1 = Math.max(by1, a.y + off[p.i][p.j].y + 22);
      });
      el('rect', { x: bx0.toFixed(1), y: by0.toFixed(1),
                   width: (bx1 - bx0).toFixed(1), height: (by1 - by0).toFixed(1),
                   class: 'demo-support-box' }, gSupport);
      ids.forEach(function (p) {
        if (!active[p.i][p.j]) return;
        var a = anchor(p.i, p.j);
        el('line', { x1: probe.x, y1: probe.y,
                     x2: a.x + off[p.i][p.j].x, y2: a.y + off[p.i][p.j].y,
                     class: 'demo-spoke',
                     'stroke-width': (1 + 6 * p.w).toFixed(2) }, gSupport);
      });

      /* all control points; the 16 in support are drawn on top, radius by weight */
      for (var a1 = 0; a1 < NX; a1++) for (var b1 = 0; b1 < NY; b1++) {
        var an = anchor(a1, b1);
        var on = active[a1][b1];
        el('circle', { cx: an.x + off[a1][b1].x, cy: an.y + off[a1][b1].y, r: 6,
                       class: 'demo-anchor' + (on ? '' : ' is-off') }, gPoints);
      }
      ids.forEach(function (p) {
        var a = anchor(p.i, p.j);
        var on = active[p.i][p.j];
        var c = el('circle', {
          cx: a.x + off[p.i][p.j].x, cy: a.y + off[p.i][p.j].y,
          r: (7 + 13 * p.w).toFixed(1),
          class: 'demo-support-pt' + (on ? '' : ' is-off'),
          'data-i': p.i, 'data-j': p.j,
        }, gPoints);
        if (on) c.style.cursor = 'grab';
      });

      /* the dragged handle: the heaviest point of the support */
      var top = ids.slice().sort(function (a, b) { return b.w - a.w; })[0];
      var ha = anchor(top.i, top.j);
      el('circle', {
        cx: ha.x + off[top.i][top.j].x, cy: ha.y + off[top.i][top.j].y, r: 11,
        class: 'demo-handle' + (active[top.i][top.j] ? '' : ' is-off'),
        'data-i': top.i, 'data-j': top.j,
      }, gPoints);

      /* probe + displacement arrow */
      el('circle', { cx: probe.x, cy: probe.y, r: 7, class: 'demo-probe-pt' }, gProbe);
      text(gProbe, probe.x + 13, probe.y - 13, 'P');
      var ex = probe.x + u.x, ey = probe.y + u.y;
      if (Math.hypot(u.x, u.y) > 2) {
        el('line', { x1: probe.x, y1: probe.y, x2: ex, y2: ey, class: 'demo-vector' }, gArrow);
        el('circle', { cx: ex, cy: ey, r: 6, class: 'demo-vector-tip' }, gArrow);
      }

      /* readouts */
      var cTop = off[top.i][top.j];
      set('c-x', fmt(cTop.x, 1));
      set('c-y', fmt(cTop.y, 1));
      set('u-x', fmt(u.x, 1));
      set('u-y', fmt(u.y, 1));
      set('w-sum', wsum.toFixed(3));
      var nOn = 0;
      for (var q1 = 0; q1 < NX; q1++) for (var q2 = 0; q2 < NY; q2++) if (active[q1][q2]) nOn++;
      set('n-param', String(nOn) + ' / ' + (NX * NY));
    }

    function set(key, val) {
      var node = root.querySelector('[data-read="' + key + '"]');
      if (node) node.textContent = val;
    }

    /* ---- dragging ---- */
    var drag = null;
    svg.style.touchAction = 'none';
    svg.addEventListener('pointerdown', function (e) {
      var hit = e.target.closest && e.target.closest('[data-i]');
      if (!hit || !active[+hit.dataset.i][+hit.dataset.j]) return;
      var a = anchor(+hit.dataset.i, +hit.dataset.j);
      var p = svg.createSVGPoint();
      p.x = e.clientX; p.y = e.clientY;
      var m = svg.getScreenCTM();
      if (!m) return;
      var loc = p.matrixTransform(m.inverse());
      drag = { i: +hit.dataset.i, j: +hit.dataset.j, dx: loc.x - a.x, dy: loc.y - a.y };
      svg.setPointerCapture(e.pointerId);
      e.preventDefault();
    });

    svg.addEventListener('pointermove', function (e) {
      if (!drag) return;
      var p = svg.createSVGPoint();
      p.x = e.clientX; p.y = e.clientY;
      var m = svg.getScreenCTM();
      if (!m) return;
      var loc = p.matrixTransform(m.inverse());
      var a = anchor(drag.i, drag.j);
      var lim = 120;
      off[drag.i][drag.j].x = Math.max(-lim, Math.min(lim, loc.x - a.x - drag.dx));
      off[drag.i][drag.j].y = Math.max(-lim, Math.min(lim, loc.y - a.y - drag.dy));
      render();
    });

    function endDrag(e) {
      if (!drag) return;
      drag = null;
      try { svg.releasePointerCapture(e.pointerId); } catch (err) {}
    }
    svg.addEventListener('pointerup', endDrag);
    svg.addEventListener('pointercancel', endDrag);

    /* ---- reset + active toggle ---- */
    var btn = root.querySelector('[data-demo-reset]');
    if (btn) btn.addEventListener('click', function () {
      for (var a = 0; a < NX; a++) for (var b = 0; b < NY; b++) {
        off[a][b].x = 0; off[a][b].y = 0; active[a][b] = true;
      }
      if (chk) chk.checked = true;
      render();
    });

    var chk = root.querySelector('[data-demo-active]');
    if (chk) chk.addEventListener('change', function () {
      var top = ids.slice().sort(function (a, b) { return b.w - a.w; })[0];
      active[top.i][top.j] = chk.checked;
      render();
    });

    render();
  }

  /* ---------- shared: the real T2 slice behind both demos ----------
     assets/demo_data.js carries a 128x128 8-bit version of the slice that
     fig1_5_joint_histogram.png is built from (data/aanlib/mr1_024.gif). */
  var MRI = null;
  function mri() {
    if (MRI) return MRI;
    var src = window.DEMO_MRI;
    var bin = atob(src.data);
    var px = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) px[i] = bin.charCodeAt(i);
    MRI = { w: src.w, h: src.h, row: src.row, px: px };
    return MRI;
  }
  function wrap01(v) { return v < 0 ? 0 : (v > 1 ? 1 : v); }
  /* grey value at a fractional position; 0 outside the image */
  function sliceAt(x, y) {
    var m = mri();
    if (x < 0 || x > 1 || y < 0 || y > 1) return 0;
    var fx = x * (m.w - 1), fy = y * (m.h - 1);
    var x0 = Math.floor(fx), y0 = Math.floor(fy);
    var x1 = Math.min(m.w - 1, x0 + 1), y1 = Math.min(m.h - 1, y0 + 1);
    var tx = fx - x0, ty = fy - y0;
    var v00 = m.px[y0 * m.w + x0], v10 = m.px[y0 * m.w + x1];
    var v01 = m.px[y1 * m.w + x0], v11 = m.px[y1 * m.w + x1];
    var v = (v00 * (1 - tx) + v10 * tx) * (1 - ty) + (v01 * (1 - tx) + v11 * tx) * ty;
    return v / 255;
  }
  function profileAt(t) {
    var m = mri();
    if (t < 0 || t > 1) return 0;
    var f = t * (m.w - 1), i0 = Math.floor(f), i1 = Math.min(m.w - 1, i0 + 1);
    var v = m.px[m.row * m.w + i0] * (1 - (f - i0)) + m.px[m.row * m.w + i1] * (f - i0);
    return v / 255;
  }

  /* ============================================================
     DEMO: ssd — one real slice row, a built-in misregistration of 0.12,
     and the residual/SSD that follows from the sampling position
     ============================================================ */
  function initSsd(root) {
    var AX0 = 70, AX1 = 830, ABASE = 292;
    var BX0 = 70, BX1 = 830, BTOP = 360, BBASE = 512;
    var S_MIN = -0.20, S_MAX = 0.20, D = 0.12;
    var K = 128;
    var svg = el('svg', {
      viewBox: '0 0 900 560', class: 'demo-svg',
      role: 'img', 'aria-label': '拖动采样位移, 观察真实剖面逐点残差与 SSD 曲线',
    }, root.querySelector('.demo-stage') || root);

    /* the moving image is the same anatomy displaced by D: Im(x) = If(x - D) */
    function Im(t) { return profileAt(t - D); }
    function If(t) { return profileAt(t); }

    function px(x) { return AX0 + x * (AX1 - AX0); }
    function py(v) { return ABASE - v * 220; }
    function bx(s) { return BX0 + (s - S_MIN) / (S_MAX - S_MIN) * (BX1 - BX0); }
    function by(v) { return BBASE - v * (BBASE - BTOP); }

    function ssd(s) {
      var sum = 0, n = 0;
      for (var k = 0; k < K; k++) {
        var x = k / (K - 1), q = x + s;
        if (q < D || q > 1 + D) continue;
        var r = If(x) - Im(q);
        sum += r * r; n++;
      }
      return n ? sum / n : 0;
    }

    var gStatic = el('g', {}, svg);
    var gDynamic = el('g', {}, svg);

    el('line', { x1: AX0, y1: ABASE, x2: AX1, y2: ABASE, class: 'demo-axis' }, gStatic);
    el('line', { x1: BX0, y1: BBASE, x2: BX1, y2: BBASE, class: 'demo-axis' }, gStatic);
    text(gStatic, AX1 - 8, ABASE + 26, 'x', 'demo-label');
    text(gStatic, BX0, BBASE + 28, '采样位移 s', 'demo-label');
    text(gStatic, AX0, ABASE - 236, '真实 T2 剖面（第 ' + (mri().row + 1) + ' 行, 128 点）', 'demo-label');

    /* moving profile: the displaced copy, drawn once */
    var ptsM = [];
    for (var i = 0; i <= 240; i++) {
      var t = i / 240;                     /* stays inside the frame: Im(t) = If(t - D) */
      ptsM.push(px(t) + ',' + py(Im(t)));
    }
    el('polyline', { points: ptsM.join(' '), class: 'demo-curve-m' }, gStatic);

    var maxSsd = 0;
    for (var j = 0; j <= 80; j++) { maxSsd = Math.max(maxSsd, ssd(S_MIN + (S_MAX - S_MIN) * j / 80)); }
    maxSsd = maxSsd || 1;
    var ssdPts = [];
    for (var j2 = 0; j2 <= 80; j2++) {
      var s2 = S_MIN + (S_MAX - S_MIN) * j2 / 80;
      ssdPts.push(bx(s2) + ',' + by(ssd(s2) / maxSsd));
    }
    el('polyline', { points: ssdPts.join(' '), class: 'demo-curve-b' }, gStatic);
    text(gStatic, BX0, BTOP - 16, 'SSD（按最大值归一）', 'demo-label');
    el('line', { x1: bx(D), y1: BTOP, x2: bx(D), y2: BBASE, class: 'demo-truth' }, gStatic);
    text(gStatic, bx(D) + 8, BTOP + 30, '真实位移', 'demo-label');

    function render(s) {
      gDynamic.textContent = '';
      var ptsF = [];
      for (var i = 0; i <= 240; i++) {
        var t = i / 240;
        ptsF.push(px(t) + ',' + py(If(t)));
      }
      el('polyline', { points: ptsF.join(' '), class: 'demo-curve-f' }, gDynamic);

      for (var k = 0; k < K; k += 3) {
        var x = k / (K - 1), q = x + s;
        if (q < D || q > 1 + D) continue;
        el('line', { x1: px(x), y1: py(If(x)), x2: px(x), y2: py(Im(q)),
                     class: 'demo-resid' }, gDynamic);
      }

      var v = ssd(s) / maxSsd;
      el('line', { x1: bx(s), y1: BTOP, x2: bx(s), y2: BBASE, class: 'demo-cursor' }, gDynamic);
      el('circle', { cx: bx(s), cy: by(v), r: 7, class: 'demo-cursor-dot' }, gDynamic);

      set('s', (s >= 0 ? '+' : '−') + Math.abs(s * 100).toFixed(0) + ' 像素');
      set('ssd', ssd(s).toFixed(4));
      set('rms', Math.sqrt(ssd(s)).toFixed(3));
    }

    function set(key, val) {
      var node = root.querySelector('[data-read="' + key + '"]');
      if (node) node.textContent = val;
    }

    var range = root.querySelector('[data-demo-range]');
    if (range) {
      range.addEventListener('input', function () { render(parseFloat(range.value)); });
      render(parseFloat(range.value));
    } else {
      render(0);
    }
  }

  /* ============================================================
     DEMO: nmi — the same real slice with an affine grey relation
     (0.6 I + 60, exactly panel (c) of fig1_5), so two misregistered
     images can have a huge SSD and still a clean joint histogram
     ============================================================ */
  function initNmi(root) {
    var NB = 32, CELL = 13, GX = 90, GY = 76;
    var S_MIN = -0.12, S_MAX = 0.12, D = 0.0;   // only the grey relation differs at s = 0
    var GAIN = 0.6, OFFSET = 60 / 255;
    var svg = el('svg', {
      viewBox: '0 0 900 560', class: 'demo-svg',
      role: 'img', 'aria-label': '拖动错位量, 观察真实 MRI 的联合直方图与 NMI',
    }, root.querySelector('.demo-stage') || root);

    /* moving: M(x) = 0.6 * I(x - D) + 60 */
    function M(x, y) { return wrap01(GAIN * sliceAt(x - D, y) + OFFSET); }

    var gStatic = el('g', {}, svg);
    var gCells = el('g', {}, svg);

    el('rect', { x: GX, y: GY, width: NB * CELL, height: NB * CELL, class: 'demo-frame' }, gStatic);
    text(gStatic, GX + NB * CELL / 2 - 42, GY + NB * CELL + 34, '浮动图像灰度', 'demo-label');
    text(gStatic, GX, GY - 16, '联合直方图（' + NB + ' 档, 越深越多）', 'demo-label');
    el('text', { x: 26, y: GY + NB * CELL / 2, class: 'demo-label',
                 transform: 'rotate(-90 26 ' + (GY + NB * CELL / 2) + ')' }, gStatic).textContent = '固定图像灰度';

    function histogram(s) {
      var H = [], i, j;
      for (i = 0; i < NB; i++) { H.push(new Array(NB).fill(0)); }
      var n = 0, m = mri();
      for (var iy = 0; iy < m.h; iy++) {
        for (var ix = 0; ix < m.w; ix++) {
          var x = ix / (m.w - 1), y = iy / (m.h - 1);
          var f = sliceAt(x, y);
          if (f < 0.08) continue;                 // brain only: background would swamp one bin
          var q = x + s;
          if (q < 0 || q > 1) continue;
          var g = M(q, y);
          var a = Math.min(NB - 1, Math.floor(f * NB));
          var b = Math.min(NB - 1, Math.floor(g * NB));
          H[a][b]++; n++;
        }
      }
      var pa = new Array(NB).fill(0), pb = new Array(NB).fill(0);
      for (i = 0; i < NB; i++) for (j = 0; j < NB; j++) {
        var p = n ? H[i][j] / n : 0;
        H[i][j] = p; pa[i] += p; pb[j] += p;
      }
      var ha = 0, hb = 0, mi = 0;
      for (i = 0; i < NB; i++) {
        if (pa[i] > 0) ha -= pa[i] * Math.log2(pa[i]);
        if (pb[i] > 0) hb -= pb[i] * Math.log2(pb[i]);
      }
      for (i = 0; i < NB; i++) for (j = 0; j < NB; j++) {
        var p2 = H[i][j];
        if (p2 > 0) mi += p2 * Math.log2(p2 / (pa[i] * pb[j]));
      }
      var hab = ha + hb - mi;
      return { H: H, mi: mi, nmi: hab > 1e-9 ? (ha + hb) / hab : 1 };
    }

    function render(s) {
      var st = histogram(s);
      gCells.textContent = '';
      var maxP = 0;
      st.H.forEach(function (row) { row.forEach(function (p) { if (p > maxP) maxP = p; }); });
      for (var i = 0; i < NB; i++) for (var j = 0; j < NB; j++) {
        var p = st.H[i][j];
        if (p <= 0) continue;
        el('rect', {
          x: GX + i * CELL, y: GY + (NB - 1 - j) * CELL,
          width: CELL - 1, height: CELL - 1,
          class: 'demo-cell',
          'fill-opacity': (0.08 + 0.92 * Math.sqrt(p / (maxP || 1))).toFixed(3),
        }, gCells);
      }
      set('s', (s >= 0 ? '+' : '−') + Math.abs(s * 100).toFixed(0) + ' 像素');
      set('mi', st.mi.toFixed(3));
      set('nmi', st.nmi.toFixed(3));
    }

    function set(key, val) {
      var node = root.querySelector('[data-read="' + key + '"]');
      if (node) node.textContent = val;
    }

    var range = root.querySelector('[data-demo-range]');
    if (range) {
      range.addEventListener('input', function () { render(parseFloat(range.value)); });
      render(parseFloat(range.value));
    } else {
      render(0);
    }
  }
  /* ---------- boot ---------- */
  function boot() {
    document.querySelectorAll('[data-demo]').forEach(function (root) {
      if (root.dataset.demoReady) return;
      root.dataset.demoReady = '1';
      if (root.dataset.demo === 'lattice') initLattice(root);
      if (root.dataset.demo === 'ssd') initSsd(root);
      if (root.dataset.demo === 'nmi') initNmi(root);
    });
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', boot);
  } else {
    boot();
  }

  /* the overview clones slides after load; pick up any demo they contain */
  window.addEventListener('load', boot);
})();
