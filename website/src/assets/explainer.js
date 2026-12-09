// Figures of the "How it works" page (docs/how-it-works.md).
// Each <figure data-xfig="name"> gets an SVG drawn here, in front of its caption.
// Everything is a planar section: atom i at the origin, its test points on a
// circle, and neighbors given by direction, distance and grown radius.
(() => {
  const NS = "http://www.w3.org/2000/svg";
  const TAU = Math.PI * 2;

  function el(name, attrs = {}, parent) {
    const e = document.createElementNS(NS, name);
    for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
    if (parent) parent.appendChild(e);
    return e;
  }

  function text(parent, x, y, s, cls = "xf-t", anchor = "middle") {
    const t = el("text", { x, y, class: cls, "text-anchor": anchor }, parent);
    t.textContent = s;
    return t;
  }

  function svg(fig, w, h, label) {
    const s = el("svg", { viewBox: `0 0 ${w} ${h}`, class: "xf-svg", role: "img", "aria-label": label });
    fig.insertBefore(s, fig.firstChild);
    return s;
  }

  // Points evenly spaced on a circle, starting at angle a0.
  function ring(n, a0 = 0) {
    return Array.from({ length: n }, (_, k) => a0 + (TAU * k) / n);
  }

  // Is the point at angle a on the circle of radius R around the origin inside
  // the circle of radius Rj around (jx, jy)? This is the distance test of SR.
  function buried(a, R, jx, jy, Rj) {
    const dx = R * Math.cos(a) - jx;
    const dy = R * Math.sin(a) - jy;
    return dx * dx + dy * dy < Rj * Rj;
  }

  // Cosine of the cap opening for grown radii Ri, Rj at distance d.
  const capT = (Ri, Rj, d) => (Ri * Ri + d * d - Rj * Rj) / (2 * Ri * d);
  // Distance at which a neighbor of grown radius Rj has cap cosine t.
  const distForT = (Ri, Rj, t) => Ri * t + Math.sqrt(Math.max(Ri * Ri * t * t - Ri * Ri + Rj * Rj, 0));
  const angDiff = (a, b) => Math.abs(((a - b + 3 * Math.PI) % TAU) - Math.PI);

  function arcPath(cx, cy, r, a0, a1) {
    const large = a1 - a0 > Math.PI ? 1 : 0;
    const p = (a) => `${(cx + r * Math.cos(a)).toFixed(2)} ${(cy - r * Math.sin(a)).toFixed(2)}`;
    return `M ${p(a0)} A ${r} ${r} 0 ${large} 0 ${p(a1)}`;
  }

  function wedge(cx, cy, r, a0, a1) {
    const p = (a) => `${(cx + r * Math.cos(a)).toFixed(2)} ${(cy - r * Math.sin(a)).toFixed(2)}`;
    return `M ${cx} ${cy} L ${p(a0)} A ${r} ${r} 0 0 0 ${p(a1)} Z`;
  }

  function arrowHead(defs) {
    const m = el("marker", { id: "xf-arrow", viewBox: "0 0 10 10", refX: 9, refY: 5, markerWidth: 7, markerHeight: 7, orient: "auto-start-reverse" }, defs);
    el("path", { d: "M 0 0 L 10 5 L 0 10 z", class: "xf-head" }, m);
  }

  // Shared scene: grown radius of i = 3.1 Å (carbon 1.7 + probe 1.4).
  const RI = 3.1;

  // ---------- Shrake-Rupley ----------
  function figSR(fig) {
    const s = svg(fig, 600, 330, "Test points on atom i; those inside the grown sphere of neighbor j are buried");
    const k = 40, cx = 220, cy = 165;
    const rj = 1.55, Rj = rj + 1.4, d = 3.4, aj = 0.35;
    const jx = d * Math.cos(aj), jy = d * Math.sin(aj);
    // Grown spheres
    el("circle", { cx, cy, r: RI * k, class: "xf-grown" }, s);
    el("circle", { cx: cx + jx * k, cy: cy - jy * k, r: Rj * k, class: "xf-grown" }, s);
    // Atoms
    el("circle", { cx, cy, r: 1.7 * k, class: "xf-atom" }, s);
    el("circle", { cx: cx + jx * k, cy: cy - jy * k, r: rj * k, class: "xf-atom" }, s);
    text(s, cx, cy + 6, "i", "xf-t xf-it");
    text(s, cx + jx * k, cy - jy * k + 6, "j", "xf-t xf-it");
    // Probe touching the surface of i on the left
    const pa = Math.PI * 0.82;
    const px = cx + RI * k * Math.cos(pa), py = cy - RI * k * Math.sin(pa);
    el("circle", { cx: px, cy: py, r: 1.4 * k, class: "xf-probe" }, s);
    el("circle", { cx: px, cy: py, r: 2.2, class: "xf-dot" }, s);
    text(s, px - 8, py - 1.4 * k - 8, "probe, 1.4 Å", "xf-t xf-small", "middle");
    // Radius annotation
    const ra = -Math.PI * 0.62;
    el("line", { x1: cx, y1: cy, x2: cx + RI * k * Math.cos(ra), y2: cy - RI * k * Math.sin(ra), class: "xf-dim" }, s);
    text(s, cx - 30, cy + 58, "r + 1.4 Å", "xf-t xf-small", "end");
    // Points
    let open = 0;
    for (const a of ring(36, 0.05)) {
      const b = buried(a, RI, jx, jy, Rj);
      if (!b) open++;
      el("circle", { cx: cx + RI * k * Math.cos(a), cy: cy - RI * k * Math.sin(a), r: 4.6, class: b ? "xf-pt xf-pt--in" : "xf-pt" }, s);
    }
    // Legend
    const lx = 470;
    el("circle", { cx: lx, cy: 120, r: 5, class: "xf-pt" }, s);
    text(s, lx + 14, 125, "exposed", "xf-t xf-small", "start");
    el("circle", { cx: lx, cy: 146, r: 5, class: "xf-pt xf-pt--in" }, s);
    text(s, lx + 14, 151, "buried", "xf-t xf-small", "start");
    text(s, lx - 6, 190, "exposed area of i =", "xf-t xf-small", "start");
    text(s, lx - 6, 208, `4π(r+1.4)² × ${open}/36`, "xf-t xf-small xf-mono", "start");
  }

  // ---------- Lee-Richards ----------
  function figLR(fig) {
    const s = svg(fig, 600, 300, "A slice through a group of atoms with the exposed arcs highlighted");
    const k = 27, cx = 300, cy = 140;
    const circles = [
      [0, 0, 2.6], [3.3, 1.2, 2.2], [2.6, -2.4, 2.4], [-3.1, -1.4, 2.3],
      [-1.6, 2.7, 2.1], [5.6, -0.9, 1.9], [-5.2, 1.0, 1.8],
    ];
    for (const [x, y, r] of circles) el("circle", { cx: cx + x * k, cy: cy - y * k, r: r * k, class: "xf-slice" }, s);
    // Exposed arcs: sample each circle and keep the runs outside every other circle.
    circles.forEach(([x, y, r], i) => {
      const n = 360;
      let run = [];
      const flush = () => {
        if (run.length > 1) el("polyline", { points: run.join(" "), class: "xf-arc" }, s);
        run = [];
      };
      // Start at a buried angle so runs do not wrap around.
      let start = 0;
      for (let q = 0; q < n; q++) {
        const a = (TAU * q) / n;
        const px = x + r * Math.cos(a), py = y + r * Math.sin(a);
        if (circles.some(([ox, oy, or], j) => j !== i && (px - ox) ** 2 + (py - oy) ** 2 < or * or)) { start = q; break; }
      }
      for (let q = 0; q <= n; q++) {
        const a = (TAU * (q + start)) / n;
        const px = x + r * Math.cos(a), py = y + r * Math.sin(a);
        const hidden = circles.some(([ox, oy, or], j) => j !== i && (px - ox) ** 2 + (py - oy) ** 2 < or * or);
        if (hidden) flush();
        else run.push(`${(cx + px * k).toFixed(1)},${(cy - py * k).toFixed(1)}`);
      }
      flush();
    });
    text(s, 300, 290, "exposed arc length × slice thickness, summed over slices", "xf-t xf-small xf-mute");
  }

  // ---------- The cap ----------
  function figCap(fig) {
    const s = svg(fig, 600, 330, "The buried points form a cap around the direction of j with opening alpha");
    const defs = el("defs", {}, s);
    arrowHead(defs);
    const k = 42, cx = 210, cy = 170;
    const Rj = 2.95, d = 3.6, aj = 0.25;
    const jx = d * Math.cos(aj), jy = d * Math.sin(aj);
    const t = capT(RI, Rj, d), alpha = Math.acos(t);
    el("path", { d: wedge(cx, cy, RI * k + 30, aj - alpha, aj + alpha), class: "xf-capwedge" }, s);
    el("circle", { cx, cy, r: RI * k, class: "xf-grown xf-grown--i" }, s);
    el("circle", { cx: cx + jx * k, cy: cy - jy * k, r: Rj * k, class: "xf-grown xf-grown--dash" }, s);
    el("path", { d: arcPath(cx, cy, RI * k, aj - alpha, aj + alpha), class: "xf-caparc" }, s);
    for (const a of ring(36, 0.05)) {
      const b = buried(a, RI, jx, jy, Rj);
      el("circle", { cx: cx + RI * k * Math.cos(a), cy: cy - RI * k * Math.sin(a), r: 4.4, class: b ? "xf-pt xf-pt--in" : "xf-pt" }, s);
    }
    // Direction of j
    el("line", { x1: cx, y1: cy, x2: cx + jx * k, y2: cy - jy * k, class: "xf-dir", "marker-end": "url(#xf-arrow)" }, s);
    el("circle", { cx: cx + jx * k, cy: cy - jy * k, r: 3, class: "xf-dot" }, s);
    text(s, cx + jx * k + 10, cy - jy * k - 8, "j", "xf-t xf-it", "start");
    el("circle", { cx, cy, r: 3, class: "xf-dot" }, s);
    text(s, cx - 10, cy + 5, "i", "xf-t xf-it", "end");
    // Edge of the cap and the angle
    const ea = aj + alpha;
    el("line", { x1: cx, y1: cy, x2: cx + RI * k * Math.cos(ea), y2: cy - RI * k * Math.sin(ea), class: "xf-dim" }, s);
    el("path", { d: arcPath(cx, cy, 46, aj, ea), class: "xf-angle" }, s);
    text(s, cx + 58 * Math.cos(aj + alpha / 2), cy - 58 * Math.sin(aj + alpha / 2) + 5, "α", "xf-t xf-it xf-acc");
    text(s, cx + (d * k) / 2 * Math.cos(aj) + 4, cy - (d * k) / 2 * Math.sin(aj) + 20, "d", "xf-t xf-it", "middle");
    // Notes
    const lx = 430;
    text(s, lx, 110, "direction of j", "xf-t xf-small", "start");
    text(s, lx, 130, "→ which cap", "xf-t xf-small xf-mute", "start");
    text(s, lx, 170, "t = cos α", "xf-t xf-small xf-acc xf-mono", "start");
    text(s, lx, 190, "→ how wide", "xf-t xf-small xf-mute", "start");
    text(s, lx, 236, "same direction, same t", "xf-t xf-small", "start");
    text(s, lx, 256, "→ same buried points", "xf-t xf-small xf-mute", "start");
  }

  // ---------- The table ----------
  function figTable(fig) {
    const s = svg(fig, 600, 300, "A grid of masks indexed by direction cell and cap bin");
    const dirs = [0, Math.PI * 0.75, Math.PI * 1.5];
    const ts = [0.92, 0.75, 0.55, 0.3, 0.05];
    const x0 = 150, dx = 96, y0 = 78, dy = 82, rr = 28;
    text(s, x0 + dx * 2, 26, "t bin →  (wider caps to the right)", "xf-t xf-small xf-mute");
    ["cell 0", "cell 1", "cell 2"].forEach((lab, r) => text(s, 70, y0 + r * dy + 5, lab, "xf-t xf-small xf-mute", "end"));
    text(s, 28, y0 + dy + 5, "↓", "xf-t xf-small xf-mute");
    dirs.forEach((a, r) => {
      ts.forEach((t, c) => {
        const gx = x0 + c * dx, gy = y0 + r * dy;
        const alpha = Math.acos(t);
        el("path", { d: wedge(gx, gy, rr + 7, a - alpha, a + alpha), class: "xf-capwedge" }, s);
        el("circle", { cx: gx, cy: gy, r: rr, class: "xf-grown" }, s);
        for (const p of ring(24, 0.1)) {
          const b = angDiff(p, a) < alpha;
          el("circle", { cx: gx + rr * Math.cos(p), cy: gy - rr * Math.sin(p), r: 2.6, class: b ? "xf-pt xf-pt--in" : "xf-pt" }, s);
        }
      });
    });
    text(s, 300, 292, "one mask per entry: 1 bit per test point", "xf-t xf-small xf-mute");
  }

  // ---------- Bits ----------
  function figBits(fig) {
    const s = svg(fig, 600, 270, "Visible bits AND NOT the masks of two neighbors, then a population count");
    const n = 16;
    const mj = [0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const mk = [0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1];
    const vis1 = mj.map((b) => 1 - b);
    const vis2 = vis1.map((v, q) => v & (1 - mk[q]));
    const rows = [
      ["visible", Array(n).fill(1), "xf-b1"],
      ["mask of j", mj, "xf-bm"],
      ["visible", vis1, "xf-b1"],
      ["mask of k", mk, "xf-bm"],
      ["visible", vis2, "xf-b1"],
    ];
    const bx = 112, bw = 22, by = 14, bh = 32;
    rows.forEach(([lab, bits, cls], r) => {
      const y = by + r * (bh + 9);
      text(s, bx - 14, y + 22, lab, "xf-t xf-small xf-mute", "end");
      bits.forEach((b, q) => {
        el("rect", { x: bx + q * bw, y, width: bw - 3, height: bh, class: b ? `xf-bit ${cls}` : "xf-bit" }, s);
        text(s, bx + q * bw + (bw - 3) / 2, y + 22, String(b), b ? "xf-t xf-mono xf-small xf-on" : "xf-t xf-mono xf-small xf-off");
      });
      if (r === 2 || r === 4) text(s, bx + n * bw + 12, y + 22, "&= ~mask", "xf-t xf-mono xf-small xf-acc", "start");
    });
    text(s, bx + n * bw + 12, by + 5 * (bh + 9) + 16, `popcount = ${vis2.reduce((a, b) => a + b, 0)}`, "xf-t xf-mono xf-small", "start");
  }

  // ---------- Table and filter modes ----------
  // One atom i, one neighbor j, drawn as one mode sees it. Shared by the
  // interactive figure and the three overview cards.
  const CELLS = 16; // direction cells around the circle (planar stand-in for the octahedral grid)
  const BINS = 12; // bins of t over [-1, 1]
  const RJ = 2.95;
  const CELL_W = TAU / CELLS;
  const binOf = (t) => Math.min(BINS - 1, Math.max(0, Math.floor(((t + 1) / 2) * BINS)));
  const binLo = (b) => -1 + (2 * b) / BINS;
  const binHi = (b) => -1 + (2 * (b + 1)) / BINS;
  // The direction slider spans two cells around the cell boundary at 1.5 cells.
  const dirOf = (u) => CELL_W * (0.6 + 1.8 * u);

  function drawScene(s, o) {
    const { mode, cx, cy, k, n, pr, labels } = o;
    const aj = dirOf(o.dir);
    const d = o.dist;
    const jx = d * Math.cos(aj), jy = d * Math.sin(aj);
    const t = capT(RI, RJ, d);
    const cell = Math.floor(aj / CELL_W);
    const ac = (cell + 0.5) * CELL_W; // cell center
    const b = binOf(t);
    // Table: the neighbor moved to the cell center, with the cap of the bin center.
    const tc = (binLo(b) + binHi(b)) / 2;
    const dc = distForT(RI, RJ, tc);
    const alphaC = Math.acos(Math.max(-1, Math.min(1, tc)));
    // Filter: inner = buried for every direction in the cell and every t in the bin.
    const half = CELL_W / 2;
    const aMin = Math.acos(Math.min(1, binHi(b)));
    const aMax = Math.acos(Math.max(-1, binLo(b)));
    const R = RI * k;

    if (labels) {
      for (let c = 0; c < CELLS; c++) {
        const a = c * CELL_W;
        el("line", { x1: cx, y1: cy, x2: cx + (R + 34) * Math.cos(a), y2: cy - (R + 34) * Math.sin(a), class: "xf-cellline" }, s);
      }
    }
    if (mode !== "standard") {
      el("path", { d: wedge(cx, cy, R + (labels ? 150 : 2.2 * RJ * k), cell * CELL_W, (cell + 1) * CELL_W), class: "xf-cell" }, s);
      if (labels) text(s, cx + R * 0.6 * Math.cos(ac), cy - R * 0.6 * Math.sin(ac) + 4, "cell", "xf-t xf-small xf-mute");
    }

    const inCap = d < RI + RJ;
    if (mode === "filter" && inCap) {
      // The uncertain band, outer minus inner, on both edges of the cap.
      const lo = Math.max(0, aMin - half), hi = aMax + half;
      for (const sgn of [-1, 1]) {
        const a0 = ac + sgn * lo, a1 = ac + sgn * hi;
        el("path", { d: arcPath(cx, cy, R, Math.min(a0, a1), Math.max(a0, a1)), class: "xf-band", "stroke-width": pr * 3.6 }, s);
      }
    }

    el("circle", { cx, cy, r: R, class: "xf-grown xf-grown--i" }, s);
    el("circle", { cx: cx + jx * k, cy: cy - jy * k, r: RJ * k, class: "xf-grown xf-grown--j" }, s);
    el("circle", { cx: cx + jx * k, cy: cy - jy * k, r: pr * 0.7, class: "xf-dot" }, s);
    text(s, cx + jx * k + pr * 2.2, cy - jy * k + 5, "j", "xf-t xf-it", "start");
    el("circle", { cx, cy, r: pr * 0.7, class: "xf-dot" }, s);
    text(s, cx - pr * 2.2, cy + 5, "i", "xf-t xf-it", "end");
    if (mode === "table" && inCap) {
      const qx = dc * Math.cos(ac), qy = dc * Math.sin(ac);
      el("circle", { cx: cx + qx * k, cy: cy - qy * k, r: RJ * k, class: "xf-grown xf-grown--table" }, s);
    }

    const r = { exposed: 0, exposedStd: 0, tests: 0, wrong: 0 };
    for (const a of ring(n, 0.03)) {
      const truth = buried(a, RI, jx, jy, RJ);
      if (!truth) r.exposedStd++;
      let res = truth, ring2 = null;
      const th = angDiff(a, ac);
      if (mode === "standard") {
        r.tests++;
      } else if (mode === "table") {
        res = inCap && th < alphaC;
        if (res !== truth) { r.wrong++; ring2 = "xf-ring xf-ring--miss"; }
      } else {
        const inner = inCap && th + half < aMin;
        const outer = inCap && th - half < aMax;
        if (!inner && outer) { r.tests++; ring2 = "xf-ring xf-ring--test"; }
      }
      if (!res) r.exposed++;
      const px = cx + R * Math.cos(a), py = cy - R * Math.sin(a);
      if (ring2) el("circle", { cx: px, cy: py, r: pr * 1.8, class: ring2 }, s);
      el("circle", { cx: px, cy: py, r: pr, class: res ? "xf-pt xf-pt--in" : "xf-pt" }, s);
    }
    return r;
  }

  // Overview cards: the same atom and neighbor in each mode.
  function miniScene(slot) {
    const mode = slot.dataset.xmini;
    const s = el("svg", { viewBox: "0 0 240 200", class: "xf-svg xf-mini", role: "img", "aria-label": `Test points of atom i in the ${mode} mode` });
    slot.appendChild(s);
    const n = 32;
    const r = drawScene(s, { mode, dir: 0.27, dist: 3.9, cx: 92, cy: 112, k: 21, n, pr: 4.2, labels: false });
    // What the figure shows, in numbers, at the foot of the card.
    const card = slot.closest(".xcard");
    if (!card) return;
    const stats = document.createElement("span");
    stats.className = "xcard__s";
    const row = (label, value, cls = "") => `<span>${label}</span><b class="${cls}">${value}</b>`;
    stats.innerHTML =
      row("distance tests", `${r.tests} / ${n}`) +
      row("wrong points", String(r.wrong), r.wrong ? "is-bad" : "is-ok");
    card.appendChild(stats);
  }

  function figModes(fig) {
    const N = 48;
    const state = { mode: "table", dir: 0.27, dist: 3.9 };

    const panel = document.createElement("div");
    panel.className = "xf-controls";
    panel.innerHTML = `
      <div class="seg" role="group" aria-label="Mode">
        <button type="button" data-m="standard">Standard</button>
        <button type="button" data-m="table">Table</button>
        <button type="button" data-m="filter">Filter</button>
      </div>
      <label class="xf-range">direction of j <input type="range" min="0" max="1" step="0.002" data-k="dir"></label>
      <label class="xf-range">distance <input type="range" min="2.4" max="5.6" step="0.01" data-k="dist"></label>`;
    fig.insertBefore(panel, fig.firstChild);
    const s = svg(fig, 640, 340, "Interactive comparison of the standard, table and filter modes");
    fig.insertBefore(s, panel.nextSibling);
    const stats = document.createElement("p");
    stats.className = "xf-stats";
    stats.setAttribute("aria-live", "polite");
    fig.insertBefore(stats, s.nextSibling);
    panel.querySelector('[data-k="dir"]').value = state.dir;
    panel.querySelector('[data-k="dist"]').value = state.dist;

    function draw() {
      while (s.firstChild) s.removeChild(s.firstChild);
      const r = drawScene(s, { ...state, cx: 190, cy: 170, k: 36, n: N, pr: 4.4, labels: true });

      const lx = 520;
      let ly = 40;
      const item = (mark, label) => { mark(lx, ly); text(s, lx + 16, ly + 5, label, "xf-t xf-small", "start"); ly += 24; };
      item((x, y) => el("circle", { cx: x, cy: y, r: 5, class: "xf-pt" }, s), "exposed");
      item((x, y) => el("circle", { cx: x, cy: y, r: 5, class: "xf-pt xf-pt--in" }, s), "buried");
      if (state.mode === "table") {
        item((x, y) => el("circle", { cx: x, cy: y, r: 8, class: "xf-ring xf-ring--miss" }, s), "wrong side");
        item((x, y) => el("line", { x1: x - 8, y1: y, x2: x + 8, y2: y, class: "xf-grown xf-grown--table" }, s), "j as the table sees it");
      }
      if (state.mode === "filter") {
        item((x, y) => el("circle", { cx: x, cy: y, r: 8, class: "xf-ring xf-ring--test" }, s), "distance test");
        item((x, y) => el("line", { x1: x - 8, y1: y, x2: x + 8, y2: y, class: "xf-band", "stroke-width": 16 }, s), "outer − inner");
      }

      const msg = {
        standard: `${N} distance tests. Exposed points: ${r.exposed} of ${N}.`,
        table: `0 distance tests. Exposed points: ${r.exposed} of ${N}; standard SR: ${r.exposedStd}. ${r.wrong} point${r.wrong === 1 ? "" : "s"} on the wrong side.`,
        filter: `${r.tests} distance test${r.tests === 1 ? "" : "s"} instead of ${N}. Exposed points: ${r.exposed} of ${N}; standard SR: ${r.exposedStd}.`,
      };
      stats.textContent = msg[state.mode];
      panel.querySelectorAll("[data-m]").forEach((btn) => btn.setAttribute("aria-pressed", String(btn.dataset.m === state.mode)));
    }

    panel.addEventListener("click", (e) => {
      const btn = e.target.closest("[data-m]");
      if (btn) { state.mode = btn.dataset.m; draw(); }
    });
    panel.addEventListener("input", (e) => {
      const key = e.target.dataset.k;
      if (key) { state[key] = parseFloat(e.target.value); draw(); }
    });
    draw();
  }

  const FIGS = { sr: figSR, lr: figLR, cap: figCap, table: figTable, bits: figBits, modes: figModes };
  document.querySelectorAll("figure[data-xfig]").forEach((fig) => {
    const f = FIGS[fig.dataset.xfig];
    if (f) f(fig);
  });
  document.querySelectorAll("[data-xmini]").forEach(miniScene);
})();
