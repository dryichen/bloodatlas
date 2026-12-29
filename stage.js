/* What the cell cloud (cloud.js) shows on this site: the data behind it, its colors, its arrangements, and the first page, on which the
   same cells are a cloud, light up for a gene, line up along the differentiation scheme, give way to the healthy people standing at their ages,
   gather by condition, and leave what repeats.
   Uses the helpers and the data of app.js, which loads after this file; nothing here runs before the atlas has booted. */
'use strict';
const STAGE_COLS = ['#8fa8ff', '#d2694a', '#ffcf7a', '#a3c42f', '#ff86b6', '#6fe6f7', '#b765d1'], NOCLASS = '#8a80a6', HIDDEN = '#5b4d93';      // the lineages on the dark plate, in the order of meta.lineages
const rgb8 = (c) => [1, 3, 5].map((k) => parseInt(c.slice(k, k + 2), 16));
const lift = (c, t, to = [255, 250, 240]) => rgb8(c).map((v, k) => Math.round(v + (to[k] - v) * t));
const dice = (seed) => () => { seed = (seed + 0x6d2b79f5) | 0; let t = Math.imul(seed ^ (seed >>> 15), 1 | seed); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const shuffled = (a, rnd) => { for (let i = a.length - 1; i > 0; i--) { const j = (rnd() * (i + 1)) | 0, t = a[i]; a[i] = a[j]; a[j] = t; } return a; };

/* ---------- the cells: coordinates, class and small neighborhood of each, in an order drawn once, so that any first part of them is an even sample ---------- */
let CELLS = null, ENGINE = null, LOST = 0;
const cellData = () => (CELLS ??= (async () => {
  const b = await bin('cloud'), hl = new DataView(b).getUint32(0, true), head = JSON.parse(new TextDecoder().decode(new Uint8Array(b, 4, hl))), n = head.cells, u = new Uint8Array(b, 4 + hl);
  const order = shuffled(Uint32Array.from({ length: n }, (_, i) => i), dice(7)), xyz = new Float32Array(n * 3), cls = new Uint16Array(n), mic = new Uint16Array(n);
  for (let i = 0; i < n; i++) { const o = order[i]; for (let a = 0; a < 3; a++) xyz[i * 3 + a] = ((u[2 * a * n + o] * 256 + u[(2 * a + 1) * n + o]) - 2048) / 2047; cls[i] = u[6 * n + o]; mic[i] = u[7 * n + o] * 256 + u[8 * n + o]; }
  const rows = new Map(head.genes.map((g, k) => [g, u.subarray(9 * n + k * head.micro, 9 * n + (k + 1) * head.micro)]));
  /* the lineage of a neighborhood: that of most of its cells */
  const NL = M.lineages.length, lin = Uint8Array.from(CLS, (c) => LIN[classLin(c)] ?? NL), vote = new Uint32Array(head.micro * NL), ml = new Uint8Array(head.micro);
  for (let i = 0; i < n; i++) vote[mic[i] * NL + lin[cls[i]]]++;
  for (let m = 0; m < head.micro; m++) { let best = 0; for (let l = 1; l < NL; l++) if (vote[m * NL + l] > vote[m * NL + best]) best = l; ml[m] = best; }
  return { n, xyz, cls, mic, rows, lin, ml, micro: head.micro, per: head.per_class };
})());
/* one engine for the whole visit; null where the browser has no WebGL2, and the pages then keep the flat map */
const STILL = () => matchMedia('(prefers-reduced-motion: reduce)').matches;
const engine = () => (ENGINE ??= (async () => {
  if (!window.BDCA_CLOUD || !document.createElement('canvas').getContext('webgl2')) return null;
  const C = await cellData(), E = BDCA_CLOUD.make({ n: C.n, still: STILL() });
  if (!E) return null;
  E.C = C; E.arrangement('cloud', C.xyz); E.key('class', C.cls); E.key('micro', C.mic);
  const r = dice(11), any = new Uint8Array(C.n); for (let i = 0; i < C.n; i++) any[i] = r() * 255; E.lag('any', any);
  E.face(-0.35, 0.06);
  /* the graphics memory can be taken away (a phone in the background): the page is drawn anew with a new engine, twice at most, then flat */
  E.lost = () => { ENGINE = ++LOST > 2 ? Promise.resolve(null) : null; setTimeout(render, 400); };
  return E;
})().catch((e) => { console.error(e); return null; }));

/* ---------- colors ---------- */
/* paint(ci) -> [color, emphasis 0..1]; the color is #rrggbb or [r, g, b] */
function classLook(E, paint, extra = []) {
  const px = new Uint8Array((CLS.length + extra.length) * 4);
  [...CLS.map((_, ci) => paint(ci)), ...extra].forEach(([c, a], k) => px.set([...(typeof c === 'string' ? rgb8(c) : c), Math.round(a * 255)], k * 4));
  return E.look('class', px);
}
const lineageLook = (E) => (E.byLineage ??= classLook(E, (ci) => [STAGE_COLS[E.C.lin[ci]] || NOCLASS, 0.78], [[NOCLASS, 0.62], [HIDDEN, 0.62]]));
/* a gene: a cell keeps the color of its lineage and shines as much as it expresses the gene; dark below 0.45 of the highest level (on the log scale) */
const glow = (v, top) => { const t = Math.max(0, Math.min(1, (v / top - 0.45) / 0.55)); return t * t * (3 - 2 * t) * 0.55 + t * 0.45; };
const shine = (col, t) => (t <= 0.015 ? [[92, 78, 138], 0.2] : [lift(col, 0.42 * t * t), 0.26 + 0.74 * t]);
function geneLook(E, gi, row, R) {
  const key = gi + (row ? ' m' : ' c'), had = (E.genes ??= new Map()).get(key); if (had) return had;
  let l;
  if (row) {
    let top = 0; for (const v of row) if (v !== 255 && v > top) top = v;
    top = Math.max(top, 48);                    // under log2(CPM + 1) = 3 nowhere: the cloud stays dark
    const px = new Uint8Array(row.length * 4);
    for (let m = 0; m < row.length; m++) { const [c, a] = shine(STAGE_COLS[E.C.ml[m]] || NOCLASS, row[m] === 255 ? 0 : glow(row[m], top)); px.set([...c, Math.round(a * 255)], m * 4); }
    l = E.look('micro', px);
  } else {
    const v = CLS.map((_, c) => { const x = R[(gi * NC + c) * 2]; return x === 255 ? 0 : x; }), top = Math.max(...v, 4);
    l = classLook(E, (c) => shine(STAGE_COLS[E.C.lin[c]] || NOCLASS, glow(v[c], top)));
  }
  E.genes.set(key, l);
  return l;
}
/* where the lit cells are: the middle of the points of a look, weighted by how much they shine */
function litCenter(E, l) {
  const K = l.key === 'micro' ? E.C.mic : E.C.cls; let x = 0, y = 0, z = 0, w = 0;
  for (let i = 0; i < E.C.n; i += 3) { const a = l.rgba[K[i] * 4 + 3] / 255, q = a > 0.45 ? a * a * a : 0; if (!q) continue; x += q * E.C.xyz[i * 3]; y += q * E.C.xyz[i * 3 + 1]; z += q * E.C.xyz[i * 3 + 2]; w += q; }
  return w ? [x / w, y / w, z / w] : null;
}

/* one class alone, in the color of its lineage; where most of its cells are */
const spotLook = (E, ci) => ((E.spots ??= {})[ci] ??= classLook(E, (q) => (q === ci ? [lift(STAGE_COLS[E.C.lin[q]] || NOCLASS, 0.3), 1] : [[92, 78, 138], 0.2])));
function spotAt(E, ci) {
  if (!E.places) { const s = CLS.map(() => new Map()), C = E.C, V = 0.09; for (let i = 0; i < C.n; i++) { const q = [0, 1, 2].map((a) => Math.round(C.xyz[i * 3 + a] / V)).join(), m = s[C.cls[i]], b = m.get(q) || [0, 0, 0, 0]; b[0]++; for (let a = 0; a < 3; a++) b[a + 1] += C.xyz[i * 3 + a]; m.set(q, b); }
    E.places = s.map((m) => { const b = [...m.values()].sort((x, y) => y[0] - x[0])[0] || [1, 0, 0, 0]; return [b[1] / b[0], b[2] / b[0], b[3] / b[0]]; }); }
  return E.places[ci];
}

/* ---------- arrangements ---------- */
const GOLD = Math.PI * (3 - Math.sqrt(5));
/* whole numbers that add up to n, in proportion to w */
function portions(w, n) {
  const sum = w.reduce((a, v) => a + v, 0) || 1, x = w.map((v) => (v / sum) * n), out = x.map(Math.floor); let left = n - out.reduce((a, v) => a + v, 0);
  for (const k of x.map((v, i) => i).sort((a, b) => (x[b] - out[b]) - (x[a] - out[a]))) { if (left-- <= 0) break; out[k]++; }
  return out;
}
/* circles as close to the middle as they can be without touching, largest first unless an order is given; wide > 1 spreads them sideways */
function packed(radii, gap, wide = 1, order = null) {
  const put = [], at = new Array(radii.length);
  for (const k of order || radii.map((_, i) => i).sort((a, b) => radii[b] - radii[a])) {
    const r = radii[k]; let best = put.length ? null : [0, 0, 0];
    const free = (x, y) => put.every((q) => Math.hypot(q.x - x, q.y - y) >= q.r + r + gap - 1e-9), test = (x, y) => { const c = Math.hypot(x / wide, y); if ((!best || c < best[2]) && free(x, y)) best = [x, y, c]; };
    for (let i = 0; i < put.length; i++) {
      const p = put[i], a = p.r + r + gap;
      for (let q = 0; q < 24; q++) test(p.x + a * Math.cos((q * Math.PI) / 12), p.y + a * Math.sin((q * Math.PI) / 12));
      for (let j = 0; j < i; j++) { const o = put[j], b = o.r + r + gap, dx = o.x - p.x, dy = o.y - p.y, d = Math.hypot(dx, dy); if (d > a + b || d < 1e-9) continue; const e = (a * a - b * b + d * d) / (2 * d), hh = Math.sqrt(Math.max(0, a * a - e * e)); for (const s of [1, -1]) test(p.x + (e * dx - s * hh * dy) / d, p.y + (e * dy + s * hh * dx) / d); }
    }
    put.push({ x: best[0], y: best[1], r }); at[k] = { x: best[0], y: best[1], r };
  }
  return at;
}
/* the spread (wide) with which circles come out largest in a room of these proportions */
function roomy(radii, gap, aspect) {
  const orders = (l) => (l.length < 2 ? [l] : l.flatMap((x, k) => orders([...l.slice(0, k), ...l.slice(k + 1)]).map((r) => [x, ...r]))), few = radii.length <= 6; let best = null;
  for (const o of few ? orders(radii.map((_, i) => i)) : [null]) for (const w of few ? [0.7, 1.2] : Array.from({ length: 18 }, (_, k) => 0.5 * Math.pow(1.09, k))) {
    const at = packed(radii, gap, w, o), F = fitted(at.map((p, k) => ({ x: p.x, y: p.y, r: radii[k] }))), s = F.s * Math.min(aspect / F.w, 1 / F.h); if (!best || s > best.s) best = { s, at };
  }
  return best.at;
}
/* the arrangement moved and scaled to fill x and y from -1 to 1 at most; its half width and half height are kept */
function fitted(at) {
  const x0 = Math.min(...at.map((p) => p.x - p.r)), x1 = Math.max(...at.map((p) => p.x + p.r)), y0 = Math.min(...at.map((p) => p.y - p.r)), y1 = Math.max(...at.map((p) => p.y + p.r)), s = 2 / Math.max(x1 - x0, y1 - y0);
  return { s, at: at.map((p) => ({ x: (p.x - (x0 + x1) / 2) * s, y: (p.y - (y0 + y1) / 2) * s, r: p.r * s })), w: ((x1 - x0) * s) / 2, h: ((y1 - y0) * s) / 2, move: (p) => ({ x: (p.x - (x0 + x1) / 2) * s, y: (p.y - (y0 + y1) / 2) * s, r: p.r * s }) };
}
/* the start of the opening: every cell where the stem cells are; a class leaves later the further it is from them in the scheme */
function seedArrangement(E) {
  const C = E.C, r = dice(5), hsc = CLS.indexOf('HSC/MPP'); let x = 0, y = 0, z = 0, k = 0;
  for (let i = 0; i < C.n; i++) if (C.cls[i] === hsc) { x += C.xyz[i * 3]; y += C.xyz[i * 3 + 1]; z += C.xyz[i * 3 + 2]; k++; }
  x /= k; y /= k; z /= k;
  const p = new Float32Array(C.n * 3), g = () => { const a = r() * 2 * Math.PI, d = Math.sqrt(-2 * Math.log(1 - r())); return d * Math.cos(a) * 0.014; };
  for (let i = 0; i < C.n; i++) { p[i * 3] = x + g(); p[i * 3 + 1] = y + g(); p[i * 3 + 2] = z + g(); }
  E.arrangement('seed', p);
  const depth = {}, walk = (c, d) => { depth[c] = d; (TREE[c] || []).forEach((q) => walk(q, d + 1)); }; walk('HSC/MPP', 0);
  const far = Math.max(...Object.values(depth)), lag = new Uint8Array(C.n);
  for (let i = 0; i < C.n; i++) lag[i] = Math.min(255, ((depth[CLS[C.cls[i]]] ?? far * 0.8) / far) * 190 + r() * 64);
  E.lag('depth', lag);
}
/* the differentiation scheme as a wheel: stem cells in the middle, one ring per step, every class a drop of its own cells and a stream from its parent */
function wheelArrangement(E) {
  const C = E.C, r = dice(23), depth = {}, angle = {}, parent = {}, leaves = [];
  const walk = (c, d) => { depth[c] = d; const kids = (TREE[c] || []).filter((k) => CLS.includes(k)); if (!kids.length) { leaves.push(c); return; } kids.forEach((k) => { parent[k] = c; walk(k, d + 1); }); }; walk('HSC/MPP', 0);
  const loose = CLS.filter((c) => !(c in depth)), steps = leaves.length + loose.length + 2.5, first = Math.PI * 0.5 + 0.35;      // the cells the scheme does not hold sit on an arc of their own
  leaves.forEach((c, k) => (angle[c] = first - ((k + 0.5) / steps) * 2 * Math.PI)); loose.forEach((c, k) => (angle[c] = first - ((leaves.length + 1.3 + k + 0.5) / steps) * 2 * Math.PI));
  const mid = (c) => { if (c in angle) return angle[c]; const a = (TREE[c] || []).filter((k) => CLS.includes(k)).map(mid); return (angle[c] = (Math.min(...a) + Math.max(...a)) / 2); }; mid('HSC/MPP');
  const far = Math.max(...Object.values(depth)), ring = (c) => (c in depth ? (depth[c] ? 0.17 + 0.83 * Math.pow(depth[c] / far, 0.86) : 0) : 0.86), spot = (c, k = 1) => { const q = ring(c) * k; return [q * Math.cos(angle[c]), q * Math.sin(angle[c])]; };
  const p = new Float32Array(C.n * 3), g = () => (r() + r() + r() + r() - 2) * 0.62;
  for (let i = 0; i < C.n; i++) {
    const c = CLS[C.cls[i]], [x, y] = spot(c); let a, b, w;
    if (c in parent && r() < 0.6) {           // on the way from the parent: along the ring of the parent first, then outward
      const t = Math.pow(r(), 0.72), q0 = ring(parent[c]), q1 = ring(c), a0 = depth[parent[c]] ? angle[parent[c]] : angle[c], q = q0 + (q1 - q0) * t, e = t * t * (3 - 2 * t), an = a0 + (angle[c] - a0) * e;
      w = 0.008 + 0.017 * Math.sin(Math.PI * t) * (r() < 0.25 ? 2.4 : 1); a = q * Math.cos(an) + g() * w; b = q * Math.sin(an) + g() * w;
    } else { const big = (depth[c] === 0 ? 0.085 : c in depth ? 0.036 : 0.05) * (r() < 0.22 ? 1.7 : 1); a = x + g() * big; b = y + g() * big; }
    p[i * 3] = a; p[i * 3 + 1] = b; p[i * 3 + 2] = g() * 0.03;
  }
  E.arrangement('wheel', p);
  E.wheel = CLS.map((c) => { const [x, y] = spot(c); return { c, x, y, a: angle[c], leaf: !(TREE[c] || []).length, root: depth[c] === 0, loose: !(c in depth) }; });
}
/* one disc per condition, its area the number of cells of its patients; from the middle outward the lineages of those cells, last the cells without a class.
   A condition whose every study was sorted or handled so that shares cannot be read (they are not shown on its page either) is an open ring */
function discArrangement(E, Cm) {
  const C = E.C, rnd = dice(41), kinds = M.disease_groups.map((k) => M.diseases.filter((d) => d.kind === k)).filter((l) => l.length), rad = (d) => Math.sqrt(d.cells);
  const inner = kinds.map((l) => { const at = packed(l.map(rad), 34), x = (Math.min(...at.map((p) => p.x - p.r)) + Math.max(...at.map((p) => p.x + p.r))) / 2, y = (Math.min(...at.map((p) => p.y - p.r)) + Math.max(...at.map((p) => p.y + p.r))) / 2; at.forEach((p) => { p.x -= x; p.y -= y; }); return { l, at, r: Math.max(...at.map((p) => Math.hypot(p.x, p.y) + p.r)) }; });
  const outer = roomy(inner.map((g) => g.r + 190), 260, 1.16), F = fitted(outer.map((o, k) => ({ x: o.x, y: o.y, r: inner[k].r })));
  const D = []; inner.forEach((g, k) => g.l.forEach((d, q) => D.push({ d, ...F.move({ x: outer[k].x + g.at[q].x, y: outer[k].y + g.at[q].y, r: g.at[q].r }) })));
  const NL = M.lineages.length, kc = Cm.classes.map((c) => CLS.indexOf(c)), order = Cm.classes.map((_, q) => q).sort((a, b) => (kc[a] < 0 ? NL : C.lin[kc[a]]) - (kc[b] < 0 ? NL : C.lin[kc[b]]) || a - b), none = CLS.length, hidden = none + 1;
  const slots = Array.from({ length: none + 2 }, () => []), counts = portions(D.map((x) => x.d.cells), C.n);
  D.forEach((x, k) => {
    const w = new Array(Cm.classes.length).fill(0); Cm.groups.forEach((g, j) => { if (g.disease === x.d.disease && g.condition !== 'control') Cm.share[j].forEach((v, q) => (w[q] += v * g.cells)); });
    if (!w.some((v) => v > 0)) { x.open = true; for (let i = 0; i < counts[k]; i++) { const rr = x.r * Math.sqrt(0.7 + (0.3 * (i + 0.5)) / counts[k]), a = i * GOLD; slots[hidden].push([x.x + rr * Math.cos(a), x.y + rr * Math.sin(a)]); } return; }
    const per = portions(order.map((q) => w[q]), counts[k]), turn = rnd() * 7; let at = 0;
    order.forEach((q, o) => { for (let i = 0; i < per[o]; i++, at++) { const rr = x.r * Math.sqrt((at + 0.5) / counts[k]), a = turn + at * GOLD; slots[kc[q] < 0 ? none : kc[q]].push([x.x + rr * Math.cos(a), x.y + rr * Math.sin(a)]); } });
  });
  /* a cell goes to a place of its own class while there is one; the rest take the places that are left */
  const p = new Float32Array(C.n * 3), key = new Uint16Array(C.n), rest = []; slots.forEach((l) => shuffled(l, rnd));
  const sit = (i, s, k) => { p[i * 3] = s[0]; p[i * 3 + 1] = s[1]; key[i] = k; };
  for (let i = 0; i < C.n; i++) { const s = slots[C.cls[i]].pop(); if (s) sit(i, s, C.cls[i]); else rest.push(i); }
  const open = shuffled(slots.flatMap((l, k) => l.map((s) => [s, k])), rnd); rest.forEach((i, k) => sit(i, open[k][0], open[k][1]));
  E.arrangement('discs', p); E.key('disc', key);
  E.discs = { D, w: F.w, h: F.h, groups: inner.map((g, k) => ({ kind: g.l[0].kind, n: g.l.length, ...F.move({ x: outer[k].x, y: outer[k].y, r: inner[k].r }) })), cells: M.diseases.reduce((a, d) => a + d.cells, 0) };
  const l = lineageLook(E); E.discLook = { key: 'disc', tex: l.tex, rgba: l.rgba };
}
/* one point per replicated finding, a disc per condition, raised above and lowered below; every other point is gone */
function findingArrangement(E) {
  const C = E.C, rnd = dice(59), by = {}; for (const c of M.layers.evidence.contexts) if (c[6] && c[4] + c[5]) { const o = (by[c[1]] ??= { name: c[1], up: 0, down: 0 }); o.up += c[4]; o.down += c[5]; }
  const L = Object.values(by).sort((a, b) => b.up + b.down - a.up - a.down), total = L.reduce((a, o) => a + o.up + o.down, 0), at = roomy(L.map((o) => Math.sqrt(o.up + o.down) + 1), 2.6, 1.12), F = fitted(at);
  const p = new Float32Array(C.n * 3), key = new Uint16Array(C.n).fill(2); let i = 0;
  L.forEach((o, k) => { const n = o.up + o.down, q = F.at[k], s = q.r * (Math.sqrt(n) / (Math.sqrt(n) + 1)); const dots = Array.from({ length: n }, (_, j) => { const rr = s * Math.sqrt((j + 0.5) / n), a = j * GOLD; return [rr * Math.cos(a), rr * Math.sin(a)]; }).sort((a, b) => b[1] - a[1]);
    dots.forEach(([x, y], j) => { p[i * 3] = q.x + x; p[i * 3 + 1] = q.y + y; key[i++] = j < o.up ? 0 : 1; }); Object.assign(o, { x: q.x, y: q.y, r: q.r }); });
  for (; i < C.n; i++) { const a = rnd() * 2 * Math.PI, d = 1.6 + rnd() * 1.6; p[i * 3] = d * Math.cos(a); p[i * 3 + 1] = d * Math.sin(a); p[i * 3 + 2] = (rnd() - 0.5) * 2; }
  E.arrangement('findings', p); E.key('finding', key);
  E.findings = { L, total, w: F.w, h: F.h, unit: F.s };
  E.findingLook = E.look('finding', new Uint8Array([255, 122, 150, 255, 122, 162, 255, 255, 60, 50, 90, 0]));
}

/* the healthy cohorts: one point per person, standing at their age (completed years); the people drawn three times or more are the lowest of their
   column and brighter; people without a recorded age stand apart at the right. Every other point is gone */
function peopleArrangement(E) {
  const A = M.layers.ranges.ages, C = E.C, rnd = dice(67), cols = A.count.length + (A.unknown ? 3 : 0), top = Math.max(...A.count, A.unknown), u = 2 / cols, hh = (top * u) / 2;
  const p = new Float32Array(C.n * 3), key = new Uint16Array(C.n).fill(2); let i = 0;
  const stack = (col, n, again) => { for (let k = 0; k < n; k++) { p[i * 3] = (col + 0.5) * u - 1; p[i * 3 + 1] = (k + 0.5) * u - hh; key[i++] = k < again ? 1 : 0; } };
  A.count.forEach((n, y) => stack(y, n, A.again[y])); if (A.unknown) stack(cols - 1, A.unknown, 0);
  const people = i;
  for (; i < C.n; i++) { const a = rnd() * 2 * Math.PI, d = 1.6 + rnd() * 1.6; p[i * 3] = d * Math.cos(a); p[i * 3 + 1] = d * Math.sin(a); p[i * 3 + 2] = (rnd() - 0.5) * 2; }
  E.arrangement('people', p); E.key('person', key);
  E.people = { A, people, cols, top, w: 1, h: hh, unit: u, x: (col) => (col + 0.5) * u - 1 };
  E.peopleLook = E.look('person', new Uint8Array([207, 200, 255, 196, 255, 252, 244, 255, 60, 50, 90, 0]));
}
const peopleScene = (E, at) => ({ pos: 'people', look: E.peopleLook, flat: true, exact: true, size: E.people.unit * 0.62, grow: 1, alpha: 0.95, glow: 0.8, at });
const PERSON = '#cfc8ff', PERSON_AGAIN = '#fffcf4';

/* ---------- names over the cells ---------- */
/* one name per lineage, where its cells are densest, a little outside them */
function lineagePlaces(E) {
  const C = E.C, V = 0.11, out = [];
  M.lineages.forEach((l, k) => {
    const bins = new Map(); for (let i = 0; i < C.n; i += 2) if (C.lin[C.cls[i]] === k) { const q = [0, 1, 2].map((a) => Math.round(C.xyz[i * 3 + a] / V)).join(); const b = bins.get(q) || [0, 0, 0, 0]; b[0]++; for (let a = 0; a < 3; a++) b[a + 1] += C.xyz[i * 3 + a]; bins.set(q, b); }
    const b = [...bins.values()].sort((x, y) => y[0] - x[0])[0]; if (b) out.push({ name: l.name, x: b[1] / b[0], y: b[2] / b[0], z: b[3] / b[0] });
  });
  return out;
}
/* the names of a scene: nodes that follow their points; made(k) is called with [x, y, depth] in pixels */
const floatNames = (cls, items) => ({ box: h('div', { class: 'names ' + cls }, items.map((i) => i.node)), items });
/* a view builds its nodes before they are put on the page */
const onPage = async (node, tries = 200) => { while (!node.isConnected && tries-- > 0) await new Promise((r) => setTimeout(r, 30)); return node.isConnected; };

const placeAt = (node, x, y, more) => { node.style.transform = `translate(${x.toFixed(1)}px,${y.toFixed(1)}px) ${more}`; };
const circleAt = (node, x, y, r) => { placeAt(node, x - r, y - r, ''); node.style.width = node.style.height = (2 * r).toFixed(1) + 'px'; };
/* each gives the nodes, and how one of them is placed: (item, [x, y, depth], pixels per unit) */
function lineageNames(E, foot = 0) { return [floatNames('lineages', lineagePlaces(E).map((p) => ({ ...p, node: h('span', {}, p.name) }))), (p, [x, y, z], s, H) => { placeAt(p.node, x, y, 'translate(-50%,-200%)'); p.node.style.opacity = y < 96 || y > H - foot ? 0 : z > -0.2 ? 1 : 0.35; }]; }
const HUBS = new Set(['LMPP', 'CLP/MLP', 'GMP', 'MEP']);
function wheelNames(E) {
  const side = E.wheel.filter((w) => w.loose), sx = Math.max(...side.map((w) => w.x)), apart = { x: sx, y: side[side.length - 1].y, z: 0, side: true, node: h('span', { class: 'side' }, 'Stroma') };
  return [floatNames('wheelnames', [apart, ...E.wheel.map((w) => ({ x: w.x, y: w.y, z: 0, w, node: h('a', { href: '#cells-' + slug(w.c), class: w.root ? 'root' : w.leaf ? (w.loose ? 'leaf loose' : 'leaf') : 'mid', style: `--c:${STAGE_COLS[LIN[classLin(w.c)]] || NOCLASS}`, tabindex: '-1', 'aria-label': w.c }, w.root || w.leaf || HUBS.has(w.c) ? h('span', {}, w.c) : null) })).map((p) => (p.w.leaf || tipOn(p.node, () => [p.w.c, [classLin(p.w.c)]]), p))]),
    /* a class with descendants is a place to point at; the four best known of them also carry their name, level and beside their drop */
    (p, [x, y]) => { if (p.side) { placeAt(p.node, x, y, 'translate(-50%,-200%)'); return; } if (!p.w.root && !p.w.leaf) { circleAt(p.node, x, y, 11); return; } const a = -p.w.a, deg = (a * 180) / Math.PI, left = Math.cos(a) < 0; placeAt(p.node, x, y, p.w.root ? 'translate(-50%,-50%)' : `translateY(-50%) rotate(${(left ? deg + 180 : deg).toFixed(1)}deg) translateX(${left ? 'calc(-100% - 13px)' : '13px'})`); }];
}
/* a name is written into its circle when its longest word fits */
const fits = (name, r) => r > 26 && Math.max(...name.split(/[ -]/).map((w) => w.length)) * 6.7 < 2 * r + 8 && Math.ceil((name.length * 7.4) / (2 * r)) * 15 < 1.75 * r;
const patients = (d) => [`${fmt(d.donors)} patients in ${d.studies} ${d.studies === 1 ? 'study' : 'studies'}`, `${fmt(d.cells)} cells`];
function discNames(E) {
  const F = E.discs;
  return [floatNames('discnames', [...F.groups.map((g) => ({ x: g.x, y: g.y + g.r, z: 0, group: true, node: h('span', { class: 'kind' }, { 'Non-malignant blood disorder': 'Non-malignant disorder', 'Clonal and pre-malignant': 'Pre-malignant' }[g.kind] || g.kind) })), ...F.D.map((d) => ({ x: d.x, y: d.y, z: 0, d, node: tipOn(h('a', { href: '#disease-' + slug(d.d.disease), 'aria-label': d.d.disease, tabindex: '-1' }, h('b', {}, d.d.disease)), () => [d.d.disease, patients(d.d)]) }))]),
    (p, [x, y], s, H, W) => { if (p.group) { const w = (p.wide ||= p.node.offsetWidth) / 2 + 6; placeAt(p.node, Math.max(w, Math.min(W - w, x)), y, 'translate(-50%,-118%)'); return; } const r = p.d.r * s; circleAt(p.node, x, y, r); p.node.classList.toggle('told', fits(p.d.d.disease, r)); }];
}
function findingNames(E) {
  const F = E.findings, known = new Set(M.diseases.map((d) => d.disease)), bulk = new Set((M.layers.arrays && M.layers.arrays.new) || []);
  return [floatNames('discnames finds', F.L.map((o) => ({ x: o.x, y: o.y, z: 0, d: o, node: tipOn(h('a', { href: known.has(o.name) ? '#disease-' + slug(o.name) : bulk.has(o.name) ? '#cohorts-' + slug(o.name) : '#evidence', 'aria-label': o.name, tabindex: '-1' }, h('b', {}, o.name, h('i', {}, fmt(o.up + o.down)))), () => [o.name, [`${fmt(o.up)} raised in patients`, `${fmt(o.down)} lowered in patients`]]) }))),
    (p, [x, y], s) => { const r = p.d.r * s; circleAt(p.node, x, y, r); p.node.classList.toggle('told', fits(p.d.name, r)); }];
}
/* the ages under the people, and how many stand apart without one */
function peopleNames(E) {
  const P = E.people, A = P.A, last = A.count.length - 1, marks = [[0, A.youngest_months < 12 ? `${A.youngest_months} months` : `${Math.floor(A.youngest_months / 12)} years`], ...[20, 40, 60, 80].filter((y) => y < last - 8).map((y) => [y, String(y)]), [last, `${last} years`]];
  return [floatNames('agenames', [...marks.map(([y, text]) => ({ x: P.x(y), y: -P.h, z: 0, node: h('span', {}, text) })), ...(A.unknown ? [{ x: P.x(P.cols - 1) + P.unit / 2, y: -P.h, z: 0, apart: true, node: h('span', { class: 'apart' }, `${A.unknown} without a recorded age`) }] : [])]),
    (p, [x, y]) => placeAt(p.node, x, y, p.apart ? 'translate(-100%,31px)' : 'translate(-50%,10px)')];
}
const WHEEL = { pos: 'wheel', flat: true, size: 1.45, grow: 330, alpha: 0.5, glow: 0.9 }, DISCS = { pos: 'discs', flat: true, size: 1.4, grow: 430, alpha: 0.9, glow: 0.5 };      // glow: how much of the light a scene takes; where colors must be told apart, less

/* ---------- a plate with the cloud: the picture on the page of a gene, a class or a condition ---------- */
/* make(E) -> { look, scene, names }: a look alone is the cloud in these colors; flat() draws the picture where there is no WebGL2 */
function cloudPlate(host, make, { tell = null, flat = null } = {}) {
  engine().then(async (E) => {
    const o = E && (await make(E)); if (!(await onPage(host))) return;
    if (!o) { host.classList.add('flat'); if (flat) flat(); return; }
    const [set, place] = o.names || [], scene = { pos: 'cloud', size: 1.5, grow: 270, alpha: 0.72, at: (W, H) => ({ x: W * 0.52, y: H * 0.51, s: Math.min(W * 0.48, H * 0.535) }), ...o.scene, look: o.look };
    let spot = -1, now = o.look; const name = h('span', { class: 'spotname', hidden: true }); if (set) host.append(set.box); else host.append(name);
    E.mount(host, [scene], { deep: PLATE_GROUND, glow: PLATE_LIGHT, fade: 1, frame: set ? ({ intro: t, W, H }) => { const s = E.fit(0).s; set.box.style.opacity = t < 1 ? Math.max(0, t * 3 - 2) : 1; for (const p of set.items) place(p, E.project(0, p.x, p.y, p.z), s, H, W); } : () => { if (spot >= 0) { const [x, y] = E.project(0, ...spotAt(E, spot)); placeAt(name, x, y, 'translate(-50%,-220%)'); } } });
    const front = (l) => { const c = o.turning || scene.flat ? null : litCenter(E, l); E.seek(...(c || [])); }; front(o.look);
    host.classList.add('on');
    handle(E, host, (i) => { const ci = E.C.cls[i]; return [CLS[ci], [classLin(CLS[ci]), ...(tell ? tell(ci) : [])]]; }, () => !scene.flat);
    if (o.better) o.better((l) => { now = l; if (E.host() === host) { if (spot < 0) E.recolor(0, l); front(l); } });
    /* a class pointed at beside the picture (a bar of the fingerprint) stands out in it */
    if (!set) host.spot = (ci) => { if (E.host() !== host || ci === spot) return; spot = ci; name.hidden = ci < 0; if (ci >= 0) name.textContent = CLS[ci]; E.recolor(0, ci < 0 ? now : spotLook(E, ci)); };
  }).catch((e) => console.error(e));
  return host;
}
const PLATE_GROUND = '#120a26', PLATE_LIGHT = '#2c1b60';
/* turn it, point at a cell, open its class */
function handle(E, host, tell, live = () => true, open = (ci) => (location.hash = '#cells-' + slug(CLS[ci]))) {
  let down = null, moved = 0, wait = 0, at = -1, told = -1, lensed = false; const point = (ci) => { if (ci !== at) { at = ci; host.dispatchEvent(new CustomEvent('cell', { detail: ci })); } };
  const rest = () => { told = -1; lensed = false; hideTip(); point(-1); E.point(); };
  host.addEventListener('pointerdown', (e) => { if (e.button || !live()) return; down = [e.clientX, e.clientY]; moved = 0;
    const up = () => { down = null; E.drop(); host.classList.remove('turning'); removeEventListener('pointerup', up); removeEventListener('pointercancel', up); }; addEventListener('pointerup', up); addEventListener('pointercancel', up); });
  host.addEventListener('pointermove', (e) => {
    const r = host.getBoundingClientRect();
    if (down) { const dx = e.clientX - down[0], dy = e.clientY - down[1]; moved += Math.abs(dx) + Math.abs(dy); if (moved > 4) { E.drag(dx, e.pointerType === 'touch' ? 0 : dy); E.point(); host.classList.add('turning'); hideTip(); } down = [e.clientX, e.clientY]; return; }
    if (e.pointerType === 'touch' || !live()) { E.point(); if (told >= 0 || lensed) rest(); return; }
    E.point(e.clientX - r.left, e.clientY - r.top); lensed = true;
    E.lean(((e.clientX - r.left) / r.width - 0.5) * 0.16, ((e.clientY - r.top) / r.height - 0.5) * 0.1);
    const now = performance.now(); if (now - wait < 40) return; wait = now;
    const i = told = E.pick(e.clientX - r.left, e.clientY - r.top); host.style.cursor = i < 0 ? '' : 'pointer'; point(i < 0 ? -1 : E.C.cls[i]);
    if (i < 0) hideTip(); else showTip(e, ...tell(i));
  });
  host.addEventListener('pointerleave', () => { rest(); E.lean(0, 0); });
  /* the page moved under a resting pointer: what was named is no longer under it, and the next scene is not to be bent by a lens */
  const away = () => { if (!host.isConnected) return removeEventListener('scroll', away); if (E.host() === host && (told >= 0 || lensed)) rest(); };
  addEventListener('scroll', away, { passive: true });
  host.addEventListener('click', (e) => { if (moved > 4 || !live()) return; const r = host.getBoundingClientRect(), i = told >= 0 && e.pointerType !== 'touch' ? told : E.pick(e.clientX - r.left, e.clientY - r.top, 9); if (i >= 0) open(E.C.cls[i]); });
}

/* ====================================================================== the first page */
/* the header lies on the picture until the reader moves, and is a plain ground again below the dark part */
function headerFollows(stage) { const f = () => { if (!stage.isConnected) return removeEventListener('scroll', f); document.body.classList.toggle('moved', scrollY > 24); document.body.classList.toggle('past', scrollY > stage.offsetHeight - 80); }; addEventListener('scroll', f, { passive: true }); f(); }
/* scenes: [{ node, k }] in reading order; box: the element that holds the canvas; peek: what the search lights */
async function openStage(stage, box, parts) {
  const E = await engine(); if (!stage.isConnected) return;
  if (!E) { stage.classList.add('flat'); return; }
  const Cm = await json('composition.json'); if (!stage.isConnected) return;
  if (!E.has('seed')) seedArrangement(E);
  const wide = (W) => W > 1000, ev = M.layers.evidence;
  const cloudAt = (W, H) => (wide(W) ? { x: W * 0.7, y: H * 0.51, s: Math.min(W * 0.315, H * 0.53) } : { x: W * 0.5, y: H * 0.27, s: Math.min(W * 0.56, H * 0.3) });
  /* the room to the right of the text; on a narrow screen, the room above it */
  const room = (w, hh, side, top) => (W, H) => { const x0 = wide(W) ? Math.max(W * 0.39, 470) : 0, x1 = W, y0 = 64, y1 = wide(W) ? H : H * 0.56, s = Math.min((x1 - x0 - 2 * side(W)) / (2 * w), (y1 - y0 - 2 * top(W)) / (2 * hh)); return { x: (x0 + x1) / 2, y: (y0 + y1) / 2, s }; };
  const look = lineageLook(E), S = [
    { pos: 'cloud', look, size: 1.75, grow: 520, alpha: 0.86, at: cloudAt },
    { pos: 'cloud', look, size: 1.9, grow: 520, alpha: 0.9, at: (W, H) => { const c = cloudAt(W, H); return wide(W) ? { ...c, x: W * 0.69, y: H * 0.54, s: c.s * 1.04 } : c; } }];
  E.mount(box, S, { deep: PLATE_GROUND, glow: PLATE_LIGHT, at: 0, frame: null, intro: E.opened || window.BDCA_NO_INTRO || scrollY > innerHeight * 0.4 ? null : { pos: 'seed', lag: 'depth', look: (E.white ??= classLook(E, () => [[236, 240, 255], 0.8], [[[236, 240, 255], 0.8], [[236, 240, 255], 0.8]])), secs: 4.2 } });
  E.opened = true; box.classList.add('on'); stage.classList.add('lit');
  const { names, tick } = stageNames(E, stage, box, S);
  /* the arrangements further down are worked out when the opening has played, or as soon as the reader scrolls */
  const pause = () => new Promise((r) => ('requestIdleCallback' in window ? requestIdleCallback(r, { timeout: 400 }) : setTimeout(r, 60)));
  const more = async () => {
    while (E.opening() && scrollY < 40 && E.host() === box) await new Promise((r) => setTimeout(r, 120));
    if (E.host() !== box) return;
    await pause(); if (!E.has('wheel')) wheelArrangement(E);
    S.push({ ...WHEEL, look, at: room(1, 1, (W) => (wide(W) ? 116 : 84), (W) => (wide(W) ? 92 : 66)) }); names.wheel(S.length - 1);
    if (M.layers.ranges && M.layers.ranges.ages) { await pause(); if (!E.has('people')) peopleArrangement(E);
      S.push(peopleScene(E, room(E.people.w, E.people.h, (W) => (wide(W) ? 56 : 30), (W) => (wide(W) ? 60 : 34)))); names.people(S.length - 1); }
    await pause(); if (!E.has('discs')) discArrangement(E, Cm);
    S.push({ ...DISCS, look: E.discLook, at: room(E.discs.w, E.discs.h, (W) => (wide(W) ? 30 : 14), (W) => (wide(W) ? 46 : 26)) }); names.discs(S.length - 1);
    if (ev) { await pause(); if (!E.has('findings')) findingArrangement(E);
      const f = room(E.findings.w, E.findings.h, (W) => (wide(W) ? 30 : 14), (W) => (wide(W) ? 40 : 20)); S.push({ pos: 'findings', look: E.findingLook, flat: true, exact: true, size: E.findings.unit * 1.28, grow: 1, alpha: 0.95, glow: 0.55, at: f }); names.findings(S.length - 1); }
    follow();
  };
  E.frame(tick);
  /* where the reader is on the strip of scenes */
  const nodes = parts.map((p) => p.node);
  const follow = () => { if (E.host() !== box || !stage.isConnected) return off(); const y = scrollY + innerHeight * 0.5, tops = nodes.map((x) => x.offsetTop + x.offsetHeight * 0.5 + stage.offsetTop); let k = 0; while (k < nodes.length - 1 && y > tops[k + 1]) k++; const f = k < nodes.length - 1 ? Math.max(0, (y - tops[k]) / (tops[k + 1] - tops[k])) : 0; E.go(Math.min(S.length - 1, k + f)); nodes.forEach((x, q) => x.classList.toggle('here', q === Math.round(k + f))); };
  const off = () => { removeEventListener('scroll', follow); removeEventListener('resize', follow); };
  addEventListener('scroll', follow, { passive: true }); addEventListener('resize', follow); follow();
  handle(E, box, (i) => { const c = CLS[E.C.cls[i]]; return [c, [classLin(c), 'Select to open the class']]; }, () => E.where().t === 0 && E.where().i < 2);
  stage.addEventListener('peek', async (e) => { const gi = e.detail; if (gi === null || gi === undefined) { E.recolor(0, look); if (E.where().i === 0) E.seek(); return; } const row = E.C.rows.get(gi), l = geneLook(E, gi, row, row ? null : await refData()); if (stage.peeked !== gi) return; E.recolor(0, l); const c = litCenter(E, l); if (c && E.where().i === 0) E.seek(...c); });
  stage.addEventListener('gene', async (e) => { const gi = e.detail, row = E.C.rows.get(gi), l = geneLook(E, gi, row, row ? null : await refData()); E.recolor(1, l); const c = litCenter(E, l); if (c && Math.round(E.where().i + E.where().t) === 1) E.seek(...c); });
  stage.querySelectorAll('.per').forEach((x) => (x.textContent = `One point: about ${fmt(Math.round(M.diseases.reduce((a, d) => a + d.cells, 0) / E.C.n))} cells`));
  if (stage.asked !== undefined) stage.dispatchEvent(new CustomEvent('gene', { detail: stage.asked }));
  await more();
}
function stageNames(E, stage, box, S) {
  const sets = [], add = (k, set, place) => { set.box.style.opacity = 0; set.box.classList.add('off'); box.append(set.box); sets.push({ k, set, place }); };
  for (const k of [0, 1]) add(k, ...lineageNames(E, k ? 30 : 130));
  const names = { wheel: (k) => add(k, ...wheelNames(E)), people: (k) => add(k, ...peopleNames(E)), discs: (k) => add(k, ...discNames(E)), findings: (k) => add(k, ...findingNames(E)) };
  const tick = ({ at, intro, W, H }) => { for (const { k, set, place } of sets) { const o = Math.max(0, Math.min(1, 1 - (Math.abs(at - k) - 0.12) / 0.14)) * (k === 0 ? Math.max(0, (intro - 0.86) / 0.14) : 1); set.box.style.opacity = o.toFixed(3); set.box.classList.toggle('off', o < 0.6); if (o <= 0) continue; const s = E.fit(k).s; for (const p of set.items) place(p, E.project(k, p.x, p.y, p.z), s, H, W); } };
  return { names, tick };
}
