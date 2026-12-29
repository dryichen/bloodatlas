/* The cell explorer (#explore): the healthy reference on the whole screen, to turn, to enter, and to ask. A gene, two genes, a condition or
   a cell class color the same cells that open the first page; the scheme of differentiation is the second arrangement. Its address names
   what is shown: #explore-CD34, #explore-CD34+CD38, #explore-Sepsis, #explore-Treg.
   Uses the helpers of app.js and the arrangements of stage.js; the values are those of the gene, disease and class pages. */
'use strict';
/* two genes in the two colors of a fluorescence picture: where both are high the cells are white, and readers who confuse red and green can tell them apart */
const PAIR = [[255, 62, 214], [58, 255, 122]], PAIR_CSS = ['#ff3ed6', '#3aff7a'], DIM = [[84, 72, 126], 0.2], HUSH = [[70, 60, 108], 0.1];
const EX_TRY = [['MPO'], ['CD34', 'CD38'], ['CD3E', 'MS4A1'], ['FOXP3']];

/* the level of a gene in every small neighborhood where that file is served, and in every class always; 0 where it was not measured */
async function exLevels(E, gi, R) {
  const own = E.C.rows.get(gi) || (M.umap.micro ? await microRow(gi).catch(() => null) : null), cls = Uint8Array.from(CLS, (_, c) => { const x = R[(gi * NC + c) * 2]; return x === 255 ? 0 : x; });
  return { gi, micro: own, cls };
}
/* two levels from 0 to 1 as one color: each gene its own, white where both are high */
const pairOf = (a, b) => { const m = Math.max(a, b); return m <= 0.015 ? DIM : [[0, 1, 2].map((q) => Math.min(255, Math.round(DIM[0][q] * (1 - m) * 0.6 + PAIR[0][q] * a + PAIR[1][q] * b))), 0.3 + 0.7 * m]; };
/* the colors of a state; keep(l) tells whether a lineage is switched on */
function exLook(E, X, levels, best) {
  const keep = (l) => X.only === null || X.only === l, key = [X.kind, X.kind === 'gene' ? levels.map((v) => v.gi + (v.micro ? 'm' : 'c')).join('+') : X.name || '', X.only].join('|'), had = (E.explored ??= new Map()).get(key);
  if (had) return had;
  let l;
  if (X.kind === 'gene') {
    const fine = levels.every((v) => v.micro), n = fine ? E.C.micro : CLS.length, lin = fine ? E.C.ml : E.C.lin, rows = levels.map((v) => (fine ? v.micro : v.cls));
    const tops = rows.map((r) => { let t = fine ? 48 : 4; for (const v of r) if (v !== 255 && v > t) t = v; return t; }), lit = (k, i) => (rows[k][i] === 255 ? 0 : glow(rows[k][i], tops[k])), px = new Uint8Array(n * 4);
    for (let i = 0; i < n; i++) {
      let c;
      if (!keep(lin[i])) c = HUSH;
      else if (rows.length === 1) c = shine(STAGE_COLS[lin[i]] || NOCLASS, lit(0, i));
      else c = pairOf(lit(0, i), lit(1, i));
      px.set([...c[0], Math.round(c[1] * 255)], i * 4);
    }
    l = E.look(fine ? 'micro' : 'class', px);
  } else if (X.kind === 'disease') {
    const mx = Math.max(2, ...Object.values(best).map((b) => b.n));
    l = classLook(E, (ci) => { const b = best[CLS[ci]]; return !keep(E.C.lin[ci]) ? HUSH : !b || !b.n ? DIM : [asRGB(eosin(Math.log(b.n) / Math.log(mx))), 0.85]; });
  } else if (X.kind === 'class') l = classLook(E, (ci) => (CLS[ci] === X.name ? [lift(STAGE_COLS[E.C.lin[ci]] || NOCLASS, 0.25), 1] : keep(E.C.lin[ci]) ? DIM : HUSH));
  else l = classLook(E, (ci) => (keep(E.C.lin[ci]) ? [STAGE_COLS[E.C.lin[ci]] || NOCLASS, X.only === null ? 0.78 : 0.95] : HUSH));
  E.explored.set(key, l);
  return l;
}
/* what an address or a name stands for */
function exRead(arg) {
  const blank = { kind: 'all', genes: [], name: null, only: null }; if (!arg) return blank;
  const gene = (t) => SYM[t] ?? SYM[t.toUpperCase()] ?? (/^ENSG\d+$/.test(t) && G.ensembl.indexOf(t) >= 0 ? G.ensembl.indexOf(t) : undefined), parts = arg.split('+').map(gene);
  if (parts.length <= 2 && parts.every((g) => g !== undefined)) return { ...blank, kind: 'gene', genes: [...new Set(parts)] };
  const c = bySlug(CLS, arg); if (c) return { ...blank, kind: 'class', name: c };
  const d = bySlug(M.diseases.map((x) => x.disease), arg); if (d) return { ...blank, kind: 'disease', name: d };
  return { ...blank, missing: arg };
}
const exAddress = (X) => (X.kind === 'gene' ? X.genes.map((g) => gh(g).slice(6)).join('+') : X.name ? slug(X.name) : '');

async function vExplore(arg) {
  document.body.classList.remove('moved', 'past');
  const R = await refData(), names = GNAME || (await json('gnames.json').catch(() => null)); let X = exRead(arg), E = null, S = [], plan = 0, levels = [], best = {}, turn = 0;
  const icon = (d) => { const s = document.createElementNS('http://www.w3.org/2000/svg', 'svg'); s.setAttribute('viewBox', '0 0 20 20'); s.setAttribute('aria-hidden', 'true'); const p = document.createElementNS(s.namespaceURI, 'path'); p.setAttribute('d', d); s.append(p); return s; };
  const box = h('div', { class: 'exbox', tabindex: '0', role: 'img', 'aria-label': 'The cells of the healthy reference. Arrow keys turn the picture, plus and minus bring it closer, 0 shows the whole.' }), card = h('div', { class: 'excard', 'aria-live': 'polite' });
  const find = geneSearch((i) => show({ kind: 'gene', genes: X.adding ? [X.genes[0], i] : [i] }), innerWidth < 1100 ? 'Gene, condition or cell class' : 'A gene, a condition or a cell class', G, entities().map((e) => ({ ...e, href: e.href.replace(/^#(disease|cells)-/, '#explore-') })), 'explore-search');
  const keys = h('div', { class: 'exkeys', role: 'group', 'aria-label': 'Lineages' }, M.lineages.map((l, k) => h('button', { type: 'button', 'aria-pressed': 'false', title: `Only ${l.name}`, onclick: () => { X.only = X.only === k ? null : k; paint(); } }, h('i', { style: `background:${STAGE_COLS[k]}` }), l.name)));
  const plans = h('div', { class: 'seg exseg', role: 'group', 'aria-label': 'Arrangement' }, ['Cloud', 'Scheme'].map((t, k) => h('button', { type: 'button', 'aria-pressed': String(k === 0), onclick: () => arrange(k) }, t)));
  const tool = (label, d, f, text) => h('button', { type: 'button', class: text ? 'extool wide' : 'extool', title: label, 'aria-label': label, onclick: f }, icon(d), text || null);
  const bar = h('div', { class: 'exbar' }, plans, h('div', { class: 'extools' }, tool('Closer', 'M10 4v12M4 10h12', () => E && E.zoom(1.5)), tool('Farther', 'M4 10h12', () => E && E.zoom(1 / 1.5)), tool('The whole picture', 'M4.5 10.5a5.5 5.5 0 1 0 1.8-4.6M4.5 3.5v3.6h3.6', () => E && E.home())),
    document.fullscreenEnabled && !HOSTED ? tool('Full screen', 'M7 3H3v4M13 3h4v4M17 13v4h-4M3 13v4h4', () => (document.fullscreenElement ? document.exitFullscreen() : head.requestFullscreen()).catch((e) => console.error(e)), 'Full screen') : null,
    HOSTED ? null : tool('Save this picture', 'M10 3v10M6 9l4 4 4-4M4 17h12', () => save().catch((e) => console.error(e)), 'Save picture'));
  const head = h('div', { class: 'head explorer' }, box, h('div', { class: 'exside' }, h('h1', {}, 'Cell explorer'), h('div', { class: 'herosearch' }, keyHint(find)), card), keys, bar);

  /* ---- the panel: what is lit, and where to read more */
  const go = (href, text) => h('a', { href }, text), clear = () => h('button', { type: 'button', class: 'exclear', onclick: () => show({ kind: 'all' }) }, 'Clear');
  const top = (gi) => { const v = CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0), m = Math.max(...v); return m > 0 ? [CLS[v.indexOf(m)], m] : null; };
  function describe() {
    const out = [];
    if (X.kind === 'gene') {
      const two = X.genes.length > 1;
      X.genes.forEach((gi, k) => { const t = top(gi), fp = fingerprint(gi, R, { height: two ? 44 : 72, caption: false });
        out.push(h('div', { class: 'exgene' + (two ? ' two' : '') }, h('a', { class: 'sym', href: gh(gi), style: two ? `--c:${PAIR_CSS[k]}` : null }, two ? h('i', { style: `background:${PAIR_CSS[k]}` }) : null, G.symbol[gi]), names && names.name[gi] ? h('p', { class: 'exname' }, cap(names.name[gi])) : null, fp, t ? h('p', {}, 'Highest in ', h('button', { type: 'button', class: 'exlink', onclick: () => show({ kind: 'class', name: t[0] }) }, t[0]), `, mean ${f2(t[1])}`) : h('p', {}, 'Not detected in the reference'))); });
      if (two) out.push(h('p', { class: 'exboth' }, h('i', {}), `White: both genes are high in the same ${levels.length && levels.every((v) => v.micro) ? 'small neighborhood of cells' : 'cell class'}`));
      out.push(h('div', { class: 'golinks' }, X.genes.map((gi) => go(gh(gi), two ? G.symbol[gi] : 'Open the gene page')), two ? null : h('button', { type: 'button', class: 'exlink', onclick: () => { X.adding = true; find.querySelector('input').placeholder = `Second gene, beside ${G.symbol[X.genes[0]]}`; find.querySelector('input').focus(); } }, 'Add a second gene'), clear()));
    } else if (X.kind === 'disease') {
      const mx = Math.max(0, ...Object.values(best).map((b) => b.n)), d = M.diseases.find((q) => q.disease === X.name);
      out.push(h('b', { class: 'extitle' }, X.name), h('p', {}, `${fmt(d.donors)} patients in ${d.studies} ${d.studies === 1 ? 'study' : 'studies'}`), mx ? h('div', { class: 'pscale' }, h('span', {}, '1'), h('i', { class: 'ramp', style: `background:linear-gradient(to right, ${EOSIN.join(',')})` }), h('span', {}, count(mx, 'gene'))) : null,
        h('p', {}, mx ? 'Healthy cells, colored by how many genes differ from controls in patients, the most in any one study.' : 'No gene differs from the controls of its own studies, or there are none.'), h('div', { class: 'golinks' }, go('#disease-' + slug(X.name), 'Open the condition'), clear()));
    } else if (X.kind === 'class') {
      const c = M.classes.find((q) => q.name === X.name), mk = classMarkers(R)[CLS.indexOf(X.name)].filter((q) => !UNNAMED.test(G.symbol[q[0]])).slice(0, 5);
      out.push(h('span', { class: 'exname' }, c.lineage), h('b', { class: 'extitle' }, X.name), h('p', {}, `${fmt(c.cells)} cells of ${fmt(c.donors)} healthy donors`), mk.length ? h('div', { class: 'askrow' }, mk.map(([g]) => h('button', { type: 'button', title: `Light ${G.symbol[g]}`, onclick: () => show({ kind: 'gene', genes: [g] }) }, G.symbol[g]))) : null, h('div', { class: 'golinks' }, go('#cells-' + slug(X.name), 'Open the class'), clear()));
    } else out.push(X.missing ? h('p', {}, `Nothing here is called ${X.missing}.`) : null, h('p', {}, E ? `${fmt(E.C.n)} cells of the healthy reference. Drag to turn, ${matchMedia('(pointer: coarse)').matches ? 'pinch' : 'scroll'} to come closer, select a cell for its class.` : 'The cells of the healthy reference, in the color of their lineage.'),
      h('div', { class: 'askrow' }, EX_TRY.filter((l) => l.every((g) => g in SYM)).map((l) => h('button', { type: 'button', onclick: () => show({ kind: 'gene', genes: l.map((g) => SYM[g]) }) }, l.join(' and '))), M.diseases.some((d) => d.disease === 'Sepsis') ? h('button', { type: 'button', onclick: () => show({ kind: 'disease', name: 'Sepsis' }) }, 'Sepsis') : null));
    card.replaceChildren(...out.filter(Boolean));
    card.querySelectorAll('.fpbars a').forEach((a) => a.addEventListener('click', (e) => { e.preventDefault(); const c = bySlug(CLS, a.getAttribute('href').slice(7)); if (c) show({ kind: 'class', name: c }); }));
  }
  /* ---- another state: colors, panel, address, title */
  async function show(next) {
    const my = ++turn; X = { kind: 'all', genes: [], name: null, only: X.only, ...next }; find.querySelector('input').placeholder = 'A gene, a condition or a cell class'; hideTip();
    if (X.kind === 'class') X.only = null;
    best = {}; if (X.kind === 'disease') for (const c of M.contrasts1.filter((q) => q.disease === X.name)) { const n = c.n_up + c.n_down; if (!best[c.label] || n > best[c.label].n) best[c.label] = { n, c }; }
    if (E) { levels = X.genes.length ? await Promise.all(X.genes.map((g) => exLevels(E, g, R))) : []; if (my !== turn) return; }
    describe(); paint(true);
    const a = exAddress(X), was = '#explore' + (a ? '-' + a : ''); if (head.isConnected && location.hash !== was) { try { history.replaceState(null, '', was); } catch (e) { /* no history here */ } drawn = pagePath(); lastKey = 'explore|' + a; }
    if (head.isConnected) document.title = [X.kind === 'gene' ? X.genes.map((g) => G.symbol[g]).join(' and ') : X.name, 'Cell explorer', SITE].filter(Boolean).join(' | ');
  }
  function paint(seek) {
    keys.querySelectorAll('button').forEach((b, k) => b.setAttribute('aria-pressed', String(X.only === k))); keys.classList.toggle('some', X.only !== null);
    if (!E) { flat(); return; }
    if (E.host() !== box) return;
    const l = exLook(E, X, levels, best); E.recolor(0, l); E.recolor(1, l);
    if (seek || X.only !== null) { const c = X.kind === 'class' ? spotAt(E, CLS.indexOf(X.name)) : X.kind === 'all' && X.only === null ? null : litCenter(E, l); E.seek(...(c || [])); }
  }
  function arrange(k) { plan = k; plans.querySelectorAll('button').forEach((b, q) => b.setAttribute('aria-pressed', String(q === k))); if (!E) return; E.home(); E.go(k); }
  /* without WebGL2: the flat map in the same colors, by class */
  function flat() {
    if (!box.classList.contains('flat')) return; const top1 = X.genes.map((g) => { const v = CLS.map((_, c) => { const x = R[(g * NC + c) * 2]; return x === 255 ? 0 : x; }); return [v, Math.max(...v, 4)]; }), mx = Math.max(2, ...Object.values(best).map((b) => b.n));
    box.replaceChildren(); flatMap(box, (ci) => { const l = LIN[classLin(CLS[ci])], col = HERO_COLS[l] || '#b9aed3'; if (X.only !== null && X.only !== l) return null;
      if (X.kind === 'gene') { const t = top1.map(([v, m]) => glow(v[ci], m)); if (Math.max(...t) <= 0.015) return null; return `rgb(${(t.length > 1 ? pairOf(...t) : shine(col, t[0]))[0].join()})`; }
      if (X.kind === 'disease') { const b = best[CLS[ci]]; return b && b.n ? eosin(Math.log(b.n) / Math.log(mx)) : null; } return X.kind === 'class' ? (CLS[ci] === X.name ? col : null) : col; }, { width: 640, labels: X.kind === 'all' });
  }
  /* ---- names: the lineages from outside, the classes as the reader comes closer; a name gives way to one that is nearer */
  let far, close, wheel, shown = new Set();
  function follow({ i, t, W, H, at, intro, z }) {
    const out = t === 0 && i === 0 && intro >= 1, in2 = z >= 1.7; far.box.style.opacity = out && !in2 ? 1 : 0; close.box.style.opacity = out ? 1 : 0; wheel[0].box.style.opacity = at > 0.985 ? 1 : 0; wheel[0].box.classList.toggle('off', at <= 0.985);
    if (at > 0.5) { const s = E.fit(1).s; for (const p of wheel[0].items) wheel[1](p, E.project(1, p.x, p.y, p.z), s, H, W); }
    if (!out) return;
    /* where a name may stand: beside the panel, or above it on a narrow screen */
    const x0 = W > 1000 ? 400 : 6, y1 = W > 1000 ? H - 76 : head.querySelector('.exside').offsetTop - 14, half = (q) => (q.half ||= q.node.offsetWidth / 2) + 4;
    if (!in2) for (const p of far.items) { const [x, y, d] = E.project(0, p.x, p.y, p.z); placeAt(p.node, x, y, 'translate(-50%,-200%)'); p.node.style.opacity = X.only !== null && M.lineages[X.only].name !== p.name ? 0 : y < 92 || y > y1 + 12 || x < x0 + half(p) || x > W - half(p) ? 0 : X.kind === 'class' ? 0 : d > -0.2 ? 1 : 0.35; }
    const put = [], now = new Set(), L = close.items.map((p) => { const [x, y, d] = E.project(0, ...p.at); return { p, x, y, d }; }).sort((a, b) => (b.p.name === X.name) - (a.p.name === X.name) || (b.d + (shown.has(b.p) ? 0.25 : 0)) - (a.d + (shown.has(a.p) ? 0.25 : 0)));
    for (const { p, x, y, d } of L) { placeAt(p.node, x, y, 'translate(-50%,-50%)'); const w = p.w / 2 + 5, me = p.name === X.name; let ok = me || (in2 && d > -0.3 && (X.only === null || E.C.lin[p.ci] === X.only)); ok = ok && x > x0 + w && x < W - w && y > 76 && y < y1 && put.every((q) => Math.abs(q.x - x) > q.w + w || Math.abs(q.y - y) > 17); if (ok) { put.push({ x, y, w }); now.add(p); } p.node.classList.toggle('told', ok); p.node.classList.toggle('me', me); }
    shown = now;
  }
  /* ---- the picture as a file, with its names, its title and where it is from */
  async function save() {
    if (!E) return; const r = box.getBoundingClientRect(), k = 2, w = Math.round(r.width), hh = Math.round(r.height), c = h('canvas', { width: w * k, height: hh * k }), g = c.getContext('2d'); g.scale(k, k); E.copyTo(g, w, hh);
    const word = (t, x, y, font, col, side = 'left', soft = 0) => { g.font = font; g.fillStyle = col; g.textAlign = side; g.textBaseline = 'middle'; g.shadowColor = PLATE_GROUND; g.shadowBlur = soft; g.fillText(t, x, y); if (soft) g.fillText(t, x, y); g.shadowBlur = 0; };
    box.querySelectorAll('.names > *').forEach((q) => { const s = getComputedStyle(q), t = q.textContent.trim(); if (!t || +s.opacity < 0.3 || +getComputedStyle(q.parentNode).opacity < 0.5) return; const m = new DOMMatrix(s.transform), b = q.getBoundingClientRect(); g.save(); g.translate(b.x + b.width / 2 - r.x, b.y + b.height / 2 - r.y); g.rotate(Math.atan2(m.b, m.a)); word(t, 0, 0, `500 13px Inter, sans-serif`, s.color, 'center', 6); g.restore(); });
    const title = X.kind === 'gene' ? X.genes.map((q) => G.symbol[q]) : [X.name || 'Healthy blood, cell by cell']; let x = 36; title.forEach((t, q) => { if (q) { word('and', x, 46, '400 20px "Source Serif 4", serif', '#b9aed3'); x += g.measureText('and').width + 12; } word(t, x, 44, '400 38px "Source Serif 4", serif', title.length > 1 ? PAIR_CSS[q] : '#fff'); x += g.measureText(t).width + 12; });
    word(X.kind === 'disease' ? 'Healthy cells, colored by how many genes differ from controls in patients' : X.kind === 'gene' ? (levels.length > 1 ? 'White: both high. ' : '') + 'Level in the healthy reference, on the log scale, against the highest' : `${fmt(E.C.n)} cells of the healthy reference`, 37, 76, '400 14px Inter, sans-serif', '#cdc4e2');
    word(`Blood Disease Cell Atlas${DL ? ' ' + DL.release : ''}. Three-dimensional UMAP; distances carry no meaning.`, 37, hh - 26, '400 12.5px Inter, sans-serif', '#aca1c6');
    const blob = await new Promise((res) => c.toBlob(res, 'image/png')), a = h('a', { href: URL.createObjectURL(blob), download: `cell-explorer${exAddress(X) ? '-' + slug(exAddress(X)) : ''}.png` }); document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);
  }
  /* ---- hands: one finger or the left button turns, two fingers or the wheel come closer, shift or the right button moves */
  function hands() {
    const on = new Map(); let gone = 0, wait = 0, twin = null, told = -1; const mid = () => { const [a, b] = [...on.values()]; return { x: (a[0] + b[0]) / 2, y: (a[1] + b[1]) / 2, d: Math.hypot(a[0] - b[0], a[1] - b[1]) }; }, place = (e) => { const r = box.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
    box.addEventListener('contextmenu', (e) => e.preventDefault());
    box.addEventListener('pointerdown', (e) => { if (e.target.closest('a')) return; box.setPointerCapture(e.pointerId); on.set(e.pointerId, [...place(e), e.button === 2 || e.shiftKey]); if (on.size === 1) gone = 0; twin = on.size === 2 ? mid() : null; hideTip(); E.point(); });
    box.addEventListener('pointermove', (e) => {
      const [x, y] = place(e), p = on.get(e.pointerId);
      if (!p) { if (e.pointerType === 'touch' || e.target.closest('a')) { E.point(); return; } E.point(x, y); const n = performance.now(); if (n - wait < 40) return; wait = n; const i = told = E.pick(x, y); box.style.cursor = i < 0 ? '' : 'pointer'; if (i < 0) hideTip(); else showTip(e, CLS[E.C.cls[i]], tell(i)); return; }
      const dx = x - p[0], dy = y - p[1]; gone += Math.abs(dx) + Math.abs(dy); p[0] = x; p[1] = y;
      if (on.size === 2) { const m = mid(); if (twin) { E.move(m.x - twin.x, m.y - twin.y); E.zoom(m.d / Math.max(20, twin.d), m.x, m.y); } twin = m; return; }
      if (gone > 4) { box.classList.add('turning'); if (p[2] || plan) E.move(dx, dy); else E.drag(dx, dy); }
    });
    const end = (e) => { const p = on.get(e.pointerId); if (!p) return; on.delete(e.pointerId); twin = null; if (!on.size) { E.drop(); box.classList.remove('turning'); if (gone <= 4 && e.type === 'pointerup' && !p[2]) { const [x, y] = place(e), i = told >= 0 && e.pointerType !== 'touch' ? told : E.pick(x, y, 9); if (i >= 0) show({ kind: 'class', name: CLS[E.C.cls[i]] }); } } };
    box.addEventListener('pointerup', end); box.addEventListener('pointercancel', end); box.addEventListener('pointerleave', () => { hideTip(); E.point(); });
    box.addEventListener('wheel', (e) => { e.preventDefault(); const [x, y] = place(e); E.zoom(Math.exp(-Math.max(-120, Math.min(120, e.deltaY * (e.deltaMode ? 24 : 1))) * (e.ctrlKey ? 0.012 : 0.0028)), x, y); hideTip(); }, { passive: false });
    box.addEventListener('dblclick', (e) => { const [x, y] = place(e); E.zoom(2, x, y); });
    box.addEventListener('keydown', (e) => { const k = { ArrowLeft: [-9, 0], ArrowRight: [9, 0], ArrowUp: [0, -9], ArrowDown: [0, 9] }[e.key]; if (k) { if (plan) E.move(-3 * k[0], -3 * k[1]); else { E.drag(...k); E.drop(); } } else if (e.key === '+' || e.key === '=') E.zoom(1.3); else if (e.key === '-') E.zoom(1 / 1.3); else if (e.key === '0') E.home(); else return; e.preventDefault(); });
  }
  const tell = (i) => { const ci = E.C.cls[i], out = [classLin(CLS[ci])]; for (const g of X.genes) { const v = dq(R[(g * NC + ci) * 2], 0, M.ref_max); out.push(Number.isFinite(v) ? `${G.symbol[g]}: mean ${f2(v)}, ${pct(dq(R[(g * NC + ci) * 2 + 1], 0, 1))} of cells` : `${G.symbol[g]}: not measured`); } if (X.kind === 'disease') { const b = best[CLS[ci]]; out.push(b ? `${fmt(b.n)} genes differ` : 'not compared'); } return out; };

  describe();
  (async () => {
    const e = await engine(); if (!(await onPage(head))) return;
    if (!e) { box.classList.add('flat'); head.classList.add('noturn'); await show(X); return; }
    E = e; if (!E.has('wheel')) wheelArrangement(E);
    const wide = (W) => W > 1000, l = lineageLook(E);
    S = [{ pos: 'cloud', look: l, size: 1.7, grow: 470, alpha: 0.86, at: (W, H) => (wide(W) ? { x: W * 0.6, y: H * 0.51, s: Math.min(W * 0.315, H * 0.465) } : { x: W * 0.5, y: H * 0.35, s: Math.min(W * 0.52, H * 0.28) }) },
      { ...WHEEL, look: l, at: (W, H) => (wide(W) ? { x: W * 0.62, y: H * 0.51, s: Math.min(W * 0.36 - 110, H * 0.5 - 150) } : { x: W * 0.5, y: H * 0.37, s: Math.min(W * 0.5 - 84, H * 0.3 - 70) }) }];
    far = floatNames('lineages', lineagePlaces(E).map((p) => ({ ...p, node: h('span', {}, p.name) }))); close = floatNames('classes', CLS.map((c, ci) => ({ name: c, ci, at: spotAt(E, ci), w: c.length * 6.8, node: h('span', { style: `--c:${STAGE_COLS[E.C.lin[ci]] || NOCLASS}` }, c) }))); wheel = wheelNames(E);
    wheel[0].box.addEventListener('click', (ev) => { const a = ev.target.closest('a'); if (!a) return; ev.preventDefault(); const c = bySlug(CLS, a.getAttribute('href').slice(7)); if (c) show({ kind: 'class', name: c }); });
    box.append(far.box, close.box, wheel[0].box);
    E.mount(box, S, { deep: PLATE_GROUND, glow: PLATE_LIGHT, at: 0, frame: follow }); box.classList.add('on'); hands(); await show(X);
  })().catch((err) => console.error(err));
  return [head];
}
