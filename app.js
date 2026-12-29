'use strict';
/* Blood Disease Cell Atlas portal. Static: every number comes from files under data/ (see scripts/30_export_portal.py). */
const $ = (q, r = document) => r.querySelector(q);
const SVG = 'http://www.w3.org/2000/svg';
function build(e, attrs, kids) {
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === null || v === undefined || v === false) continue;
    if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else e.setAttribute(k, v === true ? '' : v);
  }
  for (const kid of kids.flat(4)) if (kid !== null && kid !== undefined && kid !== false) e.append(kid.nodeType ? kid : document.createTextNode(String(kid)));
  return e;
}
const h = (tag, attrs, ...kids) => build(document.createElement(tag), attrs, kids);
const s = (tag, attrs, ...kids) => build(document.createElementNS(SVG, tag), attrs, kids);
const fmt = (n) => Number(n).toLocaleString('en-US');
const count = (n, one, many) => `${fmt(n)} ${n === 1 ? one : many || one + 's'}`;      // 1 gene, 2 genes
const pct = (x, d = 0) => (isFinite(x) ? (x * 100).toFixed(d) + '%' : '–');
const pcs = (x) => (isFinite(x) ? (x * 100).toFixed(x < 0.01 ? 2 : 1) + '%' : '–');
const short = (t, n = 46) => (t.length > n ? h('span', { title: t }, t.slice(0, n - 1).trimEnd() + '…') : t);
/* a negative figure is printed with a minus sign; a copied or saved table gets the plain hyphen back, which a spreadsheet reads as a number */
const minus = (t) => t.replace(/^-/, '\u2212');
const f2 = (x, d = 2) => (isFinite(x) ? minus(x.toFixed(d)) : '–');
const fp = (p) => (!isFinite(p) ? '–' : p >= 0.01 ? p.toFixed(2) : p >= 0.001 ? p.toFixed(3) : p < 1e-300 ? '< 1e-300' : p.toExponential(1));
/* the FDR of the paired and knock-out tests is kept in single precision, whose smallest value is 1.4e-45: below it the file holds 0, which is a bound */
const fdr = (q) => (q > 0 ? (q < 0.001 ? q.toExponential(1) : q.toFixed(q < 0.1 ? 3 : 2)) : '< 1e-44');
const slug = (t) => String(t).replace(/[^A-Za-z0-9]+/g, '-').replace(/^-|-$/g, '');
/* the entry of a list that an address names, in upper or lower case; undefined when the list holds no such name */
const bySlug = (list, arg, name = (x) => x) => { const key = slug(arg).toLowerCase(); return key ? list.find((x) => slug(name(x)).toLowerCase() === key) : undefined; };
const pad3 = (k) => String(k).padStart(3, '0');
const cap = (t) => String(t).charAt(0).toUpperCase() + String(t).slice(1);
const above = (p) => (p >= 0.999 ? 'more than 99.9%' : pct(p, p > 0.99 ? 1 : 0));
const cssv = (n) => getComputedStyle(document.documentElement).getPropertyValue('--' + n).trim();
function erfc(x) { const t = 1 / (1 + 0.3275911 * x); return ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x); }
const pz = (z) => (isFinite(z) ? (Math.abs(z) > 11.9 ? 0 : erfc(Math.abs(z) / Math.SQRT2)) : NaN);
const pzText = (z) => (!isFinite(z) ? '–' : Math.abs(z) > 11.9 ? '< 1e-32' : fp(pz(z)));

/* ---------- color ---------- */
const hex = (c) => { const m = c.replace('#', ''); return [0, 2, 4].map((i) => parseInt(m.slice(i, i + 2), 16)); };
const mix = (a, b, t) => { const x = hex(a), y = hex(b); return 'rgb(' + x.map((v, i) => Math.round(v + (y[i] - v) * t)).join(',') + ')'; };
let PAL = null;
function pal() {
  if (!PAL) PAL = { seq: [0, 1, 2, 3, 4, 5].map((i) => cssv('seq' + i)), neg: cssv('neg'), pos: cssv('pos'), mid: cssv('mid') };
  return PAL;
}
function seqCol(t) {
  const p = pal().seq; t = Math.max(0, Math.min(1, t || 0)) * (p.length - 1);
  const i = Math.min(p.length - 2, Math.floor(t));
  return mix(p[i], p[i + 1], t - i);
}
const divCol = (t) => { const p = pal(); t = Math.max(-1, Math.min(1, t || 0)); return t < 0 ? mix(p.mid, p.neg, -t) : mix(p.mid, p.pos, t); };
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { PAL = null; render(); });
new MutationObserver(() => { PAL = null; render(); }).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });

/* ---------- data ---------- */
const cache = {};
const json = (name) => (cache[name] ??= fetch('data/' + name).then((r) => { if (!r.ok) throw new Error(`${name}: HTTP ${r.status}`); return r.json(); }));
/* Binary payloads are 8-bit grayscale PNG files, one byte per pixel, every scanline with filter 0 (see the exporter).
   The page reads the file itself rather than through a canvas, so nothing can alter the bytes. */
function bin(name) {
  return (cache[name] ??= (async () => {
    const r = await fetch('data/' + name + '.png');
    if (!r.ok) throw new Error(`${name}: HTTP ${r.status}`);
    const u = new Uint8Array(await r.arrayBuffer()), dv = new DataView(u.buffer);
    if (!('DecompressionStream' in self)) throw new Error('This browser cannot unpack the data files (no DecompressionStream). Use a current Chrome, Firefox, Edge or Safari.');
    let p = 8, w = 0;
    const idat = [];
    while (p + 12 <= u.length) {
      const n = dv.getUint32(p), t = String.fromCharCode(u[p + 4], u[p + 5], u[p + 6], u[p + 7]);
      if (t === 'IHDR') w = dv.getUint32(p + 8);
      else if (t === 'IDAT') idat.push(u.subarray(p + 8, p + 8 + n));
      else if (t === 'IEND') break;
      p += 12 + n;
    }
    if (!w || !idat.length) throw new Error(`${name}: not a data file`);
    const raw = new Uint8Array(await new Response(new Blob(idat).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer());
    const rows = Math.floor(raw.length / (w + 1)), out = new Uint8Array(rows * w);
    for (let y = 0; y < rows; y++) out.set(raw.subarray(y * (w + 1) + 1, (y + 1) * (w + 1)), y * w);
    if (String.fromCharCode(...out.subarray(0, 4)) !== 'BDCA') throw new Error(`${name}: unexpected file tag`);
    const len = new DataView(out.buffer).getUint32(4, true);
    return out.buffer.slice(8, 8 + len);
  })());
}
let M, G, LAY = {}, REF, SYM = {}, CLS = [], LIN = {}, NC = 0;
async function boot() {
  /* the first screen of a gene or cell-class page needs the table of the healthy reference: it is asked for at once, beside the two files every page needs,
     and so are the two small files that say which release this is and who maintains the site (the claude.ai viewer cannot download, so there they are not asked) */
  if (/^#(gene|cells)-/.test(location.hash)) bin('ref').catch(() => {});
  const side = HOSTED ? Promise.resolve([null, null]) : Promise.all(['downloads/manifest.json', 'site.json'].map((f) => fetch(f).then((r) => (r.ok ? r.json() : null)).catch(() => null)));
  [M, G] = await Promise.all([json('meta.json'), json('genes.json')]);
  M.layout.forEach((l) => (LAY[l.name] = l));
  G.symbol.forEach((sy, i) => { if (!(sy in SYM)) SYM[sy] = i; SYM[sy.toUpperCase()] ??= i; });
  CLS = M.classes.map((c) => c.name); NC = CLS.length;
  M.lineages.forEach((l, i) => (LIN[l.name] = i));
  /* approved names and other symbols arrive after the first paint: the search box and the gene page use them once they are there */
  json('gnames.json').then((x) => { GNAME = x; x.alias.forEach((a, i) => { if (a) for (const t of a.split('|')) ALIAS[t.toUpperCase()] ??= i; }); }).catch(() => {});
  /* further layers: one script per layer of meta.layers, loaded before the first page is drawn (portal/layers/<name>.js) */
  /* async off: the layers register in the order of meta.json and not in the order in which their files arrive, so tiles and panels keep one order */
  await Promise.all(Object.keys(M.layers || {}).map((n) => new Promise((res) => { const sc = document.createElement('script'); sc.src = `layers/${n}.js`; sc.async = false; sc.onload = res; sc.onerror = res; document.head.appendChild(sc); })));
  PLUG = (window.BDCA_LAYERS || []).filter((x) => M.layers[x.id]);
  /* the numbered download release (scripts/35_release.py), when this copy of the site carries one, and who maintains the public site and how to
     reach them (site.json): a copy on another host carries neither */
  [DL, WHO] = await side;
}
let PLUG = [], DL = null, WHO = null, BOOT = null;
/* the bytes of one gene in a layer written with ctx.chunks() */
async function layerRec(name, gi, L = M.layers[name]) {
  if (!L || !L.dir || gi < 0 || gi >= L.genes) return null;
  const b = await bin(`${L.dir}/${pad3(Math.floor(gi / L.chunk))}`);
  return new Uint8Array(b, (gi % L.chunk) * L.record, L.record);
}
const plugCall = async (x, fn, ...a) => { if (!x[fn]) return null; try { return await x[fn](...a); } catch (e) { console.error(x.id, fn, e); return null; } };
let GNAME = null;
const ALIAS = {};
const linCol = (name) => (name in LIN ? `var(--s${LIN[name] + 1})` : 'var(--other)');
const classLin = (c) => (M.classes.find((x) => x.name === c) || {}).lineage || (c === 'T cell (all subsets)' ? 'T/NK' : '');
const classCol = (c) => linCol(classLin(c));
async function refData() { return (REF ??= new Uint8Array(await bin('ref'))); }
const dq = (v, lo, hi) => (v === 255 ? NaN : lo + (v / 254) * (hi - lo));
async function geneRec(i) {
  const buf = await bin(`g/${pad3(Math.floor(i / G.chunk))}`);
  return new Uint8Array(buf, (i % G.chunk) * G.record, G.record);
}
const lay = (rec, name) => rec.subarray(LAY[name].offset, LAY[name].offset + LAY[name].length);
/* FDR code: -log10 in steps, rounded down by the exporter so that code >= sig is exactly FDR < 0.05; read as the middle of its step */
const qOf = (v, L) => (v === 255 ? NaN : Math.pow(10, -(v + 0.5) * L.q_step));

/* ---------- mouse layer (loaded on first use) ---------- */
let MM = null, MG = null, MSYM = {}, MLAY = {}, H2M = {}, mouseP = null;
const mouseBoot = () => (mouseP ??= (async () => {
  const [a, b] = await Promise.all([json('mouse.json'), json('mgenes.json')]);
  a.layout.forEach((l) => (MLAY[l.name] = l));
  b.symbol.forEach((sy, i) => { if (!(sy in MSYM)) MSYM[sy] = i; });
  b.symbol.forEach((sy, i) => { MSYM[sy.toUpperCase()] ??= i; });
  for (const [mi, list] of Object.entries(b.orth)) for (const [, hi] of list) if (hi >= 0) (H2M[hi] ??= []).push(+mi);
  MM = a; MG = b;
})());
async function mouseRec(i) {
  if (M.mouse.no_records) return null;                     // a copy for a host with a size cap leaves the records out and says so
  const buf = await bin(`mg/${pad3(Math.floor(i / MG.chunk))}`);
  return new Uint8Array(buf, (i % MG.chunk) * MG.record, MG.record);
}
const mlay = (rec, name) => rec.subarray(MLAY[name].offset, MLAY[name].offset + MLAY[name].length);
const mh = (i) => '#mouse-' + (/^[A-Za-z0-9-]+$/.test(MG.symbol[i]) && MSYM[MG.symbol[i]] === i ? MG.symbol[i] : MG.ensembl[i]);
const mouseLink = (i, text) => h('a', { class: 'chip', href: mh(i) }, symNum(String(text || MG.symbol[i])));
const MGRP = { 'HSC/MPP': 'HSPC', 'Myeloid progenitor': 'HSPC', 'Erythroid/Mk progenitor': 'HSPC', 'Lymphoid progenitor': 'HSPC', Erythroid: 'Erythroid/Mk', Megakaryocyte: 'Erythroid/Mk',
  Neutrophil: 'Myeloid', 'Basophil/mast/eosinophil': 'Myeloid', 'Monocyte/macrophage': 'Myeloid', Dendritic: 'Dendritic', pDC: 'Dendritic', 'B progenitor': 'B lineage', 'B cell': 'B lineage',
  'Plasma cell': 'B lineage', Thymocyte: 'T/NK', 'T cell': 'T/NK', 'NK/ILC': 'T/NK', Stroma: 'Stroma' };
const mCol = (g) => linCol(MGRP[g]);

/* ---------- names ---------- */
const STUDY = { TALL_original: 'T-ALL, first cohort', TALL_extension: 'T-ALL, extension cohort', BALL_infant_KMT2Ar: 'Infant KMT2A-r B-ALL', cHSPC_blood: 'Circulating HSPC (MDS and related)',
  CHIP_PBMC: 'Clonal hematopoiesis, PBMC', MM_plasma_cells: 'Myeloma plasma cells', LBCL_CART_marrow: 'LBCL marrow after CAR-T', Fetal_marrow: 'Fetal marrow, trisomy 21 and disomic',
  FL_lymph_node: 'Follicular lymphoma, lymph node', LBCL_microenvironment: 'Large B-cell lymphoma, microenvironment (nuclei)', COMBAT: 'COMBAT blood atlas',
  COVID_Stephenson: 'COVID-19, three UK centers', COVID_Yoshida_adult: 'COVID-19 in children and adults: adults', COVID_Yoshida_pediatric: 'COVID-19 in children and adults: children',
  SLE_Perez: 'Lupus, multi-ancestry cohort', RA_blood: 'Rheumatoid arthritis, blood', CVID: 'Common variable immunodeficiency', JDM: 'Juvenile dermatomyositis' };
/* Healthy donors that the authors of a collection took from another deposit, without patients of their own: comparison donors, not a disease study. */
const ALONE = new Set(['CTCL_E-MTAB-10026', 'CTCL_E-MTAB-11536', 'CTCL_GSE159929', 'AML_caron_2020']);
/* healthy cohorts mapped in full (layer ranges). Two of them are the people of the reference, which holds a sample of their cells: a cell and a
   person are counted once. hc() = { people, fresh (people not in the reference), cells, more (cells beyond those the reference already counts) } or null */
const hc = () => { const R = M.layers && M.layers.ranges; if (!R) return null; const n = R.numbers, inRef = M.sources.filter((x) => n.in_reference.includes(x.key)).reduce((a, x) => a + x.cells, 0);
  return { people: n.people, fresh: n.people_new, cells: n.cells, more: n.cells - inRef, cohorts: n.cohorts }; };
const allCells = () => M.numbers.ref_cells + M.numbers.cells + (hc() ? hc().more : 0);
const allDonors = () => M.numbers.ref_donors + M.numbers.donors + (hc() ? hc().fresh : 0);
/* Control donors that the atlas holds twice: a collection took them from a deposit the atlas also reads (the donor names are the same in the two), or a second deposit holds other cells
   of the same people. They are listed with both, and counted once. One donor is a donor of the reference itself. */
const SAME_CONTROLS = { 'CTCL_E-MTAB-10026': 'COVID_Stephenson', AML_caron_2020: 'ALL_GSE132509', MM_precursor_PC_GSE193531: 'MM_precursor_GSE124310' };
const IN_REFERENCE = { 'CTCL_E-MTAB-11536': 'crosstissue_immune' };
function studyName(id) {
  if (STUDY[id]) return STUDY[id];
  if (M && M.study_names && M.study_names[id]) return M.study_names[id];
  if (id.startsWith('AML_')) { const m = id.slice(4).match(/^(.*?)[_-](\d{4})$/); if (m) return m[1].replace(/_/g, ' ').replace(/(^|[ -])([a-z])/g, (x, a, b) => a + b.toUpperCase()) + ' ' + m[2]; }
  if (id.startsWith('CTCL_')) return 'CTCL ' + id.slice(5) + (ALONE.has(id) ? ', healthy donors only' : '');
  if (id.startsWith('REF_')) return id.slice(4);
  return id.replace(/_/g, ' ');
}
const named = (t) => String(t).replace(/\b[A-Za-z0-9]+(?:_[A-Za-z0-9]+)+\b/g, (k) => (STUDY[k] || (M.study_names && M.study_names[k]) ? studyName(k) : k));      // study keys inside a sentence
// a comparison group that is not made of healthy people (reactive lymph nodes) is a control, and is never called healthy
const isCtl = (d) => d === 'healthy' || ((M && M.control_labels) || []).includes(d);
const ctlWord = (d) => (d === 'healthy' ? 'healthy' : d.toLowerCase() + ' (not healthy)');
const COND = { reference: ['Healthy reference', 'ref', 'sq'], control: ['Control donors of the same study', 'ctl', 'di'], 'external control': ['Healthy donors, other deposits', 'ctl', 'di'], case: ['Patients', 'case', ''] };

/* ---------- tooltip ---------- */
const tip = $('#tip');
function showTip(ev, value, lines) {
  tip.replaceChildren(h('b', {}, value), ...(lines || []).map((l) => h('i', {}, l)));
  tip.style.display = 'block';
  const padd = 14, r = tip.getBoundingClientRect();
  let x = ev.clientX + padd, y = ev.clientY + padd;
  if (x + r.width > innerWidth - 8) x = ev.clientX - r.width - padd;
  if (y + r.height > innerHeight - 8) y = ev.clientY - r.height - padd;
  tip.style.left = Math.max(4, x) + 'px'; tip.style.top = Math.max(4, y) + 'px';
}
const hideTip = () => (tip.style.display = 'none');
function tipOn(node, get) {
  node.addEventListener('pointermove', (e) => { const [v, l] = get(e); showTip(e, v, l); });
  node.addEventListener('pointerleave', hideTip);
  return node;
}

/* ---------- copy and download ---------- */
/* Inside the claude.ai viewer a page cannot start a download, so only Copy is offered there; on any ordinary host both work. */
const HOSTED = !!window.claude;
function tableText(tb, sep) {
  return [...tb.querySelectorAll('tr:not(.off)')].map((tr) => [...tr.children].map((td) => { const t = td.textContent.replace(/\s+/g, ' ').trim().replace(/\u2212(?=[\d.])/g, '-'); return sep === ',' ? '"' + t.replace(/"/g, '""') + '"' : t; }).join(sep)).join('\n');
}
function saveText(name, text, type = 'text/csv') {
  const url = URL.createObjectURL(new Blob([text], { type })), a = h('a', { href: url, download: name });
  document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(url), 2000);
}
function tools(getText, name) {
  const fileName = (el) => (slug((name || el.closest('.card')?.querySelector('h2')?.textContent || 'table') + ' ' + location.hash.replace(/^#/, '')).toLowerCase().slice(0, 90) || 'table');
  const flash = (b, t) => { const old = b.textContent; b.textContent = t; setTimeout(() => (b.textContent = old), 1500); };
  const copy = h('button', { type: 'button', class: 'mini', onclick: async (e) => { const b = e.currentTarget; try { await navigator.clipboard.writeText(getText('\t')); flash(b, 'Copied'); } catch (err) { flash(b, 'Copying is blocked here'); } } }, 'Copy table');
  const down = HOSTED ? null : h('button', { type: 'button', class: 'mini', onclick: (e) => saveText(fileName(e.currentTarget) + '.csv', getText(',')) }, 'Download CSV');
  return h('div', { class: 'tools' }, copy, down);
}

/* ---------- a panel as a figure ----------
   The panel is drawn again as plain SVG from what the browser has laid out: every box with a color becomes a rectangle, every
   line of text a text element at its measured place, a drawing is copied with its colors resolved, a map is set in as a
   picture. The file opens in a vector editor with text as text. It shows the panel as it is on the screen, theme included. */
const FIGS = '.rows, .stack, .track, .heat, canvas, svg:not([aria-hidden="true"])';
function figureSVG(card, fit) {
  const root = card.getBoundingClientRect(), pad = 18, out = [], defs = [], n2 = (v) => +v.toFixed(2);
  let right = root.right, bottom = root.bottom, uid = 0;
  const esc = (t) => String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  const X = (v) => n2(v - root.left + pad), Y = (v) => n2(v - root.top + pad);
  const col = (c) => {       // a computed color as [rgb(), alpha]; colors mixed in CSS come as color(srgb r g b / a)
    c = (c || '').trim();
    if (c[0] === '#') { const x = c.length < 6 ? [...c.slice(1)].map((d) => d + d).join('') : c.slice(1); return [`rgb(${[0, 2, 4].map((k) => parseInt(x.slice(k, k + 2), 16)).join(',')})`, 1]; }
    const m = c.match(/-?[\d.]+(?:e-?\d+)?%?/g); if (!m || m.length < 3) return ['none', 0];
    const f = c.startsWith('color(') ? 255 : 1, a = m[3] === undefined ? 1 : m[3].endsWith('%') ? parseFloat(m[3]) / 100 : +m[3];
    return [`rgb(${m.slice(0, 3).map((x) => Math.round(Math.max(0, Math.min(255, parseFloat(x) * f)))).join(',')})`, a];
  };
  const paint = (name, c, op = 1) => { const [rgb, a] = col(c); return a * op <= 0.004 ? null : `${name}="${rgb}"` + (a * op < 0.996 ? ` ${name}-opacity="${n2(a * op)}"` : ''); };
  const cv = document.createElement('canvas').getContext('2d'), base = new Map();
  const baseline = (font) => { if (!base.has(font)) { cv.font = font; const m = cv.measureText('Hg'); base.set(font, [m.fontBoundingBoxAscent ?? m.actualBoundingBoxAscent, m.fontBoundingBoxDescent ?? m.actualBoundingBoxDescent]); } return base.get(font); };
  const clipOf = (r) => { const id = 'c' + ++uid; defs.push(`<clipPath id="${id}"><rect x="${X(r.left)}" y="${Y(r.top - 4)}" width="${n2(r.width)}" height="${n2(r.height + 8)}"/></clipPath>`); return id; };
  const grow = (r) => { right = Math.max(right, r.right); bottom = Math.max(bottom, r.bottom); };

  function box(el, cs, r, op) {
    const rx = Math.min(parseFloat(cs.borderTopLeftRadius) || 0, r.width / 2, r.height / 2), fill = paint('fill', cs.backgroundColor, op);
    const tm = /^matrix\(([^)]+)\)/.exec(cs.transform), turned = !!tm && Math.abs(parseFloat(tm[1].split(',')[1])) > 0.01;      // a square set on its corner
    if (fill && turned) out.push(`<polygon points="${X(r.left + r.width / 2)},${Y(r.top)} ${X(r.right)},${Y(r.top + r.height / 2)} ${X(r.left + r.width / 2)},${Y(r.bottom)} ${X(r.left)},${Y(r.top + r.height / 2)}" ${fill}/>`);
    else if (fill) out.push(`<rect x="${X(r.left)}" y="${Y(r.top)}" width="${n2(r.width)}" height="${n2(r.height)}"${rx > 0.4 ? ` rx="${n2(rx)}"` : ''} ${fill}/>`);
    const img = cs.backgroundImage;
    if (img.startsWith('linear-gradient') && el.classList.contains('track')) {      // the quarter lines of a bar chart
      const st = paint('stroke', cs.getPropertyValue('--grid') || '#eeebf3', op);
      if (st) for (let k = 1; k < 4; k++) out.push(`<line x1="${X(r.left + (r.width * k) / 4)}" y1="${Y(r.top)}" x2="${X(r.left + (r.width * k) / 4)}" y2="${Y(r.bottom)}" ${st} stroke-width="1"/>`);
    } else if (img.startsWith('linear-gradient') && el.classList.contains('ramp')) {      // a color scale
      const stops = img.match(/(?:rgba?|color)\([^()]*\)/g) || [];
      if (stops.length > 1) { const id = 'g' + ++uid;
        defs.push(`<linearGradient id="${id}">${stops.map((c, k) => { const [rgb, a] = col(c); return `<stop offset="${n2(k / (stops.length - 1))}" stop-color="${rgb}"${a < 0.996 ? ` stop-opacity="${n2(a)}"` : ''}/>`; }).join('')}</linearGradient>`);
        out.push(`<rect x="${X(r.left)}" y="${Y(r.top)}" width="${n2(r.width)}" height="${n2(r.height)}"${rx > 0.4 ? ` rx="${n2(rx)}"` : ''} fill="url(#${id})"${op < 0.996 ? ` opacity="${n2(op)}"` : ''}/>`); }
    }
    const side = ['Top', 'Right', 'Bottom', 'Left'].map((k) => ({ w: parseFloat(cs[`border${k}Width`]) || 0, c: cs[`border${k}Color`], s: cs[`border${k}Style`] })).map((b) => (b.s === 'none' || b.s === 'hidden' || col(b.c)[1] < 0.01 ? { ...b, w: 0 } : b));
    if (side.every((b) => b.w > 0 && b.w === side[0].w && b.c === side[0].c) && !turned) {
      const w = side[0].w; out.push(`<rect x="${X(r.left + w / 2)}" y="${Y(r.top + w / 2)}" width="${n2(Math.max(0, r.width - w))}" height="${n2(Math.max(0, r.height - w))}"${rx > 0.4 ? ` rx="${n2(Math.max(0, rx - w / 2))}"` : ''} fill="none" ${paint('stroke', side[0].c, op)} stroke-width="${n2(w)}"${side[0].s === 'dashed' ? ' stroke-dasharray="4 3"' : ''}/>`);
    } else side.forEach((b, k) => { if (!b.w) return;
      const [x1, y1, x2, y2] = k === 0 ? [r.left, r.top + b.w / 2, r.right, r.top + b.w / 2] : k === 1 ? [r.right - b.w / 2, r.top, r.right - b.w / 2, r.bottom] : k === 2 ? [r.left, r.bottom - b.w / 2, r.right, r.bottom - b.w / 2] : [r.left + b.w / 2, r.top, r.left + b.w / 2, r.bottom];
      out.push(`<line x1="${X(x1)}" y1="${Y(y1)}" x2="${X(x2)}" y2="${Y(y2)}" ${paint('stroke', b.c, op)} stroke-width="${n2(b.w)}"${b.s === 'dashed' ? ' stroke-dasharray="4 3"' : ''}/>`); });
    grow(r);
  }
  function words(node, cs, op, clip) {
    const raw = node.nodeValue; if (!raw.trim()) return;
    const tt = cs.textTransform, cased = (t) => (tt === 'uppercase' ? t.toUpperCase() : tt === 'lowercase' ? t.toLowerCase() : tt === 'capitalize' ? t.replace(/\b\p{L}/gu, (c) => c.toUpperCase()) : t);
    const font = `${cs.fontStyle} ${cs.fontWeight} ${cs.fontSize} ${cs.fontFamily}`, [asc, desc] = baseline(font), fill = paint('fill', cs.color, op); if (!fill) return;
    const rg = document.createRange(), lines = [];
    /* one text element per line as the browser broke it: pieces between spaces are measured and put together again line by line */
    for (const m of raw.matchAll(/\S+\s*/g)) { rg.setStart(node, m.index); rg.setEnd(node, m.index + m[0].length); const rs = [...rg.getClientRects()].filter((q) => q.width > 0.2); if (!rs.length) continue;
      const q = rs[0], end = rs[rs.length - 1], last = lines[lines.length - 1];
      if (last && Math.abs(last.top - q.top) < 3 && rs.length === 1) { last.text += m[0]; last.right = Math.max(last.right, q.right); } else lines.push({ text: m[0], left: q.left, right: end.right, top: q.top, bottom: q.bottom }); }
    const attr = `font-family="${esc(cs.fontFamily.replace(/"/g, "'"))}" font-size="${n2(parseFloat(cs.fontSize))}"${cs.fontWeight !== '400' ? ` font-weight="${cs.fontWeight}"` : ''}${cs.fontStyle !== 'normal' ? ` font-style="${cs.fontStyle}"` : ''}${cs.letterSpacing !== 'normal' ? ` letter-spacing="${n2(parseFloat(cs.letterSpacing))}"` : ''}${/underline/.test(cs.textDecorationLine) ? ' text-decoration="underline"' : ''}`;
    for (const l of lines) { const t = cased(l.text.replace(/\s+/g, ' ').trimEnd()); if (!t) continue;
      out.push(`<text x="${X(l.left)}" y="${Y(l.top + (l.bottom - l.top - asc - desc) / 2 + asc)}" ${attr} ${fill}${fit && t.length > 1 ? ` textLength="${n2(l.right - l.left)}" lengthAdjust="spacingAndGlyphs"` : ''}${clip ? ` clip-path="url(#${clip})"` : ''} xml:space="preserve">${esc(t)}</text>`);
      if (!clip) grow(l); }
  }
  function drawing(el, r, op) {     // an SVG of the page: its own shapes, with what the style sheet gave them written on each
    const copy = el.cloneNode(true), src = [el, ...el.querySelectorAll('*')], dst = [copy, ...copy.querySelectorAll('*')];
    src.forEach((a, k) => { const b = dst[k], cs = getComputedStyle(a); if (k === 0) return;
      for (const [css, at] of [['fill', 'fill'], ['stroke', 'stroke']]) { const v = cs[css]; if (v.startsWith('url(')) continue; const [rgb, al] = col(v); b.setAttribute(at, v === 'none' || al < 0.004 ? 'none' : rgb); if (al < 0.996 && al >= 0.004) b.setAttribute(at + '-opacity', n2(al)); }
      if (cs.stroke !== 'none') { b.setAttribute('stroke-width', parseFloat(cs.strokeWidth) || 1); if (cs.strokeDasharray !== 'none') b.setAttribute('stroke-dasharray', cs.strokeDasharray.replace(/px/g, '')); }
      if (+cs.opacity < 1) b.setAttribute('opacity', cs.opacity);
      if (cs.display === 'none' || cs.visibility === 'hidden') b.setAttribute('display', 'none');
      if (a.tagName === 'text' || a.tagName === 'tspan') { if (cs.textAnchor !== 'start') b.setAttribute('text-anchor', cs.textAnchor); if (cs.dominantBaseline !== 'auto') b.setAttribute('dominant-baseline', cs.dominantBaseline); b.setAttribute('font-family', cs.fontFamily.replace(/"/g, "'")); b.setAttribute('font-size', parseFloat(cs.fontSize)); if (cs.fontWeight !== '400') b.setAttribute('font-weight', cs.fontWeight); if (cs.letterSpacing !== 'normal') b.setAttribute('letter-spacing', parseFloat(cs.letterSpacing));
        if (cs.textTransform === 'uppercase' && !b.children.length) b.textContent = b.textContent.toUpperCase(); }
      b.removeAttribute('class'); b.removeAttribute('style'); b.removeAttribute('tabindex'); });
    copy.removeAttribute('class'); copy.removeAttribute('style'); copy.removeAttribute('role');
    if (!copy.getAttribute('viewBox')) copy.setAttribute('viewBox', `0 0 ${el.getAttribute('width') || r.width} ${el.getAttribute('height') || r.height}`);
    for (const [k, v] of [['x', X(r.left)], ['y', Y(r.top)], ['width', n2(r.width)], ['height', n2(r.height)], ['overflow', 'visible']]) copy.setAttribute(k, v);
    if (op < 0.996) copy.setAttribute('opacity', n2(op));
    out.push(new XMLSerializer().serializeToString(copy).replace(/ xmlns="http:\/\/www\.w3\.org\/2000\/svg"/, '')); grow(r);
  }
  function walk(el, op, clip) {
    if (el.nodeType === 3) { words(el, getComputedStyle(el.parentElement), op, clip); return; }
    if (el.nodeType !== 1) return;
    const cs = getComputedStyle(el);
    if (cs.display === 'none' || cs.visibility === 'hidden' || el.matches('.tools, .cardtools, .finder, .sr, button, input, textarea, summary, .sugg') || (el.tagName === 'DETAILS' && !el.open)) return;      // a folded table is laid out but not shown
    const r = el.getBoundingClientRect(), o = op * (+cs.opacity || 0); if (o < 0.01) return;
    if (el.namespaceURI === SVG) { if (r.width > 0) drawing(el, r, o); return; }
    if (el.tagName === 'CANVAS') { if (r.width > 0) { out.push(`<image x="${X(r.left)}" y="${Y(r.top)}" width="${n2(r.width)}" height="${n2(r.height)}" href="${el.toDataURL('image/png')}"${o < 0.996 ? ` opacity="${n2(o)}"` : ''}/>`); grow(r); } return; }
    if (el.tagName === 'SELECT') { const t = el.selectedOptions[0]; if (t && r.width > 0) { const [asc, desc] = baseline(`${cs.fontWeight} ${cs.fontSize} ${cs.fontFamily}`);
      out.push(`<text x="${X(r.left)}" y="${Y(r.top + (r.height - asc - desc) / 2 + asc)}" font-family="${esc(cs.fontFamily.replace(/"/g, "'"))}" font-size="${n2(parseFloat(cs.fontSize))}" font-weight="600" ${paint('fill', cs.color, o)}>${esc(t.textContent)}</text>`); } return; }
    if (r.width > 0 && r.height > 0 && el !== card) box(el, cs, r, o);
    const c2 = cs.textOverflow === 'ellipsis' && el.scrollWidth > el.clientWidth + 1 ? clipOf(r) : clip;
    for (const k of el.childNodes) walk(k, o, c2);
  }
  walk(card, 1, null);
  const note = `${SITE}${DL ? ', release ' + DL.release : ''}. ${location.href.split('#')[0]}#${pagePath()}`, cs = getComputedStyle(card), W = n2(right - root.left + 2 * pad), H = n2(bottom - root.top + 2 * pad + 22);
  return { width: W, height: H, text: `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">\n<defs>FONTS${defs.join('')}</defs>\n<rect width="${W}" height="${H}" ${paint('fill', cs.backgroundColor) || 'fill="rgb(255,255,255)"'}/>\n${out.join('\n')}\n` +
    `<text x="${pad}" y="${n2(H - 14)}" font-family="${esc(cs.fontFamily.replace(/"/g, "'"))}" font-size="${n2(Math.min(11, (W - 2 * pad) / (note.length * 0.54)))}" ${paint('fill', cs.color, 0.62)}>${esc(note)}</text>\n</svg>\n` };
}
/* the fonts of the page, to be carried inside a picture: a picture cannot fetch them itself. Null where the host does not let the page read them. */
let FONTS;
async function figureFonts(text) {
  const used = new Set([...text].map((c) => c.codePointAt(0))), rules = [];
  try { for (const sh of document.styleSheets) if (/fonts(\.googleapis|\/fonts\.css)/.test(sh.href || '')) for (const r of sh.cssRules) if (r.constructor.name === 'CSSFontFaceRule') rules.push(r); } catch (e) { return null; }
  if (!rules.length) return null;
  const inRange = (u) => !u || u.split(',').some((part) => { const m = /U\+([0-9A-F?]+)(?:-([0-9A-F]+))?/i.exec(part); if (!m) return false; const lo = parseInt(m[1].replace(/\?/g, '0'), 16), hi = parseInt(m[2] || m[1].replace(/\?/g, 'F'), 16); for (const c of used) if (c >= lo && c <= hi) return true; return false; });
  FONTS ||= new Map();
  const faces = await Promise.all(rules.filter((r) => inRange(r.style.getPropertyValue('unicode-range'))).map(async (r) => { let url = (/url\(["']?([^"')]+)/.exec(r.style.getPropertyValue('src')) || [])[1]; if (!url) return ''; url = new URL(url, r.parentStyleSheet.href).href;
    if (!FONTS.has(url)) FONTS.set(url, fetch(url).then((x) => x.blob()).then((b) => new Promise((res, rej) => { const fr = new FileReader(); fr.onload = () => res(fr.result); fr.onerror = rej; fr.readAsDataURL(b); })));
    return `@font-face{font-family:${r.style.getPropertyValue('font-family')};font-style:${r.style.getPropertyValue('font-style') || 'normal'};font-weight:${r.style.getPropertyValue('font-weight') || '400'};src:url(${await FONTS.get(url)})}`; }));
  return `<style>${faces.join('')}</style>`;
}
async function saveFigure(card, kind, name) {
  if (kind === 'svg') { saveText(name + '.svg', figureSVG(card, false).text.replace('FONTS', ''), 'image/svg+xml'); return; }
  let fonts = null; const probe = figureSVG(card, false);
  try { fonts = await figureFonts(probe.text); } catch (e) { fonts = null; }
  const fig = fonts ? probe : figureSVG(card, true);       // without the fonts every line is held to its measured width
  const url = URL.createObjectURL(new Blob([fig.text.replace('FONTS', fonts || '')], { type: 'image/svg+xml' })), img = new Image(), k = 2;
  await new Promise((res, rej) => { img.onload = res; img.onerror = () => rej(new Error('the picture could not be drawn')); img.src = url; });
  try { await img.decode(); } catch (e) { /* drawn as loaded */ }
  const c = h('canvas', { width: Math.round(fig.width * k), height: Math.round(fig.height * k) }); c.getContext('2d').drawImage(img, 0, 0, c.width, c.height); URL.revokeObjectURL(url);
  const blob = await new Promise((res) => c.toBlob(res, 'image/png')), a = h('a', { href: URL.createObjectURL(blob), download: name + '.png' });
  document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}
/* what a panel offers besides its content: its own address, and itself as a figure. Not inside the claude.ai viewer, where a page can neither start a download nor has an address to pass on. */
function cardTools(hasFigure) {
  if (HOSTED) return null;
  const flash = (b, t) => { const old = b.textContent; b.textContent = t; setTimeout(() => (b.textContent = old), 1600); };
  const where = (b) => b.closest('[data-anchor]'), nameOf = (b) => slug(`${(b.closest('.card').querySelector('h2') || {}).textContent || 'figure'} ${pagePath()}`).toLowerCase().slice(0, 90);
  const link = h('button', { type: 'button', class: 'mini', title: 'Copy the address of this panel', onclick: async (e) => { const b = e.currentTarget, w = where(b), hash = '#' + pagePath() + (w ? '--' + w.dataset.anchor : '');
    history.replaceState(null, '', hash);
    try { await navigator.clipboard.writeText(location.href.split('#')[0] + hash); flash(b, 'Copied'); } catch (err) { flash(b, 'In the address bar'); } } }, 'Link');
  const fig = (kind) => h('button', { type: 'button', class: 'mini', title: `Download this panel as ${kind === 'svg' ? 'a vector figure (SVG)' : 'a picture (PNG, twice the screen size)'}`, onclick: async (e) => { const b = e.currentTarget;
    try { b.disabled = true; await saveFigure(b.closest('.card'), kind, nameOf(b)); } catch (err) { console.error(err); flash(b, 'Failed'); } finally { b.disabled = false; } } }, kind.toUpperCase());
  return h('div', { class: 'cardtools' }, link, hasFigure ? [fig('svg'), fig('png')] : null);
}

/* ---------- a page that arrives in parts ----------
   A long page shows its first screen at once. Every later panel is a titled place that fills when its data are in, or goes
   away when the layer has nothing for this entry; `near` waits until the reader is close to the panel. A jump to a panel
   keeps its target at the top of the window while panels above it still arrive, until the reader moves the page. */
let HOLD = null;
['wheel', 'touchstart', 'keydown', 'pointerdown'].forEach((t) => addEventListener(t, () => (HOLD = null), { passive: true, capture: true }));
const rehold = () => { if (HOLD && HOLD.isConnected) HOLD.scrollIntoView({ block: 'start' }); };
let showGroup = null;      // set by a page whose panels are spread over tabs
function jumpTo(el, smooth = true) {
  const g = el.closest('[data-group]');
  if (g && g.hidden && showGroup) showGroup(g.dataset.group, false);
  if (el.tagName === 'DETAILS') el.open = true;
  HOLD = el;
  el.scrollIntoView({ behavior: smooth && !matchMedia('(prefers-reduced-motion: reduce)').matches ? 'smooth' : 'auto', block: 'start' });
  if (!document.querySelector('#main [data-pending]')) setTimeout(() => { if (HOLD === el) HOLD = null; }, 1500);
}
function stream() {
  let open = 0, changed = null;
  const settle = () => { rehold(); if (!--open) HOLD = null; };
  function slot(id, title, make, { now = false, near = false } = {}) {
    if (now) { let node = null; try { node = make(); } catch (e) { console.error(e); } return node ? h('div', { id, 'data-toc': title }, node) : null; }
    const w = h('div', { id, 'data-toc': title, 'data-pending': near ? 'near' : 'yes' },
      h('section', { class: 'card pending', 'aria-busy': 'true' }, h('header', {}, h('h2', {}, title), h('span', { class: 'sub' }, 'loading')), h('div', { class: 'skel' })));
    const run = () => Promise.resolve().then(make).catch((e) => { console.error(e); return null; }).then((node) => {
      delete w.dataset.pending;
      document.querySelectorAll(`.toc a[data-for="${id}"]`).forEach((a) => (node ? a.classList.remove('wait') : a.remove()));
      if (node) w.replaceChildren(node); else { w.dataset.dropped = 'yes'; w.remove(); }      // dropped before the page was put up: rail() takes it out
      if (changed) changed();
      if (near) rehold(); else settle();
    });
    if (near && 'IntersectionObserver' in window) { const io = new IntersectionObserver((es) => { if (es.some((e) => e.isIntersecting)) { io.disconnect(); run(); } }, { rootMargin: '500px 0px' }); io.observe(w); }
    else { if (!near) open++; run(); }
    return w;
  }
  /* something else the page waits for (the tiles of the summary) */
  const wait = (promise) => { open++; promise.then(settle, settle); };
  return { slot, wait, onchange: (f) => (changed = f) };
}

/* ---------- small components ---------- */
function niceTicks(min, max, n = 4) {
  const span = max - min; if (!(span > 0)) return [min];
  const raw = span / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((st) => span / st <= n + 0.5) || raw;
  const out = [];
  for (let v = Math.ceil(min / step - 1e-9) * step; v <= max + 1e-9; v += step) out.push(Math.abs(v) < 1e-12 ? 0 : +v.toFixed(6));
  return out;
}
/* rows: [{group, color}] or [{label, sub, value, lo, hi, q1, q3, kind:'bar'|'dot'|'box', color, shape, text, ref, tip, href}] */
/* fold (a share, 0 = off): a group in which no row reaches that share of the chart's largest value is drawn as one line that opens.
   A group with a row that has no value is never folded: "not measured" must stay in view. The table under the chart always holds every row. */
function rowsChart(rows, { min = 0, max = 1, zero = false, unit = '', digits = 2, table = true, tick = String, fold = 0, long = 58 } = {}) {      // long: letters after which a name takes two lines instead of being cut
  const X = (v) => Math.max(0, Math.min(100, ((v - min) / (max - min)) * 100));
  const el = h('div', { class: 'rows' + (zero ? ' zeroed' : '') });
  const tb = [], groups = [];
  let cur = null;
  for (const r of rows) {
    if (r.group !== undefined) { cur = { head: h('div', { class: 'grp' }, r.color ? h('span', { class: 'sw', style: `background:${r.color}` }) : null, r.group), cells: [], n: 0, reach: 0, whole: true };
      groups.push(cur); el.append(cur.head); continue; }
    const tr = h('div', { class: 'track' });
    if (zero) tr.append(h('span', { class: 'zero', style: `left:${X(0)}%` }));
    if (isFinite(r.ref)) tr.append(h('span', { class: 'ref', style: `left:${X(r.ref)}%` }));
    const col = r.color || 'var(--bar)';
    if (isFinite(r.value)) {
      if (isFinite(r.lo) && isFinite(r.hi)) tr.append(h('span', { class: 'wh', style: `left:${X(r.lo)}%;width:${Math.max(0.3, X(r.hi) - X(r.lo))}%` }));
      if (isFinite(r.q1) && isFinite(r.q3)) tr.append(h('span', { class: 'box', style: `left:${X(r.q1)}%;width:${Math.max(0.6, X(r.q3) - X(r.q1))}%;background:${col}` }));
      if (r.kind === 'bar') {
        const a = zero ? Math.min(X(0), X(r.value)) : 0, w = zero ? Math.abs(X(r.value) - X(0)) : X(r.value);
        tr.append(h('span', { class: 'fill', style: `left:${a}%;width:${w}%;background:${col}` + (zero && r.value < 0 ? ';border-radius:4px 0 0 4px' : '') }));
      } else if (r.kind === 'box') tr.append(h('span', { class: 'med', style: `left:${X(r.value)}%` }));
      else tr.append(h('span', { class: 'dot ' + (r.shape || ''), style: `left:${X(r.value)}%;background:${col}` }));
    }
    const text = r.text ?? (isFinite(r.value) ? r.value.toFixed(digits) : '–');
    const lab = h('div', { class: 'lab' + (r.two || r.label.length + (r.sub || '').length > long ? ' two' : ''), title: r.label + (r.sub ? ' ' + r.sub : '') }, r.href ? h('a', { href: r.href }, r.label) : r.label, r.sub ? h('small', {}, ' ' + r.sub) : null);
    if (r.tip) tipOn(tr, () => r.tip);
    const val = h('div', { class: 'val' }, text);
    el.append(lab, tr, val);
    if (cur) { cur.cells.push(lab, tr, val); cur.n++; if (!isFinite(r.value)) cur.whole = false;
      cur.reach = Math.max(cur.reach, ...[r.value, r.q3, r.hi, r.lo].filter(isFinite).map(Math.abs)); }
    tb.push([r.label + (r.sub ? ' ' + r.sub : ''), text, isFinite(r.lo) ? `${r.lo.toFixed(digits)} to ${r.hi.toFixed(digits)}` : '']);
  }
  const most = Math.max(0, ...groups.map((g) => g.reach)), shut = fold && most > 0 ? groups.filter((g) => g.whole && g.n >= 3 && g.reach < fold * most) : [];
  if (shut.length && shut.length < groups.length) for (const g of shut) {
    const note = h('span', { class: 'fdn' }, `${g.n} rows, none above ${(Math.ceil(g.reach * 10 ** digits) / 10 ** digits).toFixed(digits)}`);
    const b = h('button', { class: 'fdb', type: 'button', onclick: () => set(g.cells[0].hidden) });
    const set = (open) => { g.cells.forEach((c) => (c.hidden = !open)); b.textContent = open ? 'Hide' : 'Show'; b.setAttribute('aria-expanded', String(open)); };
    g.head.append(note, b); g.head.classList.add('fd'); set(false);
  }
  const ticks = niceTicks(min, max, zero ? 3 : 4);
  el.append(h('div', { class: 'axisrow' }, h('div', {}), h('div', { class: 'axis' }, ticks.map((t) => h('span', { style: `left:${X(t)}%` }, tick(t)))), h('div', { class: 'val' }, unit)));
  if (!table) return el;
  const tbl = h('table', {}, h('tbody', {}, tb.map((r) => h('tr', {}, h('td', {}, r[0]), h('td', { class: 'n' }, r[1]), h('td', { class: 'n' }, r[2])))));
  return h('div', {}, el, h('details', { class: 'tbl' }, h('summary', {}, 'Show as table'), h('div', { class: 'scroll' }, tbl), tools((sep) => tableText(tbl, sep))));
}
const CUT = 10;
/* "5 of 6" as circles, a filled one per study that agrees; the words stay in the cell for a reader who cannot see them, for sorting and for the copy */
const dots = (n, of, text = `${n} of ${of}`) => (of > 8 ? text : [h('span', { class: 'dots', title: text, 'aria-hidden': 'true' }, Array.from({ length: of }, (_, j) => h('i', { class: j < n ? 'y' : null }))), h('span', { class: 'sr' }, text)]);
/* a column may carry bar: (row) => number, drawn beside the figure against the largest of the column, and dots: (row) => [n, of].
   facets: [[label, (row) => boolean], ...] are the ready-made choices above a table; a table of more than 50 rows can be searched (find: the words in the box, or false where the page has a filter of its own). */
function table(cols, rows, { empty = 'Nothing to show.', all = false, facets = null, find = null } = {}) {
  if (!rows.length) return h('p', { class: 'empty' }, empty);
  const tops = cols.map((c) => (c.bar ? Math.max(1e-9, ...rows.map((r) => Math.abs(c.bar(r))).filter(isFinite)) : 0));
  const cell = (c, k, r) => {
    if (c.dots) return h('td', { class: 'd' }, dots(...c.dots(r)));
    if (!c.bar) return h('td', { class: c.num ? 'n' : null }, c.get(r));
    const v = c.bar(r), w = isFinite(v) ? (Math.abs(v) / tops[k]) * 100 : 0;
    return h('td', { class: 'n b' }, h('span', { class: 'bc' }, h('span', { class: 'bt' }, w ? h('i', { style: `width:${Math.max(1, w).toFixed(1)}%;background:${c.color ? c.color(r) : 'var(--bar)'}` }) : null), h('span', { class: 'bv' }, c.get(r))));
  };
  const named = cols.some((c) => c.name);      // a table of facts has no column titles
  const tbl = h('table', { class: !named ? 'facts' : cols.length > 8 ? 'tight' : null },
    /* a long column title takes two lines, so that a column of numbers is not as wide as its title */
    !named ? null : h('thead', {}, h('tr', {}, cols.map((c) => { const long = typeof c.name === 'string' && c.name.length > 16; return h('th', { class: [c.num && !c.dots ? 'n' : '', c.dots ? 'd' : '', c.bar ? 'b' : '', long ? 'long' : ''].filter(Boolean).join(' ') || null, style: long ? `min-width:${Math.ceil(c.name.length / 2) + 2}ch` : null }, c.name); }))),
    /* a short cell stays on one line; a wide table then scrolls inside its frame, and only long text wraps */
    h('tbody', {}, rows.map((r) => h('tr', {}, cols.map((c, k) => { const td = cell(c, k, r); if (!c.num) { const n = td.textContent.length; if (n <= 16) td.classList.add('nw'); else if (n > 30) td.classList.add('wr'); } return td; })))));
  if (named && rows.length >= 3) sortable(tbl, cols);
  const foot = rows.length >= 4 ? tools((sep) => tableText(tbl, sep)) : null;
  /* a long table shows its first rows; sorting works on all of them, and so do copying and the download */
  if (!all && rows.length > CUT + 6) {
    const body = tbl.tBodies[0], label = (open) => (open ? `Show the first ${CUT} only` : `Show all ${fmt(rows.length)} rows`);
    body.classList.add('cut');
    foot.prepend(h('button', { type: 'button', class: 'mini rowsmore', 'aria-expanded': 'false', onclick: (e) => { const open = !body.classList.toggle('cut'); e.currentTarget.textContent = label(open); e.currentTarget.setAttribute('aria-expanded', String(open)); } }, label(false)));
  }
  return h('div', { class: 'tblw' }, named && find !== false && (facets || rows.length > 50) ? finder(tbl, rows, facets, find) : null, h('div', { class: 'scroll' }, tbl), foot);
}
/* the line above a long table: a box that keeps the rows holding every word typed, and choices made for the table. Copying and the download follow it. */
function finder(tbl, rows, facets, find) {
  const body = tbl.tBodies[0], trs = [...body.rows], cut = body.classList.contains('cut') || rows.length > CUT + 6, count = h('span', { class: 'fcount', role: 'status' }, '');
  let keep = null, words = [], was = null;
  const run = () => { const on = !!keep || words.length > 0; let n = 0;
    if (on && was === null) was = body.classList.contains('cut');
    trs.forEach((tr, i) => { const t = tr.textContent.toLowerCase(), ok = (!keep || keep(rows[i])) && words.every((w) => t.includes(w)); tr.classList.toggle('off', !ok); if (ok) n++; });
    if (on) body.classList.remove('cut'); else if (was !== null) { body.classList.toggle('cut', was); was = null; }
    const more = tbl.closest('.tblw').querySelector('.rowsmore'); if (more) more.hidden = on;
    none.hidden = n > 0;
    count.textContent = on ? `${fmt(n)} of ${fmt(rows.length)}` : `${fmt(rows.length)} rows`; };
  const box = h('input', { type: 'search', placeholder: find || 'Filter these rows', 'aria-label': find || 'Filter these rows', spellcheck: 'false', autocomplete: 'off', oninput: (e) => { words = e.target.value.toLowerCase().split(/\s+/).filter(Boolean); run(); } });
  const none = h('p', { class: 'empty fnone', hidden: true }, 'No row matches.');
  const seg = facets ? h('div', { class: 'facets', role: 'group', 'aria-label': 'Show' }, [['All', null], ...facets].map(([name, f], k) => h('button', { type: 'button', 'aria-pressed': String(!k), onclick: (e) => { keep = f; [...e.currentTarget.parentElement.children].forEach((b) => b.setAttribute('aria-pressed', String(b === e.currentTarget))); run(); } }, name))) : null;
  count.textContent = `${fmt(rows.length)} rows`;
  return h('div', { class: 'finder' }, seg, h('div', { class: 'fbox' }, box, count), none);
}
/* a press on a column title sorts by it: numbers from high to low first, text from A to Z; a third press gives the order of the page back.
   A cell without a number (a dash, "not measured") goes to the end either way. */
function sortable(tbl, cols) {
  const body = tbl.tBodies[0], first = [...body.rows], ths = [...tbl.tHead.rows[0].cells];
  const num = (t) => { const m = t.replace(/[\s,]/g, '').replace(/\u2212/g, '-').replace(/^[<>\u2264\u2265~+]+/, ''); const v = parseFloat(m); return /^-?\.?\d/.test(m) && isFinite(v) ? v : null; };
  ths.forEach((th, ci) => {
    th.classList.add('sortable'); th.tabIndex = 0; th.title = 'Sort by this column';
    const go = () => {
      const was = th.getAttribute('aria-sort'), dir = !was ? (cols[ci].num ? 'descending' : 'ascending') : was === (cols[ci].num ? 'descending' : 'ascending') ? (cols[ci].num ? 'ascending' : 'descending') : null;
      ths.forEach((x) => x.removeAttribute('aria-sort'));
      if (!dir) { body.append(...first); return; }
      th.setAttribute('aria-sort', dir);
      const sign = dir === 'ascending' ? 1 : -1, key = new Map(first.map((r) => { const t = (r.cells[ci] ? r.cells[ci].textContent : '').trim(); return [r, cols[ci].num ? num(t) : (t && t !== '\u2013' && t !== '-' ? t.toLowerCase() : null)]; }));
      body.append(...[...first].sort((a, b) => { const x = key.get(a), y = key.get(b); if (x === null || y === null) return (x === null) - (y === null); return sign * (typeof x === 'number' ? x - y : x.localeCompare(y, 'en', { numeric: true })); }));
    };
    th.addEventListener('click', go);
    th.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); go(); } });
  });
}
const tile = (value, label, sub) => h('div', { class: 'tile' }, h('b', {}, value), h('span', {}, label), sub ? h('i', {}, sub) : null);
/* A panel shows its figure or table. The longer explanations go behind one line, "Method and notes", so that a page reads as
   figures and not as paragraphs. A note stays in view when it is short (a caption), when it is marked keep (a caution nobody
   should miss), or when the panel holds nothing but text. */
const LONG_NOTE = 130;
function foldNotes(sec) {
  const groups = new Map();
  for (const n of sec.querySelectorAll('.note')) {
    if (n.classList.contains('keep') || n.closest('details') || n.parentElement.closest('.note') || n.textContent.length <= LONG_NOTE) continue;
    const p = n.parentElement;
    if (![...p.children].some((x) => !x.matches('.note, header, h3, details.about'))) continue;
    groups.set(p, [...(groups.get(p) || []), n]);
  }
  for (const [p, ns] of groups) p.append(h('details', { class: 'about' }, h('summary', {}, 'Method and notes'), ns));
  return sec;
}
function card(title, sub, ...body) {
  if (typeof sub === 'string' && /^[a-z]+[ ,;-]/.test(sub)) sub = cap(sub);
  const fig = body.flat(Infinity).some((x) => x instanceof Element && (x.matches(FIGS) || x.querySelector(FIGS)));
  return foldNotes(h('section', { class: 'card' }, h('header', {}, h('h2', {}, title), sub ? h('span', { class: 'sub' }, sub) : null, title ? cardTools(fig) : null), ...body));
}
/* text that is there for the reader who asks for it: one line until opened */
const more = (label, ...body) => h('details', { class: 'about' }, h('summary', {}, label), ...body);
/* a list of topics, each one line until opened: items(topic(...), topic(...)) */
const topic = (head, ...body) => { const kids = body.flat(4).filter((x) => x !== null && x !== undefined && x !== false), inline = kids.every((x) => !x.nodeType || /^(A|B|I|SPAN)$/.test(x.tagName));
  return h('details', {}, h('summary', {}, head), h('div', { class: 'topicbody' }, inline ? h('p', {}, kids) : kids)); };
const items = (...list) => h('div', { class: 'items' }, ...list);
function select(label, options, value, onchange, id) {
  const opt = (o) => { const [v, t] = Array.isArray(o) ? o : [o, o]; return h('option', { value: v, selected: String(v) === String(value) }, t); };
  const sel = h('select', { id, onchange: (e) => onchange(e.target.value) }, options.map((o) => (o && o.group ? h('optgroup', { label: o.group }, o.options.map(opt)) : opt(o))));
  return h('label', { class: 'f' }, label, sel);
}
/* an address that names nothing of its page: said so, with the list to choose from, and never answered with another entry */
const notFound = (what, arg, pick, ...extra) => [h('div', { class: 'head' }, h('h1', {}, `${what} not found`), h('p', { class: 'lede' }, `This page has no ${what.toLowerCase()} named ${arg}.`, ...extra)), h('div', { class: 'controls' }, pick)];
const CHOOSE = ['', 'Choose …'];
/* files named in a text are links to them: the plans that were logged before a test are served as they were logged */
const cited = (t) => String(t).split(/(results\/evidence\/\w+\.md)/).map((x, i) => (i % 2 ? h('a', { href: x, target: '_blank', rel: 'noopener' }, x.split('/').pop()) : x));
/* a link may carry only letters, digits and hyphens: other symbols go by their Ensembl id */
const gh = (i) => '#gene-' + (/^[A-Za-z0-9-]+$/.test(G.symbol[i]) && SYM[G.symbol[i]] === i ? G.symbol[i] : G.ensembl[i]);
/* loci without a gene name (Ensembl identifiers, LINC and LOC numbers, antisense and divergent transcripts) go to the end of a ranked list of chips */
const UNNAMED = /^(ENSG\d|LINC\d|LOC\d|MIR\d|SNOR|RNU\d|RN7S)|-AS\d+$|-DT$|-IT\d+$|-OT\d+$|\.\d+$/;
const namedFirst = (list) => [...list.filter((r) => !UNNAMED.test(G.symbol[r[0]])), ...list.filter((r) => UNNAMED.test(G.symbol[r[0]]))];
const symNum = (text) => { const k = text.indexOf(' '); return k < 0 ? text : [text.slice(0, k), ' ', h('small', {}, text.slice(k + 1))]; };
const geneLink = (i, text) => h('a', { class: 'chip', href: gh(i) }, symNum(String(text || G.symbol[i])));
/* the genes that move one way: the gene, in how many studies (n: the place of that number in a row), and its change as a bar (v: its place), and the false discovery rate (q: its place) */
const moved = (rows, dir, { v = 1, n = 0, q = 0, link = geneLink } = {}) => table([{ name: 'Gene', get: (r) => link(r[0]) }, ...(n ? [{ name: 'Studies', num: 1, get: (r) => r[n], dots: (r) => [r[n], r[n]] }] : []),
  { name: 'log2 change', num: 1, get: (r) => signed(+r[v]), bar: (r) => +r[v], color: () => (dir > 0 ? 'var(--pos)' : 'var(--neg)') }, ...(q ? [{ name: 'FDR', num: 1, get: (r) => fp(r[q]) }] : [])], rows);
/* a link to another resource: a new tab on an ordinary host, the same frame inside the claude.ai viewer */
const ext = (href, text) => h('a', { href, rel: 'noopener', target: HOSTED ? null : '_blank' }, text);
const legend = (items) => h('div', { class: 'legend' }, items.map(([cls, col, text]) => h('span', {}, h('i', { class: 'ld ' + cls, style: `background:${col}` }), text)));
const ramp = (lo, hi, cols) => h('span', { class: 'legend' }, h('span', {}, lo, h('i', { class: 'ramp', style: `background:linear-gradient(to right, ${cols.join(',')})` }), hi));

/* ---------- what a reader types ---------- */
/* One spelling for a query and for what it is compared with: no accents, the American form, a hyphen in knock-out ("Sjögren", "tet2 ko").
   The next statement is the one place of the page sources where British forms stand: a reader may type them, the site never shows them (the spelling check leaves out this statement only). */
const BRITISH = [['AEMI', 'EMI'], ['HAEM', 'HEM'], ['AGEING', 'AGING'], ['TUMOUR', 'TUMOR'], ['CENTRE', 'CENTER'], ['SMOULDER', 'SMOLDER'], ['GREY', 'GRAY'], ['LICENCE', 'LICENSE'], ['PAEDIATR', 'PEDIATR'], ['FOETAL', 'FETAL'], ['COLOUR', 'COLOR'], ['ISATION', 'IZATION']];
const plain = (t) => BRITISH.reduce((x, [a, b]) => x.split(a).join(b), String(t).normalize('NFD').replace(/[\u0300-\u036f]/g, '').toUpperCase())
  .replace(/['\u2019]S\b/g, '').replace(/\bKNOCK ?(OUT|IN|DOWN)/g, 'KNOCK-$1').replace(/\bKO\b/g, 'KNOCK-OUT').replace(/\s+/g, ' ').trim();   // "Crohn's disease" is "Crohn disease", "Hodgkin's" is "Hodgkin"
/* A disease, class, page or data set is found by the words typed, each where a word begins, in its name or in the other words it is known by
   (also: full names and abbreviations, "acute myeloid leukemia" for AML; keys: "normal" for healthy donors, an accession for a study). One letter must be a whole
   word, so "T cell" does not find "giant cell"; one word of four letters or more is also found inside a name ("blast" in erythroblast).
   The order: the name itself, another name typed in full, a name that begins with the query, a name that holds its words (the full name of an abbreviation counts as the name:
   it is marked with = in the list below), another name that holds them, the other words; within one of these, diseases and classes before pages, atlases, mouse models
   and studies, and a condition with more studies before one with fewer. */
function found(list, typed) {
  const q = plain(typed), qw = q.split(' '), re = qw.map((w) => new RegExp('(^|[^A-Z0-9])' + w.replace(/[.*+?^${}()|[\]\\]/g, '\\$&') + (w.length < 2 ? '(?![A-Z0-9])' : '')));
  const out = [];
  if (!q) return out;
  for (const e of list) {
    if (!e.lab) { e.lab = plain(e.label); const a = e.also || []; e.syn = a.map((x) => plain(x.replace(/^=/, ''))); e.names = [e.lab, ...a.filter((x) => x[0] === '=').map((x) => plain(x.slice(1)))].join(' | '); e.hay = [e.lab, ...e.syn, plain(e.keys || '')].join(' | '); }
    const all = (t) => re.every((r) => r.test(t));
    const rank = e.lab === q ? 0 : e.syn.includes(q) ? 1 : e.lab.startsWith(q) ? 2 : all(e.names) ? 3 : all([e.lab, ...e.syn].join(' | ')) ? 4 : qw.length === 1 && q.length >= 4 && e.lab.includes(q) ? 5 : all(e.hay) ? 6 : -1;
    if (rank >= 0) { e.rank = rank; e.at = e.lab.indexOf(qw[0]); out.push(e); }
  }
  return out.sort((x, y) => (x.last || 0) - (y.last || 0) || x.rank - y.rank || (x.pri || 0) - (y.pri || 0) || (y.first || 0) - (x.first || 0) || (y.size || 0) - (x.size || 0) || (x.at < 0 ? 999 : x.at) - (y.at < 0 ? 999 : y.at) || x.label.length - y.label.length);
}
/* The other names of a condition or a cell class: what a hematologist types and the atlas writes differently. Only names that mean the same thing, or of which the entry is a part
   that a reader would look for under the wider name (MPN for its three diseases, CTCL for its two). = marks the full name of an entry that the atlas abbreviates. */
const ALSO = {
  AML: '=acute myeloid leukemia|acute myelogenous leukemia', Myelofibrosis: 'MF|PMF|primary myelofibrosis|MPN|myeloproliferative neoplasm', MDS: '=myelodysplastic syndrome|myelodysplastic neoplasm|myelodysplasia',
  CMML: '=chronic myelomonocytic leukemia', 'Essential thrombocythemia': 'ET|MPN|myeloproliferative neoplasm', CML: '=chronic myeloid leukemia|chronic myelogenous leukemia', 'Mixed-phenotype acute leukemia': 'MPAL|biphenotypic leukemia',
  'Systemic mastocytosis': 'SM|mast cell disease', 'MDS/MPN': '=myelodysplastic/myeloproliferative neoplasm|overlap syndrome', 'Multiple myeloma': 'MM|plasma cell myeloma', CLL: '=chronic lymphocytic leukemia|SLL|small lymphocytic lymphoma',
  'T-ALL': 'ALL|=T-cell acute lymphoblastic leukemia|acute lymphoblastic leukemia|T lymphoblastic leukemia', 'B-ALL': 'ALL|=B-cell acute lymphoblastic leukemia|acute lymphoblastic leukemia|B lymphoblastic leukemia|BCP-ALL',
  'Large B-cell lymphoma': 'DLBCL|LBCL|diffuse large B-cell lymphoma', 'Relapsed or refractory large B-cell lymphoma': 'DLBCL|LBCL|diffuse large B-cell lymphoma', 'LBCL after CAR-T': 'DLBCL|diffuse large B-cell lymphoma|CAR T-cell therapy|chimeric antigen receptor',
  'Follicular lymphoma': 'FL', 'T-LGL leukemia': 'LGL leukemia|LGLL|=large granular lymphocytic leukemia', 'Waldenstrom macroglobulinemia': 'WM|lymphoplasmacytic lymphoma', 'Sezary syndrome': 'CTCL|cutaneous T-cell lymphoma',
  'Mycosis fungoides': 'MF|CTCL|cutaneous T-cell lymphoma', 'Classical Hodgkin lymphoma': 'cHL|HL|Hodgkin disease', 'NK/T-cell lymphoma': 'NKTCL|ENKTL|extranodal NK/T-cell lymphoma', 'T-cell prolymphocytic leukemia': 'T-PLL',
  'Chronic active Epstein-Barr virus disease': 'CAEBV|EBV', 'Mantle cell lymphoma': 'MCL', 'AL amyloidosis': 'light-chain amyloidosis|amyloid', 'Plasma cell neoplasm': 'plasma cell dyscrasia', 'Adult T-cell leukemia/lymphoma': 'ATLL|ATL|HTLV-1',
  'Marginal zone lymphoma': 'MZL', 'Burkitt lymphoma': 'BL', 'Monoclonal B-cell lymphocytosis': 'MBL', 'VEXAS syndrome': 'UBA1', MGUS: '=monoclonal gammopathy of undetermined significance|monoclonal gammopathy', 'IgM MGUS': 'monoclonal gammopathy',
  'Smoldering myeloma': 'SMM|asymptomatic myeloma', 'Clonal hematopoiesis': 'CHIP|CH|ARCH|clonal hematopoiesis of indeterminate potential', 'Unexplained cytopenia': 'CCUS|ICUS|clonal cytopenia of undetermined significance|idiopathic cytopenia',
  'Down syndrome (fetal)': 'trisomy 21', 'After allogeneic transplantation': 'HSCT|allo-HSCT|stem cell transplantation|bone marrow transplantation|transplant', 'Aplastic anemia': 'AA|SAA|bone marrow failure', 'Hemophilia B': 'factor IX deficiency|Christmas disease',
  'Paroxysmal nocturnal hemoglobinuria': 'PNH', 'Autoimmune hemolytic anemia': 'AIHA', 'Gray platelet syndrome': 'GPS|NBEAL2', 'H syndrome': 'SLC29A3', 'Beta-thalassemia major': 'beta thalassemia',
  'Immune thrombocytopenia': 'ITP|immune thrombocytopenic purpura|idiopathic thrombocytopenic purpura', 'Diamond-Blackfan anemia': 'DBA', 'GATA2 deficiency': 'MonoMAC|Emberger syndrome', 'Sickle cell disease': 'SCD|sickle cell anemia',
  'Telomere biology disorder': 'TBD|dyskeratosis congenita|short telomere syndrome', 'Fanconi anemia': 'FA', 'COVID-19': 'SARS-CoV-2|coronavirus', Sepsis: 'septic shock', 'HIV infection': 'AIDS|human immunodeficiency virus', Tuberculosis: 'TB',
  'HIV infection with tuberculosis': 'TB', 'Severe fever with thrombocytopenia syndrome': 'SFTS', 'Post-COVID-19': 'long COVID|PASC', 'Respiratory syncytial virus infection': 'RSV', Influenza: 'flu', 'Systemic lupus erythematosus': 'SLE|lupus',
  'Myasthenia gravis': 'MG', 'Type 1 diabetes': 'T1D|T1DM', 'Multiple sclerosis': 'MS', 'Sjogren syndrome': 'Sjogren disease|sicca syndrome', 'Rheumatoid arthritis': 'RA', 'Systemic juvenile idiopathic arthritis': 'sJIA|JIA|Still disease',
  'Castleman disease': 'iMCD|MCD', 'Multisystem inflammatory syndrome in children': 'MIS-C', 'Kawasaki disease': 'KD', 'Psoriatic arthritis': 'PsA', 'Juvenile dermatomyositis': 'JDM', 'Idiopathic inflammatory myopathy': 'IIM|myositis',
  'IgG4-related disease': 'IgG4-RD', 'Common variable immunodeficiency': 'CVID', 'Antiphospholipid syndrome': 'APS', 'Ankylosing spondylitis': 'AS|axial spondyloarthritis', 'Systemic sclerosis': 'SSc|scleroderma',
  'ANCA-associated vasculitis': 'AAV|granulomatosis with polyangiitis|GPA', 'Giant cell arteritis': 'GCA|temporal arteritis',
  'Crohn disease': 'Crohns disease|IBD|inflammatory bowel disease|regional enteritis', 'Ulcerative colitis': 'UC|IBD|inflammatory bowel disease', 'Chronic hepatitis B': 'HBV|CHB|hepatitis B virus',
  'Palmoplantar pustulosis': 'PPP|palmoplantar pustular psoriasis', 'IgA nephropathy': 'IgAN|Berger disease', 'Idiopathic nephrotic syndrome': 'minimal change disease|steroid-sensitive nephrotic syndrome',
  'Chronic antibody-mediated rejection of a kidney transplant': 'cAMR|ABMR|AMR|kidney transplant rejection|renal allograft rejection', 'Myocarditis after SARS-CoV-2 mRNA vaccination': 'vaccine myocarditis|vaccine-associated myocarditis',
  'Acute promyelocytic leukemia': 'APL|PML-RARA', 'Juvenile myelomonocytic leukemia': 'JMML', 'Langerhans cell histiocytosis': 'LCH', 'Polycythemia vera': 'PV|MPN|myeloproliferative neoplasm', 'Angioimmunoblastic T-cell lymphoma': 'AITL',
  'Nodal marginal zone lymphoma': 'NMZL|MZL', 'Nodular lymphocyte-predominant Hodgkin lymphoma': 'NLPHL|HL', 'Peripheral T-cell lymphoma': 'PTCL', 'Splenic marginal zone lymphoma': 'SMZL|MZL', 'Shwachman-Diamond syndrome': 'SDS',
  'Thrombotic thrombocytopenic purpura': 'TTP', Malaria: 'Plasmodium', 'Hemophagocytic lymphohistiocytosis': 'HLH', 'Hyper-IgE syndrome': 'HIES|Job syndrome', 'X-linked agammaglobulinemia': 'XLA|BTK deficiency',
  /* cell classes */
  'HSC/MPP': 'stem cell|=hematopoietic stem cell|multipotent progenitor|HSPC', LMPP: '=lymphoid-primed multipotent progenitor', 'CLP/MLP': '=common lymphoid progenitor|multi-lymphoid progenitor', GMP: '=granulocyte-monocyte progenitor',
  MEP: '=megakaryocyte-erythroid progenitor', MkP: '=megakaryocyte progenitor', 'EoBasoMast progenitor': 'eosinophil, basophil and mast cell progenitor', 'Erythroid progenitor': 'BFU-E|CFU-E|red cell progenitor',
  Erythroblast: 'normoblast|nucleated red cell|erythroid precursor', Erythrocyte: 'red cell|red blood cell|RBC', Platelet: 'thrombocyte', Promonocyte: 'monocyte precursor', 'Classical monocyte': 'CD14 monocyte',
  'Non-classical monocyte': 'CD16 monocyte|nonclassical monocyte', 'Neutrophil precursor': 'promyelocyte|myelocyte|metamyelocyte|granulocyte precursor', Neutrophil: 'granulocyte|PMN|polymorphonuclear leukocyte',
  'Baso/Eos/Mast': 'basophil|eosinophil|mast cell|granulocyte', 'pre-DC': 'dendritic cell precursor', cDC: 'DC|=conventional dendritic cell|dendritic cell', pDC: 'DC|=plasmacytoid dendritic cell|dendritic cell',
  'Pro-B': 'pro-B cell|B-cell precursor', 'Pre-B': 'pre-B cell|B-cell precursor', 'Immature B': 'immature B cell', 'Naive B': 'B cell|naive B cell|B lymphocyte', 'Memory B': 'B cell|memory B cell|B lymphocyte',
  'Germinal center B': 'germinal center B cell|GC B cell|centroblast|centrocyte', 'Plasma cell': 'plasmablast|antibody-secreting cell', ETP: '=early thymic progenitor|early T-cell precursor', 'DN thymocyte': '=double-negative thymocyte',
  'DP thymocyte': '=double-positive thymocyte', 'Post-selection thymocyte': 'single-positive thymocyte', 'CD4 naive T': 'T cell|naive CD4 T cell|CD4+ T cell|helper T cell|T lymphocyte', 'CD4 memory T': 'T cell|memory CD4 T cell|CD4+ T cell|helper T cell|T lymphocyte',
  Tfh: '=T follicular helper cell|follicular helper T cell', 'CD4 cytotoxic T': 'cytotoxic CD4 T cell', Treg: '=regulatory T cell', 'CD8 naive T': 'T cell|naive CD8 T cell|CD8+ T cell|T lymphocyte',
  'CD8 memory T': 'T cell|memory CD8 T cell|CD8+ T cell|cytotoxic T cell|T lymphocyte', MAIT: '=mucosal-associated invariant T cell', gdT: '=gamma delta T cell|gamma-delta T cell', 'NK CD56dim': 'NK cell|=natural killer cell',
  'NK CD56bright': 'NK cell|=natural killer cell', ILC: '=innate lymphoid cell', 'Mesenchymal stromal': 'MSC|mesenchymal stromal cell|mesenchymal stem cell|stroma', 'Osteo-lineage': 'osteoblast', Endothelial: 'endothelial cell|endothelium',
  'Lymphatic endothelial': 'lymphatic endothelial cell', 'Thymic epithelial': 'TEC|thymic epithelial cell', 'Smooth muscle': 'smooth muscle cell',
};
const also = (name) => (ALSO[name] ? ALSO[name].split('|') : []);

/* ---------- gene search ---------- */
/* What a search lists for what was typed, in order. One function for every search box, so that Enter opens the same thing everywhere. */
function searchHits(typed, S = G, extra = null, most = 12) {
  const q = typed.trim().toUpperCase();
  if (!q) return [];
  /* the order: a symbol typed in full, an older name typed in full (CD123, BCMA), a disease or class typed in full, symbols that begin
     with the query (short ones first: CD3 gives CD3D before CD300A), older names that begin with it, then symbols that contain it */
  const full = [], pre = [], sub = [], old = [];
  for (let i = 0; i < S.symbol.length; i++) { const u = S.symbol[i].toUpperCase(); if (u === q || S.ensembl[i] === q) full.push(i); else if (u.startsWith(q)) pre.push(i); else if (sub.length < 12 && u.includes(q)) sub.push(i); }
  pre.sort((x, y) => S.symbol[x].length - S.symbol[y].length || S.symbol[x].localeCompare(S.symbol[y], 'en', { numeric: true }));
  if (S === G && GNAME) { if (q in ALIAS) full.push(ALIAS[q]); if (q.length >= 3) for (const k in ALIAS) { if (old.length >= 4) break; if (k.startsWith(q) && !old.includes(ALIAS[k])) old.push(ALIAS[k]); } }
  const other = extra && q.length >= 2 ? found(extra, q) : [];
  /* what the query names outright (a disease or class by its name, its abbreviation or the beginning of its name) stands before the genes that merely begin with it */
  const named = other.filter((e) => e.rank === 0 || (e.rank <= 2 && !e.pri)).slice(0, 4), rest = other.filter((e) => !named.includes(e)).slice(0, 7 - named.length), room = most - named.length - rest.length;
  const symbolFirst = full.length && S.symbol[full[0]].toUpperCase() === q;
  const genes = [...new Set([...pre.slice(0, room - Math.min(old.length, 3)), ...old, ...sub])].filter((i) => !full.includes(i));
  return [...(symbolFirst ? [...full, ...named] : [...named, ...full]), ...genes.slice(0, Math.max(0, room - full.length)), ...rest];
}
/* the quiet word after a gene in the list: its Ensembl id, or the older name that was typed */
const hitNote = (x, typed, S = G) => { const q = typed.trim().toUpperCase(), a = S === G && GNAME && GNAME.alias[x] && !S.symbol[x].toUpperCase().startsWith(q) ? GNAME.alias[x].split('|').find((t) => t.toUpperCase().startsWith(q)) : null; return a ? 'also ' + a : S.ensembl[x]; };
function geneSearch(onpick, placeholder = 'Search a gene, e.g. MPO, CD34, FLT3', S = G, extra = null, id = 'gene-search', peek = null) {
  const box = h('div', { class: 'sugg', hidden: true });
  const input = h('input', { type: 'search', id, placeholder, autocomplete: 'off', 'aria-label': extra ? 'Gene, disease or cell class' : 'Gene symbol', spellcheck: 'false' });
  let cur = -1, hits = [];
  const pick = (x) => { box.hidden = true; input.value = ''; if (typeof x === 'number') onpick(x); else location.hash = x.href; };
  /* the first page lights the cells of the gene at the top of the list, or of the one pointed at, while the reader is still typing */
  let wait = 0; const show = (x) => { if (!peek) return; clearTimeout(wait); wait = setTimeout(() => peek(typeof x === 'number' ? x : null), 140); };
  function update() {
    const q = input.value.trim().toUpperCase(); cur = -1;
    if (!q) { box.hidden = true; show(null); return; }
    hits = searchHits(input.value, S, extra);
    box.replaceChildren(...(hits.length ? hits.map((x) => h('button', { type: 'button', onclick: () => pick(x), onpointerenter: () => show(x) }, typeof x === 'number' ? [S.symbol[x], h('small', {}, hitNote(x, input.value, S))] : [x.label, h('small', {}, x.kind)])) : [h('p', { class: 'empty', style: 'padding:6px 10px' }, extra ? 'Nothing with that name.' : 'No gene with that name.')]));
    box.hidden = false; show(hits[0]);
  }
  input.addEventListener('input', update);
  input.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') { e.preventDefault(); cur = Math.max(0, Math.min(hits.length - 1, cur + (e.key === 'ArrowDown' ? 1 : -1))); [...box.children].forEach((b, i) => b.classList.toggle('on', i === cur)); show(hits[cur]); }
    else if (e.key === 'Enter' && hits.length) pick(hits[Math.max(0, cur)]);
    else if (e.key === 'Escape') box.hidden = true;
  });
  input.addEventListener('blur', () => setTimeout(() => (box.hidden = true), 150));
  return h('div', { class: 'search' }, input, box);
}
/* everything else that has a page of its own: found by the search box of the first page */
const entities = () => { const layer = (id) => M.layers && M.layers[id]; return [
  ...M.diseases.map((d) => ({ label: d.disease, kind: 'disease', href: '#disease-' + slug(d.disease), also: also(d.disease), size: d.studies * 1000 + d.donors })), ...M.classes.map((c) => ({ label: c.name, kind: 'cell class', href: '#cells-' + slug(c.name), also: also(c.name) })),
  ...((M.layers.arrays && M.layers.arrays.new) || []).map((x) => ({ label: x, kind: 'disease, bulk cohorts', href: '#cohorts-' + slug(x), also: also(x) })),
  /* the normal data: the page of all healthy donors, one entry per tissue and per atlas, and the further healthy data by name; a study is found by its name or its accession */
  { label: 'Healthy donors', kind: 'normal data sets, papers and deposits', href: '#healthy', pri: 1, first: 1, also: ['=normal donors', '=control donors', 'normal data sets', 'controls'], keys: 'reference atlas atlases source paper publication dataset' },
  ...M.tissues.map((t) => ({ label: `Healthy ${t.tissue}`, kind: 'normal data sets', href: '#healthy-' + slug(t.tissue), pri: 1, also: [t.tissue, `normal ${t.tissue}`], keys: `control ${t.tissue} reference ${t.tissue}` })),
  ...M.sources.map((x) => ({ label: atlasName(x), kind: 'healthy atlas', href: '#healthy-' + slug(atlasName(x)), pri: 2, more: [`${count(x.donors, 'donor')}, ${fmt(x.cells)} cells, ${x.tissue}`, x.pub], keys: `${x.collection} ${x.title} ${x.pub || ''} ${x.key}` })),
  ...(M.healthy_other || []).map((x) => ({ label: `${x.name}: ${/^[A-Z][a-z]/.test(x.layer) ? x.layer.charAt(0).toLowerCase() + x.layer.slice(1) : x.layer}`, kind: 'healthy data set', href: '#healthy--Further-healthy-data', pri: 2, keys: `${x.what} ${x.pub || ''} normal healthy` })),
  ...(M.mouse ? [{ label: 'Healthy mice: sorted populations and single cells', kind: 'mouse data sets', href: '#studies--Mouse', pri: 2, keys: 'Haemopedia ImmGen Immunological Genome Project Tabula Muris Senis Mouse Genome Informatics MGI wild-type normal mouse murine' }] : []),
  /* a mouse model is found by its name (the gene, the treatment), its GEO accession or the first author of its publication */
  ...((M.mouse && M.mouse.models && M.mouse.models.list) || []).map(([series, model, pub, what]) => ({ label: model, kind: `mouse model · ${series}`, href: '#models-' + slug(series + '|' + model), pri: 3, more: [what, pub], keys: `${series} ${pub} mouse mice murine ${what || ''}` })),
  ...M.studies.map((x) => ({ label: studyName(x.id), kind: x.diseases ? 'study' : 'study, healthy donors', last: 1, pri: 4, more: [`${x.diseases ? count(x.donors, 'patient') + ', ' : ''}${count(x.controls, 'control donor')}, ${fmt(x.cells)} cells, ${x.tissues}`, x.pub], href: x.diseases ? `#disease-${slug(x.diseases.split('; ')[0])}--Studies` : '#healthy--Control-donors-of-the-disease-studies',
    keys: `${x.id} ${(/^(?:GEO|ArrayExpress|Zenodo) (\S+?):/.exec(x.collection || '') || [])[1] || ''} ${x.pub || ''}` })),
  /* the pages, each under the words a reader would look for it by */
  ...[['Gene sets: score your own list', '#signature', 'signature gene list enrichment'], ['Target finder', '#targets', 'drug target surface antigen CAR'], ['Compare two groups', '#compare'], ['Match your own profile', '#match', 'annotate cluster label'], ['Tools', '#tools'],
    ['Mouse disease models', '#models', 'mice murine knock-out mutant'], ['Mouse genes', '#mouse', 'mice murine ortholog'], ['Surface protein, CITE-seq', '#protein', 'antibody ADT'], ['Rankings: survival and dependency', '#lists', 'prognosis hazard CRISPR DepMap'],
    ['Benchmark: how the labels were tested', '#benchmark', 'accuracy validation test'], ['Data sources', '#studies', 'studies datasets data sets cohorts'], ['Downloads: the numbered release', '#studies--Downloads', 'download release tables archive zip model mapper checksum'],
    ['Terms of use and licenses', '#studies--Terms-of-use', 'license CC BY copyright'], ['About and method', '#about', 'methods how it was done'], ['How to cite', '#about--Citation-and-contact', 'cite citation reference'],
    ['Contact', '#about--Citation-and-contact', 'author developer feedback'], ['Help: how to use the atlas', '#help', 'guide tutorial manual how to'], ['Cell classes', '#cells', 'cell types populations'], ['Disease atlas', '#disease', 'diseases conditions'],
    ['Cell explorer', '#explore', 'UMAP map cloud 3D'],
    ...(layer('arrays') ? [['Bulk cohorts with controls', '#cohorts', 'microarray RNA-seq series patients']] : []), ...(layer('clones') ? [['Clonal cells', '#clones', 'clone clonal B-cell receptor malignant']] : []),
    ...(layer('eqtl') ? [['Expression QTL and GWAS', '#eqtl', 'eQTL variant genetics trait association']] : []), ...(layer('evidence') ? [['Replicated findings', '#evidence', 'replication evidence reproducible'], ['One file per gene, for AI and scripts', '#evidence--For-AI-and-scripts', 'API JSON llms script programmatic']] : []),
    ...(layer('knockouts') ? [['Knock-out mice, sorted cells', '#knockouts', 'mouse Stag2']] : []), ...(layer('marrow') ? [['Marrow states', '#marrow', 'bone marrow differentiation stages']] : []), ...(layer('neutrophils') ? [['Neutrophils', '#neutrophils', 'granulocytes']] : []),
    ...(layer('pathways') ? [['Pathways', '#pathways', 'pathway gene sets Hallmark Reactome enrichment']] : []), ...(layer('variation') ? [['Age and sex in healthy donors', '#variation', 'aging sex differences']] : []),
    ...(layer('ranges') ? [['Healthy range', '#ranges', 'healthy cohorts normal range reference interval normal values variation between people controls children infants marrow']] : []),
  ].map(([label, href, keys]) => ({ label, kind: 'page', href, keys, pri: 1 })),
  ...(layer('ranges') ? layer('ranges').cohorts.filter((c) => c.shown).map((c) => ({ label: c.name, kind: 'healthy cohort', href: '#ranges', pri: 2, more: [`${count(c.people, 'person', 'people')}, ${fmt(c.cells)} cells, ${c.tissue}`, c.pub || c.doi], also: /^GEO /.test(c.deposit) ? [c.deposit.slice(4)] : [], keys: `healthy normal control cohort ${c.tissue} ${c.who} ${c.assay} ${c.deposit} ${c.doi} ${c.pub || ''}` })) : [])]; };
const EXAMPLES = ['MPO', 'CD34', 'GATA1', 'CD19', 'FLT3', 'SPINK2', 'HBB', 'CD3E', 'TNFRSF17', 'BCL2'];
const examples = () => h('div', { class: 'chips' }, EXAMPLES.filter((g) => g in SYM).map((g) => geneLink(SYM[g])));

/* ====================================================================== TREE AND MAP */
/* The conventional scheme of blood-cell differentiation: a drawing aid that puts the classes where a hematologist expects them.
   It is not inferred from the data, and several branches are simplified (dendritic cells, macrophages and innate lymphocytes have more than one origin). */
const TREE = { 'HSC/MPP': ['LMPP', 'GMP', 'EoBasoMast progenitor', 'MEP'], LMPP: ['CLP/MLP', 'pre-DC', 'pDC'], 'CLP/MLP': ['Pro-B', 'ETP', 'NK CD56bright', 'ILC'],
  'Pro-B': ['Pre-B'], 'Pre-B': ['Immature B'], 'Immature B': ['Naive B'], 'Naive B': ['Germinal center B'], 'Germinal center B': ['Memory B', 'Plasma cell'],
  ETP: ['DN thymocyte'], 'DN thymocyte': ['DP thymocyte', 'gdT'], 'DP thymocyte': ['Post-selection thymocyte'], 'Post-selection thymocyte': ['CD4 naive T', 'Treg', 'CD8 naive T', 'MAIT'],
  'CD4 naive T': ['CD4 memory T', 'Tfh', 'CD4 cytotoxic T'], 'CD8 naive T': ['CD8 memory T'], 'NK CD56bright': ['NK CD56dim'], 'pre-DC': ['cDC'],
  GMP: ['Promonocyte', 'Neutrophil precursor'], Promonocyte: ['Classical monocyte'], 'Classical monocyte': ['Non-classical monocyte', 'Macrophage'], 'Neutrophil precursor': ['Neutrophil'],
  'EoBasoMast progenitor': ['Baso/Eos/Mast'], MEP: ['Erythroid progenitor', 'MkP'], 'Erythroid progenitor': ['Erythroblast'], Erythroblast: ['Erythrocyte'], MkP: ['Megakaryocyte'], Megakaryocyte: ['Platelet'] };
let TREEPOS = null;
/* a long name is written in two lines, broken at its last space */
const nameLines = (c, loose) => ((loose || c.length > 21) && c.includes(' ') ? [c.slice(0, c.lastIndexOf(' ')), c.slice(c.lastIndexOf(' ') + 1)] : [c]);
function treeLayout() {
  if (TREEPOS) return TREEPOS;
  const DX = 122, DY = 38, X0 = 34, Y0 = 34, pos = {}, edges = [], order = [], last = {};
  /* the name of a class with descendants stands above its circle: room from the circle above it, the largest with its rim, to that name */
  const room = (name) => 48 + 15 * (nameLines(name).length - 1);
  let row = Y0, depthMax = 0;
  const walk = (name, depth) => {
    const kids = (TREE[name] || []).filter((k) => CLS.includes(k)), from = order.length;
    depthMax = Math.max(depthMax, depth);
    let y = row;
    if (!kids.length) row += DY;
    else { kids.forEach((k) => { walk(k, depth + 1); edges.push([name, k]); }); y = (pos[kids[0]].y + pos[kids[kids.length - 1]].y) / 2; }
    pos[name] = { x: X0 + depth * DX, y, leaf: !kids.length };
    order.push(name);
    const short = kids.length && last[depth] ? room(name) - (y - pos[last[depth]].y) : 0;
    if (short > 0) { order.slice(from).forEach((k) => (pos[k].y += short)); row += short; }       /* the whole branch moves down */
    last[depth] = name;
  };
  walk('HSC/MPP', 0);
  const rest = CLS.filter((c) => !(c in pos));                      // stroma and anything the scheme does not place: one row below
  const yb = row + 44, step = Math.min(160, (X0 + depthMax * DX + 110) / Math.max(1, rest.length));
  rest.forEach((c, k) => (pos[c] = { x: X0 + k * step, y: yb, leaf: true, loose: true }));
  TREEPOS = { pos, edges, w: X0 + depthMax * DX + 150, h: yb + 24, rest, yb };
  return TREEPOS;
}
/* value(ci) -> {v: 0..1 for the color, r: 0..1 for the size, tip: [title, lines]} */
function treeChart(value, { highlight = null } = {}) {
  const T = treeLayout(), g = [];
  for (const [a, b] of T.edges) { const p = T.pos[a], q = T.pos[b], mx = (p.x + q.x) / 2;
    g.push(s('path', { d: `M${p.x},${p.y} C${mx},${p.y} ${mx},${q.y} ${q.x},${q.y}`, fill: 'none', stroke: classCol(b), 'stroke-width': 2, 'stroke-opacity': 0.42 })); }
  if (T.rest.length) g.push(s('text', { x: 14, y: T.yb - 24, style: 'font-size:13px;font-weight:600;fill:var(--ink)' }, 'Stroma and other non-hematopoietic classes'));
  const rims = [], nodes = [];
  CLS.forEach((c, ci) => {
    const p = T.pos[c], d = value(ci), rr = Number(d.r), r = 5.5 + 7.5 * Math.sqrt(isFinite(rr) ? Math.max(0, Math.min(1, rr)) : 0);   /* no value: the smallest circle, drawn in the color for 'no value' */
    const dim = highlight && highlight !== c, on = highlight === c;
    const two = nameLines(c, p.loose);
    const at = p.leaf ? { x: p.x + r + 7, y: p.y + (two.length > 1 ? -3 : 4.5), 'text-anchor': 'start' } : { x: p.x, y: p.y - 18 - 15 * (two.length - 1), 'text-anchor': 'middle' };
    const look = `font-size:12.5px;${on ? 'font-weight:600' : ''}`, words = () => two.map((w, j) => s('tspan', { x: at.x, dy: j ? 15 : 0 }, w));
    const node = s('a', { href: '#cells-' + slug(c), 'aria-label': c },
      s('circle', { cx: p.x, cy: p.y, r: r + 3, fill: 'var(--surface)' }),
      s('circle', { cx: p.x, cy: p.y, r, fill: isFinite(d.v) ? seqCol(d.v) : 'var(--sunk)', stroke: on ? 'var(--accent)' : classCol(c), 'stroke-width': on ? 3 : 1.5, opacity: dim ? 0.55 : 1 }),
      s('text', { ...at, style: look + `;fill:var(--${on ? 'accent' : 'ink'})` }, words()));
    rims.push(s('text', { ...at, 'aria-hidden': 'true', style: look + ';fill:var(--surface);stroke:var(--surface);stroke-width:5;stroke-linejoin:round' }, words()));
    tipOn(node, () => d.tip);
    nodes.push(node);
  });
  g.push(...rims, ...nodes);      /* a rim of the page's color under every name, so that a line does not run through the letters */
  /* drawn to the width of its panel, down to a width at which the names can still be read; below that it scrolls */
  return h('div', { class: 'scroll' }, s('svg', { viewBox: `0 0 ${T.w} ${T.h}`, role: 'group', 'aria-label': 'Cell classes arranged by the conventional differentiation scheme', style: `display:block;width:100%;min-width:900px;max-width:${T.w}px;height:auto` }, g));
}
/* the same scheme as a small picture: lineages in their colors, no names */
function treePicture() {
  const T = treeLayout(), pts = CLS.filter((c) => !T.pos[c].loose).map((c) => T.pos[c]), w = Math.max(...pts.map((p) => p.x)), hh = Math.max(...pts.map((p) => p.y)), W = 400, H = 176, m = 8;
  const at = (p) => [m + ((p.x - 34) / (w - 34)) * (W - 2 * m), m + ((p.y - 34) / (hh - 34)) * (H - 2 * m)];
  return s('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'The differentiation scheme of blood, one color per lineage', style: 'display:block;width:100%;height:100%' },
    T.edges.map(([a, b]) => { const [x1, y1] = at(T.pos[a]), [x2, y2] = at(T.pos[b]), mx = (x1 + x2) / 2; return s('path', { d: `M${x1},${y1} C${mx},${y1} ${mx},${y2} ${x2},${y2}`, fill: 'none', stroke: classCol(b), 'stroke-width': 1.6, 'stroke-opacity': 0.6 }); }),
    CLS.filter((c) => !T.pos[c].loose).map((c) => { const [x, y] = at(T.pos[c]); return s('circle', { cx: x, cy: y, r: 4, fill: classCol(c) }); }));
}
function pTree(gi, R) {
  const max = Math.max(1, ...CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0));
  const chart = treeChart((ci) => { const c = M.classes[ci], v = dq(R[(gi * NC + ci) * 2], 0, M.ref_max), fr = dq(R[(gi * NC + ci) * 2 + 1], 0, 1);
    return { v: v / max, r: fr, tip: [`${c.name}: ${isFinite(v) ? f2(v) : 'no value'}`, [isFinite(fr) ? `${pct(fr, 1)} of cells express it` : 'too few cells of this class come from a source file that holds the gene', `${c.lineage}; ${fmt(c.cells)} cells, ${c.donors} donors`]] }; });
  return card('Along the differentiation scheme', 'healthy reference; color = mean log1p(CP10k), size = share of cells expressing',
    h('div', { class: 'legend' }, ramp('0', f2(max, 1), [0, 0.25, 0.5, 0.75, 1].map(seqCol)), h('span', {}, s('svg', { width: 46, height: 16 }, s('circle', { cx: 6, cy: 8, r: 5, fill: 'none', stroke: 'var(--ink3)' }), s('circle', { cx: 30, cy: 8, r: 8, fill: 'none', stroke: 'var(--ink3)' })), 'few to all cells express it')),
    chart,
    h('p', { class: 'note' }, 'The scheme is the conventional one and serves as a drawing aid: it is not inferred from these data, and dendritic cells, macrophages and innate lymphocytes have more than one origin. The numbers are the same as in the chart below.'));
}
/* ---------- map of the healthy reference ---------- */
let UM = null;
async function umapData() {
  if (!M.umap) return null;
  return (UM ??= (async () => { const b = await bin('umap'), n = M.umap.cells; return { n, x: new Uint16Array(b, 0, n), y: new Uint16Array(b, 2 * n, n), c: new Uint8Array(b, 4 * n, n), t: new Uint8Array(b, 5 * n, n), m: M.umap.micro ? new Uint16Array(b, 6 * n, n) : null }; })());
}
/* color(ci) -> css color or null (drawn gray, underneath) */
function umapChart(U, color, { width = 560, labels = true, ink = null, halo = null, other = null, dim = 0.25, lit = 0.75, size = 1.7, tell = null, sharp = 1 } = {}) {
  const W = width, H = Math.round(W * M.umap.aspect), pad = 10, dpr = Math.max(sharp, Math.min(2, devicePixelRatio || 1));
  const cv = h('canvas', { width: W * dpr, height: H * dpr, style: `width:100%;max-width:${W}px;aspect-ratio:${W}/${H};display:block`, role: 'img', 'aria-label': 'Two-dimensional map of the healthy reference' });
  const ctx = cv.getContext('2d'); ctx.scale(dpr, dpr);
  const X = (i) => pad + (U.x[i] / 65535) * (W - 2 * pad), Y = (i) => H - pad - (U.y[i] / 65535) * (H - 2 * pad);
  const cols = CLS.map((_, ci) => color(ci)), gray = other || cssv('other');
  const resolve = (c) => { const m = /^var\(--([a-z0-9]+)\)$/.exec(c); return m ? cssv(m[1]) : c; };
  for (const pass of [0, 1]) {
    for (let i = 0; i < U.n; i++) { const c = cols[U.c[i]]; if ((c === null) !== (pass === 0)) continue;
      ctx.globalAlpha = c === null ? dim : lit; ctx.fillStyle = c === null ? gray : resolve(c); ctx.fillRect(X(i) - size / 2, Y(i) - size / 2, size, size); }
  }
  ctx.globalAlpha = 1;
  if (labels) {       // one name per lineage, in the clearest place next to where its cells are densest
    const fs = Math.max(13, Math.round(W / 42)), B = 5, nx = Math.ceil(W / B), ny = Math.ceil(H / B), per = {};
    ctx.font = `600 ${fs}px Inter, "Segoe UI", sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.lineWidth = 4; ctx.lineJoin = 'round'; ctx.strokeStyle = halo || cssv('surface'); ctx.fillStyle = ink || cssv('ink');
    const lin = CLS.map((c) => classLin(c)), dens = new Uint16Array(nx * ny);
    for (let i = 0; i < U.n; i++) { if (cols[U.c[i]] === null) continue; const bx = Math.min(nx - 1, X(i) / B | 0), by = Math.min(ny - 1, Y(i) / B | 0), k = by * nx + bx; dens[k]++; (per[lin[U.c[i]]] ??= new Uint16Array(nx * ny))[k]++; }
    const table = (src) => { const T = new Float32Array((nx + 1) * (ny + 1)); for (let y = 0; y < ny; y++) for (let x = 0; x < nx; x++) T[(y + 1) * (nx + 1) + x + 1] = Math.min(4, src[y * nx + x]) + T[y * (nx + 1) + x + 1] + T[(y + 1) * (nx + 1) + x] - T[y * (nx + 1) + x]; return T; };
    const sum = (T, x0, y0, x1, y1) => { const a = Math.max(0, x0 / B | 0), b = Math.max(0, y0 / B | 0), c = Math.min(nx, Math.ceil(x1 / B)), d = Math.min(ny, Math.ceil(y1 / B)); return T[d * (nx + 1) + c] - T[b * (nx + 1) + c] - T[d * (nx + 1) + a] + T[b * (nx + 1) + a]; };
    const all = table(dens), G2 = W / 30;
    const put = [], order = M.lineages.map((l) => l.name).filter((l) => per[l] && per[l].reduce((a, v) => a + v, 0) >= 90);
    for (const name of order) {
      const p = per[name], own = table(p), blur = (x, y) => { let v = 0; for (let j = -4; j <= 4; j++) for (let i = -4; i <= 4; i++) if (x + i >= 0 && x + i < nx && y + j >= 0 && y + j < ny) v += Math.min(4, p[(y + j) * nx + x + i]); return v; };
      let ax = 0, ay = 0, top = -1; for (let y = 0; y < ny; y += 2) for (let x = 0; x < nx; x += 2) { const v = blur(x, y); if (v > top) { top = v; ax = x * B; ay = y * B; } }
      const w = ctx.measureText(name).width / 2 + 5, hh = fs / 2 + 4; let best = null;
      for (let y = hh; y < H - hh; y += B) for (let x = w; x < W - w; x += B) {
        if (put.some((q) => Math.abs(q.x - x) < q.w + w && Math.abs(q.y - y) < q.h + hh)) continue;
        const dx = Math.max(0, Math.abs(x - ax) - w), dy = Math.max(0, Math.abs(y - ay) - hh), near = sum(own, x - w - G2, y - hh - G2, x + w + G2, y + hh + G2), other = sum(all, x - w - G2, y - hh - G2, x + w + G2, y + hh + G2) - near;
        if (near < 10) continue;
        const cost = sum(all, x - w, y - hh, x + w, y + hh) * 6 + Math.hypot(dx, dy) * 1.2 + (other / (near + other)) * 140;
        if (!best || cost < best.cost) best = { x, y, w, h: hh, cost };
      }
      if (best) { put.push(best); ctx.strokeText(name, best.x, best.y); ctx.fillText(name, best.x, best.y); }
    }
    ctx.textBaseline = 'alphabetic';
  }
  const near = (e) => { const r = cv.getBoundingClientRect(), mx = ((e.clientX - r.left) / r.width) * W, my = ((e.clientY - r.top) / r.height) * H; let best = -1, bd = 64;
    for (let i = 0; i < U.n; i++) { const dx = X(i) - mx, dy = Y(i) - my, d = dx * dx + dy * dy; if (d < bd) { bd = d; best = i; } } return best; };
  cv.addEventListener('pointermove', (e) => { const i = near(e); if (i < 0) { hideTip(); cv.style.cursor = ''; return; } cv.style.cursor = 'pointer'; showTip(e, CLS[U.c[i]], [classLin(CLS[U.c[i]]), ...(tell ? tell(U.c[i]) : [M.umap.tissues[U.t[i]]])]); });
  cv.addEventListener('pointerleave', hideTip);
  cv.addEventListener('click', (e) => { const i = near(e); if (i >= 0) location.hash = '#cells-' + slug(CLS[U.c[i]]); });
  return cv;
}
/* ---------- the plate: a page opens on a dark band that holds its name, its figures and one picture drawn from its data ---------- */
const PLATE = { labels: false, other: '#8d80b0', dim: 0.16, lit: 0.8, size: 1.5, sharp: 2, ink: '#ffffff', halo: '#1d1236' };
/* the reference as the picture of a plate, colored by color(class): the cloud (stage.js), or the flat map where the browser has no WebGL2 */
const asRGB = (c) => (c[0] === '#' ? hex(c) : c.match(/\d+/g).slice(0, 3).map(Number));
/* from the picture of a page into the explorer, with the same cells lit */
const exploreLink = (what) => h('a', { class: 'exopen', href: '#explore' + (what ? '-' + what : ''), title: 'Open these cells in the explorer' }, 'Explore');
const flatMap = (box, color, opt = {}) => umapData().then((U) => U && box.append(h('div', { class: 'pmap' }, umapChart(U, color, { width: 420, ...PLATE, ...opt })))).catch((e) => console.error(e));
function plateMap(color, opt = {}, ...under) {
  const box = h('div', { class: 'cloudbox' }, opt.explore ? exploreLink(opt.explore) : null);
  cloudPlate(box, (E) => ({ look: classLook(E, (ci) => { const c = color(ci); return c === null ? [[92, 78, 138], 0.2] : [asRGB(c), opt.lit ?? 0.8]; }) }), { tell: opt.tell,
    flat: () => flatMap(box, color, opt) });
  return h('div', { class: 'platepic' }, box, ...under);
}
/* a gene on the cloud: first by class, from the table the page already has, then by small neighborhood when that file is in */
function geneCloud(gi, R) {
  const box = h('div', { class: 'cloudbox' });
  const v = CLS.map((_, c) => { const x = R[(gi * NC + c) * 2]; return x === 255 ? 0 : x; }), top = Math.max(...v, 4);
  return cloudPlate(box, (E) => { const own = E.C.rows.get(gi), look = geneLook(E, gi, own || null, R);
    return { look, better: (show) => { if (!own && M.umap.micro) microRow(gi).then((row) => row && show(geneLook(E, gi, row, R))).catch((e) => console.error(e)); } }; },
  { tell: (ci) => { const x = dq(R[(gi * NC + ci) * 2], 0, M.ref_max); return [Number.isFinite(x) ? `${G.symbol[gi]}: mean ${f2(x)}, ${pct(dq(R[(gi * NC + ci) * 2 + 1], 0, 1))} of cells` : `${G.symbol[gi]}: not measured`]; },
    flat: () => flatMap(box, (ci) => { const t = glow(v[ci], top); return t <= 0.015 ? null : `rgb(${shine(HERO_COLS[LIN[classLin(CLS[ci])]] || '#b9aed3', t)[0].join()})`; }) });
}
/* the small pictures of a glance tile: the numbers of its line, drawn; each on a scale that is the whole (all contrasts, all patients) or is written beside it */
const PIC_W = 232, PIC_H = 38, r1 = (x) => Math.round(x * 100) / 100, picBox = (says, ...kids) => s('svg', { class: 'pic', viewBox: `0 0 ${PIC_W} ${PIC_H}`, width: PIC_W, height: PIC_H, role: 'img', 'aria-label': says }, s('title', {}, says), kids);
const PIC = {
  /* one bar per item, from nothing to the highest */
  bars(v, col, says) { const mx = Math.max(...v, 1e-9), w = PIC_W / v.length; return picBox(says, v.map((x, k) => { const t = Math.max(1.5, (x / mx) * (PIC_H - 2)); return s('rect', { x: r1(k * w), y: r1(PIC_H - t), width: r1(Math.max(0.6, w - Math.min(1.4, w * 0.3))), height: r1(t), fill: col(k) }); })); },
  /* every contrast in order of its change, up to the left; the ones that pass in color */
  fall(rows, says) { const L = [...rows].sort((a, b) => b.v - a.v), mx = Math.max(1, ...L.map((r) => Math.abs(r.v))), w = PIC_W / L.length, m = PIC_H / 2;
    const bar = (r, k) => { const t = Math.max(0.5, (Math.abs(r.v) / mx) * (m - 1)); return s('rect', { x: r1(k * w), y: r1(r.v > 0 ? m - t : m), width: r1(Math.max(r.on ? 1.6 : 0.5, w)), height: r1(t), fill: !r.on ? 'var(--other)' : r.v > 0 ? 'var(--pos)' : 'var(--neg)', opacity: r.on ? null : 0.55 }); };
    return picBox(says, L.map((r, k) => (r.on ? null : bar(r, k))), L.map((r, k) => (r.on ? bar(r, k) : null))); },
  /* parts of a whole */
  split(parts, total, says) { let x = 0; const w = (n) => (n / total) * PIC_W, y = PIC_H / 2 - 5; return picBox(says, s('rect', { x: 0, y, width: PIC_W, height: 10, rx: 2, fill: 'var(--sunk)' }), parts.filter(([n]) => n > 0).map(([n, col]) => { const q = Math.max(2, w(n) - 1), r = s('rect', { x: r1(x), y, width: r1(q), height: 10, rx: Math.min(2, q / 2), fill: col }); x += q + 1; return r; })); },
  /* points on a line; ticks: [value, text] */
  line(pts, lo, hi, ticks, says) { const X = (v) => 6 + ((Math.max(lo, Math.min(hi, v)) - lo) / (hi - lo)) * (PIC_W - 12), y = 12; return picBox(says, s('line', { x1: 0, x2: PIC_W, y1: y, y2: y, stroke: 'var(--line2, var(--line))' }), ticks.map(([v, t]) => [s('line', { x1: X(v), x2: X(v), y1: y - 9, y2: y + 9, stroke: 'var(--ink3)', 'stroke-dasharray': '2 2' }), s('text', { x: X(v), y: PIC_H - 3, 'text-anchor': 'middle' }, t)]), pts.map((p) => s('circle', { cx: r1(X(p.v)), cy: y, r: p.r || 4, fill: p.fill || 'none', stroke: p.stroke || 'var(--surface)', 'stroke-width': p.fill ? 1 : 1.6 }))); },
  /* one mark each, as many as there are */
  units(groups, says) { const n = groups.reduce((a, [k]) => a + k, 0), per = 21, step = 11; let i = 0; if (n > per * 3) return null; const rows = Math.ceil(n / per), y0 = PIC_H - 5 - (rows - 1) * step; return picBox(says, groups.flatMap(([k, col, square]) => Array.from({ length: k }, () => { const x = 4.5 + (i % per) * step, y = y0 + Math.floor(i / per) * step; i++; return square ? s('rect', { x: x - 4, y: y - 4, width: 8, height: 8, rx: 1.5, fill: col }) : s('circle', { cx: x, cy: y, r: 4, fill: col }); }))); },
};
const figureRow = (...l) => h('div', { class: 'figures' }, l.filter(Boolean).map(([v, name, title]) => h('div', { class: 'fig', title: title || null }, h('b', {}, v), h('span', {}, name))));
const plate = (text, pic, index = false) => h('div', { class: 'head plate' + (pic ? '' : ' plain'), 'data-index': index || null }, h('div', { class: 'platein' }, h('div', { class: 'platetext' }, ...text), pic));
/* patients' color on the dark ground, from a few to many */
const EOSIN = ['#6b3f78', '#a83f6b', '#e24c78', '#ff7f9b', '#ffc3cf'];
const eosin = (t) => { t = Math.max(0, Math.min(1, t || 0)) * (EOSIN.length - 1); const i = Math.min(EOSIN.length - 2, Math.floor(t)); return mix(EOSIN[i], EOSIN[i + 1], t - i); };
const umapNote = () => `${fmt(M.umap.cells)} cells, at most ${fmt(M.umap.per_class)} per class so that rare classes are visible; UMAP of the model's latent space. A picture of neighborhoods: distances between islands and the sizes of islands carry no meaning.`;
/* genes with the most similar profile over the healthy classes */
function similarGenes(gi, R, n = 24) {
  const v = new Float32Array(NC), w = new Float32Array(NC);
  const load = (g, out) => { let m = 0, mx = 0; for (let c = 0; c < NC; c++) { const x = R[(g * NC + c) * 2]; out[c] = x === 255 ? 0 : x; m += out[c]; if (out[c] > mx) mx = out[c]; } m /= NC; let ss = 0; for (let c = 0; c < NC; c++) { out[c] -= m; ss += out[c] * out[c]; } return [Math.sqrt(ss), mx]; };
  const [sv, mv] = load(gi, v);
  if (!(sv > 0) || mv < 8) return [];
  const out = [];
  for (let g = 0; g < G.symbol.length; g++) { if (g === gi) continue; const [sw, mx] = load(g, w); if (!(sw > 0) || mx < 8) continue; let d = 0; for (let c = 0; c < NC; c++) d += v[c] * w[c]; out.push([g, d / (sv * sw)]); }
  return out.sort((a, b) => b[1] - a[1]).slice(0, n);
}
function pSimilar(gi, R) {
  const sim = similarGenes(gi, R);
  if (!sim.length) return null;
  return card('Genes with the same cell-type profile', `Pearson correlation over the ${NC} class means of the healthy reference`, h('div', { class: 'chips' }, sim.map(([g, r]) => geneLink(g, `${G.symbol[g]} ${r.toFixed(2)}`))),
    h('p', { class: 'note' }, 'Two genes listed together are expressed in the same cell classes. That is not co-regulation within a cell, and a gene restricted to one class matches every other gene restricted to it.'),
    h('p', {}, h('a', { href: '#signature', onclick: () => { st.sig = [G.symbol[gi], ...sim.slice(0, 14).map(([g]) => G.symbol[g])].join(' '); } }, 'Score these genes as a set')));
}

/* ====================================================================== OVERVIEW */
const listOf = (a) => (a.length < 2 ? a.join('') : a.slice(0, -1).join(', ') + ' and ' + a[a.length - 1]);
/* ====================================================================== BEFORE A PAGE IS OPENED */
/* A small picture of a thing: for the search of every page and for the card that follows the pointer. A gene is its fingerprint (one bar per healthy
   cell class, in the color of its lineage), a condition and a cell class are their figures in the atlas, anything else is what it is called. */
function miniPrint(gi, R, height = 56) {
  const lv = CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0), mx = Math.max(...lv);
  if (!(mx > 0)) return null;
  const groups = M.lineages.map((l) => [l.name, CLS.map((c, ci) => ci).filter((ci) => classLin(CLS[ci]) === l.name)]).filter(([, ix]) => ix.length);
  const rest = CLS.map((c, ci) => ci).filter((ci) => !groups.some(([, ix]) => ix.includes(ci)));
  if (rest.length) groups.push(['Other', rest]);
  return { top: lv.indexOf(mx), max: mx, bars: h('div', { class: 'mfp', style: `height:${height}px` }, groups.map(([name, ix]) => h('span', { style: `flex:${ix.length} 1 0` }, ix.map((ci) => h('i', { style: `height:${(lv[ci] > 0 ? Math.max(4, (lv[ci] / mx) * 100) : 0).toFixed(1)}%;background:${linCol(name)}` }))))) };
}
const upper1 = (t) => t.charAt(0).toUpperCase() + t.slice(1);
const pkFigs = (...l) => h('div', { class: 'pk-figs' }, l.filter(Boolean).map(([v, name]) => h('span', {}, h('b', {}, v), name)));
function preview(x, R) {
  if (typeof x === 'number') {
    const fp = R ? miniPrint(x, R) : null;
    return [h('span', { class: 'pk-kind' }, 'Human gene'), h('b', { class: 'pk-name' }, G.symbol[x]), GNAME && GNAME.name[x] ? h('p', {}, upper1(GNAME.name[x])) : null,
      !R ? h('div', { class: 'mfp wait' }) : fp ? [fp.bars, h('p', { class: 'pk-cap' }, 'Highest in ', h('b', {}, CLS[fp.top]), `, mean ${f2(fp.max)} log1p(CP10k). One bar per healthy cell class.`)] : h('p', { class: 'pk-cap' }, 'Not detected in the healthy reference.')];
  }
  const d = x.kind === 'disease' ? M.diseases.find((y) => y.disease === x.label) : null, c = x.kind === 'cell class' ? M.classes.find((y) => y.name === x.label) : null;
  if (d) return [h('span', { class: 'pk-kind' }, d.kind || 'Condition'), h('b', { class: 'pk-name' }, d.disease), also(d.disease).filter((t) => t[0] === '=').map((t) => h('p', {}, upper1(t.slice(1)))),
    pkFigs([fmt(d.studies), d.studies === 1 ? 'study' : 'studies'], [fmt(d.donors), d.donors === 1 ? 'patient' : 'patients'], [fmt(d.cells), 'cells'])];
  if (c) return [h('span', { class: 'pk-kind' }, h('i', { class: 'pk-dot', style: `background:${classCol(c.name)}` }), `Cell class, ${c.lineage}`), h('b', { class: 'pk-name' }, c.name), also(c.name).filter((t) => t[0] === '=').map((t) => h('p', {}, upper1(t.slice(1)))),
    pkFigs([fmt(c.cells), 'reference cells'], [fmt(c.donors), c.donors === 1 ? 'healthy donor' : 'healthy donors']), h('p', { class: 'pk-cap' }, 'In ' + Object.keys(c.tissues || {}).join(', ') + '.')];
  /* a page says what its menu entry says */
  const said = x.kind === 'page' ? document.querySelector(`#nav .submenu a[href="${x.href.split('--')[0]}"] small`) : null;
  return [h('span', { class: 'pk-kind' }, upper1(x.kind)), h('b', { class: 'pk-name' + (x.label.length > 28 ? ' long' : '') }, x.label), (x.more || (said ? [said.textContent + '.'] : [])).filter(Boolean).map((t) => h('p', {}, t))];
}

/* The search of every page. One field over the page: what was found on the left, in the order of searchHits(), the pointed entry on the right.
   A gene carries its fingerprint in the list, so a symbol can be told from its neighbors before anything is opened. Opened by the field of the
   header, by / and by Ctrl or Command with K; the arrows move, Enter opens, Escape closes. */
let FINDER = null;
const RECENT = [];      // what was opened from the search during this visit, newest first
function palette() {
  if (FINDER) return FINDER;
  const ENT = entities(), named = (l) => ENT.find((e) => e.label === l), START = ['MPO', 'CD34', 'GATA1'].filter((g) => g in SYM).map((g) => SYM[g]).concat(['AML', 'Multiple myeloma', 'HSC/MPP', 'Healthy donors', 'Downloads: the numbered release'].map(named).filter(Boolean));
  const input = h('input', { type: 'search', class: 'palq', placeholder: innerWidth < 600 ? 'Gene, condition, cell class, page' : 'Search genes, conditions, cell classes, mouse models, data sets and pages', autocomplete: 'off', spellcheck: 'false', role: 'combobox', 'aria-expanded': 'true', 'aria-controls': 'pal-list', 'aria-autocomplete': 'list', 'aria-label': 'Search the atlas' });
  const list = h('div', { class: 'pallist', id: 'pal-list', role: 'listbox', 'aria-label': 'Results' }), peek = h('div', { class: 'palpeek', 'aria-hidden': 'true' });
  const keys = (k, t) => h('span', {}, k.map((x) => h('kbd', {}, x)), t);
  const box = h('div', { class: 'palbox', role: 'dialog', 'aria-modal': 'true', 'aria-label': 'Search the atlas' },
    h('div', { class: 'palin' }, input, h('button', { type: 'button', class: 'palx', 'aria-label': 'Close the search', onclick: () => close() }, 'Esc')),
    h('div', { class: 'palbody' }, list, peek),
    h('div', { class: 'palfoot', 'aria-hidden': 'true' }, keys(['↑', '↓'], 'move'), keys(['↵'], 'open'), keys(['Esc'], 'close')));
  const scrim = h('div', { class: 'pal', hidden: true, onpointerdown: (e) => { if (e.target === scrim) close(); } }, box);
  document.body.append(scrim);
  let hits = [], cur = 0, back = null, R = null;
  const same = (a, b) => (typeof a === 'number' || typeof b === 'number' ? a === b : a.href === b.href && a.label === b.label);
  const dot = (x) => h('i', { class: 'pd ' + (typeof x === 'number' ? 'gene' : x.kind === 'disease' || /^disease/.test(x.kind) ? 'cond' : x.kind === 'cell class' ? 'cls' : /healthy|normal/.test(x.kind) ? 'well' : /mouse/.test(x.kind) ? 'mus' : 'page'), style: typeof x !== 'number' && x.kind === 'cell class' ? `background:${classCol(x.label)}` : null });
  const row = (x, k) => { const fp = typeof x === 'number' && R ? miniPrint(x, R, 18) : null;
    return h('button', { type: 'button', class: 'palrow', role: 'option', id: 'pal-o' + k, 'aria-selected': 'false', tabindex: '-1', onclick: () => pick(x), onpointermove: () => { if (cur !== k) mark(k); } },
      dot(x), typeof x === 'number' ? [h('b', {}, G.symbol[x]), h('small', {}, /^also /.test(hitNote(x, input.value)) ? hitNote(x, input.value) : (GNAME && GNAME.name[x]) || G.ensembl[x]), fp ? fp.bars : null] : [h('b', {}, x.label), h('small', {}, x.kind)]); };
  function mark(k, scroll) {
    cur = k; const rows = [...list.querySelectorAll('.palrow')];
    rows.forEach((b, i) => { b.classList.toggle('on', i === k); b.setAttribute('aria-selected', i === k ? 'true' : 'false'); });
    if (rows[k]) { input.setAttribute('aria-activedescendant', rows[k].id); if (scroll) rows[k].scrollIntoView({ block: 'nearest' }); } else input.removeAttribute('aria-activedescendant');
    peek.replaceChildren(...(hits[k] === undefined ? [] : preview(hits[k], R).flat(3).filter(Boolean)));
  }
  function update(keep) {
    const q = input.value.trim(), was = keep ? cur : 0;
    if (!q) { const recent = RECENT.slice(0, 5), start = START.filter((x) => !recent.some((y) => same(x, y)));
      hits = [...recent, ...start];
      list.replaceChildren(...(recent.length ? [h('p', { class: 'palhead', role: 'presentation' }, 'Opened in this visit'), ...recent.map(row)] : []), h('p', { class: 'palhead', role: 'presentation' }, 'Try'), ...start.map((x, k) => row(x, k + recent.length))); }
    else { hits = searchHits(q, G, ENT, 20);
      list.replaceChildren(...(hits.length ? hits.map(row) : [h('p', { class: 'palnone', role: 'status' }, h('b', {}, `Nothing in the atlas is called “${q}”.`), ' A gene is found by its symbol, an older name or its Ensembl id; a condition and a cell class by their names and abbreviations.')])); }
    /* a list without an entry is no list: the sentence that says so is read as a sentence */
    if (hits.length) list.setAttribute('role', 'listbox'); else list.removeAttribute('role');
    input.setAttribute('aria-expanded', hits.length ? 'true' : 'false');
    mark(Math.min(was, Math.max(0, hits.length - 1))); if (!keep) list.scrollTop = 0;
  }
  function close(stay) { if (scrim.hidden) return; scrim.hidden = true; if (!stay && back && back.isConnected && back.focus) back.focus(); back = null; }
  function pick(x) { const k = RECENT.findIndex((y) => same(x, y)); if (k >= 0) RECENT.splice(k, 1); RECENT.unshift(x); if (RECENT.length > 8) RECENT.pop();
    const to = typeof x === 'number' ? gh(x) : x.href; close(true); if (location.hash === to) $('#main').focus({ preventScroll: true }); else location.hash = to; }
  input.addEventListener('input', () => update());
  input.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') { e.preventDefault(); if (hits.length) mark((cur + (e.key === 'ArrowDown' ? 1 : hits.length - 1)) % hits.length, true); }
    else if (e.key === 'Enter') { e.preventDefault(); if (hits[cur] !== undefined) pick(hits[cur]); }
    else if (e.key === 'Escape') { e.preventDefault(); close(); }
    else if (e.key === 'Tab') e.preventDefault();
  });
  addEventListener('hashchange', () => close(true));
  return (FINDER = { open(seed = '') { if (scrim.hidden) back = document.activeElement; scrim.hidden = false; input.value = seed; update(); input.focus();
    if (!R) refData().then((x) => { R = x; if (!scrim.hidden) update(true); }).catch(() => {}); }, close });
}

/* A card for a gene, a condition or a cell class named in a table or a sentence: it appears when the pointer rests on the name and says what the
   thing is before its page is opened. Only where a pointer can rest (not on a touch screen); the card takes no focus and no click. */
function peeks() {
  if (!matchMedia('(hover: hover) and (pointer: fine)').matches) return;
  const card = h('div', { class: 'peek', 'aria-hidden': 'true', hidden: true }), main = $('#main');
  document.body.append(card);
  let timer = 0, on = null;
  const what = (a) => { const t = decodeURIComponent(a.getAttribute('href').slice(1)).split('--')[0], cut = t.indexOf('-'), name = t.slice(0, cut), arg = t.slice(cut + 1);
    /* not for the page being read, and not in the two lists whose rows already say what the card would */
    if (t === pagePath() || pagePath() === (name === 'cells' ? 'cells' : name === 'disease' ? 'disease' : '')) return null;
    if (name === 'gene') { const i = arg in SYM ? SYM[arg] : G.ensembl.indexOf(arg); return i >= 0 ? i : null; }
    if (name === 'disease') { const d = M.diseases.find((y) => slug(y.disease) === arg); return d ? { label: d.disease, kind: 'disease' } : null; }
    const c = M.classes.find((y) => slug(y.name) === arg); return c ? { label: c.name, kind: 'cell class' } : null; };
  const hide = () => { clearTimeout(timer); on = null; card.hidden = true; };
  const place = (a) => { const r = a.getBoundingClientRect(), c = card.getBoundingClientRect(); let y = r.bottom + 8; if (y + c.height > innerHeight - 8 && r.top - c.height - 8 > 0) y = r.top - c.height - 8;
    card.style.left = Math.max(8, Math.min(r.left, innerWidth - c.width - 8)) + 'px'; card.style.top = y + 'px'; };
  const show = (a) => { const x = what(a); if (x === null) return; on = a;
    const fill = (R) => { if (on !== a) return; card.replaceChildren(...preview(x, R).flat(3).filter(Boolean)); card.hidden = false; place(a); };
    if (typeof x !== 'number' || REF) fill(REF); else { fill(null); refData().then(fill).catch(() => {}); } };
  main.addEventListener('pointerover', (e) => { const a = e.target.closest ? e.target.closest('a[href^="#gene-"], a[href^="#disease-"], a[href^="#cells-"]') : null;
    if (a === on) return; hide(); if (!a || !a.textContent.trim() || a.closest('svg, .fp, .tabs, .toc, .sugg')) return; timer = setTimeout(() => show(a), 320); });
  main.addEventListener('pointerleave', hide);
  addEventListener('scroll', hide, { passive: true }); addEventListener('hashchange', hide); addEventListener('keydown', hide); addEventListener('pointerdown', hide);
}

/* A page arrives: its panels rise into place once, the bars of its tables grow from zero and the figures of its heading count up to their value.
   Nothing moves for a reader who asked for stillness, and nothing is left on the elements once it is over (the classes go, the figures read as written). */
let arriveT = 0;
function arrive(main, band, rise) {
  if (matchMedia('(prefers-reduced-motion: reduce)').matches || document.hidden) return;
  /* panels rise only where the page opens at its top: a page opened at one of its panels must not move under the reader */
  for (const el of [main, band]) { el.classList.remove('enter', 'rise'); void el.offsetWidth; el.classList.add('enter'); }
  main.classList.toggle('rise', !!rise);
  clearTimeout(arriveT); arriveT = setTimeout(() => { main.classList.remove('enter', 'rise'); band.classList.remove('enter'); }, 1200);
  for (const b of band.querySelectorAll('.tile > b, .fig > b')) { const t = b.textContent; if (!/^\d{1,3}(,\d{3})+$|^\d+$/.test(t)) continue; const to = +t.replace(/,/g, ''); if (to < 20) continue;
    const t0 = performance.now(), step = (now) => { if (!b.isConnected) return; const k = Math.min(1, (now - t0) / 800); b.textContent = k < 1 ? fmt(Math.round(to * (1 - Math.pow(1 - k, 4)))) : t; if (k < 1) requestAnimationFrame(step); };
    b.textContent = '0'; requestAnimationFrame(step); setTimeout(() => { if (b.isConnected) b.textContent = t; }, 1500); }
}

const keyHint = (box) => { box.append(h('kbd', { 'aria-hidden': 'true', title: 'Press / to search' }, '/')); return box; };
const MONTHS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December'];
const builtText = () => { const [y, m] = String(M.built || '').split('-'); return m && MONTHS[+m - 1] ? `${MONTHS[+m - 1]} ${y}` : String(M.built || ''); };
/* lineage colors on the dark band of the first page (the page palette is tuned for a light ground) */
const HERO_COLS = ['#89a3fe', '#b85e42', '#fdce7d', '#90ae2c', '#f987b4', '#7beafa', '#a454bb'];
/* ---------- the pictures of the first page, each drawn from the data of this release ---------- */
/* every condition is one circle, its area the number of studies that cover it: the thin places show as well as the thick ones */
function conditionPicture() {
  const SHORT = { 'Non-malignant blood disorder': 'Non-malignant', 'Clonal and pre-malignant': 'Pre-malignant' };
  return h('div', { class: 'kinds' }, M.disease_groups.map((k) => { const ds = M.diseases.filter((d) => d.kind === k).sort((a, b) => b.studies - a.studies); if (!ds.length) return null;
    return [h('span', {}, SHORT[k] || k), h('div', {}, ds.map((d) => { const a = h('a', { href: '#disease-' + slug(d.disease), 'aria-label': `${d.disease}, ${d.studies} ${d.studies === 1 ? 'study' : 'studies'}`, style: `width:${(6.2 * Math.sqrt(d.studies)).toFixed(1)}px` });
      tipOn(a, () => [d.disease, [`${d.studies} ${d.studies === 1 ? 'study' : 'studies'}, ${fmt(d.donors)} donors`, `${fmt(d.cells)} cells`]]); return a; }))]; }));
}
/* the context with the most findings among those confirmed in cohorts read later (else the most findings): its leading genes, study by study */
async function repeatPicture() {
  const E = M.layers.evidence, C = E.contexts.map((c, k) => ({ k, kind: c[0], condition: c[1], context: c[2], n: c[6] ? c[4] + c[5] : 0, state: c[8] })).filter((c) => c.kind === 'sc' && c.n), ok = C.filter((c) => c.state === 'confirmed');
  const c = (ok.length ? ok : C).sort((a, b) => b.n - a.n)[0]; if (!c) return null;
  const rows = ((await json(E.tops))[c.k] || { up: [] }).up.slice(0, 9), mx = Math.max(...rows.map((r) => r[3]));
  if (!rows.length) return null;
  return h('div', { class: 'reps' }, h('div', { class: 'cap' }, `${c.condition}, ${c.context.toLowerCase()}: genes raised in patients`),
    h('span', { class: 'hd' }, 'Gene'), h('span', { class: 'hd' }, 'Studies that agree'), h('span', { class: 'hd' }, 'Median change'), h('span', { class: 'hd v' }, 'log2'),
    rows.map(([gi, n, tested, eff]) => [h('a', { href: gh(gi) }, G.symbol[gi]), h('span', { class: 'cells', role: 'img', 'aria-label': `${n} of ${tested} studies` }, Array.from({ length: tested }, (_, j) => h('i', { class: j < n ? 'y' : null }))),
      h('span', { class: 'bar' }, h('i', { style: `width:${((eff / mx) * 100).toFixed(1)}%` })), h('span', { class: 'v' }, signed(eff))]));
}
/* which tab of a gene page a layer belongs to: the first page lists the layers under the same five names */
const LAYER_GROUP = { Reference: 0, Protein: 0, Proteome: 0, Marrow: 0, Variation: 0, 'Single cell': 1, 'Bulk RNA': 1, Outcome: 1, Cohorts: 1, Clones: 1, Evidence: 1, Neutrophils: 1, Pathways: 1, Chromatin: 2, Methylation: 2, Genome: 2, Genetics: 2, Mouse: 4, 'Mouse chromatin': 4, 'Mouse models': 4 };
async function vOverview() {
  const n = M.numbers, ch = M.chromatin, mo = M.mouse;
  const tis = M.tissues.map((t) => t.tissue).join(', ');
  const layers = [
    ['Reference', 'Healthy cell types', `${fmt(n.ref_cells)} cells from ${fmt(n.ref_donors)} healthy donors of ${n.ref_sources} atlases, harmonized to ${n.ref_classes} classes in ${M.tissues.length} tissues: ${tis}.`, '#cells'],
    ['Single cell', 'Disease layer', `${fmt(n.cells)} cells from ${fmt(n.donors)} donors in ${n.studies} studies and ${n.conditions} conditions (blood cancers, infection, autoimmunity), mapped to the reference without retraining.`, '#disease'],
    ['Bulk RNA', 'Patient cohorts', `${fmt(n.bulk_samples)} patients in ${n.bulk_cohorts} cohorts (AML, ALL, myeloma, lymphoma, CNL) and ${n.sorted_samples} sorted-population profiles.`, '#gene'],
    ['Outcome', 'Survival', `Cox models, with and without age, sex or stage, and Kaplan-Meier curves for every gene in ${fmt(n.survival_patients)} patients of ${n.survival_cohorts} cohorts: ${[...new Set(M.surv.map((c) => c.disease))].join(', ')}.`, '#lists'],
    ['Protein', 'Surface protein', `Antibody-derived tags on the same cells as the RNA: ${n.antibodies || 134} surface proteins per cell class in healthy marrow.`, '#protein'],
    ['Chromatin', 'Accessibility', ch ? `${fmt(ch.summary.multiome.peaks)} peaks in ${ch.summary.multiome.classes} cell classes (same-nucleus RNA and ATAC), plus ${ch.summary.sorted.groups} sorted populations including AML stem cells and blasts.` : 'Not built.', '#gene'],
    ['Function', 'Dependency and drugs', `CRISPR dependency in ${fmt(n.depmap_lines)} cell lines by blood-cancer type; expression against ex vivo response to ${n.drugs} compounds in AML.`, '#lists'],
    ['Genome', 'Mutation and karyotype', `How often each gene is mutated in ${n.mutation_cohorts} cohorts (${fmt(n.mutation_patients)} patients: AML, MDS, MPN, ALL, CLL, myeloma, lymphomas), and chromosome gains and losses by disease family.`, '#gene'],
  ];
  if (M.proteome) layers.splice(5, 0, ['Proteome', 'Protein by mass spectrometry', `Protein copies per cell in ${M.proteome.summary.sorted_populations} sorted blood cell populations, resting and activated, and protein abundance in ${M.proteome.summary.ccle_lines} cancer cell lines.`, '#gene']);
  if (M.genetics) layers.push(['Genetics', 'Human genetics', `Mendelian diseases with blood or immune phenotypes for ${fmt(M.genetics.hpo_genes)} genes, and genome-wide association signals at ${fmt(M.genetics.gwas_genes)} genes for blood-cell traits, blood diseases, immune-mediated disease and infection.`, '#gene']);
  if (mo) layers.push(['Mouse', 'Mouse hematopoiesis', `${mo.haemopedia + mo.immgen} sorted populations of two compendia, ${mo.sc_groups} single-cell populations whose labels passed a check, knock-out phenotypes of ${fmt(mo.pheno_genes)} genes, and human to mouse conservation for ${fmt(mo.cons_scored)} gene pairs.`, '#mouse']);
  for (const x of PLUG) { const o = x.overview && x.overview(); if (o) layers.push(o); }
  if (mo && mo.models) layers.push(['Mouse models', 'Mouse disease models', `${mo.models.models} mutant, aged or challenged mouse models from ${mo.models.series} single-cell series (${fmt(mo.models.cells)} cells), each against the controls of its own series: composition and gene changes per cell group.`, '#models']);
  const fig = (v, l, more) => h('div', { class: 'fig', title: more }, h('b', {}, v), h('span', {}, l));
  const has = (k) => PLUG.some((x) => x.pages && k in x.pages), links = (...l) => h('div', { class: 'golinks' }, l.filter(Boolean).map(([href, text]) => h('a', { href }, text)));
  const Ls = M.layers || {}, ev = Ls.evidence, cf = ev && ev.confirm, cl = Ls.clones && Ls.clones.contrast, cks = Object.values(Ls).flatMap((l) => l.checks || []), met = cks.filter((c) => c.passed).length;
  /* the pictures that need a file of their own arrive after the page */
  const later = (box, make) => { Promise.resolve().then(make).then((node) => { if (node) box.append(node); }).catch((e) => console.error(e)); return box; };
  const thing = (n1, title, text, ...l) => h('div', { class: 'thing' }, h('span', { class: 'n' }, n1), h('h3', {}, title), h('p', {}, text), links(...l));
  const sec = (tint, ...kids) => h('section', { class: 'sec' + (tint ? ' tint' : '') }, ...kids);
  const byGroup = GENE_TABS.map(([, name], g) => [name, layers.filter((l) => (LAYER_GROUP[l[0]] ?? 3) === g)]).filter(([, l]) => l.length);
  /* ---- the dark part: six scenes over one canvas (stage.js). The text stands by itself, and is the page where there is no canvas. */
  const lit = (gi) => { stage.peeked = gi; stage.dispatchEvent(new CustomEvent('peek', { detail: gi })); };
  const tryrow = h('div', { class: 'tryrow' }, h('span', {}, 'Try'), examples()); tryrow.querySelectorAll('a').forEach((a) => { const gi = SYM[a.textContent]; a.addEventListener('pointerenter', () => lit(gi)); a.addEventListener('pointerleave', () => lit(null)); a.addEventListener('focus', () => lit(gi)); a.addEventListener('blur', () => lit(null)); });
  const asked = h('div', { class: 'asked' }), show = ['HBB', 'CD19', 'MPO', 'CD3E', 'CD34', 'LYZ', 'VWF'].filter((g) => g in SYM), pickers = h('div', { class: 'askrow' }, show.map((g) => h('button', { type: 'button', 'aria-pressed': 'false', onclick: () => ask(g, true) }, g)));
  let turn = 0;
  const ask = async (g, by) => { if (by) turn = Infinity; const R = await refData(), gi = SYM[g], v = CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0), top = v.indexOf(Math.max(...v));
    pickers.querySelectorAll('button').forEach((b) => b.setAttribute('aria-pressed', String(b.textContent === g)));
    asked.replaceChildren(h('a', { class: 'sym', href: gh(gi) }, g), fingerprint(gi, R, { height: 84, caption: false }), h('p', {}, 'Highest in ', h('a', { href: '#cells-' + slug(CLS[top]) }, CLS[top]), '. One bar per cell class.'));
    stage.asked = gi; stage.dispatchEvent(new CustomEvent('gene', { detail: gi })); };
  const scene = (cls, ...kids) => ({ node: h('section', { class: 'scene ' + cls }, h('div', { class: 'say' }, ...kids)) });
  const total = allCells(), H = hc(), Hr = Ls.ranges, box = h('div', { class: 'stagebox' });
  const scenes = [
    { node: h('section', { class: 'scene open' }, h('div', { class: 'say' },
      h('h1', {}, 'Blood, cell by cell'),
      h('p', { class: 'lede' }, `${n.conditions} conditions and ${n.ref_classes} healthy cell classes on one tested reference. Type a gene and its cells light up.`),
      h('div', { class: 'herosearch' }, keyHint(geneSearch((i) => (location.hash = gh(i)), innerWidth < 480 ? 'Gene, disease or cell class' : 'Search a gene, a disease or a cell class', G, entities(), 'hero-search', lit))), tryrow),
      h('div', { class: 'figures' },
        fig(fmt(total), 'single cells', `${fmt(n.cells)} in the disease layer, ` + (H ? `${fmt(H.cells)} of healthy cohorts mapped in full, ` : '') + `${fmt(n.ref_cells)} in the healthy reference` + (H ? '; a cell is counted once' : '')),
        fig(fmt(allDonors()), 'donors', `${fmt(n.donors)} donors of ${n.studies} disease studies, ${fmt(n.ref_donors + (H ? H.fresh : 0))} healthy people of the reference and the healthy cohorts`),
        fig(String(n.studies), 'disease studies', `single cell; ${fmt(n.bulk_samples)} more patients in ${n.bulk_cohorts} bulk cohorts`), fig(String(n.conditions), 'conditions', M.disease_groups.map((k) => k.toLowerCase()).join(', ')),
        fig(String(n.ref_classes), 'cell classes', `${M.lineages.length} lineages, ${M.tissues.length} tissues: ${tis}`), fig(String(layers.length), 'data layers', 'on one gene page'))) },
    scene('ask', h('h2', {}, 'Ask any gene'), h('p', {}, `${fmt(n.genes)} genes. Each lights the cells that express it, and opens on ${layers.length} layers of data.`), asked, pickers, links(['#gene', 'Open a gene'], ['#explore-CD34+CD38', 'Two genes at once'], ['#lists', 'Rankings'], has('eqtl') ? ['#eqtl', 'eQTL and GWAS'] : null)),
    scene('tree', h('h2', {}, 'One stem cell, 52 classes'.replace('52', n.ref_classes)), h('p', {}, `The same cells along the scheme of blood formation. Every patient sample is read in this one vocabulary, over ${M.tissues.length} healthy tissues.`), links(['#cells', 'All classes'], ['#protein', 'Surface protein'], has('variation') ? ['#variation', 'Age and sex'] : null)),
    Hr && Hr.ages ? scene('well', h('h2', {}, h('span', { class: 'nb' }, fmt(Hr.numbers.people)), ' healthy people'),
      h('p', {}, `Every cell of ${Hr.numbers.cohorts} healthy cohorts is read the way a patient's cells are, ${(Hr.numbers.cells / 1e6).toFixed(1)} million of them. One point is one person, standing at their age: ${Hr.ages.youngest_months} months to ${Hr.ages.oldest} years.`),
      h('div', { class: 'keys' }, h('span', {}, h('i', { style: `background:${PERSON}` }), 'One draw of blood or marrow'), h('span', {}, h('i', { style: `background:${PERSON_AGAIN}` }), `Drawn three times or more: ${Hr.numbers.repeat_people} people`)),
      links(['#ranges', 'Healthy range'], ['#healthy', 'Healthy donors'])) : null,
    scene('ill', h('h2', {}, `${n.conditions} conditions`), h('p', {}, 'Each disc is a condition, its area the number of cells from its patients, its rings the lineages they belong to.'),
      h('div', { class: 'keys' }, M.lineages.map((l, k) => h('span', {}, h('i', { style: `background:${STAGE_COLS[k]}` }), l.name)), h('span', {}, h('i', { style: `background:${NOCLASS}` }), 'No class'), h('span', {}, h('i', { class: 'open', style: `border-color:${HIDDEN}` }), 'Shares not shown'), h('span', { class: 'per' })), links(['#disease', 'All conditions'], has('cohorts') ? ['#cohorts', 'Bulk cohorts'] : null)),
    ev ? scene('left', h('h2', {}, h('span', { class: 'nb' }, 'What repeats,'), ' stays'), h('p', {}, `${fmt(ev.numbers.findings)} points are left, one for every difference that two cohorts or more show and none contradicts.`),
      h('div', { class: 'keys' }, h('span', {}, h('i', { style: 'background:#ff7a96' }), 'Raised in patients'), h('span', {}, h('i', { style: 'background:#7aa2ff' }), 'Lowered')), links(['#evidence', 'All replicated findings'])) : null].filter(Boolean);
  const stage = h('div', { class: 'stage' }, h('div', { class: 'stagehold' }, box), scenes.map((x) => x.node));
  scenes[0].node.append(h('a', { class: 'exopen', href: '#explore' }, 'Open the cell explorer'));
  ask(show[0]);
  const cycle = setInterval(() => { if (!stage.isConnected) { if (stage.was) clearInterval(cycle); return; } stage.was = true; if (document.hidden || turn === Infinity || !scenes[1].node.classList.contains('here') || STILL()) return; ask(show[++turn % show.length]); }, 4200);
  requestAnimationFrame(function wait() { if (!stage.isConnected) { if (!stage.was) setTimeout(() => requestAnimationFrame(wait), 40); return; } stage.was = true; headerFollows(stage); openStage(stage, box, scenes).then(() => { if (!stage.classList.contains('flat')) return; const say = (k, ...x) => { const q = stage.querySelector('.scene.' + k + ' .say'); if (q) q.insertBefore(h('div', { class: 'instead' }, ...x), q.lastChild); }; say('tree', treePicture()); if (Hr && Hr.ages) say('well', agePicture(), h('p', {}, 'Here one bar per year of age; its height is the number of people.')); say('ill', conditionPicture(), h('p', {}, 'Here one circle per condition; its area is the number of studies.')); umapData().then((U) => U && box.append(umapChart(U, (ci) => HERO_COLS[LIN[classLin(CLS[ci])]] || '#b9aed3', { ...PLATE, width: 660, labels: true, size: 1.7 }))); }).catch((e) => console.error(e)); });
  return [
    h('div', { class: 'head hero' }, stage),
    ev ? sec(true, h('div', { class: 'twoup' },
      h('div', { class: 'say' }, h('h2', {}, 'Study by study'),
        h('p', {}, 'Every finding is shown with the studies behind it. A filled circle is a study that agrees.'),
        cf ? h('p', {}, `Looked up once more in cohorts read later, ${(cf.both || cf).confirmed ?? ''} of ${(cf.both || cf).judged ?? ''} contexts that could be judged held.`) : null,
        links(['#evidence', 'All replicated findings'], ev.api ? ['#evidence--For-AI-and-scripts', 'One plain file per gene, for AI and scripts'] : null)),
      later(h('div', {}), repeatPicture))) : null,
    sec(false, h('div', { class: 'things' },
      cl ? thing(String(cl.numbers.people), 'The clone against the same person', `Clonal cells against the normal cells of the same patient, gene by gene, in ${cl.numbers.people} people of ${cl.numbers.studies} studies.`, ['#clones', 'Clonal cells']) : null,
      thing('4 tools', 'Your own data', 'Score a gene list, find targets, compare two groups or match a profile. Everything runs in your browser.', ['#tools', 'All tools']),
      cks.length ? thing(`${fmt(met)} of ${fmt(cks.length)}`, 'Open tests, the failed ones too', 'Rules were written before the data were read. What fails its test is not shown, and the page says so.', ['#benchmark', 'Benchmark'], ['#about', 'Method']) : null)),
    sec(false, h('div', { class: 'sechead' }, h('h2', {}, `${layers.length} layers on one gene page`)),
      h('div', { class: 'groups' }, byGroup.map(([name, l]) => h('div', {}, h('h3', {}, name), h('ul', {}, l.map(([, t, d, href]) => h('li', {}, h('a', { href, title: d }, t)))))))),
    sec(false, h('div', { class: 'sechead' }, h('h2', {}, 'How it is built'), h('p', {}, `The same five steps for every study. On donors the model never saw, it gives ${pct(n.holdout_accuracy, 1)} of cells the right class and ${pct(n.holdout_lineage_accuracy, 1)} the right lineage; a whole study left out of training is harder.`)),
      h('div', { class: 'steps' },
        h('div', {}, h('b', {}, 'Healthy reference'), h('span', {}, `Healthy donors of ${n.ref_sources} public atlases, sampled evenly and put into one vocabulary.`)),
        h('div', {}, h('b', {}, 'One frozen model'), h('span', {}, 'Trained once. A tenth of the donors of every source is held out and never seen.')),
        h('div', {}, h('b', {}, 'Mapping'), h('span', {}, 'A patient\'s cell keeps a class only when the classifier and its 15 nearest reference cells agree.')),
        h('div', {}, h('b', {}, 'Independent checks'), h('span', {}, 'Every labeled group must express the marker genes of its lineage; surface protein tests the labels again.')),
        h('div', {}, h('b', {}, 'Donors, not cells'), h('span', {}, 'Expression is summed per donor and class, and donors are compared within a study.'))),
      M.umap ? more('About the pictures at the top of this page', h('p', { class: 'note keep' }, `The cloud: at most 3,500 cells per class of the healthy reference, so that rare classes are visible; a three-dimensional UMAP of the model's latent space, colored by lineage. A picture of neighborhoods: distances between islands and the sizes of islands carry no meaning. For a gene, every cell shines with the level of its small neighborhood, on a scale from 0.45 of the highest level up (log2). The wheel follows the conventional scheme of differentiation; it is not inferred from the data. The healthy people: one point per person of the healthy cohorts, at the age of the first draw in completed years; the picture holds a count of people per year of age and nothing else about any one of them. On the discs the shares are means over the studies whose shares can be read, weighted by cells; the pages of the conditions give them study by study.`)) : null),
  ].filter(Boolean);
}

/* ====================================================================== GENE */
const st = { gene: null, pick: null, sorted: 0, surv: 0, adj: 0, pstate: 'resting', disease: null, dcls: null, contrast: null, ab: null, list: 'survival', listk: 0, cell: null, mgene: null, msorted: 'haemopedia', mmodel: null, mcontrast: null, mseries: null, sig: '', sigdraft: null, tdis: null, tmode: 'vital', tmin: 5, tsurf: true, cmpA: null, cmpB: null, cmpmin: 4, match: '', matchdraft: null, matchname: null };
try { Object.assign(st, JSON.parse(localStorage.getItem('bdca') || '{}')); } catch (e) { /* storage may be unavailable */ }
const save = () => { try { localStorage.setItem('bdca', JSON.stringify({ gene: st.gene, pick: st.pick })); } catch (e) { /* ignore */ } };

function pRef(gi, R) {
  const max = Math.max(1, ...CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0));
  const rows = [];
  for (const l of M.lineages) {
    rows.push({ group: l.name, color: linCol(l.name) });
    M.classes.forEach((c, ci) => {
      if (c.lineage !== l.name) return;
      const v = dq(R[(gi * NC + ci) * 2], 0, M.ref_max), fr = dq(R[(gi * NC + ci) * 2 + 1], 0, 1);
      rows.push({ label: c.name, value: v, kind: 'bar', color: linCol(l.name), text: `${f2(v)} · ${pct(fr)}`, href: '#cells-' + slug(c.name),
        tip: [`${c.name}: ${f2(v)}`, [`${pct(fr, 1)} of cells express it`, `${fmt(c.cells)} cells, ${c.donors} donors, ${c.sources} sources`]] });
    });
  }
  return card('Healthy cell types', ['Mean log1p(CP10k) and share of cells expressing; ', h('a', { href: '#healthy' }, `${M.sources.length} atlases of healthy donors`)], rowsChart(rows, { max: Math.ceil(max), unit: 'mean · % cells', fold: 0.1 }));
}
function scOptions(rec) {
  const a = lay(rec, 'sc'), ok = new Set();
  M.sc_groups.forEach((g, j) => { if (g.source === 'disease layer' && a[j * 3 + 1] !== 255) ok.add(g.label); });
  return ['Malignant cells', ...CLS].filter((c) => ok.has(c));
}
function pDisease(gi, rec, R, rerender) {
  const a = lay(rec, 'sc'), L = LAY.sc, opts = scOptions(rec);
  if (!opts.length) return card('Disease, single cell', null, h('p', { class: 'empty' }, 'No donor-level value for this gene in the disease layer.'));
  let cls = st.pick;
  if (!opts.includes(cls)) {      // no choice made by the visitor: the class with the highest healthy expression among those present
    let best = opts[0], bv = -1;
    opts.forEach((c) => { const ci = CLS.indexOf(c); const v = ci < 0 ? -1 : dq(R[(gi * NC + ci) * 2], 0, M.ref_max); if (v > bv) { bv = v; best = c; } });
    cls = best;
  }
  const val = (j) => ({ q1: dq(a[j * 3], 0, L.max), value: dq(a[j * 3 + 1], 0, L.max), q3: dq(a[j * 3 + 2], 0, L.max) });
  const mk = (g, j, label, sub) => { const v = val(j), [, col, shape] = COND[g.condition] || COND.case;
    return { label, sub, ...v, lo: v.q1, hi: v.q3, q1: NaN, q3: NaN, color: `var(--${col})`, shape, text: `${f2(v.value)}  n=${g.donors}`,
      tip: [`${f2(v.value)} (IQR ${f2(v.q1)} to ${f2(v.q3)})`, [`${label} ${sub || ''}`, `${g.donors} donors, ${fmt(g.cells)} cells`, cls]] }; };
  const G_ = M.sc_groups.map((g, j) => [g, j]).filter(([g, j]) => g.label === cls && a[j * 3 + 1] !== 255);
  const rows = [];
  const refs = G_.filter(([g]) => g.condition === 'reference');
  if (refs.length) { rows.push({ group: 'Healthy reference, all sources' }); refs.sort((x, y) => M.tissues.findIndex((t) => t.tissue === x[0].tissue) - M.tissues.findIndex((t) => t.tissue === y[0].tissue)).forEach(([g, j]) => rows.push(mk(g, j, cap(g.tissue), ''))); }
  const ctl = G_.filter(([g]) => g.condition === 'control' || g.condition === 'external control');
  if (ctl.length) { rows.push({ group: 'Control donors inside the disease studies' }); ctl.forEach(([g, j]) => rows.push(mk(g, j, studyName(g.study), g.disease === 'healthy' ? g.tissue : `${g.tissue}; ${ctlWord(g.disease)}`))); }
  for (const d of M.diseases) {
    const cs = G_.filter(([g]) => g.condition === 'case' && g.disease === d.disease);
    if (!cs.length) continue;
    rows.push({ group: d.disease });
    cs.forEach(([g, j]) => rows.push(mk(g, j, studyName(g.study), g.tissue)));
  }
  if (!rows.some((r) => isFinite(r.hi))) return card('Disease, single cell', null, h('p', { class: 'empty' }, 'No donor-level value for this gene in the disease layer.'));
  const max = Math.max(4, Math.ceil(Math.max(...rows.filter((r) => isFinite(r.hi)).map((r) => r.hi))));
  /* contrasts of this gene */
  const d1 = lay(rec, 'de1'), d2 = lay(rec, 'de2'), L1 = LAY.de1;
  const c1 = M.contrasts1.map((c, k) => ({ ...c, lfc: dq(d1[k * 3], -L1.lfc_max, L1.lfc_max), t: dq(d1[k * 3 + 1], -L1.t_max, L1.t_max), q: qOf(d1[k * 3 + 2], L1) })).filter((c) => isFinite(c.t));
  c1.sort((x, y) => Math.abs(y.t) - Math.abs(x.t));
  const t1 = table([{ name: 'Study', get: (r) => studyName(r.study) }, { name: 'Condition', get: (r) => r.disease }, { name: 'Cell class', get: (r) => r.label }, { name: 'Donors (case / control)', num: 1, get: (r) => `${r.n_case} / ${r.n_control}` },
    { name: 'log2 fold change', num: 1, get: (r) => h('span', { class: 'pill ' + (r.q < 0.05 ? (r.lfc > 0 ? 'up' : 'down') : '') }, (r.lfc > 0 ? '+' : '') + f2(r.lfc)) }, { name: 'FDR', num: 1, get: (r) => fp(r.q) }],
  c1.slice(0, 12), { empty: 'This gene was not tested in any within-study contrast (too little expression or too few donors).' });
  const byD = {};
  M.contrasts2.forEach((c, k) => { if (c.label !== cls) return; const v = dq(d2[k], -LAY.de2.lfc_max, LAY.de2.lfc_max); if (isFinite(v)) (byD[c.disease] ??= []).push(v); });
  const rep = Object.entries(byD).map(([d, v]) => { v.sort((x, y) => x - y); return { d, n: v.length, up: v.filter((x) => x > 0.25).length, down: v.filter((x) => x < -0.25).length, med: v[Math.floor(v.length / 2)] }; });
  return card('Disease, single cell', 'donor-level pseudobulk, log2(CPM + 1); dot = median over donors, line = interquartile range',
    h('div', { class: 'controls' }, select('Cell class', opts, cls, (v) => { st.pick = v; save(); rerender(); }, 'sc-class'),
      legend([['sq', 'var(--ref)', 'healthy reference'], ['di', 'var(--ctl)', 'healthy donors in disease studies'], ['', 'var(--case)', 'patients']])),
    cls === 'Malignant cells' ? h('p', { class: 'note' }, 'Malignant cells: all cells the submitters flagged as malignant, whatever healthy class they resemble. They have no healthy row.') : null,
    rowsChart(rows, { max, unit: 'median  donors' }),
    h('h3', {}, 'Patients against control donors of the same study'), h('p', { class: 'note' }, 'Welch test on donor values, FDR within each contrast. ' + (c1.length === 1 ? 'The one contrast in which this gene was tested.' : 'Strongest of ' + c1.length + ' contrasts in which this gene was tested, over all cell classes.')), t1,
    rep.length ? h('h3', {}, `Against the healthy reference, ${cls}`) : null,
    rep.length ? h('p', { class: 'note keep' }, 'Each study is compared with reference donors of the same tissue. Study and disease are confounded in a single comparison, so only agreement across independent studies is shown.') : null,
    rep.length ? table([{ name: 'Condition', get: (r) => r.d }, { name: 'Studies', num: 1, get: (r) => r.n }, { name: 'Higher in patients', num: 1, get: (r) => r.up }, { name: 'Lower in patients', num: 1, get: (r) => r.down }, { name: 'Median log2 fold change', num: 1, get: (r) => (r.med > 0 ? '+' : '') + f2(r.med) }], rep) : null);
}
function pBulk(rec) {
  const a = lay(rec, 'bulk'), L = LAY.bulk, rows = [];
  const v = (j, k) => dq(a[j * 5 + k], 0, L.max);
  const idx = M.bulk_groups.map((g, j) => j).filter((j) => a[j * 5 + 2] !== 255);
  if (!idx.length) return card('Patient cohorts, bulk RNA-seq', null, h('p', { class: 'empty' }, 'Not measured in the bulk cohorts.'));
  const fam = (g) => (g.kind === 'normal' ? 'Normal tissue in the same cohorts' : g.disease);
  const order = [...new Set(idx.map((j) => fam(M.bulk_groups[j])))].sort((x, y) => (x.startsWith('Normal') ? 1 : 0) - (y.startsWith('Normal') ? 1 : 0));
  for (const f of order) {
    rows.push({ group: f });
    idx.filter((j) => fam(M.bulk_groups[j]) === f).forEach((j) => { const g = M.bulk_groups[j];
      rows.push({ label: g.cohort, sub: `${g.kind === 'normal' ? g.disease : g.stage}, ${g.age}`, value: v(j, 2), lo: v(j, 0), hi: v(j, 4), q1: v(j, 1), q3: v(j, 3), kind: 'box', color: g.kind === 'normal' ? 'var(--ctl)' : 'var(--case)',
        text: `${f2(v(j, 2))}  n=${g.n}`, tip: [`median ${f2(v(j, 2))}`, [`${g.cohort}: ${g.disease}, ${g.stage}`, `IQR ${f2(v(j, 1))} to ${f2(v(j, 3))}; 5th to 95th percentile ${f2(v(j, 0))} to ${f2(v(j, 4))}`, `${g.n} patients, one sample each`]] }); });
  }
  const max = Math.max(4, Math.ceil(Math.max(...idx.map((j) => v(j, 4)))));
  return card('Patient cohorts, bulk RNA-seq', 'log2(TPM + 1); box = interquartile range, line = 5th to 95th percentile, tick = median', rowsChart(rows, { max, unit: 'median  patients' }),
    h('p', { class: 'note' }, 'Cohorts were sequenced and processed by one pipeline (GDC), but they differ in tissue and blast content: compare within a cohort before comparing between cohorts.'));
}
function kmChart(rec, k) {
  const a = lay(rec, 'km'), grid = LAY.km.grid, n = grid.length, W = 640, H = 250, m = { l: 44, r: 128, t: 10, b: 30 };
  const S = [0, 1].map((b) => grid.map((_, i) => dq(a[(k * 2 + b) * n + i], 0, 1)));
  if (!S[0].some(isFinite)) return h('p', { class: 'empty' }, 'No curve: the gene is not measured in this cohort, or a median split leaves a group under 10 patients.');
  const x = (t) => m.l + (t / 10) * (W - m.l - m.r), y = (p) => m.t + (1 - p) * (H - m.t - m.b);
  const path = (v) => { let d = '', last = null; v.forEach((p, i) => { if (!isFinite(p)) return; d += last === null ? `M${x(grid[i])},${y(p)}` : `H${x(grid[i])}V${y(p)}`; last = i; }); return [d, last]; };
  const cols = ['var(--ctl)', 'var(--case)'], names = ['Low expression', 'High expression'];
  const g = s('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Kaplan-Meier curves, high against low expression', style: 'width:100%;max-width:680px;height:auto' });
  [0, 0.25, 0.5, 0.75, 1].forEach((p) => g.append(s('line', { class: 'gl', x1: m.l, x2: W - m.r, y1: y(p), y2: y(p) }), s('text', { x: m.l - 6, y: y(p) + 4, 'text-anchor': 'end' }, pct(p))));
  [0, 2, 4, 6, 8, 10].forEach((t) => g.append(s('text', { x: x(t), y: H - 10, 'text-anchor': 'middle' }, t)));
  g.append(s('text', { x: (m.l + W - m.r) / 2, y: H - 0.5, 'text-anchor': 'middle' }, 'years'));
  const ends = S.map((v, b) => { const [d, last] = path(v); g.append(s('path', { d, fill: 'none', stroke: cols[b], 'stroke-width': 2, 'stroke-linejoin': 'round' })); return [last, v[last]]; });
  const ly = ends.map(([, p]) => y(p)); if (Math.abs(ly[0] - ly[1]) < 13) { const mid = (ly[0] + ly[1]) / 2, up = ly[0] < ly[1] ? 0 : 1; ly[up] = mid - 7; ly[1 - up] = mid + 7; }
  ends.forEach(([last, p], b) => g.append(s('circle', { cx: x(grid[last]), cy: y(p), r: 4, fill: cols[b], stroke: 'var(--surface)', 'stroke-width': 2 }), s('text', { x: x(grid[last]) + 8, y: ly[b] + 4, style: 'fill:var(--ink2)' }, names[b])));
  const cross = s('line', { y1: m.t, y2: H - m.b, stroke: 'var(--ink3)', 'stroke-width': 1, visibility: 'hidden' });
  const hit = s('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: 'transparent' });
  hit.addEventListener('pointermove', (e) => { const r = hit.getBoundingClientRect(); const i = Math.max(0, Math.min(n - 1, Math.round(((e.clientX - r.left) / r.width) * (n - 1))));
    cross.setAttribute('x1', x(grid[i])); cross.setAttribute('x2', x(grid[i])); cross.setAttribute('visibility', 'visible');
    showTip(e, `${grid[i]} years`, [`High expression: ${pct(S[1][i], 1)}`, `Low expression: ${pct(S[0][i], 1)}`]); });
  hit.addEventListener('pointerleave', () => { cross.setAttribute('visibility', 'hidden'); hideTip(); });
  g.append(cross, hit);
  return h('div', {}, g, h('details', { class: 'tbl' }, h('summary', {}, 'Show as table'), h('div', { class: 'scroll' }, table([{ name: 'Years', num: 1, get: (i) => grid[i] }, { name: 'High expression', num: 1, get: (i) => pct(S[1][i], 1) }, { name: 'Low expression', num: 1, get: (i) => pct(S[0][i], 1) }], grid.map((_, i) => i).filter((i) => i % 2 === 0 && isFinite(S[0][i]))))));
}
function pSurvival(rec, rerender) {
  const a = lay(rec, 'cox'), L = LAY.cox, lr = lay(rec, 'logrank'), ns = L.stats.length, adj = st.adj && ns >= 4 ? 1 : 0;
  const rows = M.surv.map((c, k) => ({ c, k, beta: dq(a[k * ns + 2 * adj], -L.beta_max, L.beta_max), z: dq(a[k * ns + 2 * adj + 1], -L.z_max, L.z_max), z0: dq(a[k * ns + 1], -L.z_max, L.z_max), lrz: dq(lr[k], -LAY.logrank.z_max, LAY.logrank.z_max) }));
  if (!rows.some((r) => isFinite(r.z0))) return card('Survival', null, h('p', { class: 'empty' }, 'Not tested: the gene is not expressed enough in the survival cohorts.'));
  const hr = [], lims = [];
  for (const d of [...new Set(M.surv.map((c) => c.disease))]) {
    hr.push({ group: d });
    rows.filter((r) => r.c.disease === d).forEach((r) => { const se = isFinite(r.z) && r.z !== 0 ? Math.abs(r.beta / r.z) : NaN, lo = r.beta - 1.96 * se, hi = r.beta + 1.96 * se, nn = adj ? r.c.n_adjusted : r.c.n;
      if (isFinite(hi)) lims.push(Math.abs(lo), Math.abs(hi));
      hr.push({ label: r.c.cohort, sub: `${r.c.endpoint}, ${r.c.age}`, value: r.beta, lo, hi, color: r.beta > 0 ? 'var(--pos)' : 'var(--neg)',
        text: isFinite(r.beta) ? `HR ${Math.exp(r.beta).toFixed(2)}  P ${pzText(r.z)}` : '–', tip: [isFinite(r.beta) ? `HR ${Math.exp(r.beta).toFixed(2)} per SD` : 'not tested', [`${r.c.cohort}, ${r.c.endpoint}`, `95% CI ${Math.exp(lo).toFixed(2)} to ${Math.exp(hi).toFixed(2)}`, `${nn} patients` + (adj ? '' : `, ${r.c.events} events`), adj ? `in the model: ${r.c.adjusted_for || 'nothing recorded'}` : 'no covariates']] }); });
  }
  const lim = Math.max(0.5, Math.ceil(Math.max(0, ...lims) * 4) / 4);
  if (!isFinite(rows[st.surv]?.z0)) st.surv = rows.findIndex((r) => isFinite(r.z0));
  const cur = rows[st.surv], perD = {};
  M.surv.forEach((c) => { (perD[c.disease] = perD[c.disease] || new Set()).add(c.cohort); });
  const several = Object.keys(perD).filter((d) => perD[d].size > 1), single = Object.keys(perD).length - several.length;
  return card('Survival', 'expression at diagnosis or before treatment; Cox model per standard deviation of log expression' + (adj ? ', with age, sex or stage in the model' : ', no covariates'),
    ns >= 4 ? h('div', { class: 'controls' }, h('div', { class: 'seg', role: 'group', 'aria-label': 'Model' }, [['No covariates', 0], ['Adjusted for age, sex or stage', 1]].map(([t, v]) => h('button', { type: 'button', 'aria-pressed': String(v === adj), onclick: () => { st.adj = v; rerender(); } }, t)))) : null,
    rowsChart(hr, { min: -lim, max: lim, zero: true, unit: 'log hazard ratio' }),
    h('p', { class: 'note keep' }, 'Right of zero: higher expression, shorter survival.'), h('p', { class: 'note' }, `${several.join(', ')} ${several.length === 1 ? 'has' : 'have'} two cohorts or more, and agreement between cohorts is the test` + (single ? `; the other ${single} ${single === 1 ? 'disease has' : 'diseases have'} one cohort each, so a result there is a lead to follow up` : '') + '. P values are not corrected for the 20,000 genes screened.' + (adj ? ' Adjusted: each cohort for what its records give (age, sex, stage); hover a row for its model. A cohort that records none of them is not shown adjusted.' : '')),
    h('div', { class: 'controls' }, select('Kaplan-Meier cohort', rows.map((r, k) => [k, `${r.c.disease}: ${r.c.cohort}, ${r.c.endpoint === 'overall survival' ? 'OS' : 'EFS'}`]).filter(([k]) => isFinite(rows[k].z0)), st.surv, (v) => { st.surv = +v; rerender(); }, 'km-pick')),
    h('p', { class: 'note keep' }, `Kaplan-Meier, patients split at the median expression, no covariates: ${cur.c.cohort}, ${cur.c.endpoint}, ${fmt(cur.c.n)} patients, ${fmt(cur.c.events)} events. Log-rank P ${pzText(cur.lrz)}.`), kmChart(rec, st.surv));
}
function pSorted(rec, rerender) {
  const a = lay(rec, 'sorted'), L = LAY.sorted, srcs = [...new Set(M.sorted_groups.map((g) => g.source))];
  const has = srcs.map((sname) => M.sorted_groups.some((g, j) => g.source === sname && a[j * 3] !== 255));
  if (!has.some(Boolean)) return card('Sorted populations, bulk RNA-seq', null, h('p', { class: 'empty' }, 'Not measured in the sorted-population sets.'));
  const cur = has[st.sorted] ? st.sorted : has.indexOf(true);
  const rows = M.sorted_groups.map((g, j) => [g, j]).filter(([g]) => g.source === srcs[cur]).map(([g, j]) => { const v = dq(a[j * 3], 0, L.max), lo = dq(a[j * 3 + 1], 0, L.max), hi = dq(a[j * 3 + 2], 0, L.max);
    return { label: g.population, value: v, lo, hi, color: g.kind === 'normal' ? 'var(--ref)' : 'var(--case)', text: `${f2(v)}  n=${g.n}`, tip: [f2(v), [g.population, `range ${f2(lo)} to ${f2(hi)}`, `${g.n} samples`]] }; });
  const max = Math.max(4, Math.ceil(Math.max(...rows.map((r) => (isFinite(r.hi) ? r.hi : 0)))));
  return card('Sorted populations, bulk RNA-seq', 'flow-sorted cells; dot = mean, line = range of samples',
    h('div', { class: 'controls' }, select('Data set', srcs.map((x, i) => [i, x]).filter(([i]) => has[i]), cur, (v) => { st.sorted = +v; rerender(); }, 'sorted-set')), rowsChart(rows, { max, unit: 'mean  samples' }));
}
async function pProtein(gi) {
  const P = await json('protein.json').catch(() => null);
  if (!P) return null;
  const abs = P.antibodies.map((a, i) => [a, i]).filter(([a]) => a.gene_index === gi);
  if (!abs.length) return card('Surface protein', null, h('p', { class: 'empty' }, 'No antibody against this gene product in the 134-antibody CITE-seq panel. See the Protein page for the panel.'));
  return card('Surface protein', `antibody-derived tags on healthy marrow cells, ${fmt(P.summary.cells)} cells of ${P.summary.donors} donors; centered log ratio`,
    abs.map(([a, i]) => h('div', {}, h('h3', {}, `Antibody ${a.antibody}`), proteinRows(P, i))), h('p', { class: 'note' }, 'Dashed line: the highest isotype control in the same class, the level reached by unspecific binding.'));
}
function proteinRows(P, i) {
  const lev = P.level[i], rows = [];
  let lo = Math.min(...lev, ...P.groups.map((g) => g.isotype_floor)), hi = Math.max(...lev);
  for (const l of M.lineages) {
    const gs = P.groups.map((g, j) => [g, j]).filter(([g]) => g.lineage === l.name);
    if (!gs.length) continue;
    rows.push({ group: l.name, color: linCol(l.name) });
    gs.forEach(([g, j]) => rows.push({ label: g.class, value: lev[j], ref: g.isotype_floor, color: linCol(l.name), tip: [f2(lev[j]), [g.class, `isotype floor ${f2(g.isotype_floor)}`, `${fmt(g.cells)} cells in ${g.batches} batches`]] }));
  }
  return rowsChart(rows, { min: Math.floor(lo), max: Math.ceil(hi), unit: 'CLR' });
}
async function pChromatin(gi, rec) {
  const C = M.chromatin;
  if (!C) return null;
  const act = lay(rec, 'activity'), rho = dq(lay(rec, 'rna_atac')[0], -1, 1);
  const rows = C.mo_groups.map((g, j) => ({ label: g.class, value: dq(act[j], 0, LAY.activity.max), kind: 'bar', color: classCol(g.class), tip: [f2(dq(act[j], 0, LAY.activity.max)), [g.class, `${fmt(g.nuclei)} nuclei in ${g.batches} batches`]] }));
  const hasAct = rows.some((r) => isFinite(r.value));
  const body = [];
  if (hasAct) body.push(h('h3', {}, 'Gene activity by cell class'), h('p', { class: 'note' }, `ATAC fragments over the gene body and promoter in nuclei whose own RNA was mapped to the reference.` + (isFinite(rho) ? ` Spearman correlation with RNA across the ${C.mo_groups.length} classes: ${f2(rho)}.` : '')),
    rowsChart(rows, { max: Math.max(1, Math.ceil(Math.max(...rows.map((r) => r.value || 0)) * 2) / 2), unit: 'log1p(CP10k)' }));
  const chr = 'chr' + G.chrom[gi], tss = G.tss[gi];
  if (C.files[chr] && tss > 0) {
    const buf = await bin(`chrom/${chr}`);
    const hd = new Uint32Array(buf.slice(0, 12)), nm = hd[0], ns = hd[1], nl = hd[2];
    let off = 12;
    const mc = new Uint32Array(buf.slice(off, off + nm * 8)); off += nm * 8;
    const sc = new Uint32Array(buf.slice(off, off + ns * 8)); off += ns * 8;
    const ngm = C.mo_groups.length, ngs = C.sorted_groups.length;
    const mv = new Uint8Array(buf, off, nm * ngm); off += nm * ngm;
    const sv = new Uint8Array(buf, off, ns * ngs); off += ns * ngs;
    const lk = new Uint32Array(buf.slice(off, off + nl * 8)); off += nl * 8;
    const lr = new Uint8Array(buf, off, nl);
    const WIN = 100000, a0 = tss - WIN, a1 = tss + WIN;
    const inWin = (co, n) => { const out = []; for (let i = 0; i < n; i++) if (co[i * 2 + 1] > a0 && co[i * 2] < a1) out.push(i); return out; };
    const pm = inWin(mc, nm), ps = inWin(sc, ns);
    const linked = new Map(); for (let i = 0; i < nl; i++) if (lk[i * 2] === gi) linked.set(lk[i * 2 + 1], dq(lr[i], 0, 1));
    const W = 1000, lm = 170, rh = 13, gap = 26, top = 26;
    const x = (p) => lm + ((Math.max(a0, Math.min(a1, p)) - a0) / (2 * WIN)) * (W - lm - 6);
    const H = top + ngm * rh + gap + ngs * rh + 24;
    const g = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'heat', role: 'img', 'aria-label': 'Chromatin accessibility around the gene', style: 'width:100%;min-width:720px;height:auto' });
    const block = (y0, groups, peaks, co, vals, ng, name) => {
      let mx = 0; peaks.forEach((p) => { for (let j = 0; j < ng; j++) { const v = vals[p * ng + j]; if (v !== 255 && v > mx) mx = v; } });
      groups.forEach((gr, j) => g.append(s('text', { x: lm - 8, y: y0 + j * rh + 10, 'text-anchor': 'end', style: 'fill:var(--ink2)' }, gr.class || gr.group), s('rect', { x: lm, y: y0 + j * rh, width: W - lm - 6, height: rh - 1, fill: 'var(--sunk)' })));
      peaks.forEach((p) => { const xa = x(co[p * 2]), w = Math.max(3, x(co[p * 2 + 1]) - xa);
        for (let j = 0; j < ng; j++) { const v = vals[p * ng + j]; if (v === 255) continue;
          const r = s('rect', { x: xa, y: y0 + j * rh, width: w, height: rh - 1, fill: seqCol(mx ? v / mx : 0) });
          tipOn(r, () => [f2(dq(v, 0, C.max)) + ' log2(CPM + 1)', [groups[j].class || groups[j].group, `${chr}:${fmt(co[p * 2])}-${fmt(co[p * 2 + 1])}`, `${fmt(Math.round((co[p * 2] + co[p * 2 + 1]) / 2 - tss))} bp from the TSS`, name]]);
          g.append(r); } });
      return mx;
    };
    g.append(s('text', { x: lm, y: 10 }, `${chr}:${fmt(a0)}`), s('text', { x: W - 6, y: 10, 'text-anchor': 'end' }, fmt(a1)), s('text', { x: x(tss), y: 10, 'text-anchor': 'middle', style: 'fill:var(--ink)' }, `${G.symbol[gi]} TSS`));
    const mx1 = block(top, C.mo_groups, pm, mc, mv, ngm, 'single-nucleus multiome, healthy marrow');
    pm.forEach((p) => { if (linked.has(p)) { const xc = (x(mc[p * 2]) + x(mc[p * 2 + 1])) / 2; g.append(tipOn(s('path', { d: `M${xc - 4},${top - 8}h8l-4,6z`, fill: 'var(--accent)' }), () => [`linked peak, rho ${f2(linked.get(p))}`, ['accessibility follows the RNA of this gene across cell classes']])); } });
    const y2 = top + ngm * rh + gap;
    g.append(s('text', { x: lm, y: y2 - 8, style: 'fill:var(--ink2)' }, 'Sorted populations and AML (bulk ATAC-seq)'));
    const mx2 = block(y2, C.sorted_groups, ps, sc, sv, ngs, 'sorted populations, bulk ATAC-seq');
    g.append(s('line', { x1: x(tss), x2: x(tss), y1: 14, y2: H - 22, stroke: 'var(--accent)', 'stroke-width': 1.5 }));
    body.push(h('h3', {}, 'Accessible chromatin within 100 kb of the transcription start site'),
      h('div', { class: 'controls' }, ramp('0', `${f2(dq(Math.max(mx1, mx2), 0, C.max), 1)} log2(CPM + 1), each block on its own scale`, [0, 0.25, 0.5, 0.75, 1].map(seqCol)), linked.size ? legend([['di', 'var(--accent)', `${linked.size} peak${linked.size > 1 ? 's' : ''} linked to the gene`]]) : null),
      h('div', { class: 'scroll' }, g),
      h('p', { class: 'note' }, `${pm.length} peaks in ${C.mo_groups.length} cell classes (GRCh38) and ${ps.length} peaks in ${C.sorted_groups.length} sorted populations (hg19 lifted to GRCh38). Nuclei are harder to label than cells: all T-cell classes form one group here, see Benchmark.`));
  }
  if (!body.length) return card('Chromatin', null, h('p', { class: 'empty' }, 'No chromatin data for this gene.'));
  return card('Chromatin accessibility', 'same-nucleus RNA and ATAC of healthy marrow; sorted populations', ...body);
}
async function pFunction(gi, rec) {
  const a = lay(rec, 'depmap'), L = LAY.depmap, out = [];
  const rows = M.depmap_groups.map((g, j) => { const v = dq(a[j * 4], L.lo, L.hi), q1 = dq(a[j * 4 + 1], L.lo, L.hi), q3 = dq(a[j * 4 + 2], L.lo, L.hi), fr = dq(a[j * 4 + 3], 0, 1);
    return { label: g.group, value: v, lo: q1, hi: q3, color: g.group.startsWith('All other') ? 'var(--other)' : 'var(--bar)', text: `${f2(v)}  ${pct(fr)} dep.`, tip: [f2(v), [g.group, `IQR ${f2(q1)} to ${f2(q3)}`, `${pct(fr)} of ${g.n} lines below -0.5`]] }; });
  if (rows.some((r) => isFinite(r.value))) out.push(h('h3', {}, 'CRISPR dependency in cell lines'), h('p', { class: 'note' }, 'DepMap Chronos gene effect: 0 = no effect of the knock-out, -1 = the median effect of genes essential in every line. Dot = median of the group, line = interquartile range.'),
    rowsChart(rows, { min: -2, max: 0.5, zero: true, unit: 'median  dependent lines' }));
  const d = lay(rec, 'drug'), nt = LAY.drug.n_top, D = (await json('drugs.json')).drugs;
  const lists = LAY.drug.datasets.map((name, di) => { const r = []; for (let j = 0; j < 2 * nt; j++) { const o = (di * 2 * nt + j) * 3; if (d[o + 2] === 255) continue; r.push({ drug: D[d[o] + d[o + 1] * 256], rho: dq(d[o + 2], -1, 1) }); } return [name, r]; }).filter(([, r]) => r.length);
  if (lists.length) {
    out.push(h('h3', {}, 'Expression and ex vivo drug response in AML patient samples'), h('p', { class: 'note' }, 'Spearman correlation between expression and drug sensitivity across patients. Positive: samples with higher expression are more sensitive. The eight strongest in each direction; correlation, not mechanism.'),
      h('div', { class: 'grid2' }, lists.map(([name, r]) => h('div', {}, h('p', { class: 'note', style: 'font-weight:600' }, name),
        table([{ name: 'Compound', get: (x) => x.drug.drug }, { name: 'Target or class', get: (x) => x.drug.mechanism || x.drug.class }, { name: 'rho', num: 1, get: (x) => h('span', { class: 'pill ' + (x.rho > 0 ? 'up' : 'down') }, (x.rho > 0 ? '+' : '') + f2(x.rho)) }], r.sort((x, y) => y.rho - x.rho))))));
  }
  if (!out.length) return card('Dependency and drug response', null, h('p', { class: 'empty' }, 'No dependency or drug-response data for this gene.'));
  return card('Dependency and drug response', 'cell lines and ex vivo patient samples', ...out);
}
async function pGenome(gi) {
  const [Mu, K] = await Promise.all([json('mutations.json'), json('karyotype.json')]);
  const out = [], mu = Mu.genes[gi];
  if (mu) out.push(h('h3', {}, 'Patients with a protein-changing mutation'), rowsChart(mu.map(([c, k, n]) => ({ label: Mu.cohorts[c], sub: Mu.assays[c], value: k / n, kind: 'bar', color: 'var(--bar)', text: `${pct(k / n, 1)}  ${k}/${fmt(n)}`, tip: [pct(k / n, 1), [Mu.cohorts[c], `${k} of ${fmt(n)} patients sequenced`, Mu.assays[c]]] })),
    { max: Math.max(0.05, Math.ceil(Math.max(...mu.map(([, k, n]) => k / n)) * 20) / 20), unit: 'share  patients', digits: 3 }));
  else out.push(h('p', { class: 'empty' }, `No protein-changing mutation of this gene is reported in the ${Mu.cohorts.length} cohorts. Cohorts that report a fixed gene list (see the Data page) cannot show a gene outside it.`));
  if (mu && mu.length < Mu.cohorts.length) out.push(h('p', { class: 'note keep' }, `Shown: ${mu.length} of ${Mu.cohorts.length} cohorts. A cohort is missing when it reports no mutation of this gene, or when the gene is outside the gene list that cohort reports.`));
  const ci = K.chromosomes.indexOf(G.chrom[gi]);
  if (ci >= 0) out.push(h('h3', {}, `Whole-chromosome gain and loss of chromosome ${G.chrom[gi]}`), h('p', { class: 'note' }, 'Share of abnormal karyotypes in the Mitelman database that gain or lose the whole chromosome carrying this gene.'),
    table([{ name: 'Disease family', get: (g) => K.groups[g] }, { name: 'Abnormal karyotypes', num: 1, get: (g) => fmt(K.n[g]) }, { name: 'Gain', num: 1, get: (g) => pct(K.gain[g][ci] ?? NaN, 1) }, { name: 'Loss', num: 1, get: (g) => pct(K.loss[g][ci] ?? NaN, 1) }], K.groups.map((_, g) => g)));
  return card('Mutation and karyotype', G.chrom[gi] ? `chromosome ${G.chrom[gi]}` : null, ...out);
}
async function pGenetics(gi) {
  const Gn = await json('genetics.json').catch(() => null);
  if (!Gn) return null;
  const hp = Gn.hpo.genes[gi], dz = Gn.hpo.by_gene[gi] || [], gw = Gn.gwas.genes[gi], out = [];
  if (hp) {
    const seen = new Set(), dn = dz.map(([d]) => d).filter((d) => { const k = Gn.hpo.diseases[d].toLowerCase().replace(/[^a-z0-9]+/g, ' ').trim(); return seen.has(k) ? false : seen.add(k); });
    /* names: Orphanet, or the MONDO class equivalent to an OMIM entry (OMIM's own titles are not redistributed); each links to its record */
    const dref = (d) => { const id = (Gn.hpo.links || [])[d] || '', n = id.split(':')[1];
      const url = id.startsWith('MONDO:') ? 'https://monarchinitiative.org/' + id : id.startsWith('ORPHA:') ? 'https://www.orpha.net/en/disease/detail/' + n : id.startsWith('OMIM:') ? 'https://omim.org/entry/' + n : null;
      return url ? h('a', { href: url, rel: 'noopener' }, Gn.hpo.diseases[d]) : Gn.hpo.diseases[d]; };
    const tb = (rows) => table([{ name: 'Phenotype', get: (r) => Gn.hpo.terms[r[0]][1] }, { name: 'System', get: (r) => (Gn.hpo.terms[r[0]][2] ? 'immune' : 'blood') }, { name: 'Diseases of this gene', num: 1, get: (r) => r[1] }, { name: 'Genes with this phenotype', num: 1, get: (r) => fmt(Gn.hpo.terms[r[0]][3]) }], rows);
    out.push(h('h3', {}, 'Mendelian disease with blood or immune phenotypes'),
      dn.length ? h('p', { class: 'note' }, `${dn.length} ${dn.length === 1 ? 'disease' : 'diseases'}: `, dn.slice(0, 6).flatMap((d, k) => [k ? '; ' : '', dref(d)]), dn.length > 6 ? `; and ${dn.length - 6} more.` : '.') : null,
      tb(hp.slice(0, 8)), hp.length > 8 ? h('details', { class: 'tbl' }, h('summary', {}, `All ${hp.length} phenotype terms`), tb(hp)) : null);
    if (M.mouse) { await mouseBoot(); const Ph = await json('mpheno.json'), ms = (H2M[gi] || []).filter((i) => (Ph.genes[i] || []).length);
      if (ms.length) out.push(h('p', { class: 'note' }, 'Mouse: mutants of ', h('a', { href: mh(ms[0]) }, MG.symbol[ms[0]]), ` have ${Ph.genes[ms[0]].length} blood or immune phenotype terms (Mouse card below).`)); }
  }
  if (gw) {
    const tb = (rows) => table([{ name: 'Trait', get: (r) => cap(Gn.gwas.traits[r[0]][0]) }, { name: 'Kind', get: (r) => Gn.gwas.categories[Gn.gwas.traits[r[0]][1]] }, { name: 'Lead variants', num: 1, get: (r) => r[1] },
      { name: 'Best P', num: 1, get: (r) => (r[2] >= 300 ? '< 1e-300' : '1e-' + Math.round(r[2])) }, { name: 'Studies', num: 1, get: (r) => r[3] }, { name: 'Variant position', get: (r) => (r[4] ? 'inside the gene' : 'nearest gene') }], rows);
    const cats = Gn.gwas.categories.map((c, k) => [c, gw.filter((r) => Gn.gwas.traits[r[0]][1] === k).length]).filter(([, k]) => k);
    out.push(h('h3', {}, 'Genome-wide association signals at this gene'), h('p', { class: 'note' }, cats.map(([c, k]) => `${k} ${c}${k === 1 ? '' : 's'}`).join(', ') + '. Lead variants with P at or below 5e-8.'),
      tb(gw.slice(0, 10)), gw.length > 10 ? h('details', { class: 'tbl' }, h('summary', {}, `All ${gw.length} traits`), tb(gw)) : null,
      h('p', { class: 'note keep' }, 'The gene is the one a lead variant lies in, or the nearer of the two flanking genes. Position is not proof that the gene is causal.'));
  }
  if (!out.length) return card('Human genetics', null, h('p', { class: 'empty' }, 'No Mendelian disease with a blood or immune phenotype, and no genome-wide association signal for a blood trait, blood disease, immune-mediated disease or infection at this gene.'));
  return card('Human genetics', `Human Phenotype Ontology ${Gn.summary.hpo_version}; NHGRI-EBI GWAS Catalog`, ...out);
}
const copies = (v) => { const c = Math.pow(10, v) - 1; return c >= 1e6 ? (c / 1e6).toFixed(c >= 1e7 ? 0 : 1) + ' M' : c >= 1e4 ? Math.round(c / 1e3) + ' k' : fmt(Math.round(c)); };
function pProteome(rec, rerender) {
  const P = M.proteome;
  if (!P || !LAY.prot) return null;
  const a = lay(rec, 'prot'), L = LAY.prot, out = [];
  const gs = P.sorted_groups.map((g, j) => [g, j]);
  if (gs.some(([, j]) => a[j * 2] !== 255)) {
    const rows = gs.filter(([g]) => g.state === st.pstate).map(([g, j]) => { const v = dq(a[j * 2], 0, L.max), d = dq(a[j * 2 + 1], 0, 1);
      return { label: g.population, value: v, kind: 'bar', color: linCol(g.lineage), text: isFinite(v) ? `${copies(v)}  ${Math.round(d * g.n)}/${g.n}` : '–', tip: [isFinite(v) ? `${copies(v)} copies per cell` : 'not measured', [`${g.population}, ${g.state}`, `detected in ${Math.round(d * g.n)} of ${g.n} donors`, g.atlas_class ? `atlas class: ${g.atlas_class}` : 'no matching atlas class']] }; });
    const rho = dq(lay(rec, 'rna_prot')[0], -1, 1), top = Math.max(3, Math.ceil(Math.max(...rows.map((r) => (isFinite(r.value) ? r.value : 0)))));
    out.push(h('h3', {}, 'Protein copies per cell in sorted blood cells'),
      h('div', { class: 'controls' }, h('div', { class: 'seg', role: 'group', 'aria-label': 'Cell state' }, ['resting', 'activated'].map((t) => h('button', { type: 'button', 'aria-pressed': String(t === st.pstate), onclick: () => { st.pstate = t; rerender(); } }, cap(t))))),
      rowsChart(rows, { max: top, unit: 'copies  donors', tick: (t) => (t === 0 ? '0' : '1e' + t) }),
      h('p', { class: 'note' }, 'Mass spectrometry of flow-sorted cells of healthy donors; bar = mean of log10 copies over donors, zero when the protein was not detected. ' + (isFinite(rho) ? `Across ${P.summary.matched_classes.length} cell classes that have both, protein and RNA of this gene correlate with rho ${f2(rho)} (median over genes ${f2(P.summary.rna_protein_median)}).` : 'Too few cell classes with this protein to compare with RNA.')));
  }
  const b = lay(rec, 'prot_lines'), Lb = LAY.prot_lines;
  const lr = P.line_groups.map((g, j) => { const v = dq(b[j * 3], -Lb.lim, Lb.lim), q1 = dq(b[j * 3 + 1], -Lb.lim, Lb.lim), q3 = dq(b[j * 3 + 2], -Lb.lim, Lb.lim);
    return { label: g.group, value: v, lo: q1, hi: q3, color: g.group.startsWith('All other') ? 'var(--other)' : 'var(--bar)', text: `${f2(v)}  n=${g.n}`, tip: [f2(v), [g.group, `IQR ${f2(q1)} to ${f2(q3)}`, `${g.n} cell lines`]] }; });
  if (lr.some((r) => isFinite(r.value))) { const lim = Math.max(2, Math.ceil(Math.max(...lr.filter((r) => isFinite(r.hi)).map((r) => Math.max(Math.abs(r.lo), Math.abs(r.hi))))));
    out.push(h('h3', {}, 'Protein abundance in cancer cell lines'), rowsChart(lr, { min: -lim, max: lim, zero: true, unit: 'median  lines' }),
      h('p', { class: 'note' }, `Relative abundance (log2) against the average of ${P.summary.ccle_lines} cell lines of all cancers; dot = median of the group, line = interquartile range. Compare with the dependency of the same groups below.`)); }
  if (!out.length) return card('Proteome', null, h('p', { class: 'empty' }, 'This protein was not detected in the sorted blood cells or in the cell-line proteomes.'));
  return card('Proteome', 'mass spectrometry: sorted blood cells of healthy donors, and cancer cell lines', ...out);
}
/* ---------- mouse panels ---------- */
function mCompare(hrec, mrec) {      // the same 12 sorted populations in both species: two charts, one row order
  const P = MM.pairs, ha = lay(hrec, 'sorted'), ma = mlay(mrec, 'haemopedia'), LH = LAY.sorted, LM = MLAY.haemopedia;
  const hv = P.human_index.map((j) => dq(ha[j * 3], 0, LH.max));
  const mv = P.mouse_index.map((js) => { const v = js.map((j) => dq(ma[j * 3], 0, LM.max)); return v.every(isFinite) ? v.reduce((x, y) => x + y, 0) / v.length : NaN; });
  if (!hv.some(isFinite) || !mv.some(isFinite)) return null;
  const top = (v) => Math.max(4, Math.ceil(Math.max(...v.filter(isFinite))));
  const one = (v, names, col, sp) => rowsChart(v.map((x, k) => ({ label: names[k], value: x, kind: 'bar', color: col, tip: [f2(x), [`${sp}: ${names[k]}`, sp === 'Human' ? `mouse counterpart: ${P.mouse[k]}` : `human counterpart: ${P.human[k]}`]] })), { max: top(v), unit: sp === 'Human' ? 'log2(CPM + 1)' : 'log2(TPM + 1)' });
  return h('div', { class: 'grid2' }, h('div', {}, h('h3', {}, 'Human, sorted marrow and blood populations'), one(hv, P.human, 'var(--bar)', 'Human')),
    h('div', {}, h('h3', {}, 'Mouse, Haemopedia populations'), one(mv, P.mouse.map((m, k) => `${P.human[k]} (${m})`), 'var(--bar)', 'Mouse')));
}
function consText(mi) {
  const r = MG.cons[mi], p = MG.pct[mi];
  if (r === null || r === undefined) return MG.one2one[mi] ? 'No conservation score: the gene is below 2 log2 units in every matched population of one species, or is missing from one data set.' : 'No conservation score: the orthology is not one to one.';
  return `Pearson correlation of the two profiles over the ${MM.pairs.human.length} matched populations: ${f2(r)}, higher than ${above(p)} of random human and mouse gene pairs (median of random pairs ${f2(M.mouse.null_median)}, of orthologs ${f2(M.mouse.cons_median)}).`;
}
function phenoTable(mi, Ph, limit) {
  const rows = (Ph.genes[mi] || []).map(([t, a, p]) => ({ id: Ph.terms[t][0], name: Ph.terms[t][1], sys: Ph.terms[t][2] ? 'immune' : 'hematopoietic', genes: Ph.terms[t][3], alleles: a, papers: p }));
  if (!rows.length) return null;
  return table([{ name: 'Phenotype of mutant mice', get: (r) => r.name }, { name: 'System', get: (r) => r.sys }, { name: 'Mutant alleles', num: 1, get: (r) => r.alleles }, { name: 'Publications', num: 1, get: (r) => r.papers },
    { name: 'Genes with this phenotype', num: 1, get: (r) => fmt(r.genes) }], limit ? rows.slice(0, limit) : rows);
}
function phenoNote(mi, Ph) {
  const any = Ph.any[mi], n = (Ph.genes[mi] || []).length;
  if (!any) return 'No phenotype of a single-gene mutant is recorded for this gene in the Mouse Genome Informatics (MGI) report used here, which leaves out conditional knock-outs. That is absence of a record, not a normal phenotype.';
  return `Mouse Genome Informatics (MGI), conditional knock-outs left out: ${n} hematopoietic or immune phenotype term${n === 1 ? '' : 's'}; ${any[0]} terms over all organ systems from ${any[1]} mutant allele${any[1] === 1 ? '' : 's'}` + (any[2] ? '; embryonic, perinatal or postnatal lethality is reported' : '') + '. Alleles of every kind are counted (null, hypomorphic, point mutation). A phenotype nobody looked for is not listed.';
}
/* a gene whose knock-out was read by this atlas itself (layer "knockouts"): where to find it */
const ownKnockout = (mi) => { const x = PLUG.find((p) => p.id === 'knockouts'); return x ? x.madeOf(MG.symbol[mi]) : null; };
function knockoutNote(mi) {
  const k = ownKnockout(mi); if (!k) return null;
  return h('p', { class: 'note keep' }, `${MG.symbol[mi]} knock-out mice are in this atlas: `, h('a', { href: '#knockouts' }, `${k.populations} sorted marrow populations`), k.model ? [' and ', h('a', { href: '#models-' + slug(k.model) }, 'single cells')] : null, '.');
}
async function pMouse(gi, rec) {
  if (!M.mouse) return null;
  await mouseBoot();
  const ms = H2M[gi] || [];
  if (!ms.length) return card('Mouse', null, h('p', { class: 'empty' }, 'No mouse ortholog of this gene in the homology classes of the Alliance of Genome Resources.'));
  const mi = ms.find((i) => MG.one2one[i]) ?? ms[0];
  const [mrec, Ph] = await Promise.all([mouseRec(mi), json('mpheno.json')]);
  const cmp = mrec && MG.one2one[mi] ? mCompare(rec, mrec) : null, pt = phenoTable(mi, Ph, 8), n = (Ph.genes[mi] || []).length;
  let mod = [];
  if (MLAY.models && mrec) {
    const D = await json('models.json'), all = modelValues(mrec, D), nt = all.filter((r) => r.c.tested === 'yes').length;
    const sig = all.filter((r) => r.sig && Math.abs(r.lfc) >= 1).sort((x, y) => Math.abs(y.lfc) - Math.abs(x.lfc));
    mod = [h('h3', {}, `${MG.symbol[mi]} in mouse disease models`),
      sig.length ? table([{ name: 'Model', get: (r) => h('a', { href: modelHref(r.c) }, r.c.model) }, { name: 'Cell group', get: (r) => r.c.group }, { name: 'Animals', num: 1, get: (r) => `${r.c.n_case} vs ${r.c.n_control}` },
        { name: 'log2 fold change', num: 1, get: lfcPill }, { name: 'FDR', num: 1, get: fdrText }], sig.slice(0, 6)) : null,
      h('p', { class: 'note' }, sig.length ? `Twofold or more at FDR 5% in ${sig.length} of ${nt} tested contrasts of model against control mice${sig.length > 6 ? '; the six largest are shown' : ''}. ` : nt ? `No change of twofold or more at FDR 5% in ${nt} tested contrasts of model against control mice. ` : 'Not expressed in the tested contrasts. ',
        h('a', { href: mh(mi) }, 'Every model on the mouse page'), '.')];
  }
  return card('Mouse', 'ortholog, matched sorted populations, mutant phenotypes, disease models',
    h('div', { class: 'controls' }, h('span', { class: 'note' }, ms.length > 1 ? `${ms.length} mouse orthologs:` : MG.one2one[mi] ? 'One-to-one ortholog:' : 'Mouse ortholog:'), h('div', { class: 'chips' }, ms.slice(0, 12).map((i) => mouseLink(i)))),
    h('p', { class: 'note' }, consText(mi)), cmp,
    h('h3', {}, `Mutant phenotypes of ${MG.symbol[mi]}, blood and immune system`), pt || null, h('p', { class: 'note' }, phenoNote(mi, Ph)), knockoutNote(mi), ...mod,
    h('p', { class: 'note' }, h('a', { href: mh(mi) }, n > 8 ? `All ${n} phenotype terms, ${M.mouse.haemopedia + M.mouse.immgen} sorted populations and single cells of ${MG.symbol[mi]} on the mouse page` : `Sorted populations and single cells of ${MG.symbol[mi]} on the mouse page`)));
}
function pmSorted(rec, rerender) {
  const sets = [['haemopedia', `Haemopedia (${MM.haemopedia.length})`], ['immgen', `ImmGen (${MM.immgen.length})`]];
  const has = Object.fromEntries(sets.map(([k]) => [k, MM[k].some((_, j) => mlay(rec, k)[j * 3] !== 255)]));
  if (!has.haemopedia && !has.immgen) return card('Sorted populations, bulk RNA-seq', null, h('p', { class: 'empty' }, 'Not measured in either compendium.'));
  if (!has[st.msorted]) st.msorted = has.haemopedia ? 'haemopedia' : 'immgen';
  const k = st.msorted, a = mlay(rec, k), L = MLAY[k], rows = [];
  for (const grp of MM.group_order) {
    const gs = MM[k].map((g, j) => [g, j]).filter(([g]) => g.group === grp);
    if (!gs.length) continue;
    rows.push({ group: grp, color: mCol(grp) });
    gs.forEach(([g, j]) => { const v = dq(a[j * 3], 0, L.max), lo = dq(a[j * 3 + 1], 0, L.max), hi = dq(a[j * 3 + 2], 0, L.max);
      const fl = ((MM.flagged || {})[k] || {})[g.population];
      rows.push({ label: g.population + (fl ? ' †' : ''), value: v, lo, hi, color: mCol(grp), text: `${f2(v)}  n=${g.n}`, tip: [f2(v), [g.description || g.population, `range ${f2(lo)} to ${f2(hi)}`, `${g.n} sample${g.n > 1 ? 's' : ''}${g.tissue ? ', ' + g.tissue : ''}${g.cultured ? ', cultured' : ''}`].concat(fl ? ['† ' + fl] : [])] }); });
  }
  const max = Math.max(4, Math.ceil(Math.max(...rows.map((r) => (isFinite(r.hi) ? r.hi : 0)))));
  return card('Sorted populations, bulk RNA-seq', `flow-sorted cells of healthy mice, ${L.unit}; dot = mean, line = range of samples`,
    h('div', { class: 'controls' }, h('div', { class: 'seg', role: 'group', 'aria-label': 'Compendium' }, sets.map(([key, name]) => h('button', { type: 'button', 'aria-pressed': String(key === k), disabled: !has[key], onclick: () => { st.msorted = key; rerender(); } }, name)))),
    rowsChart(rows, { max, unit: 'mean  samples' }),
    h('p', { class: 'note' }, 'The two compendia were sorted, sequenced and quantified by different groups (TPM against CPM): compare populations within a compendium.',
      Object.entries((MM.flagged || {})[k] || {}).map(([pop, why]) => ` † ${pop} ${why}; read its values with care.`)));
}
function pmCells(rec) {
  const a = mlay(rec, 'sc'), L = MLAY.sc, rows = [];
  if (!MM.sc.some((_, j) => a[j * 2] !== 255)) return card('Single cells', null, h('p', { class: 'empty' }, 'Not measured in the single-cell data sets.'));
  for (const ds of [...new Set(MM.sc.map((g) => g.dataset))]) {
    rows.push({ group: ds });
    MM.sc.forEach((g, j) => { if (g.dataset !== ds) return; const v = dq(a[j * 2], 0, L.max), fr = dq(a[j * 2 + 1], 0, 1);
      rows.push({ label: g.label, value: v, kind: 'bar', color: mCol(g.group), text: `${f2(v)} · ${pct(fr)}`, tip: [`${g.label}: ${f2(v)}`, [`${pct(fr, 1)} of cells express it`, `${fmt(g.cells)} cells of ${g.mice} mice`, `label confirmed by ${g.best} (rho ${f2(g.rho)})`]] }); });
  }
  const max = Math.max(1, Math.ceil(Math.max(...rows.map((r) => (isFinite(r.value) ? r.value : 0)))));
  return card('Single cells', 'mean log1p(CP10k) and share of cells expressing; the submitters\' labels, kept only where a check against sorted populations confirmed them',
    legend([...new Set(MM.sc.map((g) => MGRP[g.group]))].map((l) => ['sq', linCol(l), l])), rowsChart(rows, { max, unit: 'mean · % cells', fold: 0.1 }),
    h('p', { class: 'note' }, 'Each data set is shown on its own: there is no joint mouse model, and values are not comparable between data sets of different chemistry. See Benchmark for the label check.'));
}
/* ---------- mouse disease models ---------- */
const modelKey = (m) => m.series + '|' + m.model;
const modelHref = (m) => '#models-' + slug(modelKey(m));
const fracOf = (c) => `${c.tissue}, ${c.selection}`;
const geoLink = (acc) => h('a', { href: 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + acc, rel: 'noopener' }, 'GEO ' + acc);
function modelValues(rec, D) {      // one gene in every contrast: medians of the two arms, fold change, FDR
  const a = mlay(rec, 'models'), L = MLAY.models;
  return D.contrasts.map((c) => { const k = c.id * 4, qc = a[k + 3];
    return { c, ctl: dq(a[k], 0, L.max), mod: dq(a[k + 1], 0, L.max), lfc: dq(a[k + 2], -L.lfc, L.lfc), q: qc === 255 ? NaN : Math.pow(10, -(qc / 254) * L.q), sig: qc !== 255 && qc >= L.sig, floor: qc === 254 }; })
    .filter((r) => isFinite(r.lfc));
}
const lfcPill = (r) => h('span', { class: 'pill ' + (r.sig ? (r.lfc > 0 ? 'up' : 'down') : '') }, (r.lfc > 0 ? '+' : '') + f2(r.lfc));
const fdrText = (r) => (r.c.tested !== 'yes' ? 'no test' : !isFinite(r.q) ? '–' : r.floor ? '< 1e-10' : fp(r.q));
async function pmModels(rec, rerender) {
  if (!MLAY.models) return null;
  const D = await json('models.json'), all = modelValues(rec, D);
  if (!all.length) return card('Disease models', 'mutant or challenged mice against the controls of the same series', h('p', { class: 'empty' }, 'Not expressed at 1 CPM or more in any cell group of any model series.'));
  const sig = all.filter((r) => r.sig && Math.abs(r.lfc) >= 1).sort((x, y) => Math.abs(y.lfc) - Math.abs(x.lfc));
  const have = D.series.filter((x) => all.some((r) => r.c.series === x.series));
  if (!have.some((x) => x.series === st.mseries)) st.mseries = (sig[0] || [...all].sort((x, y) => Math.abs(y.lfc) - Math.abs(x.lfc))[0]).c.series;
  const rows = all.filter((r) => r.c.series === st.mseries), S = D.series.find((x) => x.series === st.mseries);
  const cols = [{ name: 'Model', get: (r) => h('a', { href: modelHref(r.c) }, r.c.model) }, { name: 'Cell group', get: (r) => r.c.group }, { name: 'Sorted fraction', get: (r) => fracOf(r.c) },
    { name: 'Animals', num: 1, get: (r) => `${r.c.n_case} vs ${r.c.n_control}` }, { name: 'Controls', num: 1, get: (r) => f2(r.ctl) }, { name: 'Model', num: 1, get: (r) => f2(r.mod) },
    { name: 'log2 fold change', num: 1, get: lfcPill }, { name: 'FDR', num: 1, get: fdrText }];
  return card('Disease models', 'mutant or challenged mice against the controls of the same series, per cell group',
    sig.length ? h('p', { class: 'note' }, `Changes at least twofold at FDR 5% in ${sig.length} of ${all.filter((r) => r.c.tested === 'yes').length} tested contrasts. Strongest: `,
      sig.slice(0, 4).flatMap((r, k) => [k ? '; ' : '', h('a', { href: modelHref(r.c) }, r.c.model), ` (${r.c.group}, ${r.lfc > 0 ? '+' : ''}${f2(r.lfc)})`]), '.')
      : h('p', { class: 'note' }, `No change of twofold or more at FDR 5% in the ${all.filter((r) => r.c.tested === 'yes').length} tested contrasts in which the gene is expressed.`),
    h('div', { class: 'controls' }, select('Series', have.map((x) => [x.series, `${x.series}: ${short2(x.models, 70)}`]), st.mseries, (v) => { st.mseries = v; rerender(); }, 'mseries-pick')),
    table(cols, rows),
    h('p', { class: 'note' }, `${S.model}. ${cap(S.selection)}. Controls and Model: median over animals, log2(CPM + 1), of the cells of that group; fold change from the means. A contrast is tested with three or more animals per arm (Welch t on animal values, FDR over the genes of the contrast); with fewer, or where each arm was run as one library, only the fold change is given. `, geoLink(S.series), '.'));
}
const FACT_KINDS = [['the altered gene', 'The altered gene: lower after a deletion, higher for a transgene'], ['expected response', 'A response the publication or the textbook predicts'], ['cell share', 'A cell group that should grow or shrink'], ['', 'Facts of the first series, written into the pipeline']];
const short2 = (t, n) => (t.length > n ? t.slice(0, n - 1).trimEnd() + '…' : t);
const ONE_RUN = 'each arm in one run';      // why a contrast with three animals per arm has no test (22_mouse_models.py, runs_apart)
async function vModels(arg) {
  if (!M.mouse || !M.mouse.models) return [h('div', { class: 'head' }, h('h1', {}, 'Mouse disease models not built'))];
  await mouseBoot();
  const D = await json('models.json'), n = M.mouse.models;
  const pick = (value, ...first) => select('Model', [...first, ...D.series.map((x) => ({ group: `${x.series}: ${short2(x.title, 60)}`, options: D.models.filter((m) => m.series === x.series).map((m) => [modelKey(m), `${m.model} (${m.n_case} vs ${m.n_control})`]) }))], value,
    (v) => v && (location.hash = '#models-' + slug(v)), 'model-pick');
  const named = bySlug(D.models, arg, modelKey);
  if (arg && !named) return notFound('Mouse model', arg, pick('', CHOOSE));
  const pub = (x) => { const d = String(x.doi || '').split('; ').filter(Boolean), pm = String(x.pmid || '').split('; ').filter(Boolean);
    return d.length ? d.map((v, k) => [k ? ', ' : '', h('a', { href: 'https://doi.org/' + v, rel: 'noopener' }, (String(x.publication || '').split('; ')[k]) || v)]) : pm.length ? pm.map((v, k) => [k ? ', ' : '', h('a', { href: 'https://pubmed.ncbi.nlm.nih.gov/' + v + '/', rel: 'noopener' }, 'PubMed ' + v)]) : 'not linked in the GEO record'; };
  const tiles = () => h('div', { class: 'tiles' }, tile(String(n.models), 'models'), tile(String(n.series), 'single-cell series'), tile(fmt(n.animals), 'animals or pools'), tile(fmt(n.cells), 'cells'));
  /* the address without a model is the list of all of them: a model is found by its gene, its treatment, its accession or the first author of its paper */
  if (!named) { const of = (x) => D.models.filter((m) => m.series === x.series), where = (x) => [...new Set(of(x).map((m) => [m.tissues, m.selections].filter(Boolean).join(', ')))].join('; ');
    return [
      h('div', { class: 'head', 'data-index': '1' }, h('span', { class: 'eyebrow' }, 'Mouse'), h('h1', {}, 'Mouse disease models'),
        h('p', { class: 'lede' }, 'Each mutant, aged or challenged mouse is compared with the controls of its own series only; no series is merged with another.')),
      tiles(),
      card('All models', `${n.models} models in ${n.series} series; ${n.contrasts} contrasts, ${n.tested} with a test`,
        table([{ name: 'Series', get: (r) => r.series }, { name: 'Models', get: (r) => h('div', { style: 'min-width:17em' }, of(r).map((m, k) => [k ? h('span', { class: 'sep', 'aria-hidden': 'true' }, ' · ') : null, h('a', { href: modelHref(m) }, m.model)])) }, { name: 'Tissue, sorted fraction', get: (r) => h('div', { style: 'min-width:12em' }, where(r)) },
          { name: 'Animals, model vs control', num: 1, get: (r) => `${r.case_animals} vs ${r.control_animals}` }, { name: 'Publication', get: pub }], D.series, { all: true, find: 'Filter by gene, treatment, accession or author' }),
        h('p', { class: 'note' }, 'Cell groups are assigned per series: clusters of the cells are compared with the sorted populations of Haemopedia and ImmGen and take the broad group of the best match, or stay unassigned (see Benchmark). Genotype, treatment and tissue come from the GEO sample records.'),
        h('p', { class: 'note' }, `Not shown: ${D.dropped.small} of ${D.dropped.all} contrasts in which one animal contributes fewer than ${D.min_cells} cells of the group (there about a fifth of all genes differ twofold by chance; ${D.min_cells_tested} cells where three or more animals per arm allow a test, which sees that noise)`,
          (D.dropped.models || []).map((x) => `; with them all of ${x.model} of ${x.series} (at most ${x.most_cells} cells)`),
          [...new Set(D.hidden.map((x) => `; ${x.model.split(',')[0]} of ${x.series} (${x.why})`))], Object.entries(D.only).map(([k, v]) => `; groups other than ${v.join(', ').toLowerCase()} of ${k} (sorted for a neutrophil marker, every group carries neutrophil RNA)`), '.')),
    ]; }
  const cur = named;
  st.mmodel = modelKey(cur);
  const S = D.series.find((x) => x.series === cur.series);
  const cons = D.contrasts.filter((c) => c.series === cur.series && c.model === cur.model);
  const weight = (c) => (c.tested === 'yes' ? 1e6 + c.n_up + c.n_down : c.n_up_fc_only + c.n_down_fc_only);
  if (!cons.some((c) => c.id === st.mcontrast)) st.mcontrast = cons.length ? [...cons].sort((x, y) => weight(y) - weight(x))[0].id : null;
  const cc = cons.find((c) => c.id === st.mcontrast), top = cc ? D.tops[cc.id] : null, tested = cc && cc.tested === 'yes';
  const ord = Object.fromEntries(D.group_order.map((g, k) => [g, k]));
  const comp = D.composition.filter((c) => c.series === cur.series && c.model === cur.model && c.group !== 'Unassigned').sort((x, y) => fracOf(x).localeCompare(fracOf(y)) || ord[x.group] - ord[y.group]);
  const anyTest = comp.some((c) => c.tested === 'yes');
  const facts = [['What was done', S.model], ['Genotype', S.genotype], ['Cells sequenced', S.selection], ['Animals in the comparisons', `${S.case_animals} model, ${S.control_animals} control${S.sexes ? ' (sex: ' + S.sexes + ')' : ''}`],
    ['Libraries and cells', `${S.libraries} libraries, ${fmt(S.cells_kept)} cells after quality control`], ['Cells given a group', `${pct(S.cells_assigned / Math.max(1, S.cells_clustered))} (${S.clusters_assigned} of ${S.clusters} clusters)`],
    ['Publication', pub(S)], ['Deposit', geoLink(S.series)]].concat(S.caution ? [['Caution', S.caution]] : []);
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, `Mouse disease models, single cell · ${cur.series}`), h('h1', {}, cur.model),
      h('p', { class: 'lede' }, 'Each mutant, aged or challenged mouse is compared with the controls of its own series only; no series is merged with another.')),
    h('div', { class: 'controls' }, pick(st.mmodel)),
    card('The series', S.title, table([{ name: '', get: (r) => r[0] }, { name: '', get: (r) => r[1] }], facts)),
    card('Composition', 'share of each cell group among the cells of an animal, model against controls',
      comp.length ? table([{ name: 'Sorted fraction', get: fracOf }, { name: 'Cell group', get: (r) => h('span', {}, h('i', { class: 'ld sq', style: `background:${mCol(r.group)}` }), ' ' + r.group) }, { name: 'Animals', num: 1, get: (r) => `${r.n_case} vs ${r.n_control}` },
        { name: 'Model', num: 1, get: (r) => pcs(r.mean_case) }, { name: 'Controls', num: 1, get: (r) => pcs(r.mean_control) },
        { name: 'log2 ratio', num: 1, get: (r) => h('span', { class: 'pill ' + (r.p !== null && r.p < 0.05 ? (r.log2_ratio > 0 ? 'up' : 'down') : '') }, (r.log2_ratio > 0 ? '+' : '') + f2(r.log2_ratio)) },
        { name: 'P', num: 1, get: (r) => (r.tested !== 'yes' ? 'no test' : r.p === null ? '–' : fp(r.p)) }], comp) : h('p', { class: 'empty' }, 'No cell group with enough cells.'),
      h('p', { class: 'note' }, 'Shares are means over animals. The cells were sorted before sequencing, so a share is a share of that sorted fraction, not of the tissue. ' + (anyTest ? 'P: Mann-Whitney on animal values, uncorrected, given with three or more animals per arm; with three against three the smallest possible value is 0.1.' : comp.some((c) => c.no_test === ONE_RUN) ? 'No test: the animals of an arm were run together as one library, apart from the other arm.' : 'Fewer than three animals per arm: no test.'))),
    card('Genes that change', 'model against controls, within one cell group',
      cons.length ? h('div', { class: 'controls' }, select('Cell group', cons.map((c) => [c.id, `${c.group} · ${fracOf(c)} (${c.n_case} vs ${c.n_control}; ${c.tested === 'yes' ? `${c.n_up} up, ${c.n_down} down` : 'no test'})`]), st.mcontrast, (v) => { st.mcontrast = +v; render(); }, 'mcontrast-pick')) : h('p', { class: 'empty' }, 'No cell group has enough cells in both arms.'),
      top ? h('div', { class: 'grid2' }, h('div', {}, h('h3', {}, 'Higher in the model'), top.up.length ? moved(top.up, 1, { link: mouseLink }) : h('p', { class: 'empty' }, tested ? 'None at FDR 5%.' : 'None.')), h('div', {}, h('h3', {}, 'Lower in the model'), top.down.length ? moved(top.down, -1, { link: mouseLink }) : h('p', { class: 'empty' }, tested ? 'None at FDR 5%.' : 'None.'))) : null,
      cc ? h('p', { class: 'note' }, tested ? `${fmt(cc.genes_compared)} genes compared; ${cc.n_up} higher and ${cc.n_down} lower at FDR 5% and a twofold change (Welch t on ${cc.n_case} against ${cc.n_control} animals). Listed: genes at FDR 5%, at most the 30 with the strongest statistic in each direction, with their log2 fold change.`
        : [h('b', {}, cc.no_test === ONE_RUN ? `No test: the ${cc.n_case} and ${cc.n_control} animals of the two arms were run as one library each, so the run and the model cannot be told apart. ` : `No test: ${cc.n_case} against ${cc.n_control} ${cc.n_case + cc.n_control > 2 ? 'animals or pools' : 'library'}. `), `Listed are the largest fold changes among genes at ${Math.round(Math.pow(2, D.min_level) - 1)} CPM or more in the higher arm; ${fmt(cc.n_up_fc_only)} of ${fmt(cc.genes_compared)} genes are at least twofold higher and ${fmt(cc.n_down_fc_only)} lower. A lead to follow up, not a finding.`],
        top && top.skipped[0] + top.skipped[1] ? ` Left out: ${top.skipped[0]} higher and ${top.skipped[1]} lower genes that belong to another lineage (in the sorted populations this group has under a tenth of their level elsewhere): RNA of an expanding population is counted in every droplet.` : '',
        top && top.sex ? ` Left out: ${top.sex} gene${top.sex > 1 ? 's' : ''} of the Y chromosome or of X inactivation, which follow the sex of the animals.` : '') : null),
    (() => { const sib = D.models.filter((m) => m.series === cur.series && m !== cur);
      return card('Other models', sib.length ? `${count(sib.length, 'more model')} of this series` : null,
        sib.length ? table([{ name: 'Model', get: (r) => h('a', { href: modelHref(r) }, r.model) }, { name: 'Animals, model vs control', num: 1, get: (r) => `${r.n_case} vs ${r.n_control}` }, { name: 'Cell groups compared', num: 1, get: (r) => r.contrasts }, { name: 'Tested', num: 1, get: (r) => r.tested }], sib, { all: true }) : null,
        h('p', { class: 'note keep' }, h('a', { href: '#models' }, `All ${n.models} models of ${n.series} series`), ', with what is not shown and why.')); })(),
  ];
}
const M_EXAMPLES = ['Kit', 'Gata1', 'Cebpa', 'Rag1', 'Cd19', 'Mpo', 'Flt3', 'Tet2', 'Ly6a', 'Hoxa9'];
async function vMouse(arg) {
  if (!M.mouse) return [h('div', { class: 'head' }, h('h1', {}, 'Mouse layer not built'))];
  await mouseBoot();
  const search = () => h('div', { class: 'controls' }, geneSearch((i) => (location.hash = mh(i)), 'Search a mouse gene, e.g. Kit, Gata1, Cd19', MG), h('div', { class: 'chips' }, M_EXAMPLES.filter((g) => g in MSYM).map((g) => mouseLink(MSYM[g]))));
  let mi = arg ? (MSYM[arg] ?? MSYM[arg.toUpperCase()]) : undefined;
  if (mi === undefined && /^ENSMUSG\d+$/.test(arg)) { const k = MG.ensembl.indexOf(arg); if (k >= 0) mi = k; }
  if (mi === undefined && arg) return [h('div', { class: 'head' }, h('h1', {}, 'Mouse gene not found'), h('p', { class: 'lede' }, `No mouse gene named ${arg}. Try the search.`)), search()];
  if (mi === undefined) mi = MSYM[st.mgene] ?? MSYM.Kit ?? 0;
  st.mgene = MG.symbol[mi];
  const [rec, Ph] = await Promise.all([mouseRec(mi), json('mpheno.json')]);
  const orth = MG.orth[mi] || [], hi = MG.one2one[mi] && orth.length === 1 ? orth[0][1] : -1;
  const hrec = hi >= 0 ? await geneRec(hi) : null;
  const cmp = hrec && rec ? mCompare(hrec, rec) : null, pt = phenoTable(mi, Ph), mo = M.mouse;
  const slots = {};
  const re = (id, make) => async () => { const y = scrollY; slots[id].replaceChildren(await make()); scrollTo(0, y); };
  const sorted = () => pmSorted(rec, re('sorted', sorted));
  const models = () => pmModels(rec, re('models', models));
  if (rec) { slots.sorted = h('div', {}, sorted()); slots.models = h('div', {}, await models()); }
  else slots.sorted = card('Expression', null, h('p', { class: 'empty' }, 'This copy of the atlas leaves out the expression of mouse genes; the full site shows sorted populations, single cells and disease models here.'));
  const more = [];
  for (const x of PLUG) { const node = await plugCall(x, 'mouseGene', mi, { rec }); if (node) more.push(h('div', { id: 'p-' + x.id }, node)); }
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Mouse gene'),
      h('div', { class: 'titlerow' }, h('h1', {}, MG.symbol[mi]), h('span', { class: 'idtag' }, MG.ensembl[mi]), MG.chrom[mi] ? h('span', { class: 'idtag' }, 'chromosome ' + MG.chrom[mi]) : null, MG.coding[mi] ? null : h('span', { class: 'idtag' }, 'not protein coding')),
      h('p', { class: 'lede' }, MG.name[mi]),
      /^ENSMUSG\d+$/.test(MG.ensembl[mi]) ? h('dl', { class: 'facts' }, h('dt', {}, 'Other resources'), h('dd', {}, h('div', { class: 'xrefs' },
        ext(`https://www.ensembl.org/Mus_musculus/Gene/Summary?g=${MG.ensembl[mi]}`, 'Ensembl'), MG.mgi && MG.mgi[mi] ? ext(`https://www.informatics.jax.org/marker/${/^MGI:/.test(MG.mgi[mi]) ? MG.mgi[mi] : 'MGI:' + MG.mgi[mi]}`, 'MGI') : null,
        ext(`https://www.ncbi.nlm.nih.gov/gene/?term=${MG.ensembl[mi]}`, 'NCBI Gene'), ext(`https://www.mousephenotype.org/data/search?term=${encodeURIComponent(MG.symbol[mi])}&type=gene`, 'IMPC')))) : null),
    search(),
    h('div', { class: 'tiles' },
      tile(orth.length ? (orth.length === 1 ? orth[0][0] : `${orth.length} genes`) : 'none', 'human ortholog', orth.length ? (MG.one2one[mi] ? 'one to one' : 'not one to one') : 'no homology class with a human gene'),
      tile(MG.cons[mi] === null ? '–' : f2(MG.cons[mi]), 'conservation of the pattern', MG.cons[mi] === null ? 'not scored' : `above ${above(MG.pct[mi])} of random gene pairs`),
      tile(String((Ph.genes[mi] || []).length), 'blood or immune phenotypes', Ph.any[mi] ? `${Ph.any[mi][0]} terms in all systems, ${Ph.any[mi][1]} alleles` : 'no mutant phenotype in MGI')),
    card('Human and mouse side by side', 'the same sorted populations in both species',
      orth.length ? h('div', { class: 'controls' }, h('span', { class: 'note' }, 'Human gene:'), h('div', { class: 'chips' }, orth.map(([sy, i]) => (i >= 0 ? geneLink(i, sy) : h('span', { class: 'chip' }, sy))))) : null,
      h('p', { class: 'note' }, orth.length ? consText(mi) : 'No human ortholog in the homology classes of the Alliance of Genome Resources.'), cmp,
      cmp ? h('p', { class: 'note' }, 'Populations were sorted with different marker schemes in the two species and the units differ, so the shape of the profile is compared, not the level.') : null),
    slots.sorted, rec ? pmCells(rec) : null, slots.models || null, ...more,
    card('Phenotypes of mutant mice', 'Mouse Genome Informatics; mice carrying a mutation in this one gene', pt || h('p', { class: 'empty' }, 'No hematopoietic or immune phenotype term on record.'), h('p', { class: 'note' }, phenoNote(mi, Ph)), knockoutNote(mi),
      h('p', { class: 'note' }, h('a', { href: 'https://www.informatics.jax.org/marker/' + MG.mgi[mi], rel: 'noopener' }, `${MG.symbol[mi]} at Mouse Genome Informatics (${MG.mgi[mi]})`), `. Mammalian Phenotype ontology ${Ph.version}; of ${fmt(mo.genes)} mouse genes here, ${fmt(mo.pheno_genes)} have a blood or immune phenotype.`)),
  ];
}

async function vGene(arg) {
  let gi = arg ? (SYM[arg] ?? SYM[arg.toUpperCase()]) : undefined;
  if (gi === undefined && /^ENSG\d+$/.test(arg)) { const k = G.ensembl.indexOf(arg); if (k >= 0) gi = k; }
  const names = GNAME || (await json('gnames.json').catch(() => null));
  if (gi === undefined && arg && names) { const k = names.alias.findIndex((a) => a && a.toUpperCase().split('|').includes(arg.toUpperCase())); if (k >= 0) gi = k; }
  if (gi === undefined && arg) return [h('div', { class: 'head' }, h('h1', {}, 'Gene not found'), h('p', { class: 'lede' }, `No gene named ${arg}. Try the search.`)), h('div', { class: 'controls' }, geneSearch((i) => (location.hash = gh(i))), examples())];
  if (gi === undefined) gi = SYM[st.gene] ?? SYM.MPO ?? 0;
  st.gene = G.symbol[gi]; save();
  /* The first screen needs the reference alone. The gene's own record and the files of the other layers arrive after it:
     each panel is a titled place that fills when its data are in, and goes away when the layer has nothing for this gene. */
  const R = await refData();
  let rec = null;
  const need = geneRec(gi).then((r) => (rec = r));
  const slots = {}, page = stream();
  const re = (id, make) => async () => { const y = scrollY; slots[id].replaceChildren(await make()); scrollTo(0, y); };
  const mk = { disease: () => pDisease(gi, rec, R, re('disease', () => mk.disease())), surv: () => pSurvival(rec, re('surv', () => mk.surv())), sorted: () => pSorted(rec, re('sorted', () => mk.sorted())), prot2: () => pProteome(rec, re('proteome', () => mk.prot2())) };
  const jump = (id) => jumpTo(slots[id] && slots[id].isConnected ? slots[id] : slots.ref);
  const parts = [['tree', 'Differentiation scheme', () => pTree(gi, R), { now: true }], ['map', 'Cell map', () => pMapGene(gi), { near: true }], ['ref', 'Healthy cell types', () => pRef(gi, R), { now: true }], ['similar', 'Similar genes', () => pSimilar(gi, R), { now: true }],
    ['disease', 'Disease, single cell', () => need.then(() => mk.disease())], ['bulk', 'Patient cohorts', () => need.then(() => pBulk(rec))], ['surv', 'Survival', () => need.then(() => mk.surv())], ['sorted', 'Sorted populations', () => need.then(() => mk.sorted())],
    ['protein', 'Surface protein', () => pProtein(gi)], ['proteome', 'Proteome', () => need.then(() => mk.prot2())], ['chrom', 'Chromatin', () => need.then(() => pChromatin(gi, rec))], ['func', 'Dependency and drugs', () => need.then(() => pFunction(gi, rec))],
    ['genome', 'Mutation and karyotype', () => pGenome(gi)], ['genetics', 'Human genetics', () => pGenetics(gi)], ['mouse', 'Mouse', () => need.then(() => pMouse(gi, rec))]];
  for (const x of PLUG) { if (!x.gene) continue; const at = parts.findIndex((p) => p[0] === x.after); parts.splice(at < 0 ? parts.length : at + 1, 0, [x.id, x.title, () => need.then(() => plugCall(x, 'gene', gi, { rec, R }))]); }
  const glance = pGlance(gi, R, need, jump, page);
  const panels = parts.map(([id, name, make, how]) => { const w = (slots[id] = page.slot('p-' + id, name, make, how)); if (w) w.dataset.group = GENE_GROUP[id] || GENE_GROUP[(PLUG.find((x) => x.id === id) || {}).after] || 'function'; return w; }).filter(Boolean);
  const ens = G.ensembl[gi], sym = G.symbol[gi], q = encodeURIComponent(sym);
  const xr = /^ENSG\d+$/.test(ens) ? [['Ensembl', `https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${ens}`], ['NCBI Gene', `https://www.ncbi.nlm.nih.gov/gene/?term=${ens}`], ['UniProt', `https://www.uniprot.org/uniprotkb?query=${encodeURIComponent(`(gene_exact:${sym}) AND (organism_id:9606)`)}`],
    ['Open Targets', `https://platform.opentargets.org/target/${ens}`], ['Human Protein Atlas', `https://www.proteinatlas.org/${ens}`], ['GTEx', `https://gtexportal.org/home/gene/${ens}`], ['DepMap', `https://depmap.org/portal/gene/${q}`], ['GeneCards', `https://www.genecards.org/cgi-bin/carddisp.pl?gene=${q}`]] : [];
  const links = xr.map(([t, href]) => ext(href, t));
  /* the Human Protein Atlas has a page for each gene it measured (its sorted populations are in the record) and for no other */
  if (links.length) need.then(() => { const a = lay(rec, 'sorted'); if (!M.sorted_groups.some((g, j) => g.source.startsWith('Human Protein Atlas') && a[j * 3] !== 255)) links[xr.findIndex((x) => x[0] === 'Human Protein Atlas')].remove(); }).catch(() => {});
  /* a bar pointed at shows its class in the cloud, a cell pointed at its bar */
  const cloud = geneCloud(gi, R), bars = fingerprint(gi, R); cloud.append(exploreLink(gh(gi).slice(6)));
  if (bars) { const of = (e) => { const a = e.target.closest('a[data-ci]'); return a ? +a.dataset.ci : -1; }, set = (ci) => cloud.spot && cloud.spot(ci), fb = bars.querySelector('.fpbars'); fb.addEventListener('pointerover', (e) => set(of(e))); fb.addEventListener('pointerleave', () => set(-1)); fb.addEventListener('focusin', (e) => set(of(e))); fb.addEventListener('focusout', () => set(-1));
    cloud.addEventListener('cell', (e) => { fb.classList.toggle('some', e.detail >= 0); fb.querySelectorAll('a').forEach((a) => a.classList.toggle('on', +a.dataset.ci === e.detail)); }); }
  return [
    h('div', { class: 'head genehead' }, h('div', { class: 'titleblock' }, h('div', { class: 'headmain' },
      h('h1', { class: sym.length > 9 ? 'long' : null }, sym), names && names.name[gi] ? h('p', { class: 'lede' }, cap(names.name[gi])) : null,
      h('dl', { class: 'facts' },
        h('dt', {}, 'Ensembl'), h('dd', {}, h('span', { class: 'idtag' }, ens), G.chrom[gi] ? `, chromosome ${G.chrom[gi]}` : null),
        names && names.alias[gi] ? [h('dt', {}, 'Also known as'), h('dd', {}, names.alias[gi].split('|').slice(0, 10).join(', '))] : null,
        xr.length ? [h('dt', {}, 'Other resources'), h('dd', {}, h('div', { class: 'xrefs' }, links))] : null)),
      cloud),
      bars),
    glance,
    geneTabs(panels, page),
    ...panels,
  ];
}

/* ---------- the panels of a gene, spread over tabs: one group of layers in view at a time ----------
   The summary above the tabs names every layer and leads to its panel, whichever tab holds it; so does a panel's address. */
const GENE_TABS = [['expression', 'Expression'], ['disease', 'Disease'], ['regulation', 'Regulation and genetics'], ['function', 'Function and drugs'], ['mouse', 'Mouse']];
const GENE_GROUP = { tree: 'expression', map: 'expression', ref: 'expression', marrow: 'expression', variation: 'expression', similar: 'expression', sorted: 'expression', protein: 'expression', proteome: 'expression',
  disease: 'disease', neutrophils: 'disease', pathways: 'disease', bulk: 'disease', arrays: 'disease', surv: 'disease',
  chrom: 'regulation', methylation: 'regulation', eqtl: 'regulation', genetics: 'regulation', genome: 'regulation',
  func: 'function', targets: 'function', perturb: 'function', mouse: 'mouse', mouseatac: 'mouse' };
let GTAB = 'expression';
function geneTabs(panels, page) {
  const keys = GENE_TABS.map((x) => x[0]), has = (g) => panels.some((w) => w.dataset.group === g && !w.dataset.dropped);
  const bar = h('div', { class: 'tabs', role: 'tablist', 'aria-label': 'Layers of the gene' });
  const btn = Object.fromEntries(GENE_TABS.map(([k, t]) => [k, h('button', { type: 'button', role: 'tab', onclick: () => show(k, true) }, t)]));
  bar.append(...Object.values(btn));
  function show(k, scroll) {
    if (!has(k)) k = keys.find(has) || k;
    GTAB = k;
    for (const w of panels) w.hidden = w.dataset.group !== k;
    for (const g of keys) { btn[g].setAttribute('aria-selected', String(g === k)); btn[g].tabIndex = g === k ? 0 : -1; }
    document.querySelectorAll('.toc a[data-for]').forEach((a) => { const el = document.getElementById(a.dataset.for); if (el && el.dataset.group) a.hidden = el.hidden; });
    /* chosen from the bar while it sticks to the top of a long tab: start the new tab at its first panel */
    const first = panels.find((w) => !w.hidden && w.isConnected);
    if (scroll && first && first.getBoundingClientRect().top < bar.getBoundingClientRect().bottom) jumpTo(first, false);
  }
  bar.addEventListener('keydown', (e) => {
    if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return;
    const open = keys.filter((g) => !btn[g].hidden), k = open[(open.indexOf(GTAB) + (e.key === 'ArrowRight' ? 1 : open.length - 1)) % open.length];
    e.preventDefault(); show(k, true); btn[k].focus();
  });
  /* a tab whose layers hold nothing for this gene goes away with its panels */
  page.onchange(() => { for (const g of keys) btn[g].hidden = !has(g); if (!has(GTAB)) show(GTAB, false); });
  showGroup = show;
  show(GTAB, false);
  return bar;
}

/* the fingerprint of a gene: one bar per class of the healthy reference, classes in the order of the lineages. Height is the
   mean level against the gene's own highest class, so the bars show where the gene is; the caption says how much of it there is. */
function fingerprint(gi, R, { height = 128, caption = true } = {}) {
  const lv = CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0), fr = CLS.map((_, c) => R[(gi * NC + c) * 2 + 1] / 255), mx = Math.max(...lv);
  if (!(mx > 0)) return null;
  const top = lv.indexOf(mx), SHORT = caption ? { 'Erythroid/Mk': 'Ery/Mk', Dendritic: 'DC' } : { 'Erythroid/Mk': 'Ery', Myeloid: 'Mye', Dendritic: 'DC', 'B lineage': 'B' };
  const groups = M.lineages.map((l) => [l.name, CLS.map((c, ci) => ci).filter((ci) => classLin(CLS[ci]) === l.name)]).filter(([, ix]) => ix.length);
  const rest = CLS.map((c, ci) => ci).filter((ci) => !groups.some(([, ix]) => ix.includes(ci)));
  if (rest.length) groups.push(['Other', rest]);
  const bar = (ci, name) => { const a = h('a', { href: '#cells-' + slug(CLS[ci]), 'aria-label': `${CLS[ci]}: ${f2(lv[ci])}`, 'data-ci': ci }, h('i', { style: `height:${((lv[ci] / mx) * 100).toFixed(1)}%;background:${linCol(name)}` }));
    tipOn(a, () => [CLS[ci], [`mean log1p(CP10k) ${f2(lv[ci])}`, `${pct(fr[ci])} of cells express it`, name]]); return a; };
  return h('div', { class: 'fp' },
    h('div', { class: 'fpbars', style: `--fph:${height}px`, role: 'group', 'aria-label': `Level of ${G.symbol[gi]} in each of the ${NC} healthy cell classes, grouped by lineage` }, groups.map(([name, ix]) => h('div', { class: 'fpg', style: `flex:${ix.length} 1 0` }, ix.map((ci) => bar(ci, name))))),
    h('div', { class: 'fpnames', 'aria-hidden': 'true' }, groups.map(([name, ix]) => h('span', { style: `flex:${ix.length} 1 0` }, SHORT[name] && (!caption || ix.length < 6) ? SHORT[name] : name))),
    caption ? h('p', { class: 'fpcap' }, 'Highest in ', h('a', { href: '#cells-' + slug(CLS[top]) }, CLS[top]), `: mean ${f2(mx)} log1p(CP10k), ${pct(fr[top])} of its cells. One bar per healthy cell class; in the cloud above, a cell is as bright as its level. Select either to open the class.`) : null);
}

/* who made the atlas (site.json): one line, in the footer of every page and beside the citation */
const madeBy = () => { const name = WHO.developer || WHO.maintainer; return ['Developed by ', WHO.maintainer_url ? ext(WHO.maintainer_url, name) : name, WHO.lab ? ', ' + WHO.lab : null]; };

/* how to cite the atlas and whom to ask. No article describes it yet, so the citation is the release and its address. */
function citeCard() {
  const url = (WHO && WHO.url) || (HOSTED ? '' : location.href.split('#')[0]), now = new Date();
  const by = WHO && WHO.developer ? [WHO.developer, WHO.lab].filter(Boolean).join(', ') + '. ' : '';
  const text = `${by}${SITE}${DL ? ', release ' + DL.release : ''} (${builtText()}).${url ? ' ' + url + '.' : ''} Accessed ${now.getDate()} ${MONTHS[now.getMonth()]} ${now.getFullYear()}.`;
  const copy = h('button', { type: 'button', class: 'mini', onclick: async (e) => { const b = e.currentTarget; try { await navigator.clipboard.writeText(text); b.textContent = 'Copied'; } catch (err) { b.textContent = 'Copying is blocked here'; } setTimeout(() => (b.textContent = 'Copy citation'), 1600); } }, 'Copy citation');
  return card('Citation and contact', DL ? `release ${DL.release}` : null,
    h('div', { class: 'grid2' },
      h('div', { class: 'col' }, h('h3', {}, 'How to cite'), h('p', { class: 'cite' }, text), h('div', { class: 'tools', style: 'justify-content:flex-start' }, copy),
        h('p', { class: 'note keep' }, 'No article describes the atlas yet: cite the release and its address, with the day you read it. Cite the original study as well for every data set you use; each is listed with its publication on the ', h('a', { href: '#studies' }, 'Data page'), '.')),
      h('div', { class: 'col' }, h('h3', {}, 'Contact'),
        WHO && WHO.maintainer ? h('p', { class: 'note', style: 'font-size:14px;color:var(--ink)' }, ...madeBy(), '.') : null,
        WHO && (WHO.contact_url || WHO.email) ? h('p', { class: 'note' }, 'Questions, corrections and requests for a data set: ', WHO.email ? h('a', { href: 'mailto:' + WHO.email }, WHO.email) : ext(WHO.contact_url, 'write to the maintainer'), '. A wrong label reported is a label fixed in the next release.')
          : h('p', { class: 'note' }, 'This copy does not carry the contact of the maintainer; the public site does.'),
        h('p', { class: 'note' }, `Built ${M.built} from the public deposits listed on the Data page. The pipeline (reference build, model, mapping, checks, export) is a set of numbered scripts; every table behind these pages is a plain file.`))));
}

/* ====================================================================== CELL TYPES */
const TECH = /^(RP[LS]\d|RPLP\d|RPSA$|MRP[LS]\d|MT-)/;
/* what marks a class: genes for which it is among the three highest of all, ranked by the lead over the fifth-highest class. A lead over a middle
   class would put genes first that every dividing or resting cell has; the fifth place leaves room for the neighbors that share a marker. */
function classMarkers(R, n = 25) {
  const out = CLS.map(() => []), v = new Uint8Array(NC);
  for (let g = 0; g < G.symbol.length; g++) {
    if (TECH.test(G.symbol[g])) continue;
    const o = g * NC * 2; for (let c = 0; c < NC; c++) { const x = R[o + c * 2]; v[c] = x === 255 ? 0 : x; }
    const w = Uint8Array.from(v).sort(), third = w[NC - 3], fifth = w[NC - 5];
    for (let c = 0; c < NC; c++) { const a = v[c], fr = R[o + c * 2 + 1]; if (!a || a < third || a <= fifth || fr === 255 || fr < 51) continue;      // 51/254: a fifth of the cells
      let higher = 0; for (let k = 0; k < NC; k++) if (v[k] > a) higher++;
      if (higher > 2) continue;
      out[c].push([g, dq(a, 0, M.ref_max), ((a - fifth) / 254) * M.ref_max, higher + 1, fr / 254]); }
  }
  return out.map((l) => l.sort((x, y) => y[2] - x[2] || x[3] - y[3]).slice(0, n));
}
/* shares of cells from a hundredth of a percent to all, on a scale of tenfold steps: one line per condition, one mark per study */
function shareChart(rows) {
  const X = (v) => (v <= 0 ? 0 : 7 + ((Math.log10(Math.max(1e-4, Math.min(1, v))) + 4) / 4) * 92), ticks = [[0, '0'], [1e-4, '0.01%'], [1e-3, '0.1%'], [1e-2, '1%'], [1e-1, '10%'], [1, '100%']];
  const el = h('div', { class: 'rows shares' });
  for (const r of rows) {
    if (r.group !== undefined) { el.append(h('div', { class: 'grp' }, r.group)); continue; }
    const tr = h('div', { class: 'track' }, ticks.slice(1).map(([v]) => h('span', { class: 'ref', style: `left:${X(v)}%` })));
    for (const m of r.marks) tr.append(tipOn(h('span', { class: 'dot' + (m.kind === 'ctl' ? ' di' : ''), style: `left:${X(m.v)}%;background:var(--${m.kind})` }), () => m.tip));
    el.append(h('div', { class: 'lab', title: r.label }, h('a', { href: r.href }, r.label)), tr, h('div', { class: 'val' }, r.text));
  }
  el.append(h('div', { class: 'axisrow' }, h('div', {}), h('div', { class: 'axis' }, ticks.map(([v, t]) => h('span', { style: `left:${X(v)}%` }, t))), h('div', { class: 'val' }, 'studies')));
  return el;
}
/* every class in one table: the way in when no class is named */
async function vClasses() {
  const mk = classMarkers(await refData(), 40), rows = M.classes.map((c, k) => ({ ...c, mk: mk[k].filter((x) => !UNNAMED.test(G.symbol[x[0]])).slice(0, 4).map((x) => x[0]) }));
  return [plate([h('h1', {}, `${NC} cell classes`), h('p', { class: 'lede' }, `${listOf(M.tissues.map((t, k) => (k ? t.tissue : cap(t.tissue))))} of healthy donors, put into one vocabulary. Every patient sample of the atlas is read against them.`),
    figureRow([fmt(M.numbers.ref_cells), 'reference cells'], [fmt(M.numbers.ref_donors), 'healthy donors'], [String(M.numbers.ref_sources), 'atlases'], [String(M.lineages.length), 'lineages'])],
    h('div', { class: 'platepic big' }, wheelBox()), true),
  h('section', { class: 'browse' }, table([{ name: 'Class', get: (r) => h('a', { class: 'big', href: '#cells-' + slug(r.name) }, h('span', { class: 'sw', style: `background:${linCol(r.lineage)}` }), r.name) }, { name: 'Lineage', get: (r) => r.lineage },
    { name: 'Leading markers', get: (r) => h('span', { class: 'mks' }, r.mk.map((g) => geneLink(g))) }, { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }, { name: 'Donors', num: 1, get: (r) => fmt(r.donors) }, { name: 'Atlases', num: 1, get: (r) => r.sources },
    { name: 'Tissues', get: (r) => Object.entries(r.tissues || {}).sort((x, y) => y[1] - x[1]).map((x) => x[0]).join(', ') }], rows, { all: true, find: 'Filter by class, marker or tissue', facets: M.lineages.map((l) => [l.name, (r) => r.lineage === l.name]) }),
    h('p', { class: 'note keep' }, 'Leading markers: genes for which the class is among the three highest, ranked by the lead over the fifth-highest class. ' + (M.umap ? 'The map: ' + umapNote() : '')))];
}
async function vCells(arg) {
  if (!arg) return vClasses();
  const [R, P, Cm] = await Promise.all([refData(), json('protein.json').catch(() => null), json('composition.json')]);
  const pick = (value, ...first) => select('Cell class', [...first, ...M.lineages.flatMap((l) => M.classes.filter((x) => x.lineage === l.name).map((x) => [x.name, `${l.name}: ${x.name}`]))], value, (v) => v && (location.hash = '#cells-' + slug(v)), 'cell-class');
  const named = bySlug(CLS, arg);
  if (arg && !named) return notFound('Cell class', arg, pick('', CHOOSE));
  const cur = named || st.cell || 'HSC/MPP';
  st.cell = cur;
  const c = M.classes.find((x) => x.name === cur), ci = CLS.indexOf(cur), mk = classMarkers(R)[ci];
  const from = M.sources.filter((x) => x.by && x.by[cur]).sort((a, b) => b.by[cur] - a.by[cur]);      // the atlases that hold the class, each with its paper and deposit
  const k = Cm.classes.indexOf(cur);
  /* one line per condition: every study a mark, the control donors of the same studies on the same line */
  const rows = [], flat = [];
  const groupMark = (g, j, kind) => ({ v: Cm.share[j][k], kind, tip: [pcs(Cm.share[j][k]), [`${kind === 'ctl' ? cap(ctlWord(g.disease)) : g.disease}: ${studyName(g.study)}, ${g.tissue}`, `${g.donors} donors, ${fmt(g.cells)} cells`]] });
  for (const kind of M.disease_groups) { const ds = M.diseases.filter((d) => d.kind === kind), out = [];
    for (const d of ds) { const gs = Cm.groups.map((g, j) => [g, j]).filter(([g]) => g.donors >= 3), pa = gs.filter(([g]) => g.disease === d.disease); if (!pa.length) continue;
      const own = new Set(pa.map(([g]) => g.study + '|' + g.tissue)), co = gs.filter(([g]) => isCtl(g.disease) && own.has(g.study + '|' + g.tissue));
      out.push({ label: d.disease, href: '#disease-' + slug(d.disease), marks: [...co.map(([g, j]) => groupMark(g, j, 'ctl')), ...pa.map(([g, j]) => groupMark(g, j, 'case'))], text: `${new Set(pa.map(([g]) => g.study)).size}` });
      for (const [g, j] of [...pa, ...co]) flat.push([d.disease, studyName(g.study), isCtl(g.disease) ? ctlWord(g.disease) : 'patients', g.tissue, g.donors, Cm.share[j][k]]); }
    if (out.length) rows.push({ group: kind }, ...out); }
  let prot = null;
  if (P) { const j = P.groups.findIndex((g) => g.class === cur);
    if (j >= 0) { const sp = P.antibodies.map((a, i) => { const v = [...P.level[i]].sort((x, y) => x - y); return [a, P.level[i][j] - v[Math.floor(v.length / 2)], P.level[i][j]]; }).sort((x, y) => y[1] - x[1]).slice(0, 20);
      prot = card('Surface proteins', `CITE-seq of healthy marrow, ${fmt(P.groups[j].cells)} cells of this class`,
        table([{ name: 'Antibody', get: (r) => h('a', { href: '#protein-' + slug(r[0].antibody) }, r[0].antibody) }, { name: 'Gene', get: (r) => (r[0].gene_index >= 0 ? geneLink(r[0].gene_index) : r[0].gene) }, { name: 'Level (CLR)', num: 1, get: (r) => f2(r[2]) }, { name: 'Above the median class', num: 1, get: (r) => '+' + f2(r[1]), bar: (r) => r[1] }], sp)); } }
  const comp = card('How much of a sample it makes up', 'Mean share of labeled cells per donor; one mark per study', legend([['', 'var(--case)', 'Patients'], ['di', 'var(--ctl)', 'Control donors of the same studies']]), shareChart(rows),
    more('Every study as a table', table([{ name: 'Condition', get: (r) => r[0] }, { name: 'Study', get: (r) => r[1] }, { name: 'Group', get: (r) => r[2] }, { name: 'Tissue', get: (r) => r[3] }, { name: 'Donors', num: 1, get: (r) => r[4] }, { name: 'Share', num: 1, get: (r) => pcs(r[5]) }], flat, { find: 'Filter by condition or study' })),
    h('p', { class: 'note keep' }, 'Shares depend on how a study sorted its cells: compare patients with the controls of the same study.'));
  const markers = card('Marker genes', `among the three highest of all ${NC} classes`, table([{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Mean', num: 1, get: (r) => f2(r[1]) }, { name: 'Lead', num: 1, get: (r) => '+' + f2(r[2]), bar: (r) => r[2] }, { name: 'Rank', num: 1, get: (r) => r[3] }, { name: '% cells', num: 1, get: (r) => pct(r[4]) }], mk, { empty: 'No gene qualifies.' }),
    h('p', { class: 'note' }, `Mean: log1p(CP10k) in the healthy reference. Lead: how far the class is above the fifth-highest of the ${NC}; the list is ranked by it, so a gene shared by a few neighboring classes still counts and one that every class has does not. Rank 1: no class is higher. Genes expressed in at least a fifth of the cells of this class; ribosomal and mitochondrial genes are left out.`));
  return [
    plate([h('span', { class: 'eyebrow' }, `Cell class · ${c.lineage}`), h('h1', {}, cur),
      h('p', { class: 'lede' }, `${cap(listOf(Object.entries(c.tissues || {}).sort((x, y) => y[1] - x[1]).map(([t, n]) => t)))} of healthy donors.${c.sources === 1 ? ' A single source: treat with care.' : ''}`),
      h('div', { class: 'controls' }, pick(cur)),
      figureRow([fmt(c.cells), 'reference cells', 'after even sampling per donor'], [fmt(c.donors), 'healthy donors'], [String(c.sources), c.sources === 1 ? 'atlas' : 'independent atlases'], [String(Object.keys(c.tissues || {}).length), Object.keys(c.tissues || {}).length === 1 ? 'tissue' : 'tissues', Object.entries(c.tissues || {}).map(([t, n]) => `${t} ${fmt(n)}`).join(', ')])],
      plateMap((q) => (q === ci ? HERO_COLS[LIN[c.lineage]] || '#ffffff' : null), { lit: 0.95, size: 1.9, explore: slug(cur) }, h('div', { class: 'pcap' }, h('p', {}, `${cur} among all cells of the healthy reference. Select another cell to open its class.`)))),
    card('Where it sits', 'the conventional differentiation scheme',
      treeChart((q) => ({ v: q === ci ? 0.8 : 0.05, r: q === ci ? 0.4 : 0.03, tip: [CLS[q], [classLin(CLS[q])]] }), { highlight: cur }),
      h('p', { class: 'note' }, 'The scheme is the conventional one and serves as a drawing aid; it is not inferred from the data. ' + (M.umap ? 'The map above: ' + umapNote() : ''))),
    h('div', { class: 'grid2' }, markers, prot || comp),
    prot ? comp : null,
    from.length ? card('Healthy sources', `${count(from.length, 'atlas', 'atlases')} hold this class`, table([{ name: 'Atlas', get: atlasLink }, { name: 'Tissue', get: (r) => r.tissue }, { name: 'Cells of this class', num: 1, get: (r) => fmt(r.by[cur]), bar: (r) => r.by[cur] },
      { name: 'Publication', get: pubLink }, { name: 'Data set', get: dataLink }], from, { all: true })) : null,
  ];
}

/* ====================================================================== DISEASE */
/* which mutation cohorts, survival cohorts and cell-line group belong to a condition of the single-cell layer */
const DIS_X = { AML: [/^AML/, 'AML', 'AML'], MDS: [/^MDS/, null, null], 'MDS/MPN': [/^MDS/, null, null], CML: [null, null, 'CML and other MPN'], 'Essential thrombocythemia': [/^MPN/, null, 'CML and other MPN'], Myelofibrosis: [/^MPN/, null, 'CML and other MPN'],
  'B-ALL': [/^ALL/, 'B-ALL', 'B-ALL'], 'T-ALL': [/^ALL/, null, 'T-ALL'], CLL: [/^CLL/, null, null], 'Multiple myeloma': [/^Multiple myeloma/, 'Multiple myeloma', 'Multiple myeloma'], 'Plasma cell neoplasm': [/^Multiple myeloma/, 'Multiple myeloma', 'Multiple myeloma'],
  MGUS: [/^Multiple myeloma/, null, null], 'Smoldering myeloma': [/^Multiple myeloma/, null, null], 'Large B-cell lymphoma': [/^DLBCL/, 'DLBCL', 'Mature B-cell lymphoma'], 'LBCL after CAR-T': [/^DLBCL/, 'DLBCL', 'Mature B-cell lymphoma'],
  'Follicular lymphoma': [null, null, 'Mature B-cell lymphoma'], 'Classical Hodgkin lymphoma': [/Hodgkin/, null, 'Hodgkin lymphoma'], 'Sezary syndrome': [/Cutaneous T-cell/, null, 'Mature T/NK-cell neoplasm'], 'Mycosis fungoides': [/Cutaneous T-cell/, null, 'Mature T/NK-cell neoplasm'] };
async function diseaseLayers(cur, T) {
  const x = DIS_X[cur];
  if (!x) return null;
  const [mre, sdis, line] = x, cols = [];
  if (mre) { const Mu = await json('mutations.json'), ks = Mu.cohorts.map((c, k) => k).filter((k) => mre.test(Mu.cohorts[k]));
    if (ks.length) { const best = {};
      for (const [gi, list] of Object.entries(Mu.genes)) for (const [c, k, n] of list) if (ks.includes(c) && n >= 20 && k / n >= 0.02 && (!best[gi] || k / n > best[gi][0])) best[gi] = [k / n, k, n, c];
      const rows = Object.entries(best).sort((a, b) => b[1][0] - a[1][0]).slice(0, 12);
      cols.push(h('div', {}, h('h3', {}, 'Most often mutated'), table([{ name: 'Gene', get: (r) => geneLink(+r[0]) }, { name: 'Patients', num: 1, get: (r) => `${pct(r[1][0], 1)}` }, { name: 'Cohort', get: (r) => short(Mu.cohorts[r[1][3]], 30) }], rows, { empty: 'No gene at 2% or more.' }),
        h('p', { class: 'note' }, `Protein-changing mutations in ${ks.length} cohort${ks.length > 1 ? 's' : ''} (${ks.map((k) => Mu.cohorts[k]).join('; ')}); for each gene the cohort where it is most frequent.` + (/^(MGUS|Smoldering|Essential|Myelofibrosis|MDS\/MPN|LBCL after|Plasma cell)/.test(cur) ? ' The cohort is of the related overt disease, not of this condition itself.' : '')))); } }
  if (sdis) { const k = M.surv.findIndex((c) => c.disease === sdis && c.endpoint === 'overall survival');
    if (k >= 0) cols.push(h('div', {}, h('h3', {}, 'Expression and survival'), table([{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Hazard ratio per SD', num: 1, get: (r) => Math.exp(r[1]).toFixed(2) }, { name: 'z', num: 1, get: (r) => signed(r[2], 1) }], [...T.survival[k].adverse.slice(0, 6), ...T.survival[k].protective.slice(0, 6)]),
      h('p', { class: 'note' }, `${M.surv[k].cohort}: ${fmt(M.surv[k].n)} patients, ${fmt(M.surv[k].events)} deaths; the six strongest genes in each direction, one gene at a time, no covariates. `, h('a', { href: '#lists', onclick: () => { st.list = 'survival'; st.listk = k; } }, 'Full ranking'), '.'))); }
  if (line) { const k = M.depmap_groups.findIndex((g) => g.group === line);
    if (k >= 0 && T.dependency[k].length) cols.push(h('div', {}, h('h3', {}, 'Selective dependencies'), table([{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Gene effect', num: 1, get: (r) => f2(r[1]) }, { name: 'Against other cancers', num: 1, get: (r) => signed(r[2]) }], T.dependency[k].slice(0, 12)),
      h('p', { class: 'note' }, `CRISPR knock-out in ${M.depmap_groups[k].n} ${line} cell lines: genes these lines need more than non-blood cancer lines do. Cell lines, not patients. `, h('a', { href: '#lists', onclick: () => { st.list = 'dependency'; st.listk = k; } }, 'Full ranking'), '.'))); }
  if (!cols.length) return null;
  return card('The same disease in other layers', 'mutation cohorts, survival and cell lines; joined by disease name, not by patient', h('div', { class: cols.length >= 3 ? 'grid3' : 'grid2' }, cols),
    cur in TUMOR_LIN && M.packs && M.packs.sc ? h('p', {}, h('a', { href: '#targets-' + slug(cur) }, `Target finder: genes that set ${cur} cells apart from healthy blood cells`)) : null);
}
/* replicated findings listed for a condition (layer "evidence"), every kind together */
const foundIn = (name) => ((M.layers.evidence || {}).contexts || []).reduce((n, c) => n + (c[1] === name && c[6] ? c[4] + c[5] : 0), 0);
/* the picture of a condition: the healthy reference, each class colored by how many genes differ from the controls of the same study;
   where no comparison passes a gene, by the share of the class among the patients' cells */
function diseaseMap(cur, cons, Cm) {
  const best = {}; for (const c of cons) { const n = c.n_up + c.n_down; if (!best[c.label] || n > best[c.label].n) best[c.label] = { n, c }; }
  const mx = Math.max(0, ...Object.values(best).map((b) => b.n)), scale = (lo, hi) => h('div', { class: 'pscale' }, h('span', {}, lo), h('i', { class: 'ramp', style: `background:linear-gradient(to right, ${EOSIN.join(',')})` }), h('span', {}, hi));
  if (mx > 0) return plateMap((ci) => { const b = best[CLS[ci]]; return !b ? null : b.n ? eosin(Math.log(b.n) / Math.log(Math.max(2, mx))) : '#7d70a3'; },
    { tell: (ci) => { const b = best[CLS[ci]]; return b ? [b.n === 1 ? '1 gene differs' : `${fmt(b.n)} genes differ`, `${studyName(b.c.study)}, ${b.c.n_case} against ${b.c.n_control} donors`] : ['not compared']; }, explore: slug(cur) },
    h('div', { class: 'pcap' }, scale('1', count(mx, 'gene')), h('p', {}, 'Genes that differ from controls, the most in any one study. Gray: none, or not compared. More donors find more genes.')));
  const k = Cm.groups.map((g, j) => [g, j]).filter(([g]) => g.disease === cur), all = k.reduce((n, [g]) => n + g.donors, 0);
  if (!all) return null;
  const sh = CLS.map((c) => { const q = Cm.classes.indexOf(c); return q < 0 ? 0 : k.reduce((n, [g, j]) => n + Cm.share[j][q] * g.donors, 0) / all; }), top = Math.max(...sh);
  if (!(top > 0)) return null;
  return plateMap((ci) => (sh[ci] >= 0.001 ? eosin(Math.log(sh[ci] / 0.001) / Math.log(top / 0.001)) : null), { tell: (ci) => [`${pcs(sh[ci])} of the cells of patients`] },
    h('div', { class: 'pcap' }, scale('0.1%', `${pct(top)} of cells`), h('p', {}, 'What the samples of patients are made of, mean per donor. It depends on how the cells were sorted.')));
}
/* the classes on the wheel of the differentiation scheme (stage.js) */
function wheelBox() {
  const box = h('div', { class: 'cloudbox' });
  return cloudPlate(box, (E) => { if (!E.has('wheel')) wheelArrangement(E); return { look: lineageLook(E), names: wheelNames(E), scene: { ...WHEEL, at: (W, H) => ({ x: W * 0.5, y: H * 0.525, s: Math.min(W / 2 - (W < 600 ? 106 : 104), H / 2 - 116) }) } }; },
    { flat: () => flatMap(box, (ci) => HERO_COLS[LIN[classLin(CLS[ci])]] || '#b9aed3', { labels: true }) });
}
/* all conditions as discs of their cells (stage.js); circles sized by the number of studies where there is no WebGL2 */
function discBox() {
  const box = h('div', { class: 'cloudbox' });
  return cloudPlate(box, async (E) => { const Cm = await json('composition.json'); if (!E.has('discs')) discArrangement(E, Cm); return { look: E.discLook, names: discNames(E), scene: { ...DISCS, at: (W, H) => ({ x: W * 0.5, y: H * 0.51, s: Math.min((W - 16) / (2 * E.discs.w), (H - 44) / (2 * E.discs.h)) }) } }; }, { flat: () => { box.append(conditionPicture()); const c = box.nextSibling && box.nextSibling.querySelector('p'); if (c) c.textContent = 'One circle per condition; its area is the number of studies.'; } });
}
/* the replicated findings as discs of points (stage.js); one line per condition where there is no WebGL2 */
function findBox() {
  const box = h('div', { class: 'cloudbox' });
  return cloudPlate(box, (E) => { if (!E.has('findings')) findingArrangement(E); const F = E.findings; return { look: E.findingLook, names: findingNames(E), scene: { pos: 'findings', flat: true, exact: true, size: F.unit * 1.28, grow: 1, alpha: 0.95, glow: 0.55, at: (W, H) => ({ x: W * 0.5, y: H * 0.51, s: Math.min((W - 16) / (2 * F.w), (H - 40) / (2 * F.h)) }) } }; },
    { flat: () => { const by = {}; for (const c of M.layers.evidence.contexts) if (c[6]) { const o = (by[c[1]] ??= { name: c[1], up: 0, down: 0 }); o.up += c[4]; o.down += c[5]; } const L = Object.values(by).sort((a, b) => b.up + b.down - a.up - a.down).slice(0, 10), mx = L[0].up + L[0].down;
      box.append(h('div', { class: 'finds10' }, L.map((o) => [h('span', {}, o.name), h('i', {}, h('b', { style: `width:${((o.up / mx) * 100).toFixed(1)}%;background:var(--pos)` }), h('b', { style: `width:${((o.down / mx) * 100).toFixed(1)}%;background:var(--neg)` })), h('span', { class: 'v' }, fmt(o.up + o.down))]))); const c = box.nextSibling && box.nextSibling.querySelector('p'); if (c) c.lastChild.textContent = 'lowered. The ten conditions with the most findings.'; } });
}
/* the healthy people as points standing at their ages (stage.js); one bar per year of age where there is no WebGL2 */
function peopleBox() {
  const box = h('div', { class: 'cloudbox' });
  return cloudPlate(box, (E) => { if (!E.has('people')) peopleArrangement(E); const P = E.people; return { look: E.peopleLook, names: peopleNames(E), scene: peopleScene(E, (W, H) => ({ x: W * 0.5, y: H * 0.46, s: Math.min((W - 90) / (2 * P.w), (H - 150) / (2 * P.h)) })) }; }, { flat: () => box.append(agePicture()) });
}
function agePicture() {
  const A = M.layers.ranges.ages, top = Math.max(...A.count);
  return h('div', { class: 'agebars', role: 'img', 'aria-label': `Healthy people per year of age, from ${A.youngest_months} months to ${A.oldest} years; at most ${top} at one age` },
    h('div', { class: 'bars' }, A.count.map((k) => h('i', { style: `height:${((k / top) * 100).toFixed(1)}%` }))), h('div', { class: 'ax' }, h('span', {}, `${A.youngest_months} months`), h('span', {}, `${A.oldest} years`)));
}
/* every condition in one table: the way in when no condition is named */
function vDiseases() {
  const has = (d) => M.studies.filter((x) => x.diseases.split('; ').includes(d) && x.controls > 0).length;
  const rows = M.diseases.map((d) => ({ ...d, own: has(d.disease), found: foundIn(d.disease) }));
  const S = { 'Non-malignant blood disorder': 'Non-malignant', 'Clonal and pre-malignant': 'Pre-malignant' };
  return [plate([h('h1', {}, `${rows.length} conditions`), h('p', { class: 'lede' }, `Blood cancers, blood disorders, infection and immune disease in ${M.numbers.studies} single-cell studies, all read against one healthy reference.`),
    figureRow([fmt(M.numbers.donors), 'donors'], [fmt(M.numbers.cells), 'cells'], [fmt(rows.filter((r) => r.studies > 1).length), 'in 2+ studies', 'conditions in two studies or more'], M.layers.evidence ? [fmt(rows.filter((r) => r.found).length), 'replicated', 'conditions with a finding that two cohorts or more show and none contradicts'] : null)],
    h('div', { class: 'platepic big' }, discBox(), h('div', { class: 'pcap' }, h('p', {}, 'Area: cells of patients. Rings: the lineages they belong to; gray cells were given no class. An open ring: shares not shown, because the samples were sorted or handled apart.'))), true),
  h('section', { class: 'browse' }, table([{ name: 'Condition', get: (r) => h('a', { class: 'big', href: '#disease-' + slug(r.disease) }, r.disease) }, { name: 'Kind', get: (r) => S[r.kind] || r.kind }, { name: 'Studies', num: 1, get: (r) => r.studies, bar: (r) => r.studies }, { name: 'With own controls', num: 1, get: (r) => r.own },
    { name: 'Patients', num: 1, get: (r) => fmt(r.donors) }, { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }, ...(M.layers.evidence ? [{ name: 'Replicated findings', num: 1, get: (r) => (r.found ? fmt(r.found) : '–'), bar: (r) => r.found, color: () => 'var(--case)' }] : [])],
    rows, { all: true, find: 'Filter by name', facets: M.disease_groups.map((k) => [S[k] || k, (r) => r.kind === k]) }),
    M.layers.arrays ? h('p', { class: 'note keep' }, `${M.layers.arrays.numbers.diseases_new} more conditions have no single-cell study here and are covered by bulk series: `, h('a', { href: '#cohorts' }, 'Bulk cohorts with controls'), '.') : null)];
}
async function vDisease(arg) {
  if (!arg) return vDiseases();
  const [T, Cm] = await Promise.all([json('tops.json'), json('composition.json')]);
  const pick = (value, ...first) => select('Condition', [...first, ...M.disease_groups.map((k) => ({ group: k, options: M.diseases.filter((d) => d.kind === k).map((d) => d.disease) })).filter((o) => o.options.length)], value, (v) => v && (location.hash = '#disease-' + slug(v)), 'disease-pick');
  const named = bySlug(M.diseases, arg, (d) => d.disease);
  if (arg && !named) return notFound('Condition', arg, pick('', CHOOSE));
  const cur = (named || M.diseases.find((d) => d.disease === st.disease) || M.diseases[0]).disease;
  st.disease = cur;
  const studies = M.studies.filter((x) => x.diseases.split('; ').includes(cur));
  const sid = new Set(studies.map((x) => x.id));
  const other = await diseaseLayers(cur, T).catch((e) => { console.error(e); return null; });
  const plugD = [], lead = []; for (const x of PLUG) { const node = await plugCall(x, 'disease', cur); if (node) (x.id === 'evidence' ? lead : plugD).push(...[node].flat()); }      // a layer may give more than one card
  const plugG = []; for (const x of PLUG) { const it = await plugCall(x, 'diseaseGlance', cur); if (it) (x.id === 'evidence' ? plugG.unshift(it) : plugG.push(it)); }
  const linNames = [...M.lineages.map((l) => l.name), 'Unassigned'];
  const linOf = Cm.classes.map((c) => (c === 'Unassigned' ? M.lineages.length : LIN[classLin(c)]));
  const gs = Cm.groups.map((g, j) => [g, j]).filter(([g]) => sid.has(g.study) && (g.disease === cur || isCtl(g.disease)) && g.donors >= 2);
  const comp = h('div', { class: 'rows mix' }, gs.map(([g, j], at) => {
    const sh = new Array(linNames.length).fill(0); Cm.share[j].forEach((v, k) => (sh[linOf[k]] += v));
    const bar = h('div', { class: 'stack' }, sh.map((v, k) => (v > 0.002 ? tipOn(h('i', { style: `flex:${v} 1 0;background:${k < M.lineages.length ? `var(--s${k + 1})` : 'var(--other)'}` }), () => [pct(v, 1), [linNames[k], `${studyName(g.study)}, ${g.disease === 'healthy' ? 'healthy donors' : g.disease}`]]) : null)));
    const again = at && gs[at - 1][0].study === g.study && gs[at - 1][0].tissue === g.tissue;
    return [h('div', { class: 'lab two' + (again ? ' again' : '') }, again ? null : studyName(g.study), h('small', {}, `${isCtl(g.disease) ? ctlWord(g.disease) : 'patients'}, ${g.tissue}`)), bar, h('div', { class: 'val' }, `n=${g.donors}`)];
  }));
  const tests = Cm.tests.filter((t) => t.disease === cur).sort((x, y) => x.p - y.p);
  const noComp = (Cm.withheld || []).filter((w) => w.diseases.includes(cur));
  const cons = M.contrasts1.filter((c) => c.disease === cur).sort((x, y) => y.n_up + y.n_down - x.n_up - x.n_down);
  const hits = cons.filter((c) => c.n_up + c.n_down > 0), conStudies = new Set(cons.map((c) => c.study)).size, few = cons.length ? `${Math.max(...cons.map((c) => c.n_case))} patients against ${Math.max(...cons.map((c) => c.n_control))} controls at most` : '';
  if (!cons.some((c) => c.id === st.contrast)) st.contrast = cons.length ? cons[0].id : null;
  const sig = tests.filter((t) => t.fdr < 0.05);
  const testCols = [{ name: 'Study', get: (r) => studyName(r.study) }, { name: 'Cell class', get: (r) => h('a', { href: '#cells-' + slug(r.label) }, r.label) }, { name: 'Patients', num: 1, get: (r) => pcs(r.median_case) }, { name: 'Controls', num: 1, get: (r) => pcs(r.median_control) },
    { name: 'log2 ratio', num: 1, get: (r) => h('span', { class: 'pill ' + (r.fdr < 0.05 ? (r.log2_ratio > 0 ? 'up' : 'down') : '') }, (r.log2_ratio > 0 ? '+' : '') + f2(r.log2_ratio)) }, { name: 'FDR', num: 1, get: (r) => fp(r.fdr) }];
  /* the summary: what holds in more than one cohort first, then one line per kind of evidence; a line opens its card */
  const toCard = (to) => (e) => { if (to[0] === '#') return; e.preventDefault(); const el = [...document.querySelectorAll('#main section.card')].find((c) => (c.querySelector(':scope > header h2') || {}).textContent === to); if (el) jumpTo(el); };
  const gl = ([to, layer, head, sub, pic]) => h('a', { class: 'gl', href: to[0] === '#' ? to : '#disease-' + slug(cur), onclick: toCard(to) }, h('span', { class: 'k' }, layer), pic || null, h('b', {}, head), h('span', { title: sub }, brief(sub)));
  const glance = [...plugG.slice(0, 1),
    !cons.length ? ['Studies', 'Single cells, within a study', 'No controls of its own', `${studies.length} ${studies.length === 1 ? 'study' : 'studies'}, none with three healthy donors of its own: patients are compared with the healthy reference only`]
      : hits.length ? ['Genes that change, within a study', 'Single cells, within a study', `Genes change in ${hits.length} of ${count(cons.length, 'comparison')}`, `patients against controls of the same study, ${conStudies} ${conStudies === 1 ? 'study' : 'studies'}; most in ${cons[0].label}: ${fmt(cons[0].n_up)} up, ${fmt(cons[0].n_down)} down`, PIC.split([[hits.length, 'var(--link)']], cons.length, `${hits.length} of ${cons.length} comparisons with a gene that changes`)]
        : ['Genes that change, within a study', 'Single cells, within a study', 'No gene passes', `${count(cons.length, 'comparison')} in ${conStudies} ${conStudies === 1 ? 'study' : 'studies'}, ${few}: not evidence of no change`],
    !tests.length ? null : sig.length ? ['Composition by lineage', 'Composition', `${sig.length} cell share${sig.length > 1 ? 's differ' : ' differs'}`, `${sig[0].label}: ${pcs(sig[0].median_case)} of cells in patients against ${pcs(sig[0].median_control)} in the controls of the same study` + (sig.length > 1 ? `; ${sig.length - 1} more` : ''), ((u) => PIC.split([[u, 'var(--pos)'], [sig.length - u, 'var(--neg)']], tests.length, `${u} shares higher in patients, ${sig.length - u} lower, of ${tests.length} tested`))(sig.filter((r) => r.median_case > r.median_control).length)]
      : ['Composition by lineage', 'Composition', 'No cell share differs', `${tests.length} tests against the controls of the same study; none at FDR 5%`],
    ...plugG.slice(1)].filter(Boolean);
  const top = st.contrast !== null ? T.contrasts[st.contrast] : null, cc = cons.find((c) => c.id === st.contrast);
  const repKeys = Object.keys(T.replication).filter((k) => k.startsWith(cur + '|')).map((k) => k.split('|')[1]);
  const nst = (k) => Math.max(0, ...['up', 'down'].flatMap((d) => T.replication[cur + '|' + k][d].slice(0, 1).map((r) => r[1])));
  if (!repKeys.includes(st.dcls)) st.dcls = [...repKeys].sort((x, y) => nst(y) - nst(x))[0] || null;
  const rep = st.dcls ? T.replication[cur + '|' + st.dcls] : null;
  const carry = (o) => (o && o.skipped && o.skipped[0] + o.skipped[1] ? ` Left out: ${o.skipped[0]} higher and ${o.skipped[1]} lower genes that belong to another lineage (in the healthy reference this class has under a tenth of their level elsewhere). When one population dominates a sample or is missing from it, its RNA leaks into, or is missing from, every droplet.` : '') +
    (o && o.sex ? ` Also left out: ${o.sex} gene${o.sex > 1 ? 's' : ''} of the Y chromosome or of X inactivation, which follow the share of women in each group, not the disease.` : '');
  const dc = M.diseases.find((d) => d.disease === cur) || { studies: studies.length }, found = foundIn(cur);
  return [
    plate([h('span', { class: 'eyebrow' }, dc.kind || ''), h('h1', {}, cur),
      h('p', { class: 'lede' }, `In ${dc.studies} single-cell ${dc.studies === 1 ? 'study' : 'studies'}${dc.deposits > dc.studies ? ` (${dc.deposits} deposits: ${dc.deposits - dc.studies === 1 ? 'one cohort is in two' : 'some cohorts are in two'})` : ''} of ${listOf([...new Set(studies.flatMap((x) => x.tissues.split('; ')))])}; ${((k) => (k === studies.length ? (k === 1 ? 'it has' : k === 2 ? 'both have' : `all ${k} have`) : k ? `${k} of them ${k === 1 ? 'has' : 'have'}` : 'none of them has'))(studies.filter((x) => x.controls > 0).length)} control donors of ${studies.length === 1 ? 'its' : 'their'} own.`),
      h('div', { class: 'controls' }, pick(cur)),
      figureRow([fmt(dc.studies), dc.studies === 1 ? 'study' : 'studies'], dc.donors ? [fmt(dc.donors), 'patients', 'people with this condition in the single-cell studies'] : null, dc.cells ? [fmt(dc.cells), 'cells', 'cells of these patients'] : null, found ? [fmt(found), found === 1 ? 'replicated finding' : 'replicated findings', 'two cohorts or more agree, none against'] : null)],
      diseaseMap(cur, cons, Cm)),
    glance.length ? h('section', { class: 'card glancecard' }, h('header', {}, h('h2', {}, 'At a glance'), h('span', { class: 'sub' }, 'Select a line to see the data behind it')), h('div', { class: 'glance' }, glance.map(gl))) : null,
    ...lead,
    card('Studies', `${studies.length} with this condition`, table([{ name: 'Study', get: (r) => studyName(r.id) }, { name: 'Tissue', get: (r) => r.tissues }, { name: 'Donors', num: 1, get: (r) => r.donors }, { name: 'Controls', num: 1, get: (r) => r.controls || 0 }, ...(studies.some((r) => r.controls && r.control_kind && !/^(healthy|normal) (donors|children)$/.test(r.control_kind)) ? [{ name: 'Control group', get: (r) => (r.controls ? r.control_kind || 'healthy donors' : '') }] : []), { name: 'Cells', num: 1, get: (r) => fmt(r.cells) },
      { name: 'Cells given a class', num: 1, get: (r) => pct(r.assigned) }, { name: 'Far from any healthy cell', num: 1, get: (r) => pct(r.novel) }, { name: 'Paper and data set', get: deposit }], studies),
    studyCautions(studies),
    h('p', { class: 'note' }, 'Far from any healthy cell: share of cells whose distance to their reference neighbors exceeds the 99th percentile seen in unseen healthy donors (1% expected by chance). High values mark malignant or otherwise unusual cells; they get no class unless they still resemble one.')),
    card('Composition by lineage', 'mean share of all cells per donor', legend([...M.lineages.map((l, k) => ['sq', `var(--s${k + 1})`, l.name]), ['sq', 'var(--other)', 'Unassigned']]), comp,
      sig.length ? h('h3', {}, 'Cell shares that differ from the control donors of the same study') : null,
      sig.length ? table(testCols, sig) : tests.length ? h('p', { class: 'empty' }, `No cell share differs from the control donors of the same study at FDR 5% (${tests.length} tests).`) : h('p', { class: 'note' }, 'No study of this condition has three healthy donors of its own, so composition is shown without a test.'),
      tests.length > sig.length ? more(`All ${tests.length} tests`, table(testCols, tests)) : null,
      noComp.length ? h('p', { class: 'note' }, 'Cell shares are not drawn or compared for ' + noComp.map((w) => `${studyName(w.study)} (${w.why})`).join('; ') + '.') : null),
    card('Genes that change, within a study', 'patients against control donors of the same study, per cell class',
      !cons.length ? h('p', { class: 'empty' }, 'No study of this condition includes at least three healthy donors of its own.')
        : !hits.length ? h('p', { class: 'empty' }, `No gene passes FDR 5% and a twofold change in ${cons.length === 1 ? 'the one comparison' : `any of the ${cons.length} comparisons`} (${conStudies} ${conStudies === 1 ? 'study' : 'studies'}, ${few}). With so few donors this is not evidence of no change.`)
          : h('div', { class: 'controls' }, select('Contrast', cons.map((c) => [c.id, `${studyName(c.study)}: ${c.label} (${c.n_case} vs ${c.n_control} donors; ${c.n_up} up, ${c.n_down} down)`]), st.contrast, (v) => { st.contrast = +v; render(); }, 'contrast-pick')),
      top && hits.length ? h('div', { class: 'grid2' }, h('div', {}, h('h3', {}, 'Higher in patients'), top.up.length ? moved(namedFirst(top.up), 1, { q: 2 }) : h('p', { class: 'empty' }, 'None at FDR 5%.')), h('div', {}, h('h3', {}, 'Lower in patients'), top.down.length ? moved(namedFirst(top.down), -1, { q: 2 }) : h('p', { class: 'empty' }, 'None at FDR 5%.'))) : null,
      (M.controls_differ || []).filter((w) => w.diseases.includes(cur)).map((w) => h('p', { class: 'note keep' }, `Not compared with its own controls: ${studyName(w.study)}, because ${w.why}. It is compared with the pooled healthy reference below.`)),
      cc && hits.length ? h('p', { class: 'note keep' }, `${fmt(cc.genes_tested)} genes tested; ${fmt(cc.n_up)} higher and ${fmt(cc.n_down)} lower at FDR 5% and a twofold change. Listed: genes at FDR 5%, at most the 30 with the strongest statistic in each direction, with their log2 fold change; loci without a gene name come last.` + carry(top)) : null),
    card('Genes that change in every study', 'each study against the healthy reference; agreement across studies is the evidence',
      repKeys.length ? h('div', { class: 'controls' }, select('Cell class', repKeys.map((k) => [k, `${k} (${nst(k)} studies)`]), st.dcls, (v) => { st.dcls = v; render(); }, 'rep-class')) : h('p', { class: 'empty' }, 'Fewer than two independent studies cover any one cell class in this condition.'),
      rep ? h('div', { class: 'grid2' }, h('div', {}, h('h3', {}, 'Higher in all studies'), moved(namedFirst(rep.up), 1, { n: 1, v: 2 })), h('div', {}, h('h3', {}, 'Lower in all studies'), moved(namedFirst(rep.down), -1, { n: 1, v: 2 }))) : null,
      rep && nst(st.dcls) < 3 ? h('p', { class: 'note' }, h('b', {}, 'Two studies only: a lead, not a replicated finding. '), 'Listed are genes that move the same way by at least twofold in both.') : null,
      rep ? h('p', { class: 'note' }, carry(rep).trim() + (carry(rep) ? ' ' : '') + 'Beside each gene: studies in agreement out of studies in which it was measured, and the median log2 fold change; loci without a gene name come last. Reference and patients come from different laboratories, so a consistent sign can still reflect how patient samples are handled; within-study contrasts above do not have that problem.') : null),
    other, ...plugD,
  ];
}

/* ====================================================================== PROTEIN */
async function vProtein(arg) {
  const P = await json('protein.json');
  const pick = (value, ...first) => select('Antibody', [...first, ...P.antibodies.map((x) => x.antibody).sort((x, y) => x.localeCompare(y, 'en', { numeric: true }))], value, (v) => v && (location.hash = '#protein-' + slug(v)), 'ab-pick');
  let i = P.antibodies.indexOf(bySlug(P.antibodies, arg, (a) => a.antibody));
  if (arg && i < 0) return notFound('Antibody', arg, pick('', CHOOSE));
  if (i < 0) i = P.antibodies.findIndex((a) => a.antibody === (st.ab || 'CD19'));
  if (i < 0) i = 0;
  const a = P.antibodies[i]; st.ab = a.antibody;
  const sm = P.summary;
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Surface protein, CITE-seq'), h('h1', {}, 'Protein on the same cells as the RNA'),
      h('p', { class: 'lede' }, `${fmt(sm.cells)} healthy marrow cells of ${sm.donors} donors, measured at four sites with ${sm.antibodies} antibodies. The RNA of each cell is mapped to the reference; its protein is then summarized by the class the RNA received.`)),
    h('div', { class: 'tiles' }, tile(pct(sm.labeled, 0), 'cells given a class'), tile(`${sm.expected_top1} of ${sm.expected_tested}`, 'textbook markers', 'highest in the class that should carry them'), tile(pct(sm.class_agreement, 1), 'agree with the submitters', `class level, ${fmt(sm.class_agreement_n)} cells`), tile(f2(sm.rna_protein_rho), 'RNA to protein', 'median Spearman across classes')),
    card(`Antibody ${a.antibody}`, a.gene ? `gene ${a.gene}; RNA to protein correlation ${f2(a.rna_protein_rho)}` : null,
      h('div', { class: 'controls' }, pick(a.antibody), a.gene_index >= 0 ? geneLink(a.gene_index, `Open gene ${a.gene}`) : null),
      proteinRows(P, i), h('p', { class: 'note' }, 'Centered log ratio of antibody counts, averaged over batches. Dashed line: the highest isotype control in the same class.')),
    card('Do the transferred classes carry the right proteins?', 'a test that uses no RNA', table([{ name: 'Antibody', get: (r) => h('a', { href: '#protein-' + slug(r.antibody) }, r.antibody) }, { name: 'Expected on', get: (r) => r.expected }, { name: 'Highest in', get: (r) => r.top_class },
      { name: 'Rank of the expected class', num: 1, get: (r) => r.best_rank_of_expected }, { name: 'Above isotype, expected', num: 1, get: (r) => f2(r.above_isotype_in_expected) }, { name: 'Above isotype, other classes', num: 1, get: (r) => f2(r.above_isotype_elsewhere) }], P.check)),
    card('All antibodies', `${P.antibodies.length} in the panel`, table([{ name: 'Antibody', get: (r) => h('a', { href: '#protein-' + slug(r.antibody) }, r.antibody) }, { name: 'Gene', get: (r) => (r.gene_index >= 0 ? geneLink(r.gene_index) : r.gene || '–') }, { name: 'Highest in', get: (r) => r.top_class },
      { name: 'Lead over the median class', num: 1, get: (r) => '+' + f2(r.top_specificity) }, { name: 'RNA to protein rho', num: 1, get: (r) => f2(r.rna_protein_rho ?? NaN) }], [...P.antibodies].sort((x, y) => y.top_specificity - x.top_specificity))),
  ];
}

/* ====================================================================== RANKINGS */
async function vLists() {
  const T = await json('tops.json');
  const modes = { survival: 'Survival', dependency: 'Dependency in blood-cancer lines' };
  if (!(st.list in modes)) st.list = 'survival';
  let body;
  if (st.list === 'survival') {
    if (st.listk >= M.surv.length) st.listk = 0;
    const c = M.surv[st.listk], t = T.survival[st.listk];
    const tb = (rows) => table([{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Hazard ratio per SD', num: 1, get: (r) => Math.exp(r[1]).toFixed(2) }, { name: 'z', num: 1, get: (r) => f2(r[2]) }, { name: 'P', num: 1, get: (r) => pzText(r[2]) }], rows.slice(0, 25));
    body = [h('div', { class: 'controls' }, select('Cohort and endpoint', M.surv.map((x, k) => [k, `${x.disease}: ${x.cohort}, ${x.endpoint} (${x.age}; ${fmt(x.n)} patients, ${fmt(x.events)} events)`]), st.listk, (v) => { st.listk = +v; render(); }, 'surv-pick')),
      h('div', { class: 'grid2' }, card('Higher expression, shorter survival', null, tb(t.adverse)), card('Higher expression, longer survival', null, tb(t.protective))),
      h('p', { class: 'note' }, `Cox model per standard deviation of log expression, one gene at a time, no covariates. ${c.cohort}: ${c.disease}, ${c.age}. Open a gene to see the model with covariates and whether other cohorts agree: that is the test that counts. A disease with one cohort has no such test.`)];
  } else {
    if (st.listk >= M.depmap_groups.length) st.listk = 0;
    const g = M.depmap_groups[st.listk];
    body = [h('div', { class: 'controls' }, select('Cell-line group', M.depmap_groups.map((x, k) => [k, `${x.group} (${x.n} lines)`]), st.listk, (v) => { st.listk = +v; render(); }, 'dep-pick')),
      card(`Selective dependencies: ${g.group}`, 'needed in this group, less so in other cancer lines', table([{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Median gene effect', num: 1, get: (r) => f2(r[1]) }, { name: 'Difference from other cancer lines', num: 1, get: (r) => f2(r[2]) }], T.dependency[st.listk].slice(0, 40), { empty: 'This group is the comparison itself.' })),
      h('p', { class: 'note' }, 'DepMap Chronos gene effect; ranked by the gap between the median of the group and the median of all non-blood cancer lines, among genes with a group median below -0.5. Small groups (under 10 lines) give unstable ranks.')];
  }
  return [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Rankings'), h('h1', {}, modes[st.list])),
    h('div', { class: 'seg', role: 'group', 'aria-label': 'Ranking' }, Object.entries(modes).map(([k, v]) => h('button', { type: 'button', 'aria-pressed': String(k === st.list), onclick: () => { st.list = k; st.listk = 0; render(); } }, v))), ...body,
    h('p', { class: 'note' }, 'Marker genes of each cell class are on the Cell types page; genes that change in a disease are on the Disease page.')];
}

/* ====================================================================== DATA */
async function vStudies() {
  const C = M.chromatin, MO = M.mouse ? await json('mouse.json') : null, Mu = await json('mutations.json'), MD = M.mouse && M.mouse.models ? await json('models.json') : null;
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Data'), h('h1', {}, 'What the atlas is made of'), h('p', { class: 'lede' }, 'Every data set is public. The atlas adds harmonized labels, one reference model, donor-level summaries and the checks reported under Benchmark.'),
      figureRow([fmt(M.numbers.studies), 'single-cell studies'], [String(M.sources.length), 'healthy atlases'], hc() ? [String(hc().cohorts), 'healthy cohorts'] : null, M.layers.arrays ? [String(M.layers.arrays.numbers.series), 'bulk series'] : null, [String(M.numbers.survival_cohorts), 'survival cohorts'], [fmt(allCells()), 'single cells'])),
    M.copy_note ? card('This copy of the data', 'what the full folder holds and this one does not', h('p', { class: 'note' }, M.copy_note)) : null,
    downloadsCard(),
    termsCard(),
    card('Healthy reference', `${M.sources.length} atlases, ${fmt(M.numbers.ref_donors)} donors, ${fmt(M.numbers.ref_cells)} cells after even sampling`, table([{ name: 'Atlas', get: atlasLink }, { name: 'Tissue', get: (r) => r.tissue }, { name: 'Donors', num: 1, get: (r) => fmt(r.donors) }, { name: 'Cells used', num: 1, get: (r) => fmt(r.cells) }, { name: 'Classes', num: 1, get: (r) => r.classes },
      { name: 'Publication', get: pubLink }, { name: 'Data set', get: dataLink }], [...M.sources].sort((x, y) => y.cells - x.cells)),
      h('h3', {}, 'By tissue'), table([{ name: 'Tissue', get: (r) => cap(r.tissue) }, { name: 'Atlases', num: 1, get: (r) => r.sources }, { name: 'Donors', num: 1, get: (r) => fmt(r.donors) }, { name: 'Cells used', num: 1, get: (r) => fmt(r.cells) }, { name: 'Classes', num: 1, get: (r) => r.classes }], M.tissues),
      h('p', { class: 'note keep' }, h('a', { href: '#healthy' }, 'All healthy donors'), ': these atlases, the control donors of the disease studies and the further healthy data, each with its paper and deposit.'),
      h('p', { class: 'note' }, 'A person who gave several tissues, or whose cells were deposited in more than one atlas, is counted once and is held out of training as a whole.')),
    card('Disease layer, single cell', `${M.numbers.studies} studies` + (M.studies.length > M.numbers.studies ? `, and ${M.studies.length - M.numbers.studies} sets of healthy donors only` : ''), table([{ name: 'Study', get: (r) => studyName(r.id) }, { name: 'Condition', get: (r) => r.diseases || 'healthy donors only' }, { name: 'Tissue', get: (r) => r.tissues }, { name: 'Donors', num: 1, get: (r) => r.donors }, { name: 'Controls', num: 1, get: (r) => r.controls },
      { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }, { name: 'Given a class', num: 1, get: (r) => pct(r.assigned) }, { name: 'Assay', get: (r) => r.assay }, { name: 'Paper and data set', get: deposit }], M.studies),
      h('p', { class: 'note keep' }, 'Who the control donors of a study are: ', h('a', { href: '#healthy--Control-donors-of-the-disease-studies' }, 'Healthy donors'), '.'),
      studyCautions(M.studies),
      h('p', { class: 'note' }, `Data set: where the counts were taken from — a CZ CELLxGENE Discover collection for ${M.studies.filter((x) => !/^(GEO|ArrayExpress|Zenodo) /.test(x.collection)).length} studies, the GEO or ArrayExpress record itself for ${M.studies.filter((x) => /^(GEO|ArrayExpress) /.test(x.collection)).length}` + (M.studies.some((x) => /^Zenodo /.test(x.collection)) ? `, and the files of the inflammation atlas on Zenodo for ${M.studies.filter((x) => /^Zenodo /.test(x.collection)).length}` : '') + `. The AML studies were gathered and re-processed by the AML scAtlas collection; cite the original study as well as the collection.`)),
    card('Survival cohorts', 'expression at diagnosis', table([{ name: 'Cohort', get: (r) => r.cohort }, { name: 'Disease', get: (r) => r.disease }, { name: 'Endpoint', get: (r) => r.endpoint }, { name: 'Age', get: (r) => r.age }, { name: 'Covariates', get: (r) => r.adjusted_for || '–' }, { name: 'Patients', num: 1, get: (r) => fmt(r.n) }, { name: 'Events', num: 1, get: (r) => fmt(r.events) }], M.surv)),
    h('div', { class: 'grid2' },
      card('Bulk RNA-seq cohorts', 'Genomic Data Commons, one sample per patient and stage', table([{ name: 'Cohort', get: (r) => r.cohort }, { name: 'Disease', get: (r) => r.disease }, { name: 'Stage', get: (r) => r.stage }, { name: 'Age', get: (r) => r.age }, { name: 'Patients', num: 1, get: (r) => fmt(r.n) }], M.bulk_groups)),
      h('div', { style: 'display:flex;flex-direction:column;gap:18px' },
        card('Sorted populations', 'bulk RNA-seq of flow-sorted cells', table([{ name: 'Data set', get: (r) => r[0] }, { name: 'Populations', num: 1, get: (r) => r[1] }, { name: 'Samples', num: 1, get: (r) => r[2] }], Object.entries(M.sorted_groups.reduce((o, g) => { (o[g.source] ??= [0, 0])[0]++; o[g.source][1] += g.n; return o; }, {})).map(([k, v]) => [k, v[0], v[1]]))),
        C ? card('Chromatin', null, table([{ name: 'Data set', get: (r) => r[0] }, { name: 'Content', get: (r) => r[1] }], [['Marrow multiome, GSE194122', `${fmt(C.summary.multiome.nuclei)} nuclei of ${C.summary.multiome.donors} donors; ${fmt(C.summary.multiome.peaks)} peaks; ${C.summary.multiome.classes} classes`],
          ['Sorted populations and AML, GSE74912', `${C.summary.sorted.samples} samples in ${C.summary.sorted.groups} groups; ${fmt(C.summary.sorted.peaks)} peaks`]])) : null,
        card('Function and genome', null, table([{ name: 'Layer', get: (r) => r[0] }, { name: 'Content', get: (r) => r[1] }], [['CRISPR dependency', `DepMap Chronos, ${fmt(M.numbers.depmap_lines)} cancer lines in ${M.depmap_groups.length} groups`], ['Ex vivo drug response', `BeatAML and FIMM AML samples, ${M.numbers.drugs} compounds`],
          ['Mutations', `cBioPortal, ${M.numbers.mutation_cohorts} cohorts, ${fmt(M.numbers.mutation_patients)} patients (table below)`], ['Karyotype', 'Mitelman database, whole-chromosome gains and losses in ten disease families'],
          ...(M.proteome ? [['Proteome, sorted cells', h('span', {}, `${M.proteome.summary.sorted_populations} populations, ${M.proteome.summary.sorted_samples} samples, ${fmt(M.proteome.summary.sorted_genes)} proteins; Rieckmann 2017, `, h('a', { href: 'https://doi.org/10.1038/ni.3693', rel: 'noopener' }, '10.1038/ni.3693'))],
            ['Proteome, cell lines', h('span', {}, `${M.proteome.summary.ccle_lines} lines, ${M.proteome.summary.ccle_blood_lines} of blood cancers; Nusinow 2020, `, h('a', { href: 'https://doi.org/10.1016/j.cell.2019.12.023', rel: 'noopener' }, '10.1016/j.cell.2019.12.023'))]] : []),
          ...(M.genetics ? [['Mendelian phenotypes', `Human Phenotype Ontology ${M.genetics.hpo_version}: ${fmt(M.genetics.hpo_genes)} genes, ${fmt(M.genetics.hpo_diseases)} diseases, ${fmt(M.genetics.hpo_terms)} blood or immune terms`],
            ['Association signals', `NHGRI-EBI GWAS Catalog: ${fmt(M.genetics.gwas_genes)} genes, ${M.genetics.gwas_traits} traits`]] : [])])))),
    card('Mutation cohorts', 'cBioPortal; patients with a protein-changing mutation over patients sequenced', table([{ name: 'Cohort', get: (r) => r[0] }, { name: 'Assay', get: (r) => r[1] }], Mu.cohorts.map((c, k) => [c, Mu.assays[k]]))),
    MO ? card('Mouse', 'healthy wild-type mice; sorted populations, single cells, mutant phenotypes', table([{ name: 'Data set', get: (r) => r.name }, { name: 'Kind', get: (r) => r.kind }, { name: 'Content', get: (r) => r.content.replace(/^1 labels\b/, '1 label') }, { name: 'Accession', get: (r) => short(r.accession, 60) },
      { name: 'Publication', get: (r) => (r.doi ? h('a', { href: 'https://doi.org/' + r.doi, rel: 'noopener' }, r.doi) : '–') }], MO.sources)) : null,
    MD ? card('Mouse disease models', 'single-cell series of mutant, aged or challenged mice; each compared with its own controls',
      table([{ name: 'Series', get: (r) => geoLink(r.series) }, { name: 'Models', get: (r) => h('a', { href: modelHref(MD.models.find((m) => m.series === r.series)) }, short(r.models, 90)) }, { name: 'Cells sequenced', get: (r) => short(r.selection, 50) },
        { name: 'Animals, model vs control', num: 1, get: (r) => `${r.case_animals} vs ${r.control_animals}` }, { name: 'Cells', num: 1, get: (r) => fmt(r.cells_kept) }, { name: 'Given a group', num: 1, get: (r) => pct(r.cells_assigned / Math.max(1, r.cells_clustered)) },
        { name: 'Publication', get: (r) => (r.doi ? h('a', { href: 'https://doi.org/' + r.doi.split('; ')[0], rel: 'noopener' }, r.publication ? r.publication.split('; ')[0] : r.doi.split('; ')[0]) : r.pmid ? h('a', { href: 'https://pubmed.ncbi.nlm.nih.gov/' + r.pmid.split('; ')[0] + '/', rel: 'noopener' }, 'PubMed ' + r.pmid.split('; ')[0]) : '–') }], MD.series)) : null,
    (M.controls_differ || []).length ? card('Studies not compared with their own controls', `the control donors lie further from the healthy reference than the patients by more than ${pct(M.control_gap)} of cells`, table([{ name: 'Study', get: (r) => studyName(r.study) }, { name: 'Condition', get: (r) => r.diseases.join(', ') }, { name: 'Why', get: (r) => cap(r.why) }], M.controls_differ),
      h('p', { class: 'note' }, 'Healthy controls should resemble the healthy reference at least as well as patients do. Where they do not, the two arms were handled differently, and a comparison between them would show the handling. These studies are compared with the pooled reference only. The rule was added after two studies gave thousands of genes lower in patients in every cell class; it looks at the controls, not at the result, and is applied to every study.')) : null,
    (M.held || []).length ? card('Built but not shown', 'studies that were downloaded and mapped, and then held back', table([{ name: 'Study', get: (r) => r.name }, { name: 'Deposit', get: (r) => r.accession }, { name: 'Why it is not shown', get: (r) => cap(r.why) }], M.held)) : null,
    plugSources(),
  ];
}

/* terms of use: what each group of sources allows and the wording its provider asks for (docs/LICENSES.md) */
function termsCard() {
  const A = (t, href) => h('a', { href, rel: 'noopener' }, t);
  const rows = [
    ['Single cell, healthy and disease', 'CZ CELLxGENE Discover; NCBI GEO; ArrayExpress (EMBL-EBI); Zenodo (inflammation atlas)', 'CC BY 4.0 (CELLxGENE, Zenodo record 14851902); NCBI places no restriction on GEO; EMBL-EBI Terms of Use',
     'Cite each study with its publication and accession. Values here are re-processed by the atlas.'],
    ['Bulk cohorts and survival', 'NCI Genomic Data Commons (TCGA, TARGET, CPTAC-3, BEATAML1.0, MMRF CoMMpass, CGCI, NCICCR, CTSP, OHSU-CNL, MP2PRT); UCSC Xena; GEO series', 'open-access tier under the NIH Genomic Data Sharing Policy',
     'The results shown here are in whole or part based upon data generated by the TCGA Research Network, by the Therapeutically Applicable Research to Generate Effective Treatments initiative (phs000218) and by the Clinical Proteomic Tumor Analysis Consortium (NCI/NIH). No attempt is made to identify any participant.'],
    ['Ex vivo drug response', 'BeatAML 2.0; FIMM', 'CC BY 4.0', 'Bottomly 2022 (10.1016/j.ccell.2022.07.002); Malani 2022, data 10.5281/zenodo.7274740.'],
    ['Dependency', 'DepMap 24Q4 Public (Broad Institute)', 'CC BY 4.0', 'Chronos gene effects, summarized per group of cell lines.'],
    ['Mutation and karyotype', 'cBioPortal datahub; Mitelman Database', 'ODbL 1.0 (datahub); CC BY 4.0 (Mitelman)',
     'Contains information from the cBioPortal datahub (github.com/cBioPortal/datahub), made available under the ODC Open Database License (ODbL) v1.0; the mutation counts shown here are a derived database and carry the same license. Mitelman F, Johansson B, Mertens F and Paulsson K (Eds.), Mitelman Database of Chromosome Aberrations and Gene Fusions in Cancer (2026).'],
    ['Human genetics', 'Human Phenotype Ontology; Orphanet; MONDO; NHGRI-EBI GWAS Catalog', 'HPO license; CC BY 4.0 (Orphanet, MONDO); EMBL-EBI Terms of Use',
     'This service is using the Human Phenotype Ontology (' + (M.genetics ? M.genetics.hpo_version : '') + '); Köhler 2014. Orphadata Science: free access data from Orphanet, © INSERM 1999. Disease names of OMIM entries are shown as the label of the equivalent MONDO class, not OMIM\u2019s own title, which OMIM does not allow to be redistributed; a few entries that MONDO does not cover are shown by number.'],
    ['Expression QTL', 'eQTL Catalogue release 8; Open Targets Platform', 'CC BY 4.0; CC0 1.0', 'Kerimov 2021 and 2023; cite each original eQTL study, as the gene pages do.'],
    ['Sorted populations, protein and chromatin', 'Human Protein Atlas; DICE; CITE-seq and multiome deposits in GEO; Corces 2016', 'CC BY 4.0 (HPA, DICE); GEO terms',
     'proteinatlas.org. Immune-cell and cell-line proteomes (Rieckmann 2017, Nusinow 2020) are shown as group summaries under the publications\u2019 own terms and are not offered for download.'],
    ['Mouse', 'Mouse Genome Informatics (MGI); ImmGen; Haemopedia; GEO series', 'CC BY 4.0 (MGI); GEO terms',
     'Mouse Genome Database (MGD) at the Mouse Genome Informatics website, The Jackson Laboratory, Bar Harbor, Maine (informatics.jax.org). This work benefitted from data assembled by the ImmGen consortium.'],
    ['Gene names and positions', 'HGNC; GENCODE; UniProtKB; PubMed', 'CC0 (HGNC); EMBL-EBI Terms of Use; CC BY 4.0 (UniProt)', 'Bibliographic records courtesy of the U.S. National Library of Medicine.'],
  ];
  return card('Terms of use', 'every value here is derived from public data; each source keeps its own license',
    h('p', { class: 'note keep', style: 'font-size:14px;color:var(--ink)' }, 'The tables this site offers for download are released under ',
      A('CC BY 4.0', 'https://creativecommons.org/licenses/by/4.0/'),
      '. They hold only the atlas\u2019s own single-cell summaries, so no share-alike term reaches them: the drug tables (derived from ChEMBL, CC BY-SA 3.0) and the mutation counts (derived from the cBioPortal datahub, ODbL 1.0) stay on the pages and are not in the release. Three tables whose terms could not be established — the two mass-spectrometry proteomes and OMIM\u2019s disease titles — are shown as summaries or replaced, and none of them is downloadable.'),
    table([{ name: 'Layer', get: (r) => r[0] }, { name: 'Sources', get: (r) => r[1] }, { name: 'Terms', get: (r) => r[2] }, { name: 'As the provider asks it to be said', get: (r) => r[3] }], rows),
    h('p', { class: 'note' }, 'Checked on 17 December 2026 against each provider\u2019s own page; the layers added in this release carry their terms in the table further down. Drugs and mechanisms come from ',
      A('ChEMBL', 'https://doi.org/10.1093/nar/gkad1004'), ' through the Open Targets Platform and are shown under CC BY-SA 3.0.'));
}

/* the download release: files, sizes and checksums from downloads/manifest.json */
function downloadsCard() {
  if (!DL) return null;
  const mp = DL.mapper || {};
  return card('Downloads', `release ${DL.release}, data of ${DL.built}; check a file against SHA256SUMS.txt`,
    table([{ name: 'File', get: (r) => h('a', { href: 'downloads/' + r.name, download: true }, r.name) }, { name: 'What it holds', get: (r) => r.what },
      { name: 'Size', num: 1, get: (r) => (r.bytes / 1048576).toFixed(1) + ' MiB' }, { name: 'SHA-256', get: (r) => h('span', { title: r.sha256, style: 'font-family:var(--mono)' }, r.sha256.slice(0, 12) + '…') }], DL.files),
    h('h3', {}, 'Label your own cells'),
    h('p', { class: 'note' }, 'The mapper holds the frozen reference model and the script that labels every study of the atlas. Your cells are embedded without any fitting and get a class only where the classifier and their 15 nearest healthy reference cells agree, exactly as here; a novelty score marks cells unlike anything healthy.'),
    h('pre', { class: 'code' }, 'unzip ' + (DL.files.find((f) => /mapper/.test(f.name)) || { name: 'the mapper zip' }).name + '\npip install -r requirements.txt\npython map_cells.py example/healthy_marrow_unseen.h5ad check.csv   # check the install\npython map_cells.py my_cells.h5ad my_labels.csv'),
    mp.loso_class ? h('p', { class: 'note' }, `What to expect on data from a laboratory the model never saw: about ${pct(mp.loso_class)} class and ${pct(mp.loso_lineage)} lineage accuracy (median of ${mp.studies} studies left out in turn). Trust the lineage; check fine classes against marker genes.`) : null,
    h('p', { class: 'note' }, DL.note, ' ', h('a', { href: 'downloads/SHA256SUMS.txt' }, 'SHA256SUMS.txt')));
}

/* what the further layers bring to the Data and Benchmark pages: read from their own description in meta.layers */
function plugSources() {
  const rows = PLUG.flatMap((x) => (M.layers[x.id].sources || []).map((r) => ({ layer: x.title, ...r })));
  if (!rows.length) return null;
  return card('Further layers', 'where the layers added in this release come from', table([{ name: 'Layer', get: (r) => r.layer }, { name: 'Source', get: (r) => r.name }, { name: 'What', get: (r) => short(r.what || '', 110) },
    { name: 'Terms of use', get: (r) => r.license || '–' }, { name: 'Publication', get: (r) => (r.doi ? h('a', { href: 'https://doi.org/' + r.doi, rel: 'noopener' }, r.doi) : '–') }], rows));
}
function plugChecks() {
  const rows = PLUG.map((x) => ({ x, Lr: M.layers[x.id], cs: M.layers[x.id].checks || [] })).filter((r) => r.cs.length);
  if (!rows.length) return [];
  const met = (cs) => cs.filter((c) => c.passed).length, tot = rows.reduce((a, r) => a + r.cs.length, 0), ok = rows.reduce((a, r) => a + met(r.cs), 0);
  const full = (r) => [table([{ name: 'Check', get: (c) => named(c.check) }, { name: 'Expected', get: (c) => String(c.expected) }, { name: 'Observed', get: (c) => short(String(c.observed).replace(/^(\d{4,})\.0(?= )/, (x, v) => fmt(+v)), 150) }, { name: 'Found', get: (c) => h('span', { class: c.passed ? 'yes' : 'no' }, c.passed ? 'yes' : 'no') }], r.cs, { all: true }),
    r.Lr.check_note ? h('p', { class: 'note' }, cited(r.Lr.check_note)) : null];
  return [card('Further layers: known facts looked for', `${ok} of ${tot} found in ${rows.length} layers; a check that is not met is shown, not removed`,
    items(rows.map((r) => { const bad = r.cs.filter((c) => !c.passed);
      return topic([r.x.title, h('span', { class: 'count' }, `${met(r.cs)} of ${r.cs.length}`), bad.length ? h('span', { class: 'no' }, `${bad.length} not met`) : null], full(r)); })))];
}

/* what a reader must know about one study before using its controls: shown wherever the study is listed, never folded */
const deposit = (r) => { const m = /^(GEO|ArrayExpress|Zenodo) ([A-Z]+-?[A-Z0-9-]+|\d+)/.exec(r.collection || ''), t = m ? (m[1] === 'Zenodo' ? 'Zenodo ' + m[2] : m[2]) : short(r.collection, 40);
  const data = r.data ? h('a', { href: r.data, rel: 'noopener', title: r.collection }, m ? t : 'CELLxGENE') : m ? h('span', { title: r.collection }, t) : null;
  if (!r.doi) return data || t;
  if (!r.pub) return h('a', { href: 'https://doi.org/' + r.doi, rel: 'noopener', title: r.collection }, t);      // a paper PubMed does not hold: the accession leads to it, as before
  return h('span', {}, h('a', { href: 'https://doi.org/' + r.doi, rel: 'noopener', title: r.doi }, r.pub), data ? [' · ', data] : null); };
const studyCautions = (list) => { const c = list.filter((r) => r.caution); if (!c.length) return null;
  if (c.length <= 2) return c.map((r) => h('p', { class: 'note keep' }, h('b', {}, `${studyName(r.id)}. `), named(r.caution)));
  if (c.length > 20) return more(`Read with care: notes on ${c.length} studies`, table([{ name: 'Study', get: (r) => studyName(r.id) }, { name: 'Condition', get: (r) => r.diseases }, { name: 'Note', get: (r) => named(r.caution) }], c, { find: 'Filter by study or condition' }));
  return [h('h3', {}, 'Read with care'), items(c.map((r) => topic(studyName(r.id), named(r.caution))))]; };

/* short names of the reference atlases; the files carry their keys */
const REFS = { aida: 'Asian Immune Diversity Atlas', bm_balanced: 'Balanced bone marrow reference map', bm_cavity: 'Cleared bone marrow', chspc_illumina: 'Circulating stem and progenitor cells', crosstissue_immune: 'Cross-tissue immune atlas',
  ctypist_lymph_node: 'CellTypist organ atlas, lymph node', ctypist_marrow: 'CellTypist organ atlas, bone marrow', immune_aging: 'Immune aging project', ln_fna: 'Lymph node aspirates around influenza vaccination', onek1k: 'OneK1K',
  pbmc_multimodal: 'Multimodal PBMC reference', spleen_donor: 'Spleen, tissue stability study', thymus_atlas: 'Thymic development atlas', thymus_postnatal: 'Postnatal thymus', thymus_spatial: 'Spatial thymus atlas', tonsil: 'Tonsil B-cell atlas',
  ts_blood: 'Tabula Sapiens, blood', ts_lymph_node: 'Tabula Sapiens, lymph node', ts_marrow: 'Tabula Sapiens, bone marrow', ts_spleen: 'Tabula Sapiens, spleen', ts_thymus: 'Tabula Sapiens, thymus' };
const refName = (k) => { const [src, part] = String(k).split(':'), nm = REFS[src] || src.replace(/_/g, ' '); return part ? `${part.replace(/_/g, ' ').replace(/([a-z])(\d{4})$/, '$1 $2').replace('HCA BM', 'Human Cell Atlas marrow')} (in: ${nm})` : nm; };

/* ====================================================================== HEALTHY DONORS */
/* where the normal data come from: every atlas, the control donors of every disease study and every further layer of healthy cells, each with its paper and its deposit */
const pubLink = (r) => (r.doi ? h('a', { href: 'https://doi.org/' + r.doi, rel: 'noopener', title: r.doi }, r.pub || r.doi) : r.pub && r.pub_url ? h('a', { href: r.pub_url, rel: 'noopener' }, r.pub) : '–');
const dataLink = (r) => { if (!r.data) return '–'; const m = /acc=([A-Z]+\d+)$|\/(E-[A-Z]+-\d+)|\/(PXD\d+)/.exec(r.data);
  return h('a', { href: r.data, rel: 'noopener' }, m ? m[1] || m[2] || m[3] : /cellxgene/.test(r.data) ? 'CELLxGENE' : r.data.replace(/^https?:\/\/(www\.)?/, '').split('/')[0]); };
const atlasName = (x) => REFS[x.key] || x.collection || x.title;
const atlasLink = (x) => h('a', { href: '#healthy-' + slug(atlasName(x)), title: x.title }, atlasName(x));
const classLit = (has) => (q) => (has(CLS[q]) ? HERO_COLS[LIN[classLin(CLS[q])]] || '#ffffff' : null);
/* one atlas: who published it, where it lies, and the classes it gives to the reference */
function healthyAtlas(x) {
  const cls = M.classes.filter((c) => x.by && x.by[c.name]).sort((a, b) => x.by[b.name] - x.by[a.name]), tis = x.tissue.split('; ');
  return [
    plate([h('span', { class: 'eyebrow' }, 'Healthy atlas'), h('h1', {}, atlasName(x)), h('p', { class: 'lede' }, x.title && x.title !== atlasName(x) ? x.title : x.collection),
      figureRow([fmt(x.donors), 'healthy donors'], [fmt(x.cells), 'cells used', 'after even sampling per donor'], [String(cls.length), 'cell classes'], [String(tis.length), tis.length === 1 ? 'tissue' : 'tissues', x.tissue])],
      plateMap(classLit((c) => x.by && x.by[c]), { lit: 0.9 }, h('div', { class: 'pcap' }, h('p', {}, 'The classes this atlas gives to the healthy reference, among all its cells.')))),
    card('Paper and data set', null, table([{ get: (r) => r[0] }, { get: (r) => r[1] }], [['Publication', pubLink(x)], ['Data set', dataLink(x)], ['Collection', x.collection || '–'], ['Tissue', tis.map((t, k) => [k ? ', ' : '', h('a', { href: '#healthy-' + slug(t) }, t)])]], { all: true }),
      h('p', { class: 'note keep' }, h('a', { href: '#healthy' }, 'All healthy donors'))),
    card('Cell classes it contributes', `${cls.length} of ${NC}`, table([{ name: 'Class', get: (c) => h('a', { class: 'swl', href: '#cells-' + slug(c.name) }, h('span', { class: 'sw', style: `background:${linCol(c.lineage)}` }), c.name) }, { name: 'Lineage', get: (c) => c.lineage },
      { name: 'Cells used', num: 1, get: (c) => fmt(x.by[c.name]), bar: (c) => x.by[c.name] }, { name: 'Share of the class', num: 1, get: (c) => { const v = x.by[c.name] / c.cells; return pct(v, v < 0.01 ? 1 : 0); } }], cls, { all: true })),
  ];
}
async function vHealthy(arg) {
  const tis = arg ? bySlug(M.tissues, arg, (t) => t.tissue) : null, one = arg && !tis ? bySlug(M.sources, arg, atlasName) : null;
  const pickT = select('Tissue', [['', 'All tissues'], ...M.tissues.map((t) => [t.tissue, cap(t.tissue)])], tis ? tis.tissue : '', (v) => (location.hash = v ? '#healthy-' + slug(v) : '#healthy'), 'healthy-tissue');
  if (arg && !tis && !one) return notFound('Healthy data set', arg, pickT);
  if (one) return healthyAtlas(one);
  const atl = M.sources.filter((x) => !tis || x.tissue.split('; ').includes(tis.tissue)).sort((a, b) => b.cells - a.cells);
  /* the control donors of the disease studies: in which tissues they were sampled, and whether they are healthy people */
  const cg = {};
  for (const g of M.sc_groups) if (g.condition === 'control') { const o = (cg[g.study] ??= { tissues: new Set(), kinds: new Set() }); o.tissues.add(g.tissue); o.kinds.add(g.disease); }
  const where = (x) => (cg[x.id] ? [...cg[x.id].tissues] : x.tissues.split('; ')), differ = new Set((M.controls_differ || []).map((x) => x.study));
  /* who they are: in the words of the study's record where the atlas keeps them, else by the label of the control group (a group of reactive lymph nodes is not healthy) */
  const kind = (x) => { if (x.control_kind) return cap(x.control_kind); if (ALONE.has(x.id)) return 'Healthy donors of another deposit, taken into the collection by its authors'; const k = cg[x.id] ? [...cg[x.id].kinds] : ['healthy']; return k.map((d) => (d === 'healthy' ? 'Healthy donors' : cap(ctlWord(d)))).join('; '); };
  /* the same people in a second deposit are listed and not counted again */
  const again = (x) => (SAME_CONTROLS[x.id] ? `the same people as the controls of ${studyName(SAME_CONTROLS[x.id])}` : IN_REFERENCE[x.id] ? `also a donor of the reference (${refName(IN_REFERENCE[x.id])})` : '');
  const ctl = M.studies.filter((x) => x.controls > 0 && (!tis || where(x).includes(tis.tissue))).sort((a, b) => b.controls - a.controls), people = ctl.reduce((a, x) => a + (again(x) ? 0 : x.controls), 0), twice = ctl.reduce((a, x) => a + (again(x) ? x.controls : 0), 0),
    marked = ctl.filter((x) => differ.has(x.id)).length;
  const inTissue = (c) => !tis || (c.tissues || {})[tis.tissue];
  /* healthy cohorts mapped in full (layer ranges): people counted once, those of the reference named as such */
  const RC = ((M.layers.ranges || {}).cohorts || []).filter((c) => c.shown && (!tis || c.tissue === tis.tissue)), rcPeople = RC.reduce((a, c) => a + c.people, 0), rcCells = RC.reduce((a, c) => a + c.cells, 0);
  return [
    plate([h('span', { class: 'eyebrow' }, 'Data'), h('h1', {}, tis ? `Healthy ${tis.tissue}` : 'Healthy donors'), h('p', { class: 'lede' }, 'Every normal data set of the atlas, with its paper and its deposit.'), h('div', { class: 'controls' }, pickT),
      figureRow([String(atl.length), atl.length === 1 ? 'atlas' : 'atlases'], [fmt(tis ? tis.donors : M.numbers.ref_donors), 'healthy donors', 'in the reference atlases'], [fmt(tis ? tis.cells : M.numbers.ref_cells), 'reference cells', 'after even sampling per donor'],
        RC.length ? [fmt(rcPeople), 'people in healthy cohorts', `${count(RC.length, 'cohort')}, ${fmt(rcCells)} cells, every cell mapped`] : null,
        [fmt(people), people === 1 ? 'control donor' : 'control donors', `in ${count(ctl.length, 'study', 'studies')}, each person counted once`])],
      plateMap(classLit((c) => inTissue(M.classes[CLS.indexOf(c)])), { lit: 0.85 }, h('div', { class: 'pcap' }, h('p', {}, tis ? `The classes of healthy ${tis.tissue}, among all cells of the reference.` : 'The healthy reference, every cell in the color of its lineage.'))), !arg),
    card('Reference atlases', `${count(atl.length, 'atlas', 'atlases')}; every patient sample is read against ${atl.length === 1 ? 'it' : 'them'}`, table([{ name: 'Atlas', get: (r) => h('a', { class: 'big', href: '#healthy-' + slug(atlasName(r)), title: r.title }, atlasName(r)) }, { name: 'Tissue', get: (r) => r.tissue },
      { name: 'Donors', num: 1, get: (r) => fmt(r.donors) }, { name: 'Cells used', num: 1, get: (r) => fmt(r.cells) }, { name: 'Classes', num: 1, get: (r) => r.classes }, { name: 'Publication', get: pubLink }, { name: 'Data set', get: dataLink }], atl, { all: true })),
    RC.length ? card('Healthy cohorts, every cell mapped', `${count(RC.length, 'cohort')}, ${count(rcPeople, 'person', 'people')}, ${fmt(rcCells)} cells; how far a gene differs from one healthy person to the next`,
      table([{ name: 'Cohort', get: (r) => h('a', { class: 'big', href: '#ranges', title: r.who }, r.name) }, { name: 'Who', get: (r) => cap(r.who) }, { name: 'Tissue', get: (r) => r.tissue }, { name: 'People', num: 1, get: (r) => fmt(r.people) },
        { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }, { name: 'Method', get: (r) => r.assay }, { name: 'Publication', get: pubLink }, { name: 'Deposit', get: dataLink }], RC, { all: true }),
      h('p', { class: 'note keep' }, RC.some((c) => c.in_reference) ? 'Two cohorts are the people of the reference atlases above, read here with every cell; a person is counted once. ' : '', h('a', { href: '#ranges' }, 'Healthy range'), ': the spread of every gene over these people, per cell class.')) : null,
    card('Control donors of the disease studies', `${count(ctl.length, 'study', 'studies')}, ${count(people, 'person', 'people')}${twice ? ', each counted once' : ''}; not always healthy`,
      table([{ name: 'Study', get: (r) => studyName(r.id) }, { name: 'Studied', get: (r) => r.diseases || 'healthy donors only' }, { name: 'Tissue', get: (r) => where(r).join('; ') }, { name: 'Control donors', num: 1, get: (r) => fmt(r.controls) },
        { name: 'Controls are', get: (r) => [kind(r), again(r) ? `: ${again(r)}` : '', differ.has(r.id) ? h('span', { class: 'no', title: 'Further from the healthy reference than the patients of the study' }, ' · unlike the reference') : null] }, { name: 'Publication', get: pubLink }, { name: 'Data set', get: dataLink }], ctl, { find: 'Filter by study, condition or tissue', empty: 'No disease study has control donors of this tissue.' }),
      marked ? h('p', { class: 'note keep' }, `Unlike the reference (${marked}): the control donors lie further from the healthy reference than the patients do, so the two arms were handled differently (`, h('a', { href: '#studies--Studies-not-compared-with-their-own-controls' }, 'which studies and why'), ').') : null),
    !tis && (M.healthy_other || []).length ? card('Further healthy data', 'sorted populations, protein, chromatin and methylation of healthy cells', table([{ name: 'Layer', get: (r) => h('a', { href: r.page }, r.layer) }, { name: 'Data set', get: (r) => r.name }, { name: 'What', get: (r) => r.what },
      { name: 'Publication', get: pubLink }, { name: 'Deposit', get: dataLink }], M.healthy_other, { all: true }),
      M.mouse ? h('p', { class: 'note keep' }, 'Healthy mice: ', h('a', { href: '#studies--Mouse' }, 'sorted populations and single cells'), '.') : null) : null,
  ];
}

/* ====================================================================== BENCHMARK */
async function vBenchmark() {
  const [B, P, MO, MD] = await Promise.all([json('benchmark.json'), json('protein.json').catch(() => null), M.mouse ? json('mouse.json') : null, M.mouse && M.mouse.models ? json('models.json') : null]);
  const seen = (o) => (o === null || typeof o !== 'object' ? (typeof o === 'number' ? String(+o.toPrecision(3)) : String(o)) : 'case' in o && 'control' in o ? `${pcs(o.case)} against ${pcs(o.control)} (${String(o.n).replace('v', ' vs ')}${o.p === null || o.p === undefined ? '' : ', P ' + fp(o.p)})`
    : 'log2fc' in o ? `${o.log2fc > 0 ? '+' : ''}${o.log2fc} (FDR ${fp(o.q)})` : Object.entries(o).map(([k, v]) => `${k.split(' | ')[0]}: ${seen(v)}`).join('; '));
  const c = B.calibration, mc = B.marker_check, C = M.chromatin;
  const pc = [...B.per_class].sort((x, y) => CLS.indexOf(x.pan_label) - CLS.indexOf(y.pan_label));
  const rows = [];
  for (const l of M.lineages) { rows.push({ group: l.name, color: linCol(l.name) }); pc.filter((r) => classLin(r.pan_label) === l.name).forEach((r) => rows.push({ label: r.pan_label, value: r.recall, kind: 'bar', color: linCol(l.name), text: `${pct(r.recall)}  n=${fmt(r.n)}`, tip: [pct(r.recall, 1), [r.pan_label, `precision ${pct(r.precision, 1)}`, `${fmt(r.n)} unseen cells`]] })); }
  const cf = B.confusion, n = cf.classes.length, cell = 14, lm = 176, tm = 8;
  const hm = s('svg', { viewBox: `0 0 ${lm + n * cell + 8} ${tm + n * cell + 8}`, class: 'heat', role: 'img', 'aria-label': 'Confusion matrix on unseen healthy donors', style: `width:100%;max-width:${lm + n * cell + 8}px;min-width:640px;height:auto` });
  cf.classes.forEach((cl, i) => { const tot = cf.n[i].reduce((a, b) => a + b, 0) || 1;
    hm.append(s('text', { x: lm - 6, y: tm + i * cell + 11, 'text-anchor': 'end', style: 'font-size:12px' }, cl));
    cf.n[i].forEach((v, j) => { const r = s('rect', { x: lm + j * cell, y: tm + i * cell, width: cell - 1, height: cell - 1, fill: v ? seqCol(0.12 + 0.88 * (v / tot)) : 'var(--sunk)' }); if (v) tipOn(r, () => [pct(v / tot, 1), [`source label: ${cl}`, `transferred: ${cf.predicted[j]}`, `${fmt(v)} of ${fmt(tot)} cells`]]); hm.append(r); }); });
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Benchmark'), h('h1', {}, 'How far to trust the labels'), h('p', { class: 'lede' }, 'Tests that reuse no training cell: donors held out of training, whole studies held out of training, marker genes, surface protein on the same cells, the submitters\' own annotation of other data, and, for the mouse, sorted populations as ground truth.')),
    h('div', { class: 'tiles' }, tile(pct(c.classifier, 1), 'class accuracy', `${fmt(c.cells)} cells of ${M.numbers.holdout_donors} unseen healthy donors`), tile(pct(M.numbers.holdout_lineage_accuracy, 1), 'lineage accuracy', 'same cells'), tile(pct(c.consensus_accuracy, 1), 'accuracy where a class is given', `${pct(c.coverage, 0)} of cells; the rest are ${pct(c.rejected_accuracy, 0)} accurate and left unassigned`),
      tile(pct(mc.holdout_marker_pass, 1), 'marker check, healthy', `${mc.holdout_marker_groups} donor groups with their source labels`), tile(pct(mc.marker_pass, 1), 'marker check, disease layer', `${fmt(mc.marker_groups)} groups; ${fmt(mc.marker_failed_cells)} cells lost their label`)),
    h('div', { class: 'grid2' },
      card('Recall per class on unseen donors', 'share of cells of a source label that receive it', rowsChart(rows, { max: 1, unit: 'recall  cells', digits: 2 })),
      h('div', { style: 'display:flex;flex-direction:column;gap:18px' },
        B.per_tissue ? card('Accuracy per tissue', 'unseen donors', table([{ name: 'Tissue', get: (r) => cap(r.tissue_group) }, { name: 'Donors', num: 1, get: (r) => r.donors }, { name: 'Cells', num: 1, get: (r) => fmt(r.n) }, { name: 'Class', num: 1, get: (r) => pct(r.accuracy, 1) }, { name: 'Lineage', num: 1, get: (r) => pct(r.lineage_accuracy, 1) }], B.per_tissue),
          h('p', { class: 'note' }, 'Lymphoid tissues rest on few unseen donors: read their class accuracy as an estimate with a wide margin.')) : null,
        card('Accuracy per reference atlas', 'unseen donors of each source', table([{ name: 'Source', get: (r) => refName(r.source_key) }, { name: 'Cells', num: 1, get: (r) => fmt(r.n) }, { name: 'Class', num: 1, get: (r) => pct(r.accuracy, 1) }, { name: 'Lineage', num: 1, get: (r) => pct(r.lineage_accuracy, 1) }], B.per_source),
          h('p', { class: 'note' }, 'Source labels were written by different groups with different vocabularies, and one source carries predicted labels. Class accuracy is therefore agreement between annotators as much as model accuracy; boundaries inside a continuum (memory T cells, progenitors) account for most disagreement.')),
        card('Marker check: labels that were withdrawn', 'disease layer; the lineage whose markers the cells do express', table([{ name: 'Transferred class', get: (r) => r.assigned }, { name: 'Markers point to', get: (r) => r.best_lineage }, { name: 'Groups', num: 1, get: (r) => r.groups }, { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }], B.marker_fail.slice(0, 10)),
          h('p', { class: 'note' }, 'A label is withdrawn when the group of cells does not express the marker genes of the lineage the label belongs to.' + (B.marker_fail.length ? ` Largest case: ${fmt(B.marker_fail[0].cells)} cells labeled ${B.marker_fail[0].assigned} whose markers point to ${B.marker_fail[0].best_lineage}.` : ''))))),
    B.leave_study_out && B.leave_study_out.length ? (() => { const Ls = B.leave_study_out, w = Ls.reduce((a, r) => a + r.labeled, 0), wa = (k) => Ls.reduce((a, r) => a + r[k] * r.labeled, 0) / w, md = (k) => { const v = Ls.map((r) => r[k]).sort((x, y) => x - y); return v.length % 2 ? v[(v.length - 1) / 2] : (v[v.length / 2 - 1] + v[v.length / 2]) / 2; };
      return card('A whole study left out', `the model is retrained ${Ls.length} times, each time without one reference study, and then labels that study`,
        h('div', { class: 'tiles' }, tile(pct(md('class_accuracy'), 1), 'class accuracy, median study', `${pct(wa('class_accuracy'), 1)} over all ${fmt(w)} cells`), tile(pct(md('lineage_accuracy'), 1), 'lineage accuracy, median study', `${pct(wa('lineage_accuracy'), 1)} over all cells`),
          tile(pct(Math.min(...Ls.map((r) => r.class_accuracy)), 1), 'lowest class accuracy', refName(Ls.reduce((a, r) => (r.class_accuracy < a.class_accuracy ? r : a)).name))),
        table([{ name: 'Study left out', get: (r) => refName(r.name) }, { name: 'Tissues', get: (r) => r.tissues.join(', ') }, { name: 'Donors', num: 1, get: (r) => fmt(r.donors) }, { name: 'Labeled cells', num: 1, get: (r) => fmt(r.labeled) },
          { name: 'Classes', num: 1, get: (r) => r.classes }, { name: 'Class', num: 1, get: (r) => pct(r.class_accuracy, 1) }, { name: 'Lineage', num: 1, get: (r) => pct(r.lineage_accuracy, 1) }], Ls),
        h('p', { class: 'note' }, 'This is the test closest to mapping a new data set: no cell of the study, and no cell of the same people in other files, is seen in training. Class accuracy is lower than on unseen donors of studies the model knows, because every study draws its class boundaries a little differently and the left-out study is scored against its own labels. Lineage accuracy is the part that does not depend on those boundaries. Reference studies under 5,000 cells are not tested.')); })() : null,
    B.tuning && B.tuning.length > 1 ? (() => { const base = B.tuning.find((r) => r.name === 'base') || B.tuning[0], Ts = [base, ...B.tuning.filter((r) => r !== base).sort((x, y) => y.class_accuracy - x.class_accuracy)], best = Ts[1];
      const what = { base: 'the model in use', latent50: '50 latent dimensions instead of 30', hidden256: 'hidden layers of 256 units instead of 128', hvg6000: '6,000 variable genes instead of 4,000', spl500: '500 labeled cells per class and batch instead of 200',
        ep50: '50 label-training epochs instead of 25', drop01: 'dropout 0.1 instead of 0.2', linear: 'linear classifier head', wide: '6,000 genes, 50 dimensions and 256 units together' };
      const dl = (v) => (v >= 0 ? '+' : '−') + Math.abs(v * 100).toFixed(1);
      return card('Would another model setting do better?', `${Ts.length - 1} alternatives, each trained once and scored on a second set of donors held back for this purpose`,
        table([{ name: 'Setting', get: (r) => what[r.name] || r.name }, { name: 'Class accuracy', num: 1, get: (r) => pct(r.class_accuracy, 1) }, { name: 'Against the model in use, points', num: 1, get: (r) => (r === base ? '' : dl(r.class_accuracy - base.class_accuracy)) },
          { name: 'Lineage accuracy', num: 1, get: (r) => pct(r.lineage_accuracy, 1) }, { name: 'Mean recall over classes', num: 1, get: (r) => pct(r.macro_recall, 1) }], Ts),
        h('p', { class: 'note' }, `The rule was fixed before the runs: a setting replaces the model in use only if it gains at least one point of class accuracy without losing recall. The best alternative gains ${dl(best.class_accuracy - base.class_accuracy)} points, so the model was kept. The donors used here (${fmt(base.labeled)} cells) are not the donors behind the figures at the top of this page, which no setting was chosen on.`)); })() : null,
    card('Where the mistakes go', 'rows: source label; columns: transferred class, in the same order; shade: share of the row', h('div', { class: 'scroll' }, hm), ramp('0%', '100% of the row', [0.12, 0.4, 0.7, 1].map(seqCol))),
    h('div', { class: 'grid2' },
      P ? card('Protein test', 'healthy marrow CITE-seq, donors outside the reference', table([{ name: 'Test', get: (r) => r.test }, { name: 'Cells', num: 1, get: (r) => fmt(r.n) }, { name: 'Agreement with the submitters', num: 1, get: (r) => pct(r.accuracy, 1) }], P.agreement),
        h('p', { class: 'note' }, `${P.summary.expected_top1} of ${P.summary.expected_tested} textbook surface markers are highest in the class that should carry them (Protein page).`)) : null,
      C ? card('Single nuclei are harder', 'marrow multiome, RNA from nuclei', table([{ name: 'Test', get: (r) => r.test }, { name: 'Nuclei', num: 1, get: (r) => fmt(r.n) }, { name: 'Agreement with the submitters', num: 1, get: (r) => pct(r.accuracy, 1) }], C.agreement),
        h('p', { class: 'note' }, `The reference holds whole cells only. ${pct(C.summary.multiome.consensus)} of nuclei reach a consensus class against about 90% of cells; those that do agree with the submitters at lineage level, but T-cell subsets are not resolved and are pooled in the chromatin layer.`)) : null),
    MO ? card('Mouse: are the submitters\' single-cell labels right?', 'every label is compared with ' + (MO.haemopedia.length + MO.immgen.length) + ' sorted populations; a study is used when at least 80% of its testable labels are confirmed',
      table([{ name: 'Annotation effort', get: (r) => r.unit }, { name: 'Labels', num: 1, get: (r) => r.labels }, { name: 'Testable', num: 1, get: (r) => r.testable }, { name: 'Confirmed', num: 1, get: (r) => `${r.confirmed} (${pct(r.confirmed / Math.max(1, r.testable))})` },
        { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }, { name: 'Used', get: (r) => (r.used ? h('span', { class: 'yes' }, `yes, ${count(r.shown, 'label', 'labels')} shown`) : h('span', { class: 'no' }, 'no')) }], MO.units),
      h('p', { class: 'note' }, 'A label is confirmed when the sorted population that correlates best with its cells (Spearman, over marker genes of the sorted populations) belongs to a group the label claims. Testable: at least 50 cells from at least 3 mice. The check works at the level of lineage and broad stage; it cannot tell neighboring stages apart.'),
      h('details', { class: 'tbl' }, h('summary', {}, 'Labels that were not confirmed'), table([{ name: 'Data set', get: (r) => r.dataset }, { name: 'Label', get: (r) => r.name }, { name: 'Cells', num: 1, get: (r) => fmt(r.cells) }, { name: 'Claims', get: (r) => r.claims },
        { name: 'Best match', get: (r) => `${r.best} (${r.best_group})` }, { name: 'rho, best', num: 1, get: (r) => f2(r.rho) }, { name: 'rho, claimed', num: 1, get: (r) => f2(r.rho_claimed ?? NaN) }], MO.check.filter((r) => r.confirmed === 'no')))) : null,
    card('Marker genes used by the check', 'the 20 genes most specific to each marker group in the healthy reference', items(Object.entries(B.markers).map(([k, v]) => topic(k, h('p', {}, v.join(', ')))))),
    MD ? card('Mouse disease models: are the cell groups and the contrasts right?', 'groups come from clusters compared with sorted populations; the checks use facts known beforehand about each model',
      table([{ name: 'Series', get: (r) => r.series }, { name: 'Cells sequenced', get: (r) => short(r.selection, 44) }, { name: 'Clusters', num: 1, get: (r) => r.clusters }, { name: 'Given a group', num: 1, get: (r) => r.clusters_assigned },
        { name: 'Cells given a group', num: 1, get: (r) => pct(r.cells_assigned / Math.max(1, r.cells_clustered), 1) }], MD.series),
      h('p', { class: 'note' }, `A cluster takes the broad group of its best-correlated sorted population when the correlation is at least ${MD.thresholds.rho_min} and that population leads the best one of any other group by ${MD.thresholds.rho_lead}; otherwise its cells stay unassigned and enter no comparison.`),
      MD.checks.length ? h('h3', {}, `Known facts looked for in the results: ${MD.checks.filter((c) => c.passed).length} of ${MD.checks.length} found`) : null,
      MD.checks.length ? table([{ name: 'The fact is about', get: (r) => r[0] }, { name: 'Looked for', num: 1, get: (r) => r[1].length }, { name: 'Found', num: 1, get: (r) => r[1].filter((c) => c.passed).length, bar: (r) => r[1].filter((c) => c.passed).length / r[1].length },
        { name: 'Not found', num: 1, get: (r) => r[1].filter((c) => !c.passed && c.readable !== false).length }, { name: 'Nothing to read it from', num: 1, get: (r) => r[1].filter((c) => c.readable === false).length }],
        FACT_KINDS.map(([k, name]) => [name, MD.checks.filter((c) => (c.kind || '') === k)]).filter((r) => r[1].length)) : null,
      MD.checks.length ? table([{ name: 'Check', get: (r) => r.check }, { name: 'Expected', get: (r) => r.expected }, { name: 'Observed', get: (r) => short(seen(r.observed), 150) },
        { name: 'Found', get: (r) => h('span', { class: r.passed ? 'yes' : 'no' }, r.passed ? 'yes' : r.readable === false ? 'nothing to read' : 'no') }], MD.checks,
        { facets: [['Not found', (r) => !r.passed], ['Decides whether the model is shown', (r) => !!r.decides]], find: 'Filter by series, gene or model' }) : null,
      h('p', { class: 'note' }, MD.checks.some((c) => !c.passed) ? 'The facts were written down before a series was compared, and one that is not met is shown, not removed. A deleted gene need not read lower: these libraries count the 3\' end of a transcript, which a deleted exon does not remove, so such a fact confirms a genotype where it is found and refutes nothing where it is not. Nothing to read: no cluster of the series took the cell group the fact is about. ' : '',
        MD.hidden.length ? `Models that failed a check of this kind are not shown: ${[...new Set(MD.hidden.map((x) => `${x.model.split(',')[0]} of ${x.series} (${x.why})`))].join('; ')}.` : '')) : null,
    ...plugChecks(),
    M.malignant_test ? malignantTestCard(M.malignant_test) : null,
  ];
}
/* a call of malignant against normal cells inside a sample: built, judged by rules fixed beforehand, and not adopted (scripts/40b_malignant_bench.py) */
function malignantTestCard(T) {
  const of = (x) => `${x.passed} of ${x.n}`;
  const found = [...new Set(T.rows.filter((r) => r.kind === 'tumor' && r.passed).map((r) => r.check.split(':')[0]))];
  return card('Malignant cells inside a sample: tested, not adopted', 'a call from the data alone, judged by rules written down before the first result',
    h('div', { class: 'verdict' }, h('div', {}, h('b', {}, 'The call is not shown on any page of the atlas.'),
      h('p', {}, `It was computed for ${fmt(T.samples_called)} of ${fmt(T.samples)} samples in ${T.studies} studies of blood cancer (${fmt(T.cells)} cells, ${fmt(T.patients)} patients) and met ${T.checks_passed} of its ${T.checks} checks. In every study where it could be compared with the cells the submitters flagged as malignant it fell short, so the atlas keeps the submitters' flags.`))),
    h('div', { class: 'tiles' },
      tile(of(T.flags), 'studies agree with the submitters\' flags', `balanced accuracy ${f2(T.flags.lo)} to ${f2(T.flags.hi)}; ${T.thresholds.flags} was needed`),
      tile(of(T.aml_cnv), 'AML studies: clone found', `${pct(T.aml_cnv.lo)} to ${pct(T.aml_cnv.hi)} of stem and progenitor cells called in patients with a copy-number subtype; ${pct(T.thresholds.aml_cnv)} was needed`),
      tile(of(T.tumor), 'checks that the tumor cells are found', `${pct(T.thresholds.tumor)} of them had to be called` + (found.length ? `; met in ${found.join(', ')}` : '')),
      tile(of(T.controls), 'studies under the false-alarm ceiling', `under ${pct(T.thresholds.false_positive)} of the cells of their own control donors called malignant`)),
    h('p', { class: 'note' }, 'The method: within one sample, expression is centered on the sample\'s own cells of a lineage that cannot be the tumor, averaged over chromosome arms and compared with healthy cells of the same class from the reference. A cluster with a gained or lost arm is called malignant, as is a cluster of a B-cell or plasma-cell neoplasm whose light chains are restricted to kappa or to lambda. '
      + `${fmt(T.samples - T.samples_called)} samples could not be called at all, most of them sorted fractions without 50 cells of another lineage.`),
    h('p', { class: 'note' }, `${T.pass_all} studies pass every check that applies to them, but ${T.pass_without_sensitivity_test} of these were never tested for finding the tumor: they pass a ceiling on false alarms and nothing else. Of the ${T.sensitivity_tested} studies in which finding the tumor could be tested, ${T.sensitivity_passed.length} pass, all by light-chain restriction in samples where one clone fills the compartment. `
      + 'Copy number read from expression does not find a clone with a quiet karyotype, and missed most of it even in AML with a recorded gain or loss. A share of malignant cells drawn from this call would have been wrong in most diseases, and a wrong label shown is worse than a missing one.'),
    h('details', { class: 'tbl' }, h('summary', {}, `All ${T.checks} checks, study by study`),
      table([{ name: 'Study', get: (r) => studyName(r.study) }, { name: 'Check', get: (r) => r.check }, { name: 'Needed', get: (r) => r.expected }, { name: 'Observed', get: (r) => r.observed.replace(/\b1 patients\b/, '1 patient') }, { name: 'Met', get: (r) => h('span', { class: r.passed ? 'yes' : 'no' }, r.passed ? 'yes' : 'no') }], T.rows)),
    h('p', { class: 'note' }, `The rules, their two dated changes and the result are kept with the code; the SHA256 of the rules as first written begins ${T.prereg.slice(0, 12)}.`));
}

/* ====================================================================== ABOUT */
async function vAbout() {
  const n = M.numbers;
  const yes = (t) => h('span', { class: 'yes' }, t || 'yes'), no = (t) => h('span', { class: 'no' }, t || 'no');
  const nd = 'none described', nv = 'not verified';
  const Lx = M.layers || {}, has = (k) => !!Lx[k];
  /* the other resources: every cell was read in the resource's own paper or site on 2026-12-17; 'none described' is not proof of absence */
  const rows = [
    ['Species', 'human (mouse: not verified for 3.0)', 'human and mouse', 'mouse and human', 'human 63%, mouse 32% of cells', 'human', yes('human and mouse')],
    ['Disease', 'AML, acute erythroid leukemia', '12 blood disease types plus infection and inflammation', 'none', 'whatever is submitted', 'whatever is public', yes(`${n.conditions} conditions in ${n.studies} single-cell studies` + (has('arrays') && Lx.arrays.numbers ? `; ${Lx.arrays.numbers.diseases} conditions in bulk cohorts with controls` : ''))],
    ['Size as stated', 'not verified for 3.0', '198 data sets (2023)', '171 samples plus nine hosted sets (2019)', '93.6 million unique cells (2024)', '106.9 million cells, 17,642 samples (2025)', `${fmt(n.cells)} cells of ${fmt(n.donors)} donors in the disease layer; reference ${fmt(n.ref_cells)} cells, ${fmt(n.ref_donors)} donors`],
    ['Cell labels', 'sorted populations', 're-annotated with scmap', 'sorted populations', 'the contributors\' own', 'manual annotation of its atlases', yes(`one model, ${n.ref_classes} classes, the same in every study`)],
    ['Accuracy of labels published', 'not applicable', 'marker examples, no figure', 'not applicable', 'none: labels are the contributors\' own', nv, yes(`${pct(n.holdout_accuracy, 1)} class and ${pct(n.holdout_lineage_accuracy, 1)} lineage on unseen donors; see Benchmark for whole studies left out`)],
    ['Bulk patient cohorts', 'AML studies (BloodPool, more than 2,000 samples, 2016)', nd, nd, nd, nd, yes(`${fmt(n.bulk_samples)} patients, ${n.bulk_cohorts} RNA-seq cohorts`)],
    ['Survival', 'TCGA AML, pre-computed', nd, nd, nd, nd, yes(`${fmt(n.survival_patients)} patients, ${n.survival_cohorts} cohorts, ${n.survival_diseases} diseases, with and without covariates`)],
    ['Protein', 'one single-cell proteome of an AML model', 'none (CITE-seq named as future work)', nd, nd, nd, yes(`${n.antibodies || 134} surface antibodies per cell class` + (M.proteome ? `; copy numbers in ${M.proteome.summary.sorted_populations} sorted populations` : ''))],
    ['Chromatin, dependency, drugs, mutation, genetics', nd, 'none (scATAC named as future work)', nd, nd, nd, yes('all five')],
    ['Compare two groups on demand', 't-test between two populations', 'yes, across samples and data sets', 'yes', 'yes, in Explorer', nv, M.packs && M.packs.groups ? yes('any two groups of donors, all genes; no selection of single cells') : no('no: fixed contrasts')],
    ['Map your own data', '2016 release compared a user\'s samples; 3.0 not verified', nd, nd, nd, 'yes (CELLiD, CellMapper)', DL ? yes('cells: the frozen model and its script are in the download release and label your cells as the atlas does; profiles: pasted and matched in the browser') : M.match ? 'a pasted expression profile is matched to the classes; cells cannot be uploaded' : no('no')],
    ['Cell-cell communication', nd, 'yes (CellPhoneDB)', nd, nd, nd, no('no')],
    ['Gene-set score', 'withdrawn in 3.0', 'yes (AUCell)', nd, nd, 'enrichment against its signatures', yes('a pasted list scored over every contrast, cohort and cell line' + (M.layers.pathways ? `; ${fmt(M.layers.pathways.numbers.sets)} Hallmark and Reactome sets tested in ${fmt(M.layers.pathways.numbers.tier1)} within-study contrasts` : ''))],
    ['API or bulk download', 'export per plot', nv, 'gene sets and plots', 'yes (Census)', 'yes (toolkit)', DL ? yes(`numbered release ${DL.release} of the single-cell tables and the model, with checksums; every page is static files a script can read; no query API`) : 'copy or CSV of every table; no API'],
    ['Site answered on 17 December 2026', 'yes', no('no'), no('no'), 'yes', 'yes', 'static files, no server'],
  ];
  const cell = (v) => (v === nd || v === nv ? h('span', { class: 'no' }, v) : v);
  const own = [
    has('targets') ? ['Drugs and surface proteins', Lx.targets.title] : null, has('perturb') ? ['Knock-down screens with single-cell read-out', Lx.perturb.title] : null,
    has('variation') ? ['Age and sex in healthy blood', Lx.variation.title] : null, has('methylation') ? ['DNA methylation', Lx.methylation.title] : null,
    has('arrays') ? ['Bulk cohorts with controls', Lx.arrays.title] : null, has('eqtl') ? ['Variants that change expression', Lx.eqtl.title] : null,
    has('mouseatac') ? ['Mouse chromatin', Lx.mouseatac.title] : null, has('mouseref') ? ['Mouse reference', Lx.mouseref.title] : null,
  ].filter(Boolean);
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'About'), h('h1', {}, 'Method and how it compares')),
    card('Method in brief', 'open a line to read it', ((list) => { const half = Math.ceil(list.length / 2); return h('div', { class: 'grid2 split' }, items(...list.slice(0, half)), items(...list.slice(half))); })([
        topic('Reference', `Healthy donors of ${n.ref_sources} public atlases of ${M.tissues.map((t) => t.tissue).join(', ')}; at most 200 cells per donor, tissue and class so that no atlas dominates. Source annotations are translated to ${n.ref_classes} classes in seven lineages; labels too coarse to translate enter training unlabeled. Donors shared between atlases are counted once.`),
        topic('Model', 'scVI then scANVI on 4,000 genes measured in every source. The encoder does not see the batch, so a new sample is embedded with the frozen weights and nothing is fitted to it. A tenth of the donors of every source is held out.'),
        topic('Labels', 'A cell keeps a class when the classifier and the distance-weighted vote of its 15 nearest reference cells agree with a vote share of 0.6 or more, and when its group passes the marker check. Otherwise it is Unassigned. For a malignant cell the class is its nearest healthy counterpart, not a diagnosis.'),
        topic('Expression', 'Counts are summed per donor and class (20 cells or more) and shown as log2(CPM + 1). Tests compare donors, never cells: Welch test within a study, Benjamini-Hochberg within a contrast, no covariates. ' + `${n.tier1_studies} of ${n.studies} studies have enough healthy donors of their own for that test; the others are set against the pooled healthy reference, where agreement between studies is reported, without P values.`),
        topic('Genes a source does not hold', 'Public files are often unions: a study that never had a gene, or dropped ribosomal, mitochondrial or HLA genes, shows it as zero. Such zeros are found from the data (genes that are solid in a cell class everywhere else and have no count at all in a batch of donors) and shown as "no value", never as 0; library sizes of those batches are put on the scale of a complete gene list. Tests use only the donors that measured the gene.'),
        topic('Ranked lists', 'Free RNA of a dominant population reaches every droplet, and sex is not balanced between patients and controls. Ranked lists therefore leave out genes that belong to another lineage, genes of the Y chromosome and genes of X inactivation, and say how many; the gene pages show every value as measured.'),
        topic('Studies from GEO and ArrayExpress', `${M.studies.filter((x) => /^(GEO|ArrayExpress) /.test(x.collection)).length} studies were taken as count matrices and filtered here with one rule: 200 genes or more and 20% mitochondrial counts or less. Studies taken from CELLxGENE or the inflammation atlas on Zenodo keep the cells their authors kept. Doublets are not removed; most end up Unassigned. The control group of every study is named in the study table.`),
        topic('Other layers', 'Other layers attach to the same classes: CITE-seq and multiome cells are labeled through their own RNA; bulk cohorts, sorted populations, proteomes, cell lines, patient drug screens, mutation cohorts and human genetics are joined by gene.'),
        M.mouse ? topic('Mouse', `Sorted populations of two compendia are the ground truth. Single-cell data sets keep their submitters' labels, and a label is shown only if its cells correlate best with a sorted population of the lineage it claims. Human and mouse genes are joined by orthology; conservation is the correlation of the two profiles over 12 matched sorted populations, read against random gene pairs.`) : null,
        M.mouse && M.mouse.models ? topic('Mouse disease models', 'Each single-cell series of mutant, aged or challenged mice is processed alone: cells are clustered, a cluster takes the broad group of the sorted population it correlates best with or stays unassigned, counts are summed per animal and group, and the model is compared with the controls of the same series. Three or more animals per arm give a Welch test with FDR; fewer give a fold change only, marked as such, and so do animals that were run together as one library per arm.') : null].filter(Boolean))),
    card('Compared with other resources', 'as each is described in its own paper or on its site, read on 17 December 2026; "none described" is not proof of absence',
      table([{ name: 'Feature', get: (r) => r[0] }, { name: 'This atlas', get: (r) => cell(r[6]) }, { name: 'BloodSpot 3.0', get: (r) => cell(r[1]) }, { name: 'ABC portal', get: (r) => cell(r[2]) }, { name: 'Haemosphere', get: (r) => cell(r[3]) },
        { name: 'CELLxGENE Discover', get: (r) => cell(r[4]) }, { name: 'DISCO', get: (r) => cell(r[5]) }], rows),
      h('p', { class: 'note' }, 'Sources: ', ...[['BloodSpot 3.0', '10.1093/nar/gkad993'], ['ABC portal', '10.1093/nar/gkac646'], ['Haemopedia and Haemosphere', '10.1093/nar/gky1020'], ['CELLxGENE Discover', '10.1093/nar/gkae1142'], ['DISCO', '10.1093/nar/gkae1108']]
        .flatMap(([t, d], k) => [k ? '; ' : '', t + ' (', h('a', { href: 'https://doi.org/' + d, rel: 'noopener' }, d), ')']), '. The live sites may hold more than their papers describe.'),
      own.length ? h('p', { class: 'note' }, 'Also in this atlas, and not looked for in the other resources, so not compared: ' + own.map((o) => (/^[A-Z][a-z]/.test(o[0]) ? o[0][0].toLowerCase() + o[0].slice(1) : o[0])).join('; ') + '.') : null,
      h('p', { class: 'note' }, h('b', {}, 'Where the others are ahead. '), `Size: ${(n.cells / 1e6).toFixed(1)} million disease cells here against 106.9 million in DISCO and 93.6 million unique cells in CELLxGENE Discover; ${n.studies} studies against 198 data sets in the ABC portal, 76 of them mouse. CELLxGENE and the ABC portal let a visitor select single cells and re-analyze them, and DISCO labels uploaded cells; here every number is a summary over donors, computed beforehand, and cells cannot be uploaded: the frozen model is in the download release, to be run on the reader's own machine. CELLxGENE and DISCO answer queries from a program; here a script reads static files (one per gene, and the tables of the release) and cannot ask a question of its own. BloodSpot and Haemosphere hold curated series of sorted populations beyond those used here. Which cells of a sample are malignant is not called here: the flag of the submitters is used${M.layers.clones ? ', and only clonal B cells are called, by their light chain' : ''}.`),
      h('h3', { style: 'margin-top:10px' }, 'Newer resources with a narrower scope'),
      ((nt) => table([{ name: 'Resource', get: (r) => h('b', {}, r[0]) }, { name: 'What it holds, as its paper states', get: (r) => r[1] }, { name: 'What it has and this atlas does not', get: (r) => r[2] }], [
        ['PBMCpedia', '519 samples and over 4.3 million blood mononuclear cells of 24 studies in 14 disease contexts, reprocessed with one pipeline', 'T- and B-cell receptor repertoires (75 samples), surface protein on the same cells (56 samples)' + (M.layers.pathways ? '' : ', pathway enrichment')],
        ['CALM', 'AML: single cells of 73 samples and 9 healthy donors, bulk RNA-seq of 87 patients', 'clinical, cytogenetic, molecular and treatment-response record per patient; cell-to-cell interaction; change in the course of treatment'],
        ['BoneMarrowMap', 'a marrow reference of 263,159 cells in 55 states, given as an R package; over 1.2 million cells of 318 leukemia samples placed on it', (M.layers.marrow ? 'patients\' cells placed on its states (here the states are shown for healthy marrow only: giving them to patients\' cells was tested three times, with the atlas\'s shared space, with a model trained on the map itself and for the stem cell alone, and no progenitor state passed)' : 'finer progenitor states') + '; patterns of differentiation related to more than 45 genetic drivers'],
        ['HemAtlas', 'human, mouse, zebrafish and culture systems across the stages of development: 1,976,361 cells or samples from 43 publications', 'series across development, zebrafish, ChIP-seq and spatial data'],
        ['SCAHN', '1 million neutrophils of 781 samples in 43 data sets', `neutrophil subsets${M.layers.neutrophils ? ` (here ${fmt(M.layers.neutrophils.numbers.neutrophils)} neutrophils of ${M.layers.neutrophils.numbers.donors} donors from three series, as one class without subsets)` : nt ? ` (here ${fmt(nt.cells)} neutrophils of ${nt.donors} donors in the reference, as in most droplet data)` : ''}; non-human primate cells placed on the human map`],
      ]))(M.classes.find((c) => c.name === 'Neutrophil')),
      h('p', { class: 'note' }, 'From the abstract and the open text of each paper, read on 17 December 2026; their sites were not opened. Sources: ', ...[['PBMCpedia', '10.1093/nar/gkaf1245'], ['CALM', '10.1016/j.celrep.2026.118174'], ['BoneMarrowMap', '10.1158/2643-3230.BCD-24-0342'], ['HemAtlas', '10.1093/gpbjnl/qzaf026'], ['SCAHN', '10.1038/s41590-026-02671-8']]
        .flatMap(([t, d], k) => [k ? '; ' : '', t + ' (', h('a', { href: 'https://doi.org/' + d, rel: 'noopener' }, d), ')']), '.'),
      h('p', { class: 'note' }, h('b', {}, 'Where this atlas is ahead. '), 'Label accuracy is measured on donors and whole studies the model never saw and printed, failures included. One gene page joins single cells of patients, bulk cohorts, survival, protein, chromatin, dependency, drugs, mutation, genetics and mouse. Every comparison is between donors, with the number of studies that agree. What was hidden and why is listed on the Data and Benchmark pages.')),
    card('Read the files yourself', 'the atlas is a folder of static files; nothing is computed on a server',
      h('p', { class: 'note', style: 'font-size:14px;color:var(--ink)' }, `Every page is drawn from the same files a script can read. meta.json describes every group, contrast and cohort and the layout of the gene record; genes.json lists the ${fmt(G.symbol.length)} genes; each file g/NNN.png holds ${G.chunk} gene records of ${fmt(G.record)} bytes, one byte per value (255 means no value; otherwise the byte scales linearly between the limits given in the layout). The files are PNG images only so that any host serves them; their pixels are the bytes. The further layers lie under x/<layer>/ and describe themselves in meta.json under layers.`),
      h('pre', { class: 'code' }, "import json, struct, zlib, numpy as np\nfrom urllib.request import urlopen\nBASE = \"https://<where the atlas is served>/data/\"\nget = lambda name: urlopen(BASE + name).read()\n\ndef payload(png):                       # a grayscale PNG whose pixels are the bytes\n    pos, idat, width = 8, b\"\", 0\n    while pos < len(png):\n        n, tag = struct.unpack(\">I4s\", png[pos:pos + 8])\n        if tag == b\"IHDR\": width = struct.unpack(\">I\", png[pos + 8:pos + 12])[0]\n        if tag == b\"IDAT\": idat += png[pos + 8:pos + 8 + n]\n        pos += 12 + n\n    body = np.frombuffer(zlib.decompress(idat), np.uint8).reshape(-1, width + 1)[:, 1:].tobytes()\n    return np.frombuffer(body[8:8 + struct.unpack(\"<I\", body[4:8])[0]], np.uint8)\n\nmeta, genes = json.loads(get(\"meta.json\")), json.loads(get(\"genes.json\"))\ni, per = genes[\"symbol\"].index(\"CD19\"), genes[\"chunk\"]\nrec = payload(get(\"g/%03d.png\" % (i // per))).reshape(-1, genes[\"record\"])[i % per]\nsc = next(l for l in meta[\"layout\"] if l[\"name\"] == \"sc\")          # one block of the record\nmed = rec[sc[\"offset\"]:sc[\"offset\"] + sc[\"length\"]].reshape(-1, 3)[:, 1].astype(float)\nmed = np.where(med == 255, np.nan, med / 254 * sc[\"max\"])          # 255 = no value\nfor g, v in zip(meta[\"sc_groups\"], med):                           # log2(CPM + 1), median over donors\n    print(g[\"study\"], g[\"disease\"], g[\"tissue\"], g[\"label\"], g[\"donors\"], v)"),
      h('p', { class: 'note' }, `Release ${M.built}. Each release is rebuilt from the public deposits by numbered scripts and checked file by file against its source tables before it is served; the checks and their results are on the Benchmark page. Every source keeps its own terms of use, listed on the Data page.`)),
    citeCard(),
  ];
}

/* ---------- the gene at a glance: one line per layer, each computed from the same numbers as the card it points to ---------- */
function pGlance(gi, R, need, jump, page) {
  const grid = h('div', { class: 'glance filling' }), jobs = [];
  const put = (k, it) => { if (!it) return; const [id, layer, head, sub, pic] = it;
    const a = h('a', { class: 'gl', 'data-k': k, href: gh(gi), onclick: (e) => { e.preventDefault(); jump(id); } }, h('span', { class: 'k' }, layer), pic || null, h('b', {}, head), h('span', { title: typeof sub === 'string' ? sub : null }, brief(sub)));
    grid.insertBefore(a, [...grid.children].find((c) => +c.dataset.k > k) || null); };
  /* the tiles keep one order whatever arrives first */
  const job = (f) => { const k = jobs.length; jobs.push(Promise.resolve().then(f).then((it) => put(k, it)).catch((e) => console.error(e))); };
  job(() => {
    const lv = CLS.map((_, c) => dq(R[(gi * NC + c) * 2], 0, M.ref_max) || 0), mx = Math.max(...lv), top = lv.indexOf(mx);
    if (mx > 0) { const tau = lv.reduce((a, v) => a + (1 - v / mx), 0) / (NC - 1);
      return ['ref', 'Healthy cell types', CLS[top], `highest of ${NC} classes (mean ${f2(mx)}); specificity ${tau.toFixed(2)}, where 0 is every class alike and 1 a single class`, PIC.bars(lv, (c) => linCol(classLin(CLS[c])), `Mean level in ${NC} healthy cell classes`)]; }
    return ['ref', 'Healthy cell types', 'Not detected', 'no class of the healthy reference expresses it'];
  });
  job(() => need.then((rec) => {
    const d1 = lay(rec, 'de1'), L1 = LAY.de1; let up = 0, dn = 0, tested = 0, best = null; const all = [];
    M.contrasts1.forEach((c, k) => { const t = dq(d1[k * 3 + 1], -L1.t_max, L1.t_max); if (!isFinite(t)) return; tested++;
      const lf = dq(d1[k * 3], -L1.lfc_max, L1.lfc_max), q = qOf(d1[k * 3 + 2], L1);
      all.push({ v: lf, on: q < 0.05 && Math.abs(lf) >= 1 });
      if (q < 0.05 && Math.abs(lf) >= 1) { if (lf > 0) up++; else dn++; if (!best || Math.abs(t) > Math.abs(best.t)) best = { c, t, lf }; } });
    return !tested ? null : ['disease', 'Disease, single cell', up + dn ? `${up} up, ${dn} down` : 'No change', up + dn ? `of ${fmt(tested)} within-study contrasts, at FDR 5% and twofold; strongest ${signed(best.lf)} in ${best.c.label}, ${best.c.disease}` : `at FDR 5% and twofold in ${fmt(tested)} within-study contrasts`, PIC.fall(all, `Change in each of ${fmt(tested)} contrasts, from most raised to most lowered; in color what passes`)];
  }));
  job(() => need.then((rec) => {
    const cx = lay(rec, 'cox'), LC = LAY.cox, byD = {};
    M.surv.forEach((c, k) => { const z = dq(cx[k * 4 + 1], -LC.z_max, LC.z_max); if (isFinite(z) && c.endpoint === 'overall survival') (byD[c.disease] ??= []).push(z); });
    /* a disease counts when every cohort agrees: two or more cohorts each at P < 0.05, or a single cohort at P < 0.001 */
    const sv = Object.entries(byD).map(([d, zs]) => { const cut = zs.length > 1 ? 1.96 : 3.29; return { d, zs, dir: zs.every((z) => z > cut) ? 1 : zs.every((z) => z < -cut) ? -1 : 0 }; }).filter((x) => x.dir);
    const zs = Object.entries(byD).flatMap(([d, z]) => z.map((v) => ({ v, on: sv.some((x) => x.d === d) }))), top = Math.max(4, ...zs.map((p) => Math.abs(p.v)));
    return !Object.keys(byD).length ? null : ['surv', 'Survival', sv.length ? sv.map((x) => `${x.dir > 0 ? 'Shorter' : 'Longer'} in ${x.d}`).join('; ') : 'No consistent association',
      sv.length ? 'with higher expression: ' + sv.map((x) => `${x.d}, ${x.zs.length} cohort${x.zs.length > 1 ? 's' : ''} (z ${x.zs.map((z) => f2(z, 1)).join(', ')})`).join('; ') + '; no covariates' : `in ${count(Object.keys(byD).length, 'disease', 'diseases')}; needed: every cohort at P < 0.05 in one direction, or P < 0.001 where there is one cohort`,
      PIC.line(zs.sort((a, b) => a.on - b.on).map((p) => (p.on ? { v: p.v, fill: p.v > 0 ? 'var(--pos)' : 'var(--neg)' } : { v: p.v, stroke: 'var(--ink3)', r: 3.4 })), -top, top, [[-1.96, 'longer'], [1.96, 'shorter']], `z value of each of ${zs.length} cohorts; the ticks are at P = 0.05`)];
  }));
  job(() => need.then((rec) => {
    const dm = lay(rec, 'depmap'), LD = LAY.depmap, med = (k) => (k < 0 ? NaN : dq(dm[k * 4], LD.lo, LD.hi));
    const other = med(M.depmap_groups.findIndex((g) => g.group === 'All other cancer lines')), blood = med(M.depmap_groups.findIndex((g) => g.group === 'All blood-cancer lines'));
    if (!isFinite(blood)) return null;
    const pic = PIC.line([isFinite(other) ? { v: other, stroke: 'var(--ink3)' } : null, { v: blood, fill: 'var(--link)' }].filter(Boolean), -2, 0.5, [[-1, '−1, essential'], [0, '0']], `Median gene effect: ${f2(blood)} in blood-cancer lines (filled), ${f2(other)} in other cancer lines (ring)`);
    const sel = M.depmap_groups.map((g, k) => ({ g, v: med(k) })).filter((x) => !/^All /.test(x.g.group) && x.g.n >= 5 && x.v < -0.5 && x.v - other < -0.3).sort((a, b) => a.v - b.v);
    if (other < -0.5 && blood < -0.5) return ['func', 'Dependency', 'Common essential', `median gene effect ${f2(blood)} in blood-cancer lines and ${f2(other)} in other cancer lines`, pic];
    if (sel.length) return ['func', 'Dependency', `Selective: ${sel.slice(0, 2).map((x) => x.g.group).join(', ')}`, `median gene effect ${f2(sel[0].v)} in ${sel[0].g.n} ${sel[0].g.group} lines against ${f2(other)} in other cancer lines`, pic];
    return ['func', 'Dependency', 'Not a dependency', `median gene effect ${f2(blood)} in blood-cancer lines`, pic];
  }));
  job(async () => {
    const Mu = await json('mutations.json'), mm = (Mu.genes[gi] || []).map(([c, k, n]) => ({ c: Mu.cohorts[c], f: k / n, k, n })).filter((x) => x.n >= 20).sort((a, b) => b.f - a.f), m1 = mm.filter((x) => x.f >= 0.01);
    if (m1.length) return ['genome', 'Mutation', `${pcs(m1[0].f)} of ${m1[0].c.replace(/ \(.*$/, '')}`, `${m1[0].k} of ${fmt(m1[0].n)} patients` + (m1.length > 1 ? `; 1% or more in ${m1.length} of ${Mu.cohorts.length} cohorts` : ''), PIC.split([[m1[0].k, 'var(--case)']], m1[0].n, `${m1[0].k} of ${m1[0].n} patients carry a mutation`)];
    return ['genome', 'Mutation', 'Rarely mutated', `under 1% of patients in every one of the ${Mu.cohorts.length} cohorts that could report it`, mm.length ? PIC.split([[mm[0].k, 'var(--case)']], mm[0].n, `At most ${mm[0].k} of ${mm[0].n} patients`) : PIC.split([], 1, 'No patient')];
  });
  job(async () => {
    const Gn = M.genetics ? await json('genetics.json').catch(() => null) : null;
    if (!Gn) return null;
    const hd = Gn.hpo.by_gene[gi] || [], gw = Gn.gwas.genes[gi] || [];
    if (hd.length || gw.length) return ['genetics', 'Human genetics', [hd.length ? `${hd.length} Mendelian disease${hd.length > 1 ? 's' : ''}` : null, gw.length ? `${gw.length} GWAS trait${gw.length > 1 ? 's' : ''}` : null].filter(Boolean).join(', '),
        [hd.length ? Gn.hpo.diseases[hd[0][0]] : null, gw.length ? `strongest signal: ${Gn.gwas.traits[gw[0][0]][0]}` : null].filter(Boolean).join('; '), PIC.units([[hd.length, 'var(--case)', true], [gw.length, 'var(--link)']], `${hd.length} Mendelian diseases (squares), ${gw.length} GWAS traits (points)`)];
    return ['genetics', 'Human genetics', 'No record', 'no Mendelian blood or immune phenotype and no association signal assigned to this gene'];
  });
  job(async () => {
    if (!M.mouse) return null;
    await mouseBoot(); const ms = H2M[gi] || [];
    if (!ms.length) return null;
    const mi = ms.find((i) => MG.one2one[i]) ?? ms[0], Ph = await json('mpheno.json'), n = (Ph.genes[mi] || []).length, r = MG.cons[mi];
    return ['mouse', `Mouse, ${MG.symbol[mi]}`, n ? `${n} phenotype${n > 1 ? 's' : ''}` : 'No blood phenotype', (n ? 'blood or immune, in MGI; ' : 'in MGI; ') + (n ? '' : ownKnockout(mi) ? 'the knock-out is in this atlas (Knock-out mice); MGI leaves out conditional knock-outs; ' : 'conditional knock-outs left out; ') + (r === null || r === undefined ? 'no conservation score' : `expression profile conserved with r ${f2(r)} over matched sorted populations`) + (Ph.any[mi] && Ph.any[mi][2] ? '; lethality reported in mutants' : ''), n ? PIC.units([[n, 'var(--link)']], `${n} phenotypes`) : null];
  });
  for (const f of GLANCE_MORE) job(() => need.then((rec) => f(gi, rec, R)));
  for (const x of PLUG) if (x.glance) job(() => need.then((rec) => plugCall(x, 'glance', gi, { rec, R })));
  /* the lead: what holds for this gene in more than one cohort (layer "evidence"), then one line per layer, the first two rows in view */
  const ev = PLUG.find((x) => x.id === 'evidence'), lead = h('div', {});
  if (ev) job(() => plugCall(ev, 'strip', gi, jump).then((node) => { if (node) lead.replaceChildren(node); return null; }));
  const all = h('button', { type: 'button', class: 'mini glmore', hidden: true, onclick: () => { grid.classList.remove('short'); all.remove(); } }, 'All layers');
  grid.classList.add('short');
  page.wait(Promise.all(jobs).then(() => { grid.classList.remove('filling'); const n = grid.children.length; if (n > GLANCE_SHOW) { all.textContent = `All ${n} layers`; all.hidden = false; } else grid.classList.remove('short'); }));
  return h('section', { class: 'card glancecard' }, h('header', {}, h('h2', {}, 'At a glance'), h('span', { class: 'sub' }, 'Select a line to see the data behind it'), ev && ev.aiTools ? ev.aiTools(gi) : null), lead, grid, all);
}
const brief = (t) => { if (typeof t !== 'string') return t; const cl = t.split('; '); let o = cl[0]; for (const c of cl.slice(1)) { if (o.length + c.length > 90) break; o += '; ' + c; } return o; };
const GLANCE_SHOW = 8;
const GLANCE_MORE = [];      // further layers add their line here: async (gi, rec, R) => [section id, layer, headline, detail] or null

/* ====================================================================== GENE SETS */
const SETS = { 'Interferon response': 'ISG15 IFI6 IFI44L IFI44 MX1 OAS1 OAS2 OAS3 IFIT1 IFIT2 IFIT3 RSAD2 XAF1 STAT1 IRF7', 'Erythroid': 'HBB HBA1 GATA1 KLF1 ALAS2 GYPA EPOR TFRC SLC4A1 HEMGN',
  'Stem cell': 'CD34 AVP HLF CRHBP MECOM HOPX SPINK2 PROM1 MLLT3 MEIS1', 'Cytotoxic': 'GZMB GZMA GZMH GZMK PRF1 NKG7 GNLY KLRD1 CST7 CTSW',
  'Plasma cell': 'JCHAIN MZB1 XBP1 SDC1 TNFRSF17 PRDM1 IRF4 SSR4 DERL3 FKBP11', 'Proliferation': 'MKI67 TOP2A BIRC5 CDK1 CCNB1 TYMS UBE2C NUSAP1 CENPF AURKB' };
const NRAND = 500, SET_MAX = 2000;
let ZREF = null, ENS = null;
/* every gene standardized over the healthy classes, and ten bins of expression level from which matched random sets are drawn */
async function zref() {
  if (ZREF) return ZREF;
  const R = await refData(), n = G.symbol.length, z = new Float32Array(n * NC), top = new Uint8Array(n), ok = new Uint8Array(n);
  for (let g = 0; g < n; g++) {
    let m = 0, t = 0;
    for (let c = 0; c < NC; c++) { const x = R[(g * NC + c) * 2], v = x === 255 ? 0 : x; z[g * NC + c] = v; m += v; if (v > t) t = v; }
    m /= NC; let ss = 0;
    for (let c = 0; c < NC; c++) { z[g * NC + c] -= m; ss += z[g * NC + c] * z[g * NC + c]; }
    const sd = Math.sqrt(ss / NC); top[g] = t;
    if (sd > 0 && t >= 4) { ok[g] = 1; for (let c = 0; c < NC; c++) z[g * NC + c] /= sd; } else for (let c = 0; c < NC; c++) z[g * NC + c] = 0;
  }
  const idx = []; for (let g = 0; g < n; g++) if (ok[g]) idx.push(g);
  idx.sort((a, b) => top[a] - top[b] || a - b);
  const binOf = new Int8Array(n).fill(-1), bins = Array.from({ length: 10 }, () => []);
  idx.forEach((g, k) => { const b = Math.min(9, Math.floor((k / idx.length) * 10)); binOf[g] = b; bins[b].push(g); });
  return (ZREF = { z, ok, binOf, bins });
}
function rng(seed) { return () => { seed = (seed + 0x6D2B79F5) | 0; let t = Math.imul(seed ^ (seed >>> 15), 1 | seed); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
function parseSet(text) {
  ENS ??= Object.fromEntries(G.ensembl.map((e, i) => [e, i]));
  const seen = new Set(), hit = [], miss = [];
  for (const tok of String(text).split(/[\s,;]+/).filter(Boolean)) {
    const i = SYM[tok] ?? SYM[tok.toUpperCase()] ?? ENS[tok.toUpperCase().replace(/\.\d+$/, '')];
    if (i === undefined) { if (!miss.includes(tok)) miss.push(tok); } else if (!seen.has(i)) { seen.add(i); hit.push(i); }
  }
  return { hit, miss };
}
function bh(ps) {
  const idx = ps.map((p, i) => [p, i]).filter(([p]) => isFinite(p)).sort((a, b) => a[0] - b[0]), q = new Array(ps.length).fill(NaN);
  let prev = 1;
  for (let k = idx.length - 1; k >= 0; k--) { prev = Math.min(prev, (idx[k][0] * idx.length) / (k + 1)); q[idx[k][1]] = prev; }
  return q;
}
/* For each column: the mean of the set, and where it lies among the random sets (z, two-sided normal P, FDR over the columns).
   get(gene, column) -> value, or NaN where the gene was not measured in that column. */
function scoreColumns(setGenes, randSets, ncol, get, minGenes) {
  const meanOf = (genes, j) => { let a = 0, k = 0; for (let i = 0; i < genes.length; i++) { const v = get(genes[i], j); if (v === v) { a += v; k++; } } return [k ? a / k : NaN, k]; };
  const out = [];
  for (let j = 0; j < ncol; j++) {
    const [m, k] = meanOf(setGenes, j);
    if (!(k >= minGenes)) { out.push({ j, mean: NaN, n: k, z: NaN, p: NaN }); continue; }
    let s1 = 0, s2 = 0, nb = 0;
    for (const r of randSets) { const [x, kk] = meanOf(r, j); if (kk >= minGenes) { s1 += x; s2 += x * x; nb++; } }
    const mu = s1 / nb, sd = Math.sqrt(Math.max(1e-12, s2 / nb - mu * mu)), z = (m - mu) / sd;
    out.push({ j, mean: m, n: k, z, p: pz(z), rand: mu });
  }
  const q = bh(out.map((o) => o.p));
  out.forEach((o, i) => (o.q = q[i]));
  return out;
}
function setHeat(genes, Z, R) {
  const cw = 15, ch = 15, left = 104, top = 176, W = left + NC * cw + 6, H = top + genes.length * ch + 6, g = [];
  CLS.forEach((c, ci) => { const x = left + ci * cw;
    g.push(s('rect', { x, y: top - 8, width: cw - 1, height: 5, fill: classCol(c) }));
    const t = s('text', { x: x + cw / 2 + 3.5, y: top - 12, transform: `rotate(-90 ${x + cw / 2 + 3.5} ${top - 12})`, 'text-anchor': 'start' }, c);
    t.setAttribute('style', 'font-family:var(--body);font-size:12px;fill:var(--ink2)'); g.push(t); });
  genes.forEach((gi, r) => { const y = top + r * ch;
    const t = s('text', { x: left - 6, y: y + ch - 3.5, 'text-anchor': 'end' }, G.symbol[gi]); t.setAttribute('style', 'font-size:12px;fill:var(--ink)');
    g.push(s('a', { href: gh(gi) }, t));
    for (let ci = 0; ci < NC; ci++) { const z = Z.z[gi * NC + ci];
      g.push(tipOn(s('rect', { x: left + ci * cw, y, width: cw - 1, height: ch - 1, fill: divCol(z / 2.5) }), () => [`${G.symbol[gi]} in ${CLS[ci]}`, [`mean ${f2(dq(R[(gi * NC + ci) * 2], 0, M.ref_max))} log1p(CP10k)`, `${z >= 0 ? '+' : ''}${z.toFixed(2)} SD from this gene's mean over the classes`]])); } });
  return h('div', { class: 'scroll' }, s('svg', { class: 'heat', viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: 'img', 'aria-label': 'Genes of the set by cell class', style: 'max-width:none;display:block' }, g));
}
const signed = (x, d = 2) => (isFinite(x) ? (x > 0 ? '+' : '') + minus(x.toFixed(d)) : '–');
async function vSignature() {
  const [Z, R] = await Promise.all([zref(), refData()]);
  const text = st.sigdraft ?? st.sig ?? '';
  const ta = h('textarea', { id: 'sig-genes', rows: 4, spellcheck: 'false', 'aria-label': 'Gene symbols or Ensembl ids', placeholder: 'Paste gene symbols or Ensembl ids, separated by spaces, commas or new lines', oninput: (e) => { st.sigdraft = e.target.value; } }, text);
  const run = (t) => { st.sig = t; st.sigdraft = t; render(); };
  const head = [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Gene sets'), h('h1', {}, 'Score your own gene list'),
    h('p', { class: 'lede' }, 'Paste a signature, a list of hits from a screen or the markers of a cluster. The page shows in which healthy cell classes the genes are expressed together, in which patient groups they move together, and how they relate to survival and to dependency in cell lines. Everything is computed in your browser; the list is sent nowhere.')),
  card('Gene list', null, ta, h('div', { class: 'controls' }, h('button', { type: 'button', class: 'primary', onclick: () => run(ta.value) }, 'Score the list'), h('span', { class: 'note' }, 'or try:'),
    h('div', { class: 'chips' }, Object.entries(SETS).map(([k, v]) => h('button', { type: 'button', class: 'chip', onclick: () => run(v) }, k)))))];
  if (!st.sig || !st.sig.trim()) return head;
  const { hit, miss } = parseSet(st.sig);
  const used = hit.filter((g) => Z.ok[g]).slice(0, SET_MAX), silent = hit.filter((g) => !Z.ok[g]);
  const found = h('p', { class: 'note' }, `${hit.length} gene${hit.length === 1 ? '' : 's'} recognized` + (silent.length ? `; ${silent.length} not scored because ${silent.length === 1 ? 'its' : 'their'} mean is under 0.13 in every healthy class (${silent.slice(0, 8).map((g) => G.symbol[g]).join(', ')}${silent.length > 8 ? ', …' : ''})` : '') +
    (miss.length ? `; ${miss.length} name${miss.length === 1 ? '' : 's'} not found (${miss.slice(0, 8).join(', ')}${miss.length > 8 ? ', …' : ''})` : '') + (hit.filter((g) => Z.ok[g]).length > SET_MAX ? `; the first ${fmt(SET_MAX)} are used` : '') + '.');
  if (used.length < 3) return [...head, card('Result', null, found, h('p', { class: 'empty' }, 'At least three recognized and expressed genes are needed.'))];
  const rand = rng(20261217 + used.length), rs = [];
  for (let b = 0; b < NRAND; b++) rs.push(used.map((g) => { const pool = Z.bins[Z.binOf[g]]; return pool[Math.floor(rand() * pool.length)]; }));
  /* healthy classes */
  const cs = scoreColumns(used, rs, NC, (g, c) => Z.z[g * NC + c], 3);
  const lo = Math.min(-1, Math.floor(Math.min(...cs.map((o) => o.mean)) * 2) / 2), hi = Math.max(1, Math.ceil(Math.max(...cs.map((o) => o.mean)) * 2) / 2);
  const rows = [];
  for (const l of M.lineages) { rows.push({ group: l.name, color: linCol(l.name) });
    M.classes.forEach((c, ci) => { if (c.lineage !== l.name) return; const o = cs[ci];
      rows.push({ label: c.name, value: o.mean, kind: 'bar', color: o.q < 0.05 && o.mean > 0 ? linCol(l.name) : 'var(--other)', href: '#cells-' + slug(c.name), text: `${signed(o.mean)}  ${o.q < 0.05 ? 'FDR ' + fp(o.q) : 'n.s.'}`,
        tip: [`${c.name}: ${signed(o.mean)}`, [`mean over ${o.n} genes of their standardized level`, `random sets: ${signed(o.rand)}; z ${signed(o.z, 1)}, FDR ${fp(o.q)}`]] }); }); }
  const best = cs.filter((o) => o.q < 0.05 && o.mean > 0).sort((a, b) => b.mean - a.mean).slice(0, 3).map((o) => CLS[o.j]);
  const order = [...used].sort((a, b) => { const am = (g) => { let k = 0; for (let c = 1; c < NC; c++) if (Z.z[g * NC + c] > Z.z[g * NC + k]) k = c; return k; }; return am(a) - am(b) || a - b; });
  const out = [...head, card('Healthy cell classes', `${used.length} genes; mean of their standardized expression in each class`, found,
    best.length ? h('p', {}, 'Expressed together in: ', h('b', {}, best.join(', ')), '.') : h('p', { class: 'note' }, 'No class stands out against random gene sets.'),
    rowsChart(rows, { min: lo, max: hi, zero: true, unit: 'score  FDR' }),
    h('p', { class: 'note' }, `Each gene is centered and scaled over the ${NC} class means of the healthy reference, so a class scores high when the genes of the set peak there. Colored bars: above ${NRAND} random gene sets of the same size and expression level at FDR 5%. Genes that are regulated together move together, so a real set stands out more easily than independent genes would: read the FDR as a ranking aid, not as a test of your hypothesis.`))];
  if (used.length <= 60) out.push(card('Gene by class', 'standardized expression of every gene of the set', ramp('−2.5 SD', '+2.5 SD', [-1, -0.5, 0, 0.5, 1].map(divCol)), setHeat(order, Z, R)));
  /* patients against controls, within a study */
  if (M.packs) {
    const [b1, b2] = await Promise.all([bin('mx/de1'), bin('mx/small')]);
    const D1 = new Uint8Array(b1), n1 = M.packs.de1.columns, P1 = M.packs.de1;
    const ds = scoreColumns(used, rs, n1, (g, j) => { const v = D1[g * n1 + j]; return v === 255 ? NaN : P1.lo + (v / 254) * (P1.hi - P1.lo); }, 5).filter((o) => isFinite(o.z));
    const cols = [{ name: 'Condition', get: (o) => h('a', { href: '#disease-' + slug(M.contrasts1[o.j].disease) }, M.contrasts1[o.j].disease) }, { name: 'Study', get: (o) => studyName(M.contrasts1[o.j].study) }, { name: 'Cell class', get: (o) => M.contrasts1[o.j].label },
      { name: 'Donors', num: 1, get: (o) => `${M.contrasts1[o.j].n_case} / ${M.contrasts1[o.j].n_control}` }, { name: 'Genes tested', num: 1, get: (o) => o.n }, { name: 'Mean t of the set', num: 1, get: (o) => h('span', { class: 'pill ' + (o.mean > 0 ? 'up' : 'down') }, signed(o.mean)) },
      { name: 'Random sets', num: 1, get: (o) => signed(o.rand) }, { name: 'FDR', num: 1, get: (o) => fp(o.q) }];
    const upc = ds.filter((o) => o.q < 0.05 && o.z > 0).sort((a, b) => b.z - a.z), dnc = ds.filter((o) => o.q < 0.05 && o.z < 0).sort((a, b) => a.z - b.z);
    out.push(card('Patients against control donors of the same study', `${ds.length} contrasts in which at least five genes of the set were tested`,
      h('h3', {}, `Set higher in patients (${upc.length})`), table(cols, upc.slice(0, 15), { empty: 'No contrast at FDR 5%.' }),
      h('h3', {}, `Set lower in patients (${dnc.length})`), table(cols, dnc.slice(0, 15), { empty: 'No contrast at FDR 5%.' }),
      h('p', { class: 'note' }, 'Mean of the Welch t statistics of the set (patients against control donors, per cell class), compared with the same random sets; FDR over all contrasts; the 15 strongest in each direction. A set of genes of another lineage can rise in every class of a sample dominated by one population (free RNA): look at the genes before believing the row.')));
    const S = new Uint8Array(b2), parts = M.packs.small.parts, wid = parts.reduce((a, p) => a + p.columns, 0), off = {};
    parts.reduce((a, p) => { off[p.name] = [a, p]; return a + p.columns; }, 0);
    const getS = (name) => { const [o, p] = off[name]; return (g, j) => { const v = S[g * wid + o + j]; return v === 255 ? NaN : p.lo + (v / 254) * (p.hi - p.lo); }; };
    const sv = scoreColumns(used, rs, off.cox[1].columns, getS('cox'), 5).filter((o) => isFinite(o.z));
    const dp = scoreColumns(used, rs, off.depmap[1].columns, getS('depmap'), 5).filter((o) => isFinite(o.z));
    out.push(h('div', { class: 'grid2' },
      card('Survival', 'mean Cox z of the set, per cohort', table([{ name: 'Cohort', get: (o) => `${M.surv[o.j].disease}: ${M.surv[o.j].cohort}` }, { name: 'Endpoint', get: (o) => M.surv[o.j].endpoint }, { name: 'Mean z', num: 1, get: (o) => h('span', { class: 'pill ' + (o.q < 0.05 ? (o.mean > 0 ? 'up' : 'down') : '') }, signed(o.mean)) },
        { name: 'Random sets', num: 1, get: (o) => signed(o.rand) }, { name: 'FDR', num: 1, get: (o) => fp(o.q) }], sv),
      h('p', { class: 'note' }, 'Positive: patients with higher expression of these genes live shorter, gene by gene, without covariates. Random sets are not centered on zero in a cohort where most expressed genes lean one way.')),
      card('Dependency in cell lines', 'mean CRISPR gene effect of the set', table([{ name: 'Cell-line group', get: (o) => `${M.depmap_groups[o.j].group} (${M.depmap_groups[o.j].n})` }, { name: 'Mean effect', num: 1, get: (o) => h('span', { class: 'pill ' + (o.q < 0.05 ? (o.mean < o.rand ? 'down' : 'up') : '') }, signed(o.mean)) },
        { name: 'Random sets', num: 1, get: (o) => signed(o.rand) }, { name: 'FDR', num: 1, get: (o) => fp(o.q) }], dp),
      h('p', { class: 'note' }, 'DepMap Chronos gene effect; 0 = no effect of the knock-out, -1 = the median of genes essential everywhere. Lower than random sets: the lines need these genes more than other genes of the same expression level.'))));
  }
  return out;
}

/* ====================================================================== TARGET FINDER */
/* lineages whose loss is the accepted price of hitting the tumor (the tumor's own healthy counterpart) */
const TUMOR_LIN = { AML: ['Myeloid', 'Dendritic'], 'B-ALL': ['B lineage'], 'T-ALL': ['T/NK'], 'Sezary syndrome': ['T/NK'], 'Mycosis fungoides': ['T/NK'], 'Follicular lymphoma': ['B lineage'] };
const TUMOR_LINES = { AML: 'AML', 'B-ALL': 'B-ALL', 'T-ALL': 'T-ALL', 'Sezary syndrome': 'Mature T/NK-cell neoplasm', 'Mycosis fungoides': 'Mature T/NK-cell neoplasm', 'Follicular lymphoma': 'Mature B-cell lymphoma' };
const T_CELLS = ['CD4 naive T', 'CD4 memory T', 'CD8 naive T', 'CD8 memory T', 'Treg'];
async function targetData() {
  const P = M.packs.sc, S = new Uint8Array(await bin('mx/sc')), nc = P.columns;
  const cols = P.groups.map((gi, col) => ({ g: M.sc_groups[gi], col }));
  const refc = {};
  cols.filter((x) => x.g.source === 'healthy reference').forEach((x) => (refc[x.g.label] ??= []).push(x.col));
  const val = (g, col) => { const v = S[g * nc + col]; return v === 255 ? NaN : P.lo + (v / 254) * (P.hi - P.lo); };
  const healthy = (g, c) => { let m = NaN; for (const col of refc[c] || []) { const v = val(g, col); if (v === v && !(m >= v)) m = v; } return m; };      // the highest tissue
  return { cols, refc, val, healthy, diseases: [...new Set(cols.filter((x) => x.g.label === 'Malignant cells').map((x) => x.g.disease))] };
}
/* one disease: every gene that passes the filters, ranked by the margin between malignant cells and the healthy cells to be spared */
function targetRows(T, cur, { mode, min, keep }) {
  const mal = T.cols.filter((x) => x.g.label === 'Malignant cells' && x.g.disease === cur), tol = new Set(TUMOR_LIN[cur] || []), classes = Object.keys(T.refc), tcs = T_CELLS.filter((c) => c in T.refc), rows = [];
  let unseen = 0;
  for (let g = 0; g < G.symbol.length; g++) {
    if (keep && !keep(g)) continue;
    const tv = mal.map((x) => T.val(g, x.col)).filter((v) => v === v).sort((a, b) => a - b);
    if (tv.length < Math.ceil(mal.length / 2)) continue;
    const tmed = tv.length % 2 ? tv[tv.length >> 1] : (tv[tv.length / 2 - 1] + tv[tv.length / 2]) / 2;
    if (tmed < min) continue;
    /* a healthy class without a value (its source files do not hold the gene) is not taken as zero: a gene is ranked only when the
       cells to be spared were measured: stem cells and every T-cell class, and in the other mode nine tenths of the classes outside the lineage */
    const hsc = T.healthy(g, 'HSC/MPP'), tv2 = tcs.map((c) => T.healthy(g, c));
    let out = 0, outc = '', seen = 0, all = 0;
    for (const c of classes) { if (tol.has(classLin(c))) continue; all++; const v = T.healthy(g, c); if (v === v) seen++; if (v > out) { out = v; outc = c; } }
    if (hsc !== hsc || tv2.some((v) => v !== v) || seen < 0.9 * all) { unseen++; continue; }
    const tc = Math.max(0, ...tv2);
    rows.push({ g, tmed, tlow: tv[0], n: tv.length, hsc, tc, out, outc, margin: mode === 'vital' ? tmed - Math.max(hsc, tc) : tmed - out });
  }
  return { rows: rows.sort((a, b) => b.margin - a.margin), studies: mal, unseen };
}
async function vTargets(arg) {
  if (!M.packs || !M.packs.sc) return [h('div', { class: 'head' }, h('h1', {}, 'Target finder'), h('p', { class: 'lede' }, 'Not built in this version of the data.'))];
  const [T, b2, X] = await Promise.all([targetData(), bin('mx/small'), extraTargets()]);
  const pick = (value, ...first) => select('Disease', [...first, ...T.diseases], value, (v) => v && (location.hash = '#targets-' + slug(v)), 'target-disease');
  const named = bySlug(T.diseases, arg);
  if (arg && !named) { const d = bySlug(M.diseases, arg, (x) => x.disease);       /* a condition of the atlas in which no study flags malignant cells */
    return notFound('Condition', d ? d.disease : arg, pick('', CHOOSE), d ? [' It needs malignant cells flagged by the study. See ', h('a', { href: '#disease-' + slug(d.disease) }, `${d.disease} in the atlas`), '.'] : null); }
  const cur = named || (T.diseases.includes(st.tdis) ? st.tdis : T.diseases[0]);
  st.tdis = cur;
  if (!['vital', 'lineage'].includes(st.tmode)) st.tmode = 'vital';
  const min = +st.tmin || 5, surfOnly = !!(X && st.tsurf !== false);
  const { rows, studies, unseen } = targetRows(T, cur, { mode: st.tmode, min, keep: surfOnly ? (g) => X.surface[g] >= 1 : null });
  const S = new Uint8Array(b2), parts = M.packs.small.parts, wid = parts.reduce((a, p) => a + p.columns, 0), dOff = parts.slice(0, parts.findIndex((p) => p.name === 'depmap')).reduce((a, p) => a + p.columns, 0), dP = parts.find((p) => p.name === 'depmap');
  const line = M.depmap_groups.findIndex((x) => x.group === TUMOR_LINES[cur]);
  const dep = (g) => { if (line < 0) return NaN; const v = S[g * wid + dOff + line]; return v === 255 ? NaN : dP.lo + (v / 254) * (dP.hi - dP.lo); };
  const lin = (TUMOR_LIN[cur] || []).map((l) => (/lineage$/.test(l) ? 'the ' + l : l + ' cells')).join(' and ');
  const cols = [{ name: 'Gene', get: (r) => geneLink(r.g) }, { name: 'Malignant cells', num: 1, get: (r) => f2(r.tmed, 1) }, { name: 'Lowest study', num: 1, get: (r) => f2(r.tlow, 1) }, { name: 'HSC/MPP', num: 1, get: (r) => f2(r.hsc, 1) }, { name: 'T cells', num: 1, get: (r) => f2(r.tc, 1) },
    { name: `Highest class outside ${lin}`, get: (r) => (r.outc ? `${r.outc} ${f2(r.out, 1)}` : '–') }, { name: 'Margin', num: 1, get: (r) => h('span', { class: 'pill ' + (r.margin >= 2 ? 'up' : '') }, signed(r.margin, 1)) },
    { name: `Dependency, ${TUMOR_LINES[cur] || ''} lines`, num: 1, get: (r) => { const v = dep(r.g); return h('span', { class: 'pill ' + (v < -0.5 ? 'down' : '') }, f2(v)); } }];
  if (X) cols.push({ name: 'Surface protein', get: (r) => ['–', 'one source', 'two or more sources'][X.surface[r.g] || 0] }, { name: 'Drugs against it', get: (r) => X.drugText(r.g) });
  const pos = rows.filter((r) => r.margin >= 2).length;
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Target finder'), h('h1', {}, 'Genes that set ', h('span', { style: cur.length < 12 ? 'white-space:nowrap' : null }, cur), ' cells apart'),
      h('p', { class: 'lede' }, 'For a cell therapy or an antibody the question is not only whether the tumor expresses a gene, but which healthy cells would be hit with it. This page ranks genes by the gap between the malignant cells of patients and the healthy blood cells that should be spared.')),
    h('div', { class: 'controls' }, pick(cur),
      select('Spare', [['vital', 'stem cells and T cells'], ['lineage', `every class outside ${lin}`]], st.tmode, (v) => { st.tmode = v; render(); }, 'target-mode'),
      select('Malignant cells at least', [3, 4, 5, 6, 7, 8].map((v) => [v, `${v} (${fmt(Math.round(Math.pow(2, v) - 1))} per million)`]), min, (v) => { st.tmin = +v; render(); }, 'target-min'),
      X ? select('Genes', [['1', 'cell-surface proteins'], ['0', 'all genes']], surfOnly ? '1' : '0', (v) => { st.tsurf = v === '1'; render(); }, 'target-surface') : null),
    h('div', { class: 'tiles' }, tile(String(studies.length), 'studies with malignant cells', `${studies.reduce((a, x) => a + x.g.donors, 0)} patients, ${fmt(studies.reduce((a, x) => a + x.g.cells, 0))} cells flagged by the submitters`), tile(fmt(rows.length), 'genes pass the filters'), tile(fmt(pos), 'with a margin of 2 or more', 'fourfold above the cells to spare')),
    card('Ranked by margin', st.tmode === 'vital' ? 'malignant cells minus the higher of healthy stem cells and T cells' : `malignant cells minus the highest healthy class outside ${lin}`, table(cols, rows.slice(0, 60), { empty: 'No gene passes these filters.' }),
      h('p', { class: 'note' }, `Levels are log2(counts per million + 1), summed per donor: for malignant cells the median over ${studies.length} ${studies.length === 1 ? 'study' : 'studies'} of the median over patients, and the lowest study beside it; for healthy classes the median over reference donors, in the tissue where it is highest. A margin of 2 is a fourfold difference. The first 60 of ${fmt(rows.length)} genes are listed.`),
      unseen ? h('p', { class: 'note' }, `Not ranked: ${fmt(unseen)} gene${unseen > 1 ? 's' : ''} that pass the filters in the malignant cells but have no value in healthy stem cells, in a T-cell class or in more than a tenth of the other healthy classes, because the source files of those cells do not hold the gene. A missing value is not read as absence.`) : null,
      h('p', { class: 'note keep' }, h('b', {}, 'What this screen cannot see. '), 'Only blood, marrow and lymphoid tissue are in the atlas: a gene absent from healthy blood cells may be essential in brain, heart or gut. RNA is not surface protein. A class median hides a small subpopulation that expresses the gene. Malignant cells are those the submitters flagged, by their own methods. Treat the list as candidates to check, not as targets.')),
  ];
}
/* surface proteins and drugs, once that layer is exported (targets.json); the page works without it */
let XT = null;
async function extraTargets() {
  if (!M.layers || !M.layers.targets || !M.layers.targets.finder) return null;
  return (XT ??= (async () => { const t = await json(M.layers.targets.finder); const surface = new Uint8Array(G.symbol.length);
    (t.surface.one || []).forEach((g) => (surface[g] = 1)); (t.surface.two || []).forEach((g) => (surface[g] = 2));
    const PH = (p) => (p >= 4 ? 'approved' : p >= 1 ? 'phase ' + Math.floor(p) : 'preclinical');
    const drugText = (g) => { const d = t.drugs.genes[g]; if (!d) return '–'; const best = [...d].sort((a, b) => b[2] - a[2] || b[1] - a[1])[0]; return `${t.drugs.names[best[0]]}${d.length > 1 ? ' +' + (d.length - 1) : ''} (${best[2] > 0 ? PH(best[2]) + ', blood or immune' : PH(best[1])})`; };
    return { ...t, surface, drugText, PH }; })());
}

/* ====================================================================== A GENE ON THE MAP */
/* every cell of the map is drawn with the level of its small neighborhood (28_reference_micro.py) */
async function microRow(gi) {
  const mi = M.umap && M.umap.micro;
  if (!mi) return null;
  const b = await bin(`u/${pad3(Math.floor(gi / mi.chunk))}`);
  return new Uint8Array(b, (gi % mi.chunk) * mi.k, mi.k);
}
function umapGene(U, row, name, { width = 520 } = {}) {
  const mi = M.umap.micro, W = width, H = Math.round(W * M.umap.aspect), pad = 10, dpr = Math.min(2, devicePixelRatio || 1);
  const cv = h('canvas', { width: W * dpr, height: H * dpr, style: `width:100%;max-width:${W}px;aspect-ratio:${W}/${H};display:block`, role: 'img', 'aria-label': `${name} on the map of the healthy reference` });
  const ctx = cv.getContext('2d'); ctx.scale(dpr, dpr);
  const X = (i) => pad + (U.x[i] / 65535) * (W - 2 * pad), Y = (i) => H - pad - (U.y[i] / 65535) * (H - 2 * pad);
  const code = (i) => { const v = row[U.m[i]]; return v === 255 ? 0 : v; };
  let top = 0; for (let k = 0; k < mi.k; k++) if (row[k] !== 255 && row[k] > top) top = row[k];
  const by = Array.from({ length: 255 }, () => []);          // cells in the order of their level: those that express the gene are drawn last
  for (let i = 0; i < U.n; i++) by[code(i)].push(i);
  const gray = cssv('other');
  for (let v = 0; v < 255; v++) { if (!by[v].length) continue;
    const t = top ? v / top : 0;
    if (t < 0.1) { ctx.globalAlpha = 0.2; ctx.fillStyle = gray; } else { ctx.globalAlpha = 0.9; ctx.fillStyle = seqCol(0.15 + 0.85 * t); }
    for (const i of by[v]) ctx.fillRect(X(i) - 0.85, Y(i) - 0.85, 1.7, 1.7); }
  ctx.globalAlpha = 1;
  const near = (e) => { const r = cv.getBoundingClientRect(), mx = ((e.clientX - r.left) / r.width) * W, my = ((e.clientY - r.top) / r.height) * H; let best = -1, bd = 64;
    for (let i = 0; i < U.n; i++) { const dx = X(i) - mx, dy = Y(i) - my, d = dx * dx + dy * dy; if (d < bd) { bd = d; best = i; } } return best; };
  cv.addEventListener('pointermove', (e) => { const i = near(e); if (i < 0) { hideTip(); cv.style.cursor = ''; return; } cv.style.cursor = 'pointer'; showTip(e, `${name} ${f2(dq(code(i), 0, mi.max), 1)}`, [CLS[U.c[i]], M.umap.tissues[U.t[i]], 'level of the neighborhood, log2(CPM + 1)']); });
  cv.addEventListener('pointerleave', hideTip);
  cv.addEventListener('click', (e) => { const i = near(e); if (i >= 0) location.hash = '#cells-' + slug(CLS[U.c[i]]); });
  return { cv, top: dq(top, 0, mi.max) };
}
async function pMapGene(gi) {
  const [U, row] = await Promise.all([umapData(), microRow(gi)]);
  if (!U || !U.m || !row) return null;
  const mi = M.umap.micro, g = umapGene(U, row, G.symbol[gi]);
  if (!(g.top > 0)) return card('On the map of healthy cells', null, h('p', { class: 'empty' }, 'No neighborhood of the healthy reference has a count for this gene.'));
  return card('On the map of healthy cells', 'every cell drawn with the level of its neighborhood',
    h('div', { class: 'grid2' },
      h('div', {}, g.cv, h('div', { class: 'legend' }, ramp('0', `${f2(g.top, 1)} log2(CPM + 1)`, [0.15, 0.36, 0.58, 0.79, 1].map(seqCol)), h('span', {}, h('i', { class: 'ld', style: 'background:var(--other)' }), 'under a tenth of the highest'))),
      h('div', {}, umapChart(U, (ci) => classCol(CLS[ci]), { width: 520 }), legend(M.lineages.map((l, k) => ['', `var(--s${k + 1})`, l.name])))),
    h('p', { class: 'note' }, `Left: ${G.symbol[gi]}. Right: the same map by lineage. The ${fmt(mi.cells)} cells of the reference were grouped into ${fmt(mi.of)} small neighborhoods of the model's latent space without using the labels (median ${fmt(mi.median_cells)} cells); counts were summed in each, and every cell on the map carries the value of its neighborhood. This is a smoothed picture: finer than the ${NC} classes, but it does not show how cells differ inside a neighborhood. ${pct(mi.own_lineage, 1)} of cells sit in a neighborhood whose majority lineage is their own. The scale is the gene's own.`));
}

/* ====================================================================== COMPARE TWO GROUPS */
const pad2 = (k) => String(k).padStart(2, '0');
async function groupColumn(k) {
  const P = M.packs.groups, n = G.symbol.length, b = await bin(`mx/c${pad2(Math.floor(k / P.per_file))}`);
  return new Uint8Array(b, (k % P.per_file) * n, n);
}
const gStudy = (x) => (x.source === 'healthy reference' ? '' : x.study);
const gCond = (x) => `${x.disease}|${x.condition}|${x.tissue}`;
const condText = (x) => (x.source === 'healthy reference' ? `Healthy donors, ${x.tissue}` : x.condition === 'case' ? `${x.disease}, ${x.tissue}` : `${x.condition === 'control' ? 'Control donors' : 'Control donors of another study'}, ${x.tissue}`);
const gText = (x) => `${x.label} · ${condText(x)} · ${gStudy(x) ? studyName(x.study) : 'healthy reference'}`;
function groupPicker(tag, color, cur, set) {
  const all = M.sc_groups.map((x, k) => [x, k]), g = M.sc_groups[cur];
  const studies = [...new Set(all.map(([x]) => gStudy(x)))].map((s) => [s, s ? studyName(s) : 'Healthy reference']).sort((a, b) => (a[0] === '') - (b[0] === '') || String(a[1]).localeCompare(String(b[1])));
  const inStudy = all.filter(([x]) => gStudy(x) === gStudy(g)), conds = [...new Map(inStudy.map(([x]) => [gCond(x), condText(x)]))], inCond = inStudy.filter(([x]) => gCond(x) === gCond(g));
  const pick = (list) => (list.find(([x]) => x.label === g.label) || [...list].sort((a, b) => b[0].donors - a[0].donors)[0])[1];      // keep the cell class when the study changes
  return h('div', { class: 'controls picker' }, h('span', { class: 'gtag' }, h('i', { class: 'ld', style: `background:${color}` }), tag),
    select('Study', [studies.find((s) => s[0] === ''), { group: 'Disease studies', options: studies.filter((s) => s[0] !== '') }], gStudy(g), (v) => set(pick(all.filter(([x]) => gStudy(x) === v))), `cmp-study-${tag}`),
    select('Donors', conds, gCond(g), (v) => set(pick(inStudy.filter(([x]) => gCond(x) === v))), `cmp-cond-${tag}`),
    select('Cells', inCond.map(([x, k]) => [k, `${x.label} (${x.donors} donors)`]), cur, (v) => set(+v), `cmp-class-${tag}`));
}
function compareScatter(rows, mark, names, hi) {
  const W = 440, H = 440, L = 44, B = 40, T = 12, R = 12, dpr = Math.min(2, devicePixelRatio || 1);
  const cv = h('canvas', { width: W * dpr, height: H * dpr, style: `width:100%;max-width:${W}px;aspect-ratio:1;display:block`, role: 'img', 'aria-label': `Every gene: level in ${names[0]} against level in ${names[1]}` });
  const ctx = cv.getContext('2d'); ctx.scale(dpr, dpr);
  const X = (v) => L + (v / hi) * (W - L - R), Y = (v) => H - B - (v / hi) * (H - B - T);
  ctx.strokeStyle = cssv('grid'); ctx.fillStyle = cssv('ink3'); ctx.font = '12px Inter, sans-serif'; ctx.lineWidth = 1;
  for (let v = 0; v <= hi; v += 4) { ctx.beginPath(); ctx.moveTo(X(v), Y(0)); ctx.lineTo(X(v), Y(hi)); ctx.moveTo(X(0), Y(v)); ctx.lineTo(X(hi), Y(v)); ctx.stroke(); ctx.textAlign = 'center'; ctx.fillText(String(v), X(v), H - B + 14); ctx.textAlign = 'right'; ctx.fillText(String(v), L - 6, Y(v) + 4); }
  ctx.strokeStyle = cssv('ink3'); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(X(0), Y(0)); ctx.lineTo(X(hi), Y(hi)); ctx.stroke(); ctx.setLineDash([]);
  ctx.font = '13px Inter, sans-serif'; ctx.fillStyle = cssv('ink2'); ctx.textAlign = 'center'; ctx.fillText('B', (L + W - R) / 2, H - 6);
  ctx.save(); ctx.translate(12, (T + H - B) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText('A', 0, 0); ctx.restore();
  ctx.fillStyle = cssv('other'); ctx.globalAlpha = 0.45;
  for (const r of rows) if (!mark.has(r.g)) ctx.fillRect(X(r.b) - 1, Y(r.a) - 1, 2, 2);
  ctx.globalAlpha = 0.95;
  for (const r of rows) { const m = mark.get(r.g); if (!m) continue; ctx.fillStyle = cssv(m); ctx.beginPath(); ctx.arc(X(r.b), Y(r.a), 3, 0, 6.3); ctx.fill(); }
  ctx.globalAlpha = 1;
  const near = (e) => { const q = cv.getBoundingClientRect(), mx = ((e.clientX - q.left) / q.width) * W, my = ((e.clientY - q.top) / q.height) * H; let best = null, bd = 100;
    for (const r of rows) { const dx = X(r.b) - mx, dy = Y(r.a) - my, d = dx * dx + dy * dy - (mark.has(r.g) ? 30 : 0); if (d < bd) { bd = d; best = r; } } return best; };
  cv.addEventListener('pointermove', (e) => { const r = near(e); if (!r) { hideTip(); cv.style.cursor = ''; return; } cv.style.cursor = 'pointer'; showTip(e, G.symbol[r.g], [`A ${f2(r.a, 1)}`, `B ${f2(r.b, 1)}`, `difference ${signed(r.a - r.b, 1)}`]); });
  cv.addEventListener('pointerleave', hideTip);
  cv.addEventListener('click', (e) => { const r = near(e); if (r) location.hash = gh(r.g); });
  return cv;
}
async function vCompare() {
  const P = M.packs && M.packs.groups;
  if (!P) return [h('div', { class: 'head' }, h('h1', {}, 'Compare two groups'), h('p', { class: 'lede' }, 'Not built in this version of the data.'))];
  const ok = (k) => Number.isInteger(k) && k >= 0 && k < M.sc_groups.length;
  if (!ok(st.cmpA)) { const c = M.sc_groups.map((x, k) => [x, k]).filter(([x]) => x.label === 'Malignant cells' && x.disease === 'AML').sort((a, b) => b[0].donors - a[0].donors)[0]; st.cmpA = c ? c[1] : 0; }
  if (!ok(st.cmpB)) { const c = M.sc_groups.findIndex((x) => x.source === 'healthy reference' && x.tissue === 'bone marrow' && x.label === 'HSC/MPP'); st.cmpB = c >= 0 ? c : M.sc_groups.length - 1; }
  const A = st.cmpA, B = st.cmpB, ga = M.sc_groups[A], gb = M.sc_groups[B], min = +st.cmpmin || 4;
  const [ca, cb] = await Promise.all([groupColumn(A), groupColumn(B)]);
  const rows = [];
  for (let g = 0; g < G.symbol.length; g++) { if (ca[g] === 255 || cb[g] === 255 || (ca[g] === 0 && cb[g] === 0)) continue; rows.push({ g, a: dq(ca[g], P.lo, P.hi), b: dq(cb[g], P.lo, P.hi) }); }
  const up = rows.filter((r) => r.a >= min).sort((x, y) => y.a - y.b - (x.a - x.b)).slice(0, 40), down = rows.filter((r) => r.b >= min).sort((x, y) => x.a - x.b - (y.a - y.b)).slice(0, 40);
  const mark = new Map([...up.slice(0, 25).map((r) => [r.g, 'case']), ...down.slice(0, 25).map((r) => [r.g, 'ref'])]);
  const hi = Math.max(8, Math.ceil(Math.max(...rows.map((r) => Math.max(r.a, r.b))) / 4) * 4);
  const same = A === B, cross = gStudy(ga) !== gStudy(gb);
  const tested = !cross && ga.label === gb.label && ga.tissue === gb.tissue && ga.condition !== gb.condition ? M.contrasts1.find((c) => c.study === ga.study && c.label === ga.label && c.tissue === ga.tissue) : null;
  const cols = (first) => [{ name: 'Gene', get: (r) => geneLink(r.g) }, { name: 'A', num: 1, get: (r) => f2(r.a, 1) }, { name: 'B', num: 1, get: (r) => f2(r.b, 1) }, { name: 'A − B', num: 1, get: (r) => signed(r.a - r.b, 1), bar: (r) => r.a - r.b, color: () => (first ? 'var(--case)' : 'var(--ref)') }];
  const toSet = (list) => h('a', { href: '#signature', onclick: () => { st.sig = st.sigdraft = list.map((r) => G.symbol[r.g]).join(' '); } }, 'Score these genes as a set');
  return [
    h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Compare'), h('h1', {}, 'Any two groups, side by side'),
      h('p', { class: 'lede' }, `Pick any two of the ${fmt(M.sc_groups.length)} groups of the atlas: a cell class in the patients or controls of one study, or in the healthy reference. The page lists the genes that differ most between them.`)),
    h('div', { class: 'pickers' }, groupPicker('A', 'var(--case)', A, (k) => { st.cmpA = k; render(); }), groupPicker('B', 'var(--ref)', B, (k) => { st.cmpB = k; render(); }),
      h('div', { class: 'controls' }, select('Listed genes reach at least', [2, 3, 4, 5, 6, 8].map((v) => [v, `${v} (${fmt(Math.round(Math.pow(2, v) - 1))} per million)`]), min, (v) => { st.cmpmin = +v; render(); }, 'cmp-min'),
        h('button', { type: 'button', class: 'mini', onclick: () => { [st.cmpA, st.cmpB] = [st.cmpB, st.cmpA]; render(); } }, 'Swap A and B'))),
    h('div', { class: 'tiles' }, tile(`${ga.donors}`, 'donors in A', `${fmt(ga.cells)} cells · ${gText(ga)}`), tile(`${gb.donors}`, 'donors in B', `${fmt(gb.cells)} cells · ${gText(gb)}`), tile(fmt(rows.length), 'genes with a value in both')),
    same ? card('Pick two different groups', null, h('p', { class: 'empty' }, 'A and B are the same group.')) : null,
    same ? null : card('Every gene', 'level in A against level in B; select a point to open the gene', h('div', { class: 'mapwrap' }, compareScatter(rows, mark, [gText(ga), gText(gb)], hi),
      h('div', {}, legend([['', 'var(--case)', 'the 25 genes most above the diagonal (higher in A)'], ['', 'var(--ref)', 'the 25 genes most below it (higher in B)']]),
        h('p', { class: 'note', style: 'margin-top:10px' }, 'Both axes: median over donors of log2(counts per million + 1), counts summed per donor. One unit is a twofold difference.'),
        tested ? h('p', { style: 'margin-top:10px' }, 'These two groups are patients and controls of one study: a tested version of this comparison, with a model per gene, is on the page of ', h('a', { href: '#disease-' + slug(tested.disease) }, tested.disease), '.') : null,
        cross ? h('p', { class: 'note keep', style: 'margin-top:10px' }, h('b', {}, 'Different sources. '), 'A and B were measured by different laboratories, often with different chemistry. Part of every difference below is technical; genes that also differ between healthy donors of the two sources are not evidence of biology.') : null))),
    same ? null : h('div', { class: 'grid2' }, card('Higher in A', gText(ga), table(cols(true), up, { empty: 'No gene reaches the level asked for.' }), up.length ? h('p', {}, toSet(up)) : null), card('Higher in B', gText(gb), table(cols(false), down, { empty: 'No gene reaches the level asked for.' }), down.length ? h('p', {}, toSet(down)) : null)),
    card('How to read this', null, h('p', { class: 'note' }, 'This is a description, not a test: the atlas serves a summary per group and never a value per donor, so no P value can be computed here. The difference of two medians says nothing about the spread between donors; a group of three donors is listed like a group of three hundred. Where patients and controls of the same study are compared, use the tested contrasts on the Disease page. Genes of the sex chromosomes (XIST, RPS4Y1) appear when the two groups differ in their share of women; hemoglobin and platelet genes appear when samples differ in free RNA.')),
  ];
}

/* ====================================================================== MATCH YOUR OWN PROFILE */
const MATCH_EX = [['AML blasts of patients', (x) => x.label === 'Malignant cells' && x.disease === 'AML'], ['T-ALL blasts', (x) => x.label === 'Malignant cells' && x.disease === 'T-ALL'], ['Follicular lymphoma cells', (x) => x.label === 'Malignant cells' && x.disease === 'Follicular lymphoma'], ['Sézary cells', (x) => x.label === 'Malignant cells' && x.disease === 'Sezary syndrome']];
function parseProfile(text) {
  ENS ??= Object.fromEntries(G.ensembl.map((e, i) => [e, i]));
  const val = new Map(), miss = []; let lines = 0;
  for (const line of String(text).split(/\r?\n/)) {
    const t = line.trim().split(/[\t,; ]+/).filter(Boolean);
    if (t.length < 2) continue;
    const x = Number(t[t.length - 1]);
    if (!isFinite(x)) continue;                                  // a header line
    lines++;
    const name = t[0].replace(/^["']|["']$/g, ''), u = name.toUpperCase().replace(/\.\d+$/, ''), g = SYM[name] ?? SYM[u] ?? ENS[u] ?? ALIAS[u];
    if (g === undefined) { if (miss.length < 2000) miss.push(name); } else if (!val.has(g)) val.set(g, x);
  }
  return { val, miss, lines };
}
function ranks(v) {      // average ranks for ties
  const o = v.map((x, i) => i).sort((a, b) => v[a] - v[b]), r = new Float64Array(v.length);
  for (let i = 0; i < o.length;) { let j = i; while (j + 1 < o.length && v[o[j + 1]] === v[o[i]]) j++; const m = (i + j) / 2 + 1; for (let k = i; k <= j; k++) r[o[k]] = m; i = j + 1; }
  return r;
}
function pearson(a, b) { let ma = 0, mb = 0; const n = a.length; for (let i = 0; i < n; i++) { ma += a[i]; mb += b[i]; } ma /= n; mb /= n; let sab = 0, sa = 0, sb = 0; for (let i = 0; i < n; i++) { const x = a[i] - ma, y = b[i] - mb; sab += x * y; sa += x * x; sb += y * y; } return sab / Math.sqrt(sa * sb); }
/* the same rule as match_classes() of the exporter, which tests it on sorted populations */
function matchClasses(val, R) {
  const code = (g, c) => { const x = R[(g * NC + c) * 2]; return x === 255 ? 0 : x; }, cand = [];
  for (const g of val.keys()) { let m = 0, t = 0; for (let c = 0; c < NC; c++) { const x = code(g, c); m += x; if (x > t) t = x; } m /= NC; let ss = 0; for (let c = 0; c < NC; c++) ss += (code(g, c) - m) ** 2; if (t >= 4 && ss > 0) cand.push([g, Math.sqrt(ss / NC)]); }
  const mk = cand.sort((a, b) => b[1] - a[1] || a[0] - b[0]).slice(0, M.match.markers).map((x) => x[0]);
  if (mk.length < 50) return { n: mk.length, rho: [] };
  const u = ranks(mk.map((g) => val.get(g)));
  return { n: mk.length, rho: CLS.map((_, c) => pearson(u, ranks(mk.map((g) => code(g, c))))) };
}
async function vMatch() {
  if (!M.match) return [h('div', { class: 'head' }, h('h1', {}, 'Match your own profile'), h('p', { class: 'lede' }, 'Not built in this version of the data.'))];
  const R = await refData(), mc = M.match;
  const text = st.matchdraft ?? st.match ?? '';
  const ta = h('textarea', { id: 'match-profile', rows: 6, spellcheck: 'false', 'aria-label': 'One gene and one number per line', placeholder: 'One gene and one number per line, for example:\nCD79A\t812\nMS4A1\t455\nCD3E\t0\n…\nTab, comma or space between them. Symbols or Ensembl ids. Counts, CPM, TPM or log values all work: only the order of the genes is used.', oninput: (e) => { st.matchdraft = e.target.value; } }, text);
  const run = (t) => { st.match = t; st.matchdraft = t; render(); };
  const example = async (test) => { const c = M.sc_groups.map((x, k) => [x, k]).filter(([x]) => test(x)).sort((a, b) => b[0].donors - a[0].donors)[0]; if (!c) return; const col = await groupColumn(c[1]), P = M.packs.groups, out = [];
    for (let g = 0; g < G.symbol.length; g++) if (col[g] !== 255) out.push(`${G.symbol[g]}\t${dq(col[g], P.lo, P.hi).toFixed(2)}`);
    st.matchname = `${gText(c[0])} (${c[0].donors} donors)`; run(out.join('\n')); };
  const head = [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Match'), h('h1', {}, 'Which healthy cell does your profile resemble?'),
    h('p', { class: 'lede' }, 'Paste the expression profile of a cluster, a sorted population or a bulk sample. The page ranks the healthy cell classes of the reference by how closely their profile follows yours. Everything is computed in your browser; the profile is sent nowhere.')),
  card('Your profile', null, ta, h('div', { class: 'controls' }, h('button', { type: 'button', class: 'primary', onclick: () => { st.matchname = null; run(ta.value); } }, 'Match the profile'), M.packs && M.packs.groups ? [h('span', { class: 'note' }, 'or try a group of the atlas:'),
    h('div', { class: 'chips' }, MATCH_EX.map(([k, test]) => h('button', { type: 'button', class: 'chip', onclick: () => example(test) }, k)))] : null))];
  const how = card('How well this works', 'tested on populations sorted and measured in bulk by others', h('p', {}, `${mc.right} of ${mc.n} sorted populations from ${mc.sources} bulk data sets, none of them used to build the reference, land in the lineage their name says (${pct(mc.right / mc.n)}).`),
    table([{ name: 'Lineage by name', get: (r) => r.lineage }, { name: 'Populations', num: 1, get: (r) => r.n }, { name: 'Best class in that lineage', num: 1, get: (r) => `${r.right} (${pct(r.right / r.n)})` }], mc.by_lineage),
    mc.wrong.length ? h('p', { class: 'note' }, 'Not in the expected lineage: ' + mc.wrong.map((w) => `${w.population} (${w.source}) → ${w.best}`).join('; ') + '.') : null,
    h('p', { class: 'note' }, `Rule: of the genes you give, the ${fmt(mc.markers)} that differ most between the ${NC} healthy classes are kept; Spearman correlation between your values and each class mean over those genes. The lineage a population should fall in was fixed by its name before the test was run. A lineage is the level this test supports: neighboring classes of one lineage (naive and memory T cells, for instance) are often close. This is a match of one averaged profile, not a mapping of single cells.`));
  if (!st.match || !st.match.trim()) return [...head, how];
  const { val, miss, lines } = parseProfile(st.match), res = matchClasses(val, R);
  const found = h('p', { class: 'note' }, `${fmt(lines)} lines read, ${fmt(val.size)} genes recognized` + (miss.length ? `, ${fmt(miss.length)}${miss.length >= 2000 ? ' or more' : ''} names not found (${miss.slice(0, 6).join(', ')}${miss.length > 6 ? ', …' : ''})` : '') + `; ${fmt(res.n)} genes used.` + (st.matchname ? ` Profile: ${st.matchname}.` : ''));
  if (!res.rho.length) return [...head, card('Result', null, found, h('p', { class: 'empty' }, 'At least 50 recognized genes that differ between healthy classes are needed. A whole profile works best: several thousand genes, including those that are not expressed.')), how];
  const order = CLS.map((_, c) => c).sort((a, b) => res.rho[b] - res.rho[a]), best = order[0], other = order.find((c) => classLin(CLS[c]) !== classLin(CLS[best]));
  const gap = res.rho[best] - res.rho[other], weak = res.rho[best] < 0.3, close = gap < 0.03;
  const lo = Math.min(0, Math.floor(Math.min(...res.rho) * 10) / 10), rows = [];
  for (const l of M.lineages) { rows.push({ group: l.name, color: linCol(l.name) });
    M.classes.forEach((c, ci) => { if (c.lineage !== l.name) return; rows.push({ label: c.name, value: res.rho[ci], kind: 'bar', color: order.indexOf(ci) < 3 ? linCol(l.name) : 'var(--other)', href: '#cells-' + slug(c.name), text: f2(res.rho[ci]), tip: [`${c.name}: ${f2(res.rho[ci])}`, [`Spearman correlation over ${fmt(res.n)} genes`]] }); }); }
  return [...head,
    h('div', { class: 'tiles' }, tile(CLS[best], 'closest healthy class', `correlation ${f2(res.rho[best])}`), tile(classLin(CLS[best]), 'lineage', `${signed(gap)} above the best class of another lineage (${CLS[other]})`), tile(fmt(res.n), 'genes used', `of ${fmt(val.size)} recognized`)),
    card('Healthy classes, by resemblance', 'Spearman correlation with your profile; the three closest are colored', found,
      weak ? h('p', {}, h('b', {}, 'No healthy class resembles this profile closely. '), 'A best correlation under 0.3 usually means too few genes, a tissue outside blood, or values that are not expression levels.') : close ? h('p', {}, h('b', {}, 'Two lineages are about equally close. '), `${CLS[best]} and ${CLS[other]} differ by ${f2(gap)}: a mixture of cells, or a state between the two.`) : h('p', {}, 'Closest: ', h('b', {}, order.slice(0, 3).map((c) => CLS[c]).join(', ')), '.'),
      rowsChart(rows, { min: lo, max: 1, zero: lo < 0, unit: 'correlation' })),
    how];
}

/* ====================================================================== TOOLS */
/* a list of pages: the name, what it answers, and what to know before trusting it */
const dir = (list) => h('div', { class: 'dir' }, list.map(([href, name, text, note]) => h('a', { href }, h('h2', {}, name), h('p', {}, text), h('p', { class: 'dnote' }, note || ''))));
function vTools() {
  const it = [['#signature', 'Score a gene list', 'Paste a signature or the hits of a screen: in which healthy classes the genes are expressed together, in which patient groups they move together, and how they relate to survival and dependency.', 'Against 500 random gene sets of the same size and expression level.'],
    ['#targets', 'Target finder', 'Genes that set the malignant cells of patients apart from the healthy blood cells that should be spared, with dependency in cell lines beside them.', [...new Set(M.sc_groups.filter((g) => g.label === 'Malignant cells').map((g) => g.disease))].join(', ') + '.'],
    ['#compare', 'Compare two groups', `Any two of the ${fmt(M.sc_groups.length)} groups of the atlas side by side: a cell class in patients, in controls or in the healthy reference.`, 'A description of two medians, not a test.'],
    ['#match', 'Match your own profile', 'Paste the profile of a cluster or a sorted population: which healthy cell classes it resembles most.', M.match ? `${M.match.right} of ${M.match.n} sorted populations measured by others land in the right lineage.` : '']];
  const more = PLUG.filter((x) => x.pages && x.overview).map((x) => { const o = x.overview(), m = o && /^(.*?[.;]) (?=\S)(.*)$/s.exec(o[2]); return o ? [o[3] && o[3] !== '#gene' ? o[3] : '#' + Object.keys(x.pages)[0], o[1], m ? m[1].replace(/;$/, '.') : o[2], m ? cap(m[2]) : ''] : null; }).filter(Boolean);
  return [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Tools'), h('h1', {}, 'Ask your own question'), h('p', { class: 'lede' }, 'Five tools that work on the whole atlas at once. All of them run in your browser: nothing you paste leaves this page.')),
    dir([...it, ['#explore', 'Cell explorer', 'The healthy reference on the whole screen: turn it, enter it, light one gene or two, a condition or a cell class, and save the picture.', '']]),
    DL ? h('h2', { class: 'part' }, 'On your own computer') : null,
    DL ? dir([['#studies', 'Label your own cells', `Download the frozen reference model and the script the atlas uses for every study: one of ${NC} classes, a lineage and a novelty score for each cell of your count matrix.`,
      `Release ${DL.release}` + (DL.mapper && DL.mapper.loso_class ? `; about ${pct(DL.mapper.loso_class)} class and ${pct(DL.mapper.loso_lineage)} lineage accuracy on a new laboratory's data.` : '.')]]) : null,
    more.length ? h('h2', { class: 'part' }, 'More pages') : null,
    more.length ? dir(more) : null];
}

/* ====================================================================== HELP */
/* Worked questions: each a few steps with a live example. The examples are chosen from the data, so they stay true when the data change. */
function vHelp() {
  const n = M.numbers, ev = M.layers.evidence, steps = (...li) => h('ol', { class: 'steps' }, li.filter(Boolean).map((x) => h('li', {}, x)));
  const a = (href, text) => h('a', { href }, text), b = (t) => h('b', {}, t);
  const eg = ((ev && ev.numbers.examples) || ['CD19', 'MPO']).filter((x) => x in SYM), g1 = eg[0] || G.symbol[0];
  /* a condition with replicated findings, to show a full disease page; else the condition with the most studies */
  const rc = ev ? ev.contexts.map(([kind, condition, , , up, down, shown]) => ({ kind, condition, nf: up + down, shown })).filter((c) => c.shown && M.diseases.some((d) => d.disease === c.condition)).sort((x, y) => y.nf - x.nf)[0] : null;
  const d1 = rc ? rc.condition : [...M.diseases].sort((x, y) => y.studies - x.studies)[0].disease;
  const tl = M.packs && M.packs.sc;
  const opened = (d) => { d.open = true; return d; };      // the first question shows what an answer looks like
  return [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Help'), h('h1', {}, 'How to use the atlas'), h('p', { class: 'lede' }, 'Five questions, each answered in a few steps. On every page a number opens the data behind it, and every table and chart can be copied or saved.')),
    card('Start from a question', 'open one', items(
      opened(topic('Where is my gene expressed, and does it change in disease?', steps(
        ['Type the gene in the search box at the top (press ', h('kbd', {}, '/'), '): a symbol, an older name or an Ensembl id. Example: ', a('#gene-' + g1, g1), '.'],
        [b('At a glance'), ' leads with the replicated findings of the gene, then one line per layer. Select a line to open its data.'],
        ['The tabs hold the rest: Expression, Disease, Regulation and genetics, Function and drugs, Mouse.'],
        ['Each card has ', b('Link'), ' (the address of that card), ', b('SVG'), ' and ', b('PNG'), ' (the figure), and each table ', b('Copy'), ' and ', b('CSV'), '.']))),
      topic('What changes in a disease, and does it hold in a second cohort?', steps(
        ['Open ', a('#disease', 'Diseases'), ' and choose the condition. Example: ', a('#disease-' + slug(d1), d1), '.'],
        [b('At a glance'), ' says first what two cohorts or more agree on, then what single cells, cell shares and bulk series show.'],
        [b('What holds in more than one cohort'), ' lists the genes raised and lowered, with the number of cohorts behind each.'],
        ['A difference found in one study is a lead. Every list says how many studies and how many donors stand behind it.'])),
      topic('Which cell is this? What marks a cell class?', steps(
        ['Open ', a('#cells', 'Cell types'), ` and choose one of the ${n.ref_classes} classes: its marker genes, surface proteins and its share of every study.`],
        ['Or point at the cells themselves in the ', a('#explore', 'cell explorer'), ': drag to turn, scroll to come closer, and light one gene or ', a('#explore-CD34+CD38', 'two at once'), '.'],
        ['A cluster of your own: paste its profile into ', a('#match', 'Match your own profile'), ' and read which healthy classes it resembles.'],
        [`Labels were tested on donors the model never saw: ${pct(n.holdout_accuracy, 1)} of cells get the right class, ${pct(n.holdout_lineage_accuracy, 1)} the right lineage (`, a('#benchmark', 'Benchmark'), '). Trust the lineage; check a fine class against its markers.'])),
      topic('I have a gene list, or two groups to compare', steps(
        [a('#signature', 'Score a gene list'), ': in which classes and patient groups the genes move together, against 500 random sets of the same size.'],
        [a('#compare', 'Compare two groups'), ': any two groups of the atlas side by side. A description of two medians, not a test.'],
        tl ? [a('#targets', 'Target finder'), ': genes that set malignant cells apart from the healthy blood cells to be spared.'] : null,
        ['Everything runs in your browser; nothing you paste leaves the page.'])),
      topic('I want the numbers in a script, or for an AI assistant', steps(
        ev && ev.api ? ['One plain file per gene: ', a(`${ev.api.dir}/${gh(SYM[g1]).slice(6)}.json`, `${ev.api.dir}/${gh(SYM[g1]).slice(6)}.json`), '. ', a('llms.txt', 'llms.txt'), ' says what the files hold.'] : null,
        ['On a gene page, ', b('Copy for AI'), ' puts the same record on the clipboard as text, every number with its study.'],
        DL ? ['All tables and the frozen model: the numbered release on ', a('#studies', 'Sources and downloads'), ', with checksums.'] : ['Every table on the site has Copy and CSV.'],
        ['Cite the release number with any number you use (', a('#about--Citation-and-contact', 'How to cite'), ').'])))),
    card('How to read a number', null, items(
      topic('What "passes"', 'A gene passes a comparison at a false discovery rate of 5% and at least a twofold change. Donors are the unit: cells of one person are summed before any test.'),
      topic('Within a study, or against the healthy reference', 'Patients against the control donors of the same study is the stronger comparison: same laboratory, same handling. Against the pooled healthy reference a consistent sign can still come from how patient samples were handled, so only agreement across studies is listed there.'),
      topic('Replicated', ['Two cohorts or more show the difference one way and none the other. A kind of comparison is listed as replicated only when its cohorts agree at least five times as often as the same cohorts with their genes shuffled (', a('#evidence', 'the rule and the counts'), ').']),
      topic('"Cells given a class" and "far from any healthy cell"', 'A cell gets a class only when the classifier and its nearest reference cells agree. Cells far from every healthy cell are malignant or otherwise unusual; they get no class unless they still resemble one.'))),
    card('Where things are', null, table([{ name: 'You want', get: (r) => r[0] }, { name: 'Page', get: (r) => a(r[1], r[2]) }], [
      ['One gene in every layer', '#gene', 'Human gene'], ['A cell class and its markers', '#cells', 'Cell classes'], ['A condition: composition and genes', '#disease', 'Disease atlas'],
      ['What two cohorts agree on', '#evidence', 'Replicated findings'], ['Patients against controls in bulk series', '#cohorts', 'Bulk cohorts with controls'],
      ['Mouse genes and disease models', '#mouse', 'Mouse'], ['The normal data: atlases, control donors, papers and deposits', '#healthy', 'Healthy donors'], ['Every source, the release and the downloads', '#studies', 'Sources and downloads'],
      ['How the labels were tested', '#benchmark', 'Benchmark'], ['Method and other resources', '#about', 'About']].filter((r) => r[1] !== '#evidence' || ev).filter((r) => r[1] !== '#cohorts' || M.layers.arrays), { all: true })),
  ];
}

/* ---------- router ---------- */
const VIEWS = { overview: vOverview, explore: vExplore, gene: vGene, signature: vSignature, targets: vTargets, compare: vCompare, match: vMatch, tools: vTools, mouse: vMouse, models: vModels, cells: vCells, disease: vDisease, protein: vProtein, lists: vLists, studies: vStudies, healthy: vHealthy, benchmark: vBenchmark, about: vAbout, help: vHelp };
let token = 0, lastKey = '', framed = false, spy = null, busyT = 0;
/* what is in the page frame and comes from the data: the search box of the masthead, the release, the pages of the further layers */
function frame() {
  if (framed) return; framed = true;
  const n = M.numbers, nav = $('#nav'), burger = $('#burger');
  const mac = /Mac|iPhone|iPad/.test(navigator.platform || navigator.userAgent);
  $('#site-search').append(h('button', { type: 'button', class: 'palopen', 'aria-haspopup': 'dialog', 'aria-label': 'Search the atlas', onclick: () => palette().open() }, h('span', {}, 'Gene, disease or cell class'), h('kbd', { 'aria-hidden': 'true' }, mac ? '⌘K' : 'Ctrl K')));
  document.addEventListener('keydown', (e) => {
    if ((e.key === 'k' || e.key === 'K') && (e.ctrlKey || e.metaKey) && !e.altKey && !e.shiftKey) { e.preventDefault(); palette().open(); return; }
    if (e.key !== '/' || e.ctrlKey || e.metaKey || e.altKey || /^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement.tagName)) return;
    /* the first page and the explorer have a field of their own, which lights the cells while a gene is typed */
    const box = [...document.querySelectorAll('.herosearch input, .explorer .search input')].find((x) => x.offsetParent && getComputedStyle(x).visibility !== 'hidden');
    e.preventDefault(); if (box) box.focus(); else palette().open(); });
  peeks();
  $('#rel').textContent = DL ? `Release ${DL.release}` : builtText();
  $('#foot-rel').textContent = (DL ? `Release ${DL.release}, ${builtText()}. ` : `Build of ${builtText()}. `) + `${fmt(allCells())} single cells, ${n.studies} studies, ${n.conditions} conditions, ${n.ref_classes} cell classes.`;
  if (WHO && (WHO.developer || WHO.maintainer)) { $('#foot-by').append(...madeBy().filter(Boolean)); $('#foot-by').hidden = false; }
  const WHERE = { cohorts: 'diseases', eqtl: 'genes', variation: 'cells', pathways: 'diseases', marrow: 'cells', neutrophils: 'cells', clones: 'diseases', knockouts: 'mouse', evidence: 'genes' };
  const BLURB = { cohorts: 'Patients against the controls of their own series, microarray and RNA-seq', eqtl: 'Fine-mapped expression signals and the traits they explain', variation: 'What changes with age and between women and men', pathways: 'Gene sets raised or lowered in patients, class by class', marrow: 'Healthy marrow in 52 states, from stem cell to erythroblast', neutrophils: 'The cell droplet studies lose, from three series that kept it', clones: 'The clone against the same person\'s normal cells, gene by gene', evidence: 'Differences that two cohorts or more show, and none against', knockouts: 'Knock-out against wild type in sorted marrow populations: Stag2' };
  for (const x of PLUG) { const o = x.pages && x.overview ? x.overview() : null;
    for (const k of Object.keys(x.pages || {})) { const sub = $(`#nav .menu[data-menu="${WHERE[k] || 'tools'}"] .submenu`); if (sub && !$(`#nav a[href="#${k}"]`)) sub.append(h('a', { href: '#' + k }, h('b', {}, (o && o[1]) || x.title), BLURB[k] ? h('small', {}, BLURB[k]) : null)); } }
  burger.addEventListener('click', () => burger.setAttribute('aria-expanded', String(nav.classList.toggle('open'))));
  /* a menu opens under the pointer or the keyboard focus (style sheet) and also on a press of its title, for touch screens */
  const menus = [...nav.querySelectorAll('.menu')];
  const shut = (keep = null) => menus.forEach((m) => { if (m !== keep) { m.classList.remove('open'); m.querySelector('button').setAttribute('aria-expanded', 'false'); } });
  for (const m of menus) { const b = m.querySelector('button'); b.setAttribute('aria-expanded', 'false');
    b.addEventListener('click', () => { const on = !m.classList.contains('open'); shut(m); m.classList.toggle('open', on); b.setAttribute('aria-expanded', String(on)); }); }
  document.addEventListener('click', (e) => { if (!e.target.closest('#nav .menu')) shut(); });
  document.addEventListener('keydown', (e) => { if (e.key === 'Escape' && nav.contains(document.activeElement)) { shut(); document.activeElement.blur(); } });
  /* a menu closes when one of its links is taken: the page changes under it without a reload */
  nav.addEventListener('click', (e) => { if (!e.target.closest('a')) return; shut(); nav.classList.remove('open'); burger.setAttribute('aria-expanded', 'false'); nav.classList.add('shut'); if (document.activeElement) document.activeElement.blur(); setTimeout(() => nav.classList.remove('shut'), 350); });
  $('#skip').addEventListener('click', () => { $('#main').focus(); $('#main').scrollIntoView(); });
}
/* where the reader is: Home / menu / page / entity */
const ENTITY = new Set(['gene', 'mouse', 'cells', 'disease', 'models']), SITE = 'Blood Disease Cell Atlas';
function crumbs(view, arg, head) {
  const link = $(`#nav a[href="#${view}"]`), menu = link && link.closest('.menu'), h1 = head.querySelector('h1'), name = link ? (link.querySelector('b') || link).textContent : '';
  const entity = h1 && !('index' in head.dataset) && (ENTITY.has(view) || arg) && (!link || h1.textContent !== name) ? h1.textContent : null;
  const parts = [h('a', { href: '#overview' }, 'Home')];
  if (menu) parts.push(h('span', {}, menu.querySelector('button').textContent));
  if (link && !(menu && name === menu.querySelector('button').textContent)) parts.push(entity ? h('a', { href: '#' + view }, name) : h('span', {}, name));
  if (entity) parts.push(h('span', {}, short(entity, 60)));
  const eb = head.querySelector('.eyebrow'), known = parts.map((x) => x.textContent.toLowerCase());
  if (eb) { const left = eb.textContent.split(' · ').filter((x) => x && !known.some((k) => k === x.toLowerCase() || k.startsWith(x.toLowerCase()) || x.toLowerCase().startsWith(k))); if (left.length) eb.textContent = left.join(' · '); else eb.remove(); }
  head.prepend(h('div', { class: 'crumbs' }, parts.flatMap((x, i) => (i ? [h('i', { 'aria-hidden': 'true' }, '/'), x] : [x]))));
  return [entity, name || (h1 && h1.textContent)].filter(Boolean);      // what the tab is called: GATA1 | Human gene | the atlas
}
/* how far down the reader was is kept with the entry of the browser's history: back and reload lead to the same place */
let drawn = null, placing = false, keepT = 0;
if ('scrollRestoration' in history) history.scrollRestoration = 'manual';
/* the panel being read and where its top is: panels above it may still be drawn when the reader returns, so a number of pixels alone would miss it */
const keepPlace = () => { if (placing || drawn !== pagePath()) return; let p = null; for (const x of document.querySelectorAll('#main [data-anchor]')) { const t = x.offsetParent ? x.getBoundingClientRect().top : 1e6; if (t <= 160) p = [x.dataset.anchor, Math.round(t)]; }
  try { history.replaceState({ y: Math.round(scrollY), p }, ''); } catch (e) { /* no history here */ } };
/* for the keyboard: a frame that scrolls sideways can be reached with Tab and moved with the arrow keys; worked out when Tab is pressed */
addEventListener('keydown', (e) => { if (e.key !== 'Tab') return;
  document.querySelectorAll('#main .scroll, #main pre.code').forEach((x) => { if (x.scrollWidth > x.clientWidth + 1) { x.tabIndex = 0; x.setAttribute('role', 'region'); x.setAttribute('aria-label', 'Scrolls sideways'); } else if (x.tabIndex === 0) { x.removeAttribute('tabindex'); x.removeAttribute('role'); x.removeAttribute('aria-label'); } }); }, true);
addEventListener('scroll', () => { clearTimeout(keepT); keepT = setTimeout(keepPlace, 250); }, { passive: true });
document.addEventListener('click', (e) => { if (e.target.closest && e.target.closest('a[href^="#"]')) keepPlace(); }, true);
const keptPlace = () => (history.state && Number.isFinite(history.state.y) ? history.state : null);
function toPlace({ y, p }) {
  const at = p && y > 0 ? [...document.querySelectorAll('#main [data-anchor]')].find((x) => x.dataset.anchor === p[0] && x.offsetParent) : null;
  const go = () => scrollTo({ top: at && at.isConnected ? at.getBoundingClientRect().top + scrollY - p[1] : y, behavior: 'instant' });
  go(); if (!y || !('ResizeObserver' in window)) return;
  /* held there while the panels are being drawn, until the reader moves */
  placing = true; let still = 0;
  const on = ['wheel', 'touchstart', 'pointerdown', 'keydown'], stop = () => { placing = false; ro.disconnect(); clearTimeout(still); clearTimeout(t); on.forEach((k) => removeEventListener(k, stop)); };
  const calm = () => { clearTimeout(still); still = setTimeout(() => (document.querySelector('#main [data-pending="yes"]') ? calm() : stop()), 500); }, ro = new ResizeObserver(() => { go(); calm(); }), t = setTimeout(stop, 10000);
  on.forEach((k) => addEventListener(k, stop, { passive: true })); ro.observe($('#main')); calm();
}
/* the address of the page without the panel: gene-GATA1 of #gene-GATA1--Survival */
const pagePath = () => decodeURIComponent(location.hash.replace(/^#/, '')).split('--')[0] || 'overview';
function toAnchor(anchor, smooth) {
  const el = [...document.querySelectorAll('#main [data-anchor]')].find((x) => x.dataset.anchor.toLowerCase() === anchor.toLowerCase());
  if (el) jumpTo(el, smooth);
  return !!el;
}
/* a page with four or more titled panels gets a contents rail; the panel in view is marked */
function rail(main, show = true) {
  if (spy) { spy.disconnect(); spy = null; }
  const items = [];
  main.querySelectorAll('[data-dropped]').forEach((el) => el.remove());
  for (const el of [...main.children]) {
    if (el.dataset.toc) { items.push([el.dataset.toc, el]); continue; }
    const cards = el.matches('section.card') ? [el] : [...el.querySelectorAll('section.card')].filter((c) => !c.parentElement.closest('section.card'));
    for (const c of cards) { const t = c.querySelector(':scope > header h2'); if (t) items.push([t.textContent, c]); }
  }
  const here = pagePath();
  items.forEach(([t, el]) => (el.dataset.anchor = slug(t)));
  if (!show || items.length < 4) return;
  const links = items.map(([t, el]) => h('a', { href: `#${here}--${el.dataset.anchor}`, 'data-for': el.id || null, hidden: el.hidden || null, class: el.dataset.pending === 'yes' ? 'wait' : null,
    onclick: (e) => { e.preventDefault(); history.replaceState(null, '', `#${here}--${el.dataset.anchor}`); jumpTo(el); } }, t.length > 46 && t.includes(':') ? t.split(':')[0] : t));
  const content = h('div', { class: 'content' });
  content.append(...main.children);
  main.append(h('div', { class: 'layout' }, h('nav', { class: 'toc', 'aria-label': 'On this page' }, h('h2', {}, 'On this page'), links,
    h('button', { type: 'button', class: 'totop', onclick: () => { HOLD = null; history.replaceState(null, '', '#' + here); scrollTo({ top: 0, behavior: 'smooth' }); } }, 'Back to top')), content));
  if (!('IntersectionObserver' in window)) return;
  const seen = new Set();
  const mark = () => { const k = items.findIndex(([, el]) => seen.has(el)); if (k >= 0) links.forEach((a, i) => (i === k ? a.setAttribute('aria-current', 'true') : a.removeAttribute('aria-current'))); };
  spy = new IntersectionObserver((es) => { es.forEach((e) => (e.isIntersecting ? seen.add(e.target) : seen.delete(e.target))); mark(); }, { rootMargin: '-70px 0px -55% 0px' });
  items.forEach(([, el]) => spy.observe(el));
}
async function render(ev) {
  const [raw, anchor] = decodeURIComponent(location.hash.replace(/^#/, '')).split('--');
  const cut = raw.indexOf('-'), name = cut < 0 ? raw : raw.slice(0, cut), arg = cut < 0 ? '' : raw.slice(cut + 1);
  /* the pages of the further layers exist only once the atlas has booted: a page opened by its address is resolved again after that */
  const pages = () => { for (const x of PLUG) for (const [k, f] of Object.entries(x.pages || {})) VIEWS[k] ??= f; };
  pages();
  let view = VIEWS[name] ? name : 'overview', key = view + '|' + arg;
  /* the same page, another panel: nothing to draw again */
  if (ev && ev.type === 'hashchange' && key === lastKey) { drawn = pagePath(); if (keptPlace() !== null) { HOLD = null; toPlace(keptPlace()); return; } if (!anchor) { HOLD = null; scrollTo(0, 0); return; } if (toAnchor(anchor, true)) return; }
  const my = ++token, main = $('#main'), band = $('#band');
  main.style.opacity = '0.55';
  clearTimeout(busyT); busyT = setTimeout(() => document.body.classList.add('busy'), 160);
  try {
    if (!M) { BOOT ||= boot().catch((e) => { BOOT = null; throw e; }); await BOOT; }
    pages();
    view = VIEWS[name] ? name : 'overview'; key = view + '|' + arg;
    frame();
    const nodes = (await VIEWS[view](arg)).filter(Boolean);
    if (my !== token) return;
    document.querySelectorAll('#nav a').forEach((a) => { if (a.getAttribute('href') === '#' + view) a.setAttribute('aria-current', 'page'); else a.removeAttribute('aria-current'); });
    document.querySelectorAll('#nav .menu').forEach((m) => m.classList.toggle('on', !!m.querySelector('a[aria-current="page"]')));
    document.body.classList.toggle('home', view === 'overview' || view === 'explore'); document.body.classList.toggle('explore', view === 'explore');
    /* the title of a page, and the controls that choose what it shows, sit in the band under the section bar */
    const head = nodes[0].classList && nodes[0].classList.contains('head') ? nodes.shift() : null;
    if (head && !head.matches('.hero, .plate, .explorer')) {
      while (nodes[0] && nodes[0].matches && nodes[0].matches('.controls, .pickers, .seg')) head.append(nodes.shift());
      /* so do the figures a page opens with: standing alone, or first in a card, which goes with them when a line of text is all it holds besides */
      if (nodes[0] && nodes[0].matches && nodes[0].matches('.tiles')) head.append(nodes.shift());
      else if (nodes[0] && nodes[0].matches && nodes[0].matches('section.card') && nodes[0].querySelector(':scope > .tiles')) {
        const c = nodes[0], rest = [...c.children].filter((x) => !x.matches('header, .tiles'));
        head.append(c.querySelector(':scope > .tiles'));
        if (rest.every((x) => x.matches('p'))) { head.append(...rest); nodes.shift(); }
      }
      const figs = head.querySelector(':scope > .tiles');
      while (nodes[0] && nodes[0].matches && nodes[0].matches('.controls, .seg')) head.insertBefore(nodes.shift(), figs);
    }
    band.className = 'band' + (head && head.matches('.hero, .explorer') ? ' hero' : '');
    band.hidden = !head;
    band.replaceChildren(...(head ? [head] : []));
    const where = view === 'explore' ? ['Cell explorer'] : head && view !== 'overview' ? crumbs(view, arg, head) : [];
    document.title = [...where, SITE].join(' | ');
    main.replaceChildren(...nodes);
    HOLD = null;
    rail(main, view !== 'overview');
    const y = keptPlace(); drawn = pagePath();
    arrive(main, band, y === null && !anchor);
    if (y !== null) toPlace(y); else if (!(anchor && toAnchor(anchor, false)) && key !== lastKey) scrollTo(0, 0);
    lastKey = key;
  } catch (e) {
    if (my !== token) return;
    band.hidden = true; band.replaceChildren();
    main.replaceChildren(h('div', { class: 'card' }, h('h2', {}, 'This page could not be loaded'), h('p', { class: 'note' }, String(e.message || e)), h('p', { class: 'note' }, 'Reload the page. If you opened index.html from disk, serve the folder over HTTP instead: browsers do not let a page read neighboring files from file:// addresses.')));
    console.error(e);
  }
  main.style.opacity = '';
  clearTimeout(busyT); document.body.classList.remove('busy');
  hideTip();
}
/* a new version reloads open pages: hand the selections over so the reader lands where they were */
const hot = window.claude?.hot;
try { hot?.snapshot?.(() => st); } catch (e) { /* not hosted */ }
/* on paper nothing can be opened: a printed page carries its notes and every row of its tables */
addEventListener('beforeprint', () => { document.querySelectorAll('#main details').forEach((d) => (d.open = true)); document.querySelectorAll('#main tbody.cut').forEach((b) => b.classList.remove('cut')); });
/* a frame that scrolls sideways (a wide table, a chart, a block of code) and holds nothing to tab to gets a place in the tab order, so that the keyboard can scroll it;
   it loses the place when it no longer scrolls. Looked at again when the page is filled, when a tab or a note is opened and when the window changes. */
let reachT = 0;
const reach = () => { clearTimeout(reachT); reachT = setTimeout(() => document.querySelectorAll('#main .scroll, #main pre.code').forEach((e) => {
  const wide = e.scrollWidth > e.clientWidth + 1 && !e.querySelector('a[href], button, input, select, [tabindex]');
  if (wide) e.tabIndex = 0; else if (e.hasAttribute('tabindex')) e.removeAttribute('tabindex'); }), 250); };
new MutationObserver(reach).observe($('#main'), { childList: true, subtree: true });
addEventListener('resize', reach); $('#main').addEventListener('click', reach); document.addEventListener('toggle', reach, true);
function start(d) { if (d && typeof d === 'object') Object.assign(st, d); addEventListener('hashchange', render); render(); }
if (hot?.ready) hot.ready(start); else start(hot?.data ?? {});
