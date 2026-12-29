/* Layer `perturb`: what the transcriptome does when one gene is knocked down (K562 and primary CD4 T cells).
   Data under data/x/perturb (scripts/layers/perturb_export.py): one variable-length record per gene, layers.perturb.chunk genes a file. */
(() => {
  const L = () => M.layers.perturb;
  const GAP = 'margin-top:14px';          // space above a heading that follows a block of chips or a chart
  const SHOWN = 12;                       // rows drawn as bars per direction; the rest of a list follows as chips

  /* the record of one gene: { exps: [...], resp: [...] } or null */
  async function record(gi) {
    const n = L().per_file, b = await bin(`${L().blobs}/${pad3(Math.floor(gi / n))}`), dv = new DataView(b), k = gi % n, base = (n + 1) * 4;
    let p = base + dv.getUint32(k * 4, true);
    const end = base + dv.getUint32((k + 1) * 4, true);
    if (end === p) return null;
    const list = (m, scale) => { const o = []; for (let i = 0; i < m; i++, p += 4) o.push({ g: dv.getUint16(p, true), v: dv.getInt16(p + 2, true) / scale }); return o; };
    const exps = [], resp = [];
    for (let i = dv.getUint8(p++); i > 0; i--) {
      const ds = dv.getUint8(p), fl = dv.getUint8(p + 1), cells = dv.getUint16(p + 2, true), rem = dv.getUint16(p + 4, true), nu = dv.getUint16(p + 6, true), nd = dv.getUint16(p + 8, true), a = dv.getUint8(p + 10), c = dv.getUint8(p + 11);
      p += 12;
      const up = list(a, 100), down = list(c, 100), sim = list(dv.getUint8(p++), 1000);
      exps.push({ ds, primary: !!(fl & 1), phenotype: !!(fl & 2), strong: !!(fl & 4), out: !!(fl & 8), low: !!(fl & 16), undetected: !!(fl & 32), single: !!(fl & 64), second: !!(fl & 128),
        cells, left: rem === 65535 ? NaN : rem / 1000, nu: fl & 8 ? NaN : nu, nd: fl & 8 ? NaN : nd, up, down, sim });
    }
    for (let i = dv.getUint8(p++); i > 0; i--) { const ds = dv.getUint8(p), a = dv.getUint8(p + 1), c = dv.getUint8(p + 2); p += 3; resp.push({ ds, up: list(a, 100), down: list(c, 100) }); }
    if (p !== end) throw new Error('perturbation record of gene ' + gi + ' does not end where its file says');
    return { exps, resp };
  }

  const unitWord = (d) => (d.unit === 'z' ? 'mean z-score' : 'log2 fold change');
  const val = (d, v) => (Math.abs(v) >= d.cap ? (v > 0 ? '+' : '-') + d.cap + ' or beyond' : signed(v));
  /* one direction of a list: bars for the first SHOWN, chips for the rest */
  function bars(d, items, dir, what) {
    if (!items.length) return h('p', { class: 'empty' }, `None ${dir > 0 ? 'raised' : 'lowered'} under the rule.`);
    items = [...items].sort((x, y) => Math.abs(y.v) - Math.abs(x.v));      // the list is chosen by the exporter; here it is put in order of the value that is drawn
    const top = Math.min(d.cap, Math.max(1, Math.ceil(Math.max(...items.map((x) => Math.abs(x.v))))));
    const rows = items.slice(0, SHOWN).map((x) => ({ label: G.symbol[x.g], href: gh(x.g), value: Math.max(-top, Math.min(top, x.v)), kind: 'bar', color: divCol(dir * 0.75), text: val(d, x.v),
      tip: [`${G.symbol[x.g]} ${val(d, x.v)}`, [what(x), unitWord(d)]] }));
    const rest = items.slice(SHOWN);
    return h('div', {}, rowsChart(rows, dir > 0 ? { min: 0, max: top, zero: true, unit: d.unit === 'z' ? 'z' : 'log2' } : { min: -top, max: 0, zero: true, unit: d.unit === 'z' ? 'z' : 'log2' }),
      rest.length ? h('p', { class: 'note', style: 'margin:8px 0 4px' }, `and ${rest.length} more:`) : null,
      rest.length ? h('div', { class: 'chips' }, rest.map((x) => geneLink(x.g, `${G.symbol[x.g]} ${val(d, x.v)}`))) : null);
  }
  const two = (d, up, down, whatUp, whatDown, headUp, headDown) => h('div', { class: 'grid2' },
    h('div', {}, h('p', { class: 'note', style: 'font-weight:600' }, headUp), bars(d, up, 1, whatUp)),
    h('div', {}, h('p', { class: 'note', style: 'font-weight:600' }, headDown), bars(d, down, -1, whatDown)));

  function remark(e) {
    if (e.out) return 'left out: the depositors flag a neighboring gene or a possible off-target';
    const t = [];
    if (e.low) t.push('target too low to measure');
    else if (e.undetected) t.push('knock-down not detected');
    if (e.single) t.push('one guide only');
    if (e.second) t.push('two promoters targeted; the stronger knock-down is shown');
    if (!e.low && isFinite(e.left) && e.left > 0.5) t.push('weak knock-down');
    return t.join('; ') || '–';
  }

  function detail(gi, R, k) {
    const D = L().datasets, d = D[k], sym = G.symbol[gi], e = R.exps.find((x) => x.ds === k && !x.out), r = R.resp.find((x) => x.ds === k), out = [];
    const where = d.system === 'K562' ? 'K562 leukemia cells' : 'CD4 T cells';
    if (e) {
      out.push(h('h3', {}, `Genes that respond when ${sym} is knocked down`),
        h('p', { class: 'note' }, `${d.label}: ${count(e.nu, 'gene')} raised and ${fmt(e.nd)} lowered under the rule. ${d.unit === 'z' ? `Up to ${L().rule.listed} are listed in each direction, the largest change first.` : `The ${L().rule.listed} with the strongest test statistic are listed in each direction, here in order of the size of the change.`} Values are ${d.unit === 'z' ? 'the mean expression z-score of the cells with the knock-down against control cells' : 'log2 fold changes against cells with a non-targeting guide'}.`),
        e.nu + e.nd ? two(d, e.up, e.down, (x) => `${G.symbol[x.g]} in ${where} with ${sym} knocked down`, (x) => `${G.symbol[x.g]} in ${where} with ${sym} knocked down`, `Raised (${fmt(e.nu)})`, `Lowered (${fmt(e.nd)})`)
          : h('p', { class: 'empty' }, `No gene passes the rule: in this experiment the knock-down of ${sym} leaves the transcriptome as it is, or the knock-down was too weak to tell.`));
    }
    if (r) {
      out.push(h('h3', { style: out.length ? GAP : null }, `Knock-downs that change ${sym}`),
        h('p', { class: 'note' }, `${d.label}: the genes whose knock-down moves ${sym} most, among those that pass the rule (up to ${L().rule.listed} in each direction). A gene whose knock-down raises ${sym} normally holds it down, directly or through other genes.`),
        two(d, r.up, r.down, (x) => `${sym} in ${where} with ${G.symbol[x.g]} knocked down`, (x) => `${sym} in ${where} with ${G.symbol[x.g]} knocked down`, `Knock-down raises ${sym}`, `Knock-down lowers ${sym}`));
    }
    if (e && e.sim.length) {
      out.push(h('h3', { style: out.length ? GAP : null }, 'Knock-downs with the most similar effect'),
        h('p', { class: 'note' }, `${d.label}: among the ${fmt(d.strong)} knock-downs that change ${L().rule.strong} genes or more, those whose whole profile correlates best with that of ${sym} (up to ${L().rule.similar}; a knock-down that is left out does not appear). Subunits of one complex and steps of one pathway find each other here.`),
        rowsChart(e.sim.map((x) => ({ label: G.symbol[x.g], href: gh(x.g), value: x.v, kind: 'bar', color: 'var(--bar)', tip: [`r ${f2(x.v)}`, [`${G.symbol[x.g]} and ${sym}, knocked down in ${where}`]] })), { min: 0, max: 1, unit: 'r' }));
    } else if (e && !e.strong) out.push(h('p', { class: 'note', style: GAP }, `Similar knock-downs are only looked for when a knock-down changes ${L().rule.strong} genes or more; here it changes ${fmt(e.nu + e.nd)}.`));
    return out;
  }

  async function gene(gi) {
    const R = await record(gi);
    const D = L().datasets, n = L().numbers, rule = L().rule, sym = G.symbol[gi];
    const lede = h('p', {}, `Each gene was switched down by CRISPR interference in a pool of cells, and the RNA of the cells carrying each guide was read. `,
      h('b', {}, 'K562 is a leukemia cell line, not a normal cell; '), `the CD4 T cells come from four donors and were grown in culture. A gene counts as changed when its test statistic is ${rule.s_min} or more in size and the effect at least ${rule.z_min} (K562: mean z-score; T cells: log2 fold change).`);
    if (!R) return card('Knock-down', 'what changes when one gene is switched down', lede,
      h('p', { class: 'empty' }, `${sym} was not knocked down in these experiments, and no knock-down changes it under the rule. Only genes expressed in the cells were targeted (${fmt(n.k562_genes)} in K562, ${fmt(n.t_genes)} in T cells).`));
    const cols = [
      { name: 'Experiment', get: (e) => [D[e.ds].label, h('small', { style: 'color:var(--ink3)' }, ' ' + D[e.ds].sub)] },
      { name: 'Cells', num: 1, get: (e) => (e.cells >= 65535 ? '65,535 or more' : fmt(e.cells)) },
      { name: `${sym} left`, num: 1, get: (e) => (e.out ? '–' : pct(e.left)) },
      { name: 'Genes raised', num: 1, get: (e) => (e.out ? '–' : fmt(e.nu)) },
      { name: 'Genes lowered', num: 1, get: (e) => (e.out ? '–' : fmt(e.nd)) },
      { name: 'Remark', get: (e) => remark(e) },
    ];
    const withDetail = D.map((_, k) => k).filter((k) => R.exps.some((e) => e.ds === k && !e.out) || R.resp.some((r) => r.ds === k));
    const size = (k) => { const e = R.exps.find((x) => x.ds === k && !x.out), r = R.resp.find((x) => x.ds === k); return (e ? e.nu + e.nd : 0) * 1000 + (r ? r.up.length + r.down.length : 0); };
    let cur = withDetail.includes(st.perturbDs) ? st.perturbDs : [...withDetail].sort((a, b) => size(b) - size(a))[0];
    const box = h('div', { style: 'display:flex;flex-direction:column;gap:10px' });
    const draw = () => box.replaceChildren(...detail(gi, R, cur));
    const pick = withDetail.length > 1 ? h('div', { class: 'controls' }, select('Experiment shown below', withDetail.map((k) => [k, D[k].label]), cur, (v) => { cur = st.perturbDs = +v; draw(); }, 'perturb-ds')) : null;
    if (withDetail.length) draw();
    return card('Knock-down', 'what changes when one gene is switched down', lede,
      h('h3', {}, `When ${sym} is knocked down`),
      R.exps.length ? table(cols, R.exps) : h('p', { class: 'empty' }, `${sym} itself was not knocked down in these experiments (only genes expressed in the cells were). What other knock-downs do to it is shown below.`),
      R.exps.length ? h('p', { class: 'note' }, `Left: expression of ${sym} itself in the cells with the knock-down, as a share of control cells. Raised and lowered: genes that pass the rule, not counting ${sym} and genes within 10 kb of it, which the same guide can silence.`) : null,
      pick, box,
      h('p', { class: 'note' }, `K562: Replogle and colleagues 2022 (Cell), chronic myeloid leukemia line; a knock-down there says what the gene does in that line. CD4 T cells: Zhu, Dann and colleagues 2026 (Cell), cells of four donors at rest and 8 and 48 hours after stimulation through CD3, CD28 and CD2. `
        + `CRISPR interference lowers a gene and does not remove it. The two systems are tested in different ways, so sizes of effect cannot be compared between them. Knock-downs of genes needed for growth are read in the cells that survive. `
        + `${fmt(n.t_rows_left_out)} T cell knock-downs that the depositors flag for a neighboring gene or a possible off-target are left out of every list.`));
  }

  async function glance(gi) {
    const R = await record(gi);
    if (!R) return null;
    const D = L().datasets, ok = R.exps.filter((e) => !e.out), nResp = Math.max(0, ...R.resp.map((r) => r.up.length + r.down.length));
    if (ok.length) {
      const best = [...ok].sort((a, b) => b.nu + b.nd - (a.nu + a.nd))[0], nc = best.nu + best.nd, others = ok.filter((e) => e !== best && e.nu + e.nd >= L().rule.phenotype).length;
      const head = nc >= L().rule.phenotype ? `Knock-down changes ${fmt(nc)} genes` : nc ? `Knock-down changes ${nc} gene${nc > 1 ? 's' : ''}` : 'Knock-down changes no gene';
      return ['perturb', 'Knock-down', head, `${nc ? 'most ' : ''}in ${D[best.ds].label}${D[best.ds].system === 'K562' ? ' (a leukemia cell line)' : ''}, ${isFinite(best.left) ? pct(best.left) + ' of the transcript left' : 'target not measured'}; `
        + `knocked down in ${ok.length} experiment${ok.length > 1 ? 's' : ''}${others ? `, ${others} more with 10 genes or more` : ''}`];
    }
    if (nResp) return ['perturb', 'Knock-down', 'Moved by other knock-downs', `${nResp} listed in ${D[[...R.resp].sort((a, b) => b.up.length + b.down.length - a.up.length - a.down.length)[0].ds].label} (up to ${L().rule.listed} in each direction); ${G.symbol[gi]} itself was not knocked down`];
    return null;
  }

  function overview() {
    const n = L().numbers;
    return ['Perturbation', 'Knock-down of single genes', `What the transcriptome does when one gene is switched down by CRISPR interference: ${fmt(n.k562_genes)} genes in the leukemia cell line K562 and ${fmt(n.t_genes)} in primary CD4 T cells at rest and after stimulation, with the responding genes that pass a stated rule.`, '#gene'];
  }

  const B = (window.BDCA_LAYERS ||= []);
  B.push({ id: 'perturb', title: 'Knock-down', after: 'targets', gene, glance, overview });
  /* this card comes after the targets card whichever of the two scripts arrives first */
  const a = B.findIndex((x) => x.id === 'targets'), p = B.findIndex((x) => x.id === 'perturb');
  if (a >= 0 && p < a) B.splice(a, 0, B.splice(p, 1)[0]);
})();
