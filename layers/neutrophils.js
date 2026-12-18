/* Neutrophils: three series that kept the cell most droplet studies lose. Expression per group of donors, and
   patients against the controls of the same series. No subsets and no neutrophil share (see the layer's limits). */
(() => {
  const ID = 'neutrophils', L = () => M.layers[ID];
  const UP = 'var(--pos)', DOWN = 'var(--neg)', HEALTHY = 'var(--ctl)', CASE = 'var(--case)';
  const fp = fdr;
  const groups = () => L().groups.map(([study, name, disease, donors, cells], k) => ({ k, study, name, disease, donors, cells }));
  const contrasts = () => L().contrasts.map(([study, name, disease, nCase, nCtl, tested, up, down, flagged, shMed, shP95], k) => ({ k, study, name, disease, nCase, nCtl, tested, up, down, flagged, shMed, shP95 }));
  const FLAG = { 1: 'a gene of another lineage, or immunoglobulin or hemoglobin: likely free RNA of other cells', 2: 'sex-linked: follows the mix of women and men in the two arms' };
  async function read(gi) {
    const r = await layerRec(ID, gi); if (!r) return null;
    const G = groups(), C = contrasts(), V = L().vmax, X = L().lmax, o = 3 * G.length;
    const g = G.map((x) => ({ ...x, q1: dq(r[3 * x.k], 0, V), med: dq(r[3 * x.k + 1], 0, V), q3: dq(r[3 * x.k + 2], 0, V) }));
    const c = C.map((x) => { const b = r[o + 2 * x.k], qb = r[o + 2 * x.k + 1], lfc = dq(b, -X, X); return { ...x, lfc, q: qOf(qb, L()), sig: qb >= L().sig && qb < 255, pass: qb >= L().sig && qb < 255 && Math.abs(lfc) >= 1, floor: qb === 254 }; });
    return g.some((x) => isFinite(x.med)) ? { g, c, flag: r[o + 2 * C.length] } : null;
  }
  const qCell = (x) => (isFinite(x.q) ? (x.floor ? '< ' + Math.pow(10, -254 * L().q_step).toExponential(0) : fp(x.q)) : 'not tested');
  const lfcCell = (x) => (isFinite(x.lfc) ? (Math.abs(x.lfc) >= L().lmax - 0.05 ? (x.lfc > 0 ? '> +' : '< −') + L().lmax : signed(x.lfc)) : '–');

  /* ---------------------------------------------------------------- gene page */
  async function geneCard(gi) {
    const d = await read(gi); if (!d) return null;
    const n = L().numbers, sym = G.symbol[gi], mx = Math.max(4, Math.ceil(Math.max(...d.g.filter((x) => isFinite(x.q3)).map((x) => x.q3))));
    const rows = [];
    for (const st of [...new Set(d.g.map((x) => x.study))]) {
      rows.push({ group: `${d.g.find((x) => x.study === st).name}, ${st}` });
      for (const x of d.g.filter((y) => y.study === st)) rows.push({ label: x.disease === 'healthy' ? 'Healthy' : x.disease, sub: `${x.donors} donors` + (x.disease !== 'healthy' && L().qual[x.study] ? `, ${L().qual[x.study].split(',')[0]}` : ''), value: x.med, q1: x.q1, q3: x.q3, kind: 'box', color: x.disease === 'healthy' ? HEALTHY : CASE,
        text: isFinite(x.med) ? x.med.toFixed(2) : 'not measured', tip: isFinite(x.med) ? `${x.disease}, ${x.name}: median ${x.med.toFixed(2)} (quartiles ${x.q1.toFixed(2)} to ${x.q3.toFixed(2)}) over ${x.donors} donors` : 'not measured in this series' });
    }
    const pass = d.c.filter((x) => x.pass), dirs = new Set(d.c.filter((x) => isFinite(x.lfc)).map((x) => Math.sign(x.lfc)));
    const lead = pass.length
      ? h('p', {}, `${sym} is `, h('b', {}, pass[0].lfc > 0 ? 'raised' : 'lowered'), ` in the neutrophils of ${pass[0].disease} in ${pass.length} of ${d.c.length} series`,
        d.c.length > pass.length && dirs.size === 1 ? '; the other series points the same way without passing.' : d.c.length > pass.length && dirs.size > 1 ? '; the other series points the other way.' : '.')
      : h('p', {}, `${sym} does not pass in either comparison of patients with controls.`);
    return card('Neutrophils', `${fmt(n.neutrophils)} neutrophils of ${n.donors} donors in ${n.series} series that kept them`, lead,
      d.flag ? h('p', { class: 'note' }, h('b', {}, 'Marked: '), FLAG[d.flag] + '. It is kept out of the ranked lists.') : null,
      rowsChart(rows, { min: 0, max: mx, unit: 'log2(CPM + 1)', digits: 2 }),
      table([{ name: 'Series', get: (x) => `${x.name}, ${x.study}` }, { name: 'Comparison', get: (x) => `${x.disease} (${L().qual[x.study]}) against healthy` }, { name: 'Patients', num: 1, get: (x) => fmt(x.nCase) }, { name: 'Controls', num: 1, get: (x) => fmt(x.nCtl) },
        { name: 'Change, log2', num: 1, get: lfcCell }, { name: 'FDR', num: 1, get: qCell }, { name: 'Passes', get: (x) => (x.pass ? h('b', {}, 'yes') : isFinite(x.lfc) ? 'no' : '–') }], d.c),
      h('p', { class: 'note' }, 'One profile per donor from the cells the atlas labels neutrophil; box: quartiles over donors, line: median. A gene passes at FDR 5% and a twofold change, patients against the controls of the same series. Three series and few controls: ',
        h('a', { href: '#neutrophils' }, 'what was done and how far to trust it'), '.'));
  }
  async function glance(gi) {
    const d = await read(gi); if (!d) return null;
    const p = d.c.filter((x) => x.pass)[0]; if (!p || d.flag) return null;
    return [ID, 'Neutrophils', `${p.lfc > 0 ? 'Raised' : 'Lowered'} in ${p.disease}`, `log2 change ${lfcCell(p)} in neutrophils, ${p.name}`];
  }

  /* ---------------------------------------------------------------- ranked lists */
  async function lists(only) {
    const T = await json(L().tops), C = contrasts(), out = [];
    for (const c of C) {
      if (only && c.disease !== only) continue;
      const other = C.filter((x) => x.k !== c.k);
      const cols = [{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Change, log2', num: 1, get: (r) => signed(r[1]) }, { name: 'FDR', num: 1, get: (r) => fp(r[2]) },
        ...other.map((o, j) => ({ name: `Change in ${o.name}`, num: 1, get: (r) => (r[3 + j] === null ? 'not tested' : signed(r[3 + j])) }))];
      const part = (sign) => (T.find((t) => t.contrast === c.k && t.direction === sign) || { genes: [] }).genes;
      out.push(h('h3', { style: 'margin:14px 0 4px' }, `${c.disease} (${L().qual[c.study]}) against healthy, ${c.name} (${c.study}): ${c.nCase} patients, ${c.nCtl} controls`),
        h('p', { class: 'note keep' }, `${fmt(c.tested)} genes tested; ${fmt(c.up)} raised and ${fmt(c.down)} lowered, ${fmt(c.flagged)} of them marked as likely free RNA or sex-linked and not listed. With patients and controls shuffled ${c.shMed.toFixed(0)} genes pass (median of 200 shuffles; 95th percentile ${c.shP95.toFixed(0)}).`),
        h('div', { class: 'cols' }, [[1, 'Raised in patients'], [-1, 'Lowered in patients']].map(([s, t]) => h('div', {}, h('h3', { style: 'margin:0 0 6px;padding-top:6px' }, t), part(s).length ? table(cols, part(s).slice(0, only ? 15 : L().numbers.top)) : h('p', { class: 'empty' }, 'No unmarked gene passes.')))));
    }
    return out;
  }
  async function diseaseCard(name) {
    if (!contrasts().some((c) => c.disease === name)) return null;
    const n = L().numbers;
    return card('Neutrophils', 'whole-blood series that kept them; patients against the controls of the same series', ...(await lists(name)),
      h('p', { class: 'note' }, `The largest changes that pass, 15 a side; the last column is the same gene in the other series. ${fmt(n.neutrophils)} neutrophils of ${n.donors} donors in all; no subsets, no neutrophil share. `, h('a', { href: '#neutrophils' }, 'All of it, with the limits'), '.'));
  }

  /* ---------------------------------------------------------------- #neutrophils */
  async function index() {
    const n = L().numbers, pur = L().purified;
    const head = h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Neutrophils'), h('h1', {}, 'The cell most single-cell studies of blood lose'),
      h('p', { class: 'lede' }, `Density gradients remove neutrophils and freezing kills them, so the ${fmt(M.numbers.cells)} cells of the disease layer hold few. Three series kept them: ${fmt(n.neutrophils)} neutrophils of ${n.donors} donors, ${n.healthy_donors} of them healthy.`));
    const eg = ['CSF3R', 'FCGR3B', 'CXCR2', 'CD177', 'MMP8', 'LCN2', 'S100A12', 'IFI27'].filter((x) => x in SYM);
    return [head,
      card('What it holds', null, h('div', { class: 'tiles' }, tile(fmt(n.neutrophils), 'neutrophils', `of ${fmt(n.cells)} cells read`), tile(String(n.donors), 'donors', `${n.healthy_donors} healthy`), tile(String(n.series), 'series', 'two platforms'),
        tile(fmt(n.passing), 'gene results that pass', `${n.contrasts} comparisons with controls`)),
        h('p', {}, 'Every gene page shows the gene in the neutrophils of each group: ', h('span', { class: 'chips', style: 'display:inline-flex' }, eg.map((x) => geneLink(SYM[x]))), '.'),
        table([{ name: 'Series', get: (r) => h('b', {}, `${r[1]}, ${r[0]}`) }, { name: 'Preparation', get: (r) => r[2] }, { name: 'Donors', get: (r) => r[3] }, { name: 'Samples', num: 1, get: (r) => fmt(r[4]) }, { name: 'People', num: 1, get: (r) => fmt(r[5]) },
          { name: 'Cells read', num: 1, get: (r) => fmt(r[6]) }, { name: 'Labeled neutrophil', num: 1, get: (r) => fmt(r[8]) }, { name: 'Used', get: (r) => (r[9] ? 'yes' : 'control of the label only') }], L().preparations),
        h('p', { class: 'note' }, `Cells with ${n.min_counts} counts or more are labeled by the same frozen model as every disease study; a donor counts with ${n.min_cells} neutrophils or more, all preparations of a person pooled. A neutrophil here has a median of ${fmt(Math.round(n.median_counts))} counts.`)),
      card('How far to trust the label', 'the check that failed, and the ones that did not',
        h('p', {}, 'Samples of purified neutrophils should be labeled neutrophil throughout. They are not: the label finds ', h('b', {}, `${pct(L().purified_range[0])} to ${pct(L().purified_range[1])}`), ` of the labeled cells in the ${L().purified_range[2]} samples, least where a cell has few counts. The rest stay without a label or get the label of another class.`),
        table([{ name: 'Purified neutrophils', get: (p) => p[0] }, { name: 'Samples', num: 1, get: (p) => fmt(p[1]) }, { name: 'Cells read', num: 1, get: (p) => fmt(p[4]) }, { name: 'Given a label', num: 1, get: (p) => fmt(p[5]) },
          { name: 'Labeled neutrophil', num: 1, get: (p) => fmt(p[6]) }, { name: 'Share of labeled, by sample', num: 1, get: (p) => `${pct(p[2])} to ${pct(p[3])}` }], pur),
        h('p', {}, 'What is labeled neutrophil is a neutrophil: CSF3R, CXCR2, FCGR3B and S100A8 lie in the top tenth of the detected genes in every one of the ', String(n.donors), ' donors, and CD3E, CD79A and MS4A1 below CSF3R in every one. So the profiles can be read, and the share of neutrophils in a sample cannot: none is shown.'),
        h('p', { class: 'note' }, 'All checks of the layer, with their outcome, are on the ', h('a', { href: '#benchmark' }, 'Benchmark page'), '.')),
      card('Patients against controls', 'the largest changes that pass, genes marked as likely free RNA left out', ...(await lists(null)),
        h('ul', { class: 'note', style: 'margin:12px 0 0;padding-left:18px;max-width:78ch' }, (L().limits || []).map((t) => h('li', { style: 'margin:4px 0' }, t)))),
    ];
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Neutrophils', after: 'disease',
    gene: (gi) => geneCard(gi),
    glance: (gi) => glance(gi),
    disease: (name) => diseaseCard(name),
    overview: () => { const n = L().numbers; return ['Neutrophils', 'Neutrophils', `${fmt(n.neutrophils)} neutrophils of ${n.donors} donors from ${n.series} series that kept the cell droplet studies lose; severe COVID-19 against controls, with the limits of a label that misses part of them.`, '#neutrophils']; },
    pages: { neutrophils: () => index() },
  });
})();
