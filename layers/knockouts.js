/* Knock-out mice read in bulk from sorted populations: knock-out against wild type, one comparison per population.
   A card on the mouse gene page, a short one on the human gene page (one-to-one ortholog), and a page of its own. */
(() => {
  const ID = 'knockouts', L = () => M.layers[ID];
  const comps = () => L().comparisons.map(([series, model, population, ko, wt, tested, up, down, ig, other], k) => ({ k, series, model, population, short: population.split(' (')[0], ko, wt, tested, up, down, ig, other }));
  async function read(mi) {
    const r = await layerRec(ID, mi); if (!r) return null;
    const V = L().vmax, X = L().lmax, C = comps();
    const c = C.map((x) => { const qb = r[4 * x.k + 3], lfc = dq(r[4 * x.k + 2], -X, X); return { ...x, wtv: dq(r[4 * x.k], 0, V), kov: dq(r[4 * x.k + 1], 0, V), lfc, q: qOf(qb, L()), floor: qb === 254, pass: qb >= L().sig && qb < 255 && Math.abs(lfc) >= 1 }; });
    return c.some((x) => isFinite(x.wtv)) ? { c, flag: r[4 * C.length] } : null;
  }
  const qCell = (x) => (isFinite(x.q) ? (x.floor ? '< ' + Math.pow(10, -254 * L().q_step).toExponential(0) : fdr(x.q)) : '–');
  const lfcCell = (x) => (isFinite(x.lfc) ? (Math.abs(x.lfc) >= L().lmax - 0.05 ? (x.lfc > 0 ? '> +' : '< −') + L().lmax : signed(x.lfc)) : 'not tested');
  const inBoth = (d) => { const lab = L().numbers.labs; if (!lab) return false; const a = d.c[lab.a], b = d.c[lab.b]; return a.pass && b.pass && Math.sign(a.lfc) === Math.sign(b.lfc); };
  const lead = (sym, d, model) => {
    const pass = d.c.filter((x) => x.pass);
    return pass.length
      ? h('p', {}, `${sym} is `, h('b', {}, pass.every((x) => x.lfc > 0) ? 'raised' : pass.every((x) => x.lfc < 0) ? 'lowered' : 'changed'), ` in the ${model} in ${pass.length} of ${d.c.length} populations: ${pass.map((x) => x.short).join(', ')}.`,
        inBoth(d) ? h('span', {}, ' ', h('b', {}, 'Replicated'), ': it passes in the LSK cells of both laboratories, in the same direction.') : null)
      : h('p', {}, `${sym} does not pass in any of the ${d.c.length} populations of the ${model}.`);
  };
  const body = (sym, d) => {
    const rows = [], mx = Math.max(4, Math.ceil(Math.max(...d.c.flatMap((x) => [x.wtv, x.kov]).filter(isFinite))));
    for (const x of d.c) {
      rows.push({ group: x.population });
      rows.push({ label: 'Wild type', sub: `${x.wt} animals`, value: x.wtv, kind: 'bar', color: 'var(--ctl)', text: isFinite(x.wtv) ? x.wtv.toFixed(2) : 'not measured' });
      rows.push({ label: 'Knock-out', sub: `${x.ko} animals`, value: x.kov, kind: 'bar', color: 'var(--case)', text: isFinite(x.kov) ? x.kov.toFixed(2) : 'not measured' });
    }
    return [rowsChart(rows, { min: 0, max: mx, unit: 'log2(CPM + 1), mean over animals', digits: 2 }),
      table([{ name: 'Population', get: (x) => x.short }, { name: 'Change, log2', num: 1, get: lfcCell }, { name: 'FDR', num: 1, get: qCell }, { name: 'Passes', get: (x) => (x.pass ? h('b', {}, 'yes') : isFinite(x.lfc) ? 'no' : '–') }], d.c)];
  };
  const NOTE = () => h('p', { class: 'note' }, `Stag2 knock-out against wild-type mice, RNA-seq of sorted marrow populations from two laboratories (Viny et al., 2019; Ochi et al., 2020). DESeq2 within one population; a gene passes at FDR 5% and a twofold change. `, h('a', { href: '#knockouts' }, 'All comparisons and their limits'), '.');

  async function mouseCard(mi) {
    await mouseBoot();
    const d = await read(mi); if (!d) return null;
    const sym = MG.symbol[mi], model = comps()[0].model;
    return card('Knock-out mice', `${model} against wild type in ${d.c.length} sorted marrow populations of two laboratories`, lead(sym, d, model),
      d.flag ? h('p', { class: 'note' }, h('b', {}, 'Marked: '), 'an immunoglobulin or T-cell receptor gene. In a sorted population it points to cells of another lineage, and it is kept out of the ranked lists.') : null,
      ...body(sym, d), NOTE());
  }
  async function humanCard(gi) {
    await mouseBoot();
    const mi = (H2M[gi] || []).find((i) => MG.one2one[i] && (MG.orth[i] || []).length === 1 && MG.orth[i][0][1] === gi);
    if (mi === undefined) return null;
    const d = await read(mi); if (!d || !d.c.some((x) => x.pass)) return null;
    const sym = MG.symbol[mi], model = comps()[0].model;
    return card('Knock-out mice', `${sym}, the one-to-one mouse ortholog, in the ${model}`, lead(sym, d, model),
      table([{ name: 'Population', get: (x) => x.short }, { name: 'Change, log2', num: 1, get: lfcCell }, { name: 'FDR', num: 1, get: qCell }, { name: 'Passes', get: (x) => (x.pass ? h('b', {}, 'yes') : isFinite(x.lfc) ? 'no' : '–') }], d.c),
      h('p', { class: 'note' }, 'Mouse data: the ortholog in sorted marrow populations of knock-out mice, not a measurement in human cells. ', h('a', { href: '#mouse-' + sym }, `${sym} on its mouse page`), '.'));
  }
  async function glance(gi) {
    await mouseBoot();
    const mi = (H2M[gi] || []).find((i) => MG.one2one[i] && (MG.orth[i] || []).length === 1 && MG.orth[i][0][1] === gi);
    if (mi === undefined) return null;
    const d = await read(mi); if (!d || d.flag) return null;
    const p = d.c.filter((x) => x.pass); if (!p.length) return null;
    return [ID, 'Knock-out mice', `${p[0].lfc > 0 ? 'Raised' : 'Lowered'} in the ${p[0].model}`, `${MG.symbol[mi]} in ${p.map((x) => x.short).join(', ')}`];
  }

  async function index() {
    await mouseBoot();
    const n = L().numbers, C = comps(), T = await json(L().tops);
    const head = h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Knock-out mice'), h('h1', {}, 'Knock-out against wild type in sorted marrow cells'),
      h('p', { class: 'lede' }, `Some mouse models exist as RNA-seq of sorted populations and not as single cells. Here: the Stag2 knock-out made in two laboratories, ${n.comparisons} populations, ${n.animals} animal samples.`));
    const lab = n.labs;
    const eg = ['Stag2', 'Stag1', 'Cnn3', 'Dapk2', 'Scd1', 'Gpx3'].filter((x) => x in MSYM);
    const lists = [];
    for (const c of C) {
      const part = (sign) => (T.find((t) => t.comparison === c.k && t.direction === sign) || { genes: [] }).genes;
      const cols = [{ name: 'Gene', get: (r) => h('a', { href: '#mouse-' + MG.symbol[r[0]] }, MG.symbol[r[0]]) }, { name: 'Change, log2', num: 1, get: (r) => signed(r[1]) }, { name: 'FDR', num: 1, get: (r) => fdr(r[2]) }, { name: 'Also passes in', num: 1, get: (r) => `${r[3]} of ${C.length - 1}` }];
      lists.push(topic(`${c.short}: ${fmt(c.up)} raised, ${fmt(c.down)} lowered`,
        h('div', { class: 'cols' }, [[1, 'Raised in the knock-out'], [-1, 'Lowered in the knock-out']].map(([s, t]) => h('div', {}, h('h3', { style: 'margin:0 0 6px;padding-top:6px' }, t), part(s).length ? table(cols, part(s)) : h('p', { class: 'empty' }, 'None passes.')))),
        h('p', { class: 'note keep' }, `${c.ko} knock-out and ${c.wt} wild-type animals, ${fmt(c.tested)} genes tested. The ${n.top} largest changes a side among protein-coding genes; ${c.ig} immunoglobulin or T-cell receptor genes and ${c.other} other genes that are not protein-coding pass and are not listed.`)));
    }
    return [head,
      card('What it holds', null, h('div', { class: 'tiles' }, tile(String(n.models), 'model', 'Stag2 knock-out'), tile(String(n.comparisons), 'sorted populations', `${n.series} series, two laboratories`), tile(String(n.animals), 'animal samples', 'three or four an arm'),
        tile(fmt(n.passing), 'genes pass', `${fmt(n.in_two)} in two populations or more`), lab ? tile(String(lab.same), 'replicated in LSK', `of ${lab.both} that pass in both laboratories`) : null),
        h('p', {}, 'Every mouse gene page shows the gene in each population: ', h('span', { class: 'chips', style: 'display:inline-flex' }, eg.map((x) => h('a', { href: '#mouse-' + x }, x))), '.'),
        L().single_cell ? h('p', {}, 'The same knock-out read as single cells: ', h('a', { href: '#models-' + slug(L().single_cell) }, 'Stag2 knock-out, lineage-negative cells'), '.') : null),
      lab ? card('Two laboratories', 'LSK cells, the one population both sorted',
        h('p', {}, h('b', {}, `${lab.both} genes pass in both`), `, ${lab.same} of them in the same direction; ${lab.chance} would pass in both by chance (${fmt(lab.pass_a)} and ${fmt(lab.pass_b)} of the ${fmt(lab.tested)} genes tested in both).`),
        h('div', { class: 'chips' }, lab.genes.map((i) => h('a', { href: '#mouse-' + MG.symbol[i] }, MG.symbol[i]))),
        h('p', { class: 'note' }, 'The mice were made separately and the two comparisons are never pooled. Protein-coding genes, the largest changes first.')) : null,
      card('Comparisons', 'knock-out against wild type, inside one sorted population',
        table([{ name: 'Model', get: (c) => h('b', {}, c.model) }, { name: 'Population', get: (c) => c.population }, { name: 'Series', get: (c) => c.series }, { name: 'Knock-out', num: 1, get: (c) => c.ko }, { name: 'Wild type', num: 1, get: (c) => c.wt },
          { name: 'Genes tested', num: 1, get: (c) => fmt(c.tested) }, { name: 'Raised', num: 1, get: (c) => fmt(c.up) }, { name: 'Lowered', num: 1, get: (c) => fmt(c.down) }], C),
        h('p', { class: 'note' }, `DESeq2 on the counts of the deposit, one population at a time; a gene is tested when its mean is ${n.min_mean} log2(CPM + 1) or more in either arm and passes at FDR 5% and a twofold change. Of the ${fmt(n.in_two)} genes that pass in two populations or more, ${fmt(n.in_two_same)} point the same way in all of them.`)),
      card('Largest changes', 'genes that pass, by population', items(...lists)),
      card('Limits', null, h('ul', { class: 'note keep', style: 'margin:0;padding-left:18px;max-width:78ch' }, (L().limits || []).map((t) => h('li', { style: 'margin:4px 0' }, t)))),
    ];
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Knock-out mice', after: 'mouse',
    gene: (gi) => humanCard(gi),
    glance: (gi) => glance(gi),
    mouseGene: (mi) => mouseCard(mi),
    /* the knock-outs of this layer made in one gene: how many sorted populations, and the same model as single cells when the atlas has it */
    madeOf: (sym) => { const c = comps().filter((x) => x.model === `${sym} knock-out`); return c.length ? { populations: c.length, model: L().single_cell || null } : null; },
    overview: () => { const n = L().numbers; return ['Mouse', 'Knock-out mice, sorted cells', `Stag2 knock-out against wild type in ${n.comparisons} sorted marrow populations of two laboratories; ${fmt(n.passing)} genes pass in at least one${n.labs ? `, ${n.labs.same} in the LSK cells of both` : ''}.`, '#knockouts']; },
    pages: { knockouts: () => index() },
  });
})();
