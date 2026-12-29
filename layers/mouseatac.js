/* Layer mouseatac: chromatin accessibility of flow-sorted populations of healthy mice (Immunological Genome Project, ATAC-seq).
   One record per mouse gene, written by scripts/layers/mouseatac_export.py (its header gives the byte layout). */
(() => {
  const ID = 'mouseatac', HEAT_MAX = 8;
  const N = () => M.layers[ID].numbers;
  const u16 = (rec, o) => rec[o] | (rec[o + 1] << 8);

  async function read(mi) {
    const rec = await layerRec(ID, mi);
    if (!rec) return null;
    const n = N(), np = n.populations.length, o = n.offsets, peaks = [];
    const act = Array.from(rec.subarray(0, np), (v) => dq(v, 0, n.max));
    for (let k = 0; k < n.k_peaks; k++) {
      const p = o.peaks + k * n.peak_bytes, d = u16(rec, p);
      if (d === 65535) continue;
      peaks.push({ d: (d - 32768) * n.dist_step, cons: dq(rec[p + 2], 0, 1), g: n.groups.map((_, j) => dq(rec[p + 3 + j], 0, n.max)) });
    }
    const r = u16(rec, o.rho);
    return { act, rho: r === 65535 ? NaN : (r / 65534) * 2 - 1, total: u16(rec, o.n_peaks), peaks, has: act.some(isFinite) };
  }
  /* mean and range of a list of values over the populations of every lineage group */
  function byGroup(vals) {
    const n = N();
    return n.groups.map((g) => {
      const v = n.populations.map((p, i) => (p.group === g.group ? vals[i] : NaN)).filter(isFinite);
      return { group: g.group, n: v.length, mean: v.length ? v.reduce((a, b) => a + b, 0) / v.length : NaN, lo: Math.min(...v), hi: Math.max(...v) };
    });
  }
  /* share of shuffled gene pairs with a lower correlation: the exporter gives the 0th to 100th percentile of the shuffled pairs */
  const nullBelow = (rho) => { const q = N().rho.null_quantiles; let k = 0; while (k < q.length - 1 && q[k + 1] <= rho) k++; return k / (q.length - 1); };
  const nullWords = (rho) => { const k = Math.round(nullBelow(rho) * 100), r = N().rho;
    return k >= 100 ? `higher than all ${fmt(r.null_pairs)} pairs of unrelated genes that were tried` : k <= 0 ? 'lower than 99% of pairs of unrelated genes' : `higher than ${k}% of pairs of unrelated genes`; };
  const rhoText = (D, sym) => {
    const n = N(), r = n.rho;
    if (!isFinite(D.rho)) return D.has ? `No correlation with expression was computed for ${sym}: its RNA stays under 10 counts per million in every population that has both measurements, or one of the two profiles does not vary.` : '';
    return `Across the ${n.with_rna} populations with both measurements, the rank correlation of promoter accessibility and RNA of ${sym} is ${f2(D.rho)}, ${nullWords(D.rho)}. Over all ${fmt(r.genes)} scored genes the median is ${f2(r.median, 3)}, against ${f2(r.null_median, 3)} for unrelated pairs.`;
  };
  const DEFINE = 'The score of a gene is the strongest ATAC-seq signal among the open regions whose summit lies within 1 kb of one of its transcript starts, as log2(signal + 1): it says how accessible the promoter is in a population. Open chromatin is not expression: a promoter can be open in cells that do not transcribe the gene.';
  const scaleText = () => { const n = N(), q = n.scale; return `For scale: over the ${fmt(n.genes_with_value)} genes with such a region and all ${n.populations.length} populations, half of the scores lie between ${q.q25.toFixed(1)} and ${q.q75.toFixed(1)}, with a median of ${q.median.toFixed(1)}.`; };
  const top = (v) => Math.max(4, Math.ceil(Math.max(...v.filter(isFinite), 0)));
  const groupChart = (S, unit, what) => rowsChart(S.map((g) => ({ label: g.group, value: g.mean, lo: g.n > 1 ? g.lo : NaN, hi: g.n > 1 ? g.hi : NaN, color: mCol(g.group), text: `${f2(g.mean)}  n=${g.n}`,
    tip: [isFinite(g.mean) ? f2(g.mean) : 'not measured', [`${g.group}: ${what}`, g.n > 1 ? `mean of ${g.n} populations, range ${f2(g.lo)} to ${f2(g.hi)}` : g.n === 1 ? 'one population' : 'no population with this measurement']] })),
    { max: top(S.flatMap((g) => [g.mean, g.hi])), unit: `${unit}  populations` });

  /* expression of the same populations: the ImmGen RNA-seq block of the mouse gene record, matched by population name */
  function rnaOf(mrec) {
    const n = N(), a = mlay(mrec, 'immgen'), ix = Object.fromEntries(MM.immgen.map((p, j) => [p.population, j]));
    return n.populations.map((p) => (p.rna && p.rna in ix ? dq(a[ix[p.rna] * 3], 0, MLAY.immgen.max) : NaN));
  }
  function scatter(D, rna, sym) {
    const n = N(), W = 460, H = 300, m = { l: 46, r: 12, t: 10, b: 40 };
    const pts = n.populations.map((p, i) => ({ p, a: D.act[i], r: rna[i] })).filter((q) => isFinite(q.a) && isFinite(q.r));
    const xm = top(pts.map((q) => q.a)), ym = top(pts.map((q) => q.r));
    const X = (v) => m.l + (v / xm) * (W - m.l - m.r), Y = (v) => H - m.b - (v / ym) * (H - m.t - m.b);
    const g = s('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': `${sym}: promoter accessibility against expression in ${pts.length} sorted populations`, style: 'width:100%;max-width:520px;height:auto' });
    niceTicks(0, xm).forEach((t) => g.append(s('line', { class: 'gl', x1: X(t), x2: X(t), y1: Y(0), y2: Y(ym) }), s('text', { x: X(t), y: H - m.b + 14, 'text-anchor': 'middle' }, t)));
    niceTicks(0, ym).forEach((t) => g.append(s('line', { class: 'gl', x1: X(0), x2: X(xm), y1: Y(t), y2: Y(t) }), s('text', { x: m.l - 6, y: Y(t) + 4, 'text-anchor': 'end' }, t)));
    g.append(s('line', { class: 'ax', x1: X(0), x2: X(xm), y1: Y(0), y2: Y(0) }), s('line', { class: 'ax', x1: X(0), x2: X(0), y1: Y(0), y2: Y(ym) }));
    g.append(s('text', { x: (m.l + W - m.r) / 2, y: H - 4, 'text-anchor': 'middle' }, 'promoter accessibility, log2(signal + 1)'));
    const yl = s('text', { x: 12, y: (m.t + H - m.b) / 2, 'text-anchor': 'middle', transform: `rotate(-90 12 ${(m.t + H - m.b) / 2})` }, `RNA, ${MLAY.immgen.unit}`);
    g.append(yl);
    for (const q of pts) {
      const c = s('circle', { cx: X(q.a), cy: Y(q.r), r: 4.5, stroke: 'var(--surface)', 'stroke-width': 1 });
      c.setAttribute('style', `fill:${mCol(q.p.group)}`);
      g.append(tipOn(c, () => [q.p.population, [q.p.group, `accessibility ${f2(q.a)}`, `RNA ${f2(q.r)} ${MLAY.immgen.unit}`, `${q.p.n} ATAC-seq sample${q.p.n === 1 ? '' : 's'}`]]));
    }
    return g;
  }
  function allChart(D, rna) {
    const n = N(), rows = [];
    for (const g of n.groups) {
      rows.push({ group: `${g.group} (${g.populations})`, color: mCol(g.group) });
      n.populations.forEach((p, i) => { if (p.group !== g.group) return;
        rows.push({ label: p.population, value: D.act[i], kind: 'bar', color: mCol(g.group), text: `${f2(D.act[i])} · ${p.rna ? f2(rna[i]) : 'none'}`,
          tip: [`${p.population}: ${f2(D.act[i])}`, [g.group, p.rna ? `RNA of the same population: ${f2(rna[i])} ${MLAY.immgen.unit}` : 'no RNA-seq of this population', `${p.n} ATAC-seq sample${p.n === 1 ? '' : 's'}`]] }); });
    }
    return rowsChart(rows, { max: top(D.act), unit: 'open · RNA' });
  }
  const place = (d) => (Math.abs(d) < 1000 ? `${d > 0 ? '+' : d < 0 ? '−' : ''}${Math.abs(d)} bp` : `${d > 0 ? '+' : '−'}${(Math.abs(d) / 1000).toFixed(1)} kb`);
  const placeWords = (d) => (Math.abs(d) <= N().start_window ? `${Math.abs(d)} bp from a transcript start` : `${(Math.abs(d) / 1000).toFixed(1)} kb ${d < 0 ? 'upstream of' : 'downstream of'} the nearest transcript start`);
  function peakHeat(D) {
    const n = N(), cw = 24, ch = 18, left = 96, topm = 146, W = left + n.groups.length * cw + 8, H = topm + D.peaks.length * ch + 6, g = [];
    n.groups.forEach((gr, j) => { const x = left + j * cw;
      const sw = s('rect', { x, y: topm - 8, width: cw - 1, height: 5 }); sw.setAttribute('style', `fill:${mCol(gr.group)}`); g.push(sw);
      const t = s('text', { x: x + cw / 2 + 3.5, y: topm - 12, transform: `rotate(-90 ${x + cw / 2 + 3.5} ${topm - 12})`, 'text-anchor': 'start' }, gr.group);
      t.setAttribute('style', 'font-family:var(--body);font-size:12px;fill:var(--ink2)'); g.push(t); });
    D.peaks.forEach((p, r) => { const y = topm + r * ch, at = Math.abs(p.d) <= n.start_window;
      const t = s('text', { x: left - 8, y: y + ch - 5, 'text-anchor': 'end' }, place(p.d) + (at ? ' •' : ''));
      t.setAttribute('style', `fill:var(--${at ? 'ink' : 'ink2'})`); g.push(t);
      p.g.forEach((v, j) => g.push(tipOn(s('rect', { x: left + j * cw, y, width: cw - 1, height: ch - 1, fill: seqCol(v / HEAT_MAX) }),
        () => [`${n.groups[j].group}: ${f2(v)}`, [placeWords(p.d), `mean of ${n.groups[j].populations} population${n.groups[j].populations === 1 ? '' : 's'}, log2(signal + 1)`, `conservation ${f2(p.cons)}`]]))); });
    return h('div', { class: 'scroll' }, s('svg', { class: 'heat', viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: 'img', 'aria-label': 'Open regions near the gene by lineage', style: 'max-width:none;display:block' }, g));
  }
  function peakBlock(D, sym) {
    const n = N();
    if (!D.total) return [h('h3', {}, 'Open regions near the gene'), h('p', { class: 'empty' }, `No open region has a transcript start of ${sym} as its nearest within ${n.gene_window / 1000} kb.`)];
    const cols = [{ name: 'Summit', get: (p) => (Math.abs(p.d) <= n.start_window ? `${place(p.d)}, at a start` : place(p.d)) }, { name: 'Conservation', num: 1, get: (p) => f2(p.cons) }, ...n.groups.map((g, j) => ({ name: g.group, num: 1, get: (p) => f2(p.g[j]) }))];
    return [h('h3', {}, 'Open regions near the gene'),
      h('p', { class: 'note' }, `${D.total} open region${D.total === 1 ? ' has' : 's have'} a transcript start of ${sym} as the nearest one within ${n.gene_window / 1000} kb` +
        (D.total > D.peaks.length ? `; the ${D.peaks.length} with the highest signal in any lineage are shown` : '') + '. Rows run from upstream to downstream of the gene; • marks a region at a transcript start (within 1 kb), the ones the score above is taken from. Shade: mean log2(signal + 1) of the populations of a lineage.'),
      h('div', { class: 'controls' }, ramp('0', `${HEAT_MAX} or more`, [0, 0.25, 0.5, 0.75, 1].map(seqCol))),
      peakHeat(D),
      h('details', { class: 'tbl', id: ID + '-regions' }, h('summary', {}, 'Show as table'), table(cols, D.peaks)),
      h('p', { class: 'note' }, 'A region is listed with the gene whose transcript start is nearest. That is a rule of proximity: it does not show that the region regulates this gene. Positions are counted from the nearest transcript start, minus for upstream. Conservation is the phastCons score of the consortium\'s table (0 to 1, 60 vertebrates).')];
  }
  const sourceNote = () => { const n = N(); return `ATAC-seq of ${n.populations.length} flow-sorted populations of healthy mice, ${n.samples} samples, replicates merged by the consortium (Immunological Genome Project, GEO GSE100738; ${n.genome}). RNA: the consortium's RNA-seq of the same populations, ${n.with_rna} of ${n.populations.length}. No erythroid or megakaryocyte population was profiled, so genes of those lineages read as closed here.`; };

  async function mouseCard(mi, { rec }) {
    await mouseBoot();
    const D = await read(mi);
    if (!D) return null;
    const n = N(), sym = MG.symbol[mi], sub = `ATAC-seq of ${n.populations.length} flow-sorted populations of healthy mice, Immunological Genome Project`;
    if (!D.has) return card('Chromatin accessibility', sub,
      h('p', { class: 'empty' }, `No open region lies within 1 kb of a transcript start of ${sym} in any of the ${n.populations.length} populations: by this measure its promoter is closed in all of them. No erythroid or megakaryocyte population was profiled.`),
      h('p', { class: 'note' }, DEFINE), ...peakBlock(D, sym), h('p', { class: 'note' }, sourceNote()));
    const rna = rnaOf(rec), A = byGroup(D.act), R = byGroup(rna), best = A.reduce((x, y) => (y.mean > x.mean ? y : x));
    const anyRna = rna.some(isFinite);
    return card('Chromatin accessibility', sub,
      h('div', { class: 'tiles' },
        tile(best.group, 'most accessible promoter', `mean ${f2(best.mean)} over ${best.n} population${best.n === 1 ? '' : 's'}`),
        tile(isFinite(D.rho) ? f2(D.rho) : '–', 'accessibility against expression', isFinite(D.rho) ? `rank correlation over ${n.with_rna} populations; ${nullWords(D.rho)}` : 'not scored'),
        tile(String(D.total), 'open regions nearest to this gene', `within ${n.gene_window / 1000} kb of a transcript start`)),
      h('p', { class: 'note' }, DEFINE + ' ' + scaleText()),
      h('div', { class: 'grid2' },
        h('div', {}, h('h3', {}, 'Promoter accessibility by lineage'), groupChart(A, 'mean', 'promoter accessibility, log2(signal + 1)')),
        h('div', {}, h('h3', {}, 'Expression in the same lineages'), anyRna ? groupChart(R, 'mean', `RNA, ${MLAY.immgen.unit}`) : h('p', { class: 'empty' }, 'Not measured in the RNA-seq of these populations.'))),
      h('p', { class: 'note' }, `Dot: mean of the populations of a lineage; line: their range. Left, log2(signal + 1) of the ATAC-seq; right, ${MLAY.immgen.unit} of the RNA-seq. The two scales are not comparable: read each chart for its shape.`),
      anyRna ? h('h3', {}, 'Population by population') : null,
      anyRna ? h('div', { class: 'grid2' }, scatter(D, rna, sym),
        h('div', { style: 'display:flex;flex-direction:column;gap:10px' }, legend([...new Set(n.groups.map((g) => MGRP[g.group]))].map((l) => ['', linCol(l), l])),
          h('p', { class: 'note' }, `One dot is one of the ${n.with_rna} populations that have both measurements: its promoter accessibility against its RNA.`), h('p', { class: 'note' }, rhoText(D, sym))))
        : h('p', { class: 'note' }, rhoText(D, sym)),
      h('details', { class: 'tbl', id: ID + '-all' }, h('summary', {}, `All ${n.populations.length} populations`), allChart(D, rna),
        h('p', { class: 'note' }, 'Bar: promoter accessibility, log2(signal + 1). The second number is the RNA of the same population; none where the consortium has no RNA-seq of it.')),
      ...peakBlock(D, sym),
      h('p', { class: 'note' }, sourceNote()));
  }

  async function humanCard(gi) {
    if (!M.mouse) return null;
    await mouseBoot();
    const mi = (H2M[gi] || []).find((i) => MG.one2one[i] && (MG.orth[i] || []).length === 1 && MG.orth[i][0][1] === gi);
    if (mi === undefined) return null;
    const D = await read(mi);
    if (!D) return null;
    const n = N(), sym = MG.symbol[mi];
    const link = h('p', { class: 'note' }, h('a', { href: mh(mi) }, `All ${n.populations.length} populations, the open regions near ${sym} and its expression on the mouse page`));
    const sub = `promoter of ${sym}, the one-to-one mouse ortholog, in ${n.populations.length} flow-sorted populations of healthy mice`;
    if (!D.has) return card('Mouse chromatin accessibility', sub,
      h('p', { class: 'empty' }, `No open region lies within 1 kb of a transcript start of ${sym} in any of the ${n.populations.length} populations. No erythroid or megakaryocyte population was profiled.`), link);
    return card('Mouse chromatin accessibility', sub,
      groupChart(byGroup(D.act), 'mean', 'promoter accessibility, log2(signal + 1)'),
      h('p', { class: 'note' }, `Dot: mean log2(signal + 1) of the populations of a lineage; line: their range. ${DEFINE} ${scaleText()} ${rhoText(D, sym)}`),
      h('p', { class: 'note' }, 'Mouse data (Immunological Genome Project, ATAC-seq): the pattern of the ortholog, not a measurement in human cells. No erythroid or megakaryocyte population was profiled.'), link);
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID,
    title: 'Mouse chromatin',
    after: 'mouse',
    gene: humanCard,
    mouseGene: mouseCard,
    overview: () => { const n = N(); return ['Mouse chromatin', 'Open chromatin in mouse', `ATAC-seq of ${n.populations.length} flow-sorted populations of healthy mice (${n.samples} samples): promoter accessibility of ${fmt(n.genes_with_value)} genes next to their expression, and ${fmt(n.regions_shown)} open regions near genes.`, '#mouse-Spi1']; },
  });
})();
