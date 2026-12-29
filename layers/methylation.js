/* Layer `methylation`: promoter methylation of sorted blood cells and of patient groups, on Illumina arrays.
   Data under data/x/methylation and data/x/methylation_p (scripts/layers/methylation_export.py):
   one record per gene (layout in M.layers.methylation.layout), single CpGs around the gene start, info.json, tops.json. */
(() => {
  const ID = 'methylation';
  const L = () => M.layers[ID];
  const info = () => json('x/methylation/info.json');
  const tops = () => json('x/methylation/tops.json');
  const sexLinked = (gi) => G.chrom[gi] === 'X' || G.chrom[gi] === 'Y';
  const plural = (n, one, many) => `${fmt(n)} ${n === 1 ? one : many || one + 's'}`;
  const b2 = (x) => (isFinite(x) ? x.toFixed(2) : '–');
  const fdrText = (code, q) => (code === 255 ? '–' : code === 254 ? '< 1e-10' : fp(q));
  const ruleText = () => `FDR 5% and a difference of at least ${L().rule.min_difference} in beta`;

  /* one summary per group: median and percentiles of the patients (patient groups of 10 or more), or mean and range of the samples */
  function values(rec, I) {
    const o = L().layout;
    return I.groups.map((g, i) => {
      const gone = rec[o.nd + i], n = g.n - gone;
      if (g.s >= 0) { const m = rec[o.s_mean + g.s]; return m === 255 ? { n, none: true } : { n, v: m / 254, lo: (m - rec[o.s_lo + g.s]) / 254, hi: (m + rec[o.s_hi + g.s]) / 254 }; }
      const m = rec[o.q_med + g.q];
      if (m === 255) return { n, none: true, few: gone > 0 };
      const q1 = m - rec[o.q_d25 + g.q], q3 = m + rec[o.q_d75 + g.q];
      return { n, box: true, v: m / 254, q1: q1 / 254, q3: q3 / 254, lo: (q1 - rec[o.q_d05 + g.q]) / 254, hi: (q3 + rec[o.q_d95 + g.q]) / 254 };
    });
  }
  function row(I, i, x, { label, sub, color, href, xl }) {
    const g = I.groups[i];
    const lines = [g.name, `${g.series}, ${g.platform} array, ${g.tissue}`];
    if (x.box) lines.push(`median of ${fmt(x.n)} patients${x.n < g.n ? ` (of ${fmt(g.n)})` : ''}`, `half of them between ${b2(x.q1)} and ${b2(x.q3)}`, `5th to 95th percentile: ${b2(x.lo)} to ${b2(x.hi)}`);
    else lines.push(`mean of ${plural(x.n, 'sample')}${x.n < g.n ? ` (of ${g.n})` : ''}`, `lowest ${b2(x.lo)}, highest ${b2(x.hi)}`);
    if (g.note) lines.push(g.note);
    if (xl) lines.push(g.fem === null ? 'share of women: could not be measured in this series' : `${pct(g.fem)} of the samples carry the female pattern on the X chromosome`);
    return { label, sub, value: x.v, kind: x.box ? 'box' : 'dot', lo: x.lo, hi: x.hi, q1: x.q1, q3: x.q3, color, href, text: `${b2(x.v)}  n=${fmt(x.n)}`, tip: [b2(x.v), lines] };
  }

  /* single CpGs within 5 kb of the gene start, in the healthy populations of M.layers.methylation.probes.columns */
  async function cpgs(gi, rec) {
    const Pm = L().probes, pr = await layerRec(null, gi, Pm);
    if (!pr) return null;
    const dv = new DataView(pr.buffer, pr.byteOffset, pr.byteLength), C = Pm.columns.length, list = [];
    for (let k = 0; k < Pm.cap; k++) if (pr[Pm.flag + k]) list.push({ d: dv.getInt16(Pm.distance + 2 * k, true), prom: pr[Pm.flag + k] === 2, v: pr.subarray(Pm.value + k * C, Pm.value + (k + 1) * C) });
    if (!list.length) return null;
    const o = L().layout, start = new DataView(rec.buffer, rec.byteOffset, rec.byteLength).getUint32(o.head + 3, true), dir = rec[o.head + 2] === 2 ? -1 : 1;
    list.forEach((p) => { p.pos = start + dir * p.d; });
    return { list, start, minus: dir < 0 };
  }
  function trackChart(gi, I, T) {
    const Pm = L().probes, cols = Pm.columns, R_ = L().rule, n = T.list.length, win = Pm.window;
    const W = 1000, lm = 196, rm = 8, rh = 13, top = 62;
    const cw = Math.min(26, (W - lm - rm) / n), x0 = lm + (W - lm - rm - cw * n) / 2;
    const xr = (d) => lm + ((d + win) / (2 * win)) * (W - lm - rm);
    const ys = []; let y = top;
    cols.forEach((gx, j) => { if (j && I.groups[gx].lineage !== I.groups[cols[j - 1]].lineage) y += 5; ys.push(y); y += rh; });
    const H = y + 4;
    const g = s('svg', { viewBox: `0 0 ${W} ${H}`, class: 'heat', role: 'img', 'aria-label': `Methylation of single CpGs around the start of ${G.symbol[gi]} in healthy sorted cell types`, style: 'width:100%;min-width:760px;height:auto' });
    g.append(s('rect', { x: xr(-R_.upstream), y: 21, width: xr(R_.downstream) - xr(-R_.upstream), height: 10, fill: 'var(--accent)', opacity: 0.22 }),
      s('line', { x1: lm, x2: W - rm, y1: 26, y2: 26, class: 'ax' }),
      s('text', { x: lm, y: 12 }, `${win / 1000} kb before the gene start`), s('text', { x: W - rm, y: 12, 'text-anchor': 'end' }, `${win / 1000} kb into the gene`),
      s('text', { x: xr(0), y: 12, 'text-anchor': 'middle', style: 'fill:var(--ink)' }, `${G.symbol[gi]} start`),
      s('line', { x1: xr(0), x2: xr(0), y1: 16, y2: 36, stroke: 'var(--accent)', 'stroke-width': 1.5 }));
    T.list.forEach((p, c) => {
      const xc = x0 + (c + 0.5) * cw;
      g.append(s('path', { d: `M${xr(p.d).toFixed(1)},31 L${xc.toFixed(1)},${top - 8}`, stroke: 'var(--ink3)', 'stroke-width': 0.6, fill: 'none', opacity: 0.7 }),
        s('line', { x1: xr(p.d), x2: xr(p.d), y1: 21, y2: 31, stroke: p.prom ? 'var(--accent)' : 'var(--ink2)', 'stroke-width': 1 }));
      if (p.prom) g.append(s('rect', { x: x0 + c * cw, y: top - 6, width: Math.max(1, cw - 1), height: 3, fill: 'var(--accent)' }));
      cols.forEach((gx, j) => {
        const v = p.v[j], gr = I.groups[gx];
        const r = s('rect', { x: x0 + c * cw, y: ys[j], width: Math.max(1, cw - 1), height: rh - 1, fill: v === 255 ? 'var(--sunk)' : seqCol(v / Pm.scale) });
        tipOn(r, () => [v === 255 ? 'no value' : (v / Pm.scale).toFixed(2), [`${Pm.labels[j]} (${gr.series}, n=${gr.n})`, `chr${G.chrom[gi]}:${fmt(p.pos)}, GRCh38`, `${fmt(Math.abs(p.d))} bp ${p.d < 0 ? 'before' : 'after'} the gene start`,
          p.prom ? 'counts in the promoter value' : 'not part of the promoter value', v === 255 ? 'this CpG is not on the array of this series, or failed there' : null].filter(Boolean)]);
        g.append(r);
      });
    });
    cols.forEach((gx, j) => g.append(s('rect', { x: 0, y: ys[j], width: 4, height: rh - 1, fill: linCol(I.groups[gx].lineage) }), s('text', { x: lm - 8, y: ys[j] + 10, 'text-anchor': 'end', style: 'fill:var(--ink2)' }, Pm.labels[j])));
    const first = T.list.findIndex((p) => p.d >= 0);
    if (first > 0) g.append(s('line', { x1: x0 + first * cw - 0.5, x2: x0 + first * cw - 0.5, y1: top - 10, y2: H - 2, stroke: 'var(--accent)', 'stroke-width': 1.5 }));
    return g;
  }
  function trackTable(gi, I, T) {
    const Pm = L().probes;
    return table([{ name: 'Position (GRCh38)', get: (p) => `chr${G.chrom[gi]}:${fmt(p.pos)}` }, { name: 'From the gene start, bp', num: 1, get: (p) => (p.d > 0 ? '+' : '') + p.d }, { name: 'In the promoter value', get: (p) => (p.prom ? 'yes' : 'no') },
      ...Pm.labels.map((t, j) => ({ name: t, num: 1, get: (p) => (p.v[j] === 255 ? '–' : (p.v[j] / Pm.scale).toFixed(2)) }))], T.list);
  }

  async function gene(gi) {
    const rec = await layerRec(ID, gi);
    if (!rec) return null;
    const [I, n] = [await info(), L().numbers], o = L().layout, R_ = L().rule, sym = G.symbol[gi], xl = sexLinked(gi);
    const np = rec[o.head], pset = rec[o.head + 1];
    const T = await cpgs(gi, rec).catch((e) => { console.error(e); return null; });
    const sub = 'promoter CpGs on Illumina arrays: sorted cells of healthy donors, patients and the controls of their series';
    if (!pset && !T) return card('DNA methylation', sub, h('p', { class: 'empty' }, `No value: the arrays carry no usable CpG within ${L().probes.window / 1000} kb of the start of ${sym}.`));
    const body = [];
    if (pset) {
      const V = values(rec, I);
      body.push(h('p', {}, `Share of the DNA copies that carry a methyl group at the promoter of ${sym} (beta, from 0 to 1): the mean of ${np >= 254 ? '254 or more' : np} CpGs from ${fmt(R_.upstream)} bp before to ${R_.downstream} bp after the start of the gene's main transcript. `,
        pset === 2 ? h('b', {}, `Fewer than two of these CpGs are on both arrays, so the value comes from the EPIC array and only the series run on it have one.`) : 'The same CpGs are read in every series, on the 450k and on the EPIC array.'));
      const rh = I.rho.map((r, k) => ({ r, v: dq(rec[o.rho + k], -1, 1) })).filter((x) => isFinite(x.v));
      body.push(h('p', { class: 'note' }, h('b', {}, 'A promoter value is not expression. '), `An unmethylated promoter lets a gene be read; it does not show that it is. Across the ${n.rho_atlas_pairs} cell classes that have both layers, promoter methylation and RNA run against each other for ${pct(n.rho_atlas_negative)} of genes, with a median Spearman correlation of ${signed(n.rho_atlas, 3)}: `,
        n.rho_atlas_met ? `as stated beforehand (below ${n.rho_atlas_stated}).` : `weaker than the value stated beforehand (below ${n.rho_atlas_stated}), so that check counts as not met (see Benchmark).`,
        rh.length ? ` For ${sym}: ` + rh.map((x) => `${signed(x.v)} across ${x.r.pairs} ${x.r.label}`).join('; ') + '.' : ` For ${sym} no correlation with expression could be computed.`));
      if (xl) body.push(h('p', { class: 'note' }, h('b', {}, `${sym} is on the ${G.chrom[gi]} chromosome. `), G.chrom[gi] === 'X' ? 'In women one of the two copies is methylated at many promoters, so the value of a group follows its share of women as well as its cell type or disease; in a group shown as a box, the men lie at one end and the women at the other. The share of women is given with each group where it could be measured, and three series were deposited without the CpGs of the sex chromosomes.'
        : 'Its value exists only in men; three series were deposited without the CpGs of the sex chromosomes.'));
      const hrows = [], prows = [];
      let hno = 0, pno = 0, few = 0;
      for (const sec of I.healthy) {
        const rs = sec.groups.filter((i) => !V[i].none); hno += sec.groups.length - rs.length;
        if (rs.length) hrows.push({ group: sec.lineage, color: linCol(sec.lineage) }, ...rs.map((i) => { const g = I.groups[i]; return row(I, i, V[i], { label: g.name, sub: `${g.tissue}, ${g.series}`, color: linCol(sec.lineage), href: g.cls ? '#cells-' + slug(g.cls) : null, xl }); }));
      }
      for (const b of I.blocks) {
        const cs = b.cases.filter((i) => !V[i].none), ct = b.controls.filter((i) => !V[i].none);
        pno += b.cases.length - cs.length; few += b.cases.filter((i) => V[i].few).length;
        if (!cs.length) continue;
        prows.push({ group: `${b.title} · ${b.series}` }, ...cs.map((i) => row(I, i, V[i], { label: I.groups[i].name, color: 'var(--case)', xl })),
          ...ct.map((i) => row(I, i, V[i], { label: I.ctl_label[i] || I.groups[i].name, sub: I.ctl_label[i] || /healthy/i.test(I.groups[i].name) ? '' : 'healthy donors', color: 'var(--ctl)', xl })));
      }
      const noCtl = I.blocks.filter((b) => !b.controls.length && !I.blocks.some((c) => c.series === b.series && c.controls.length)).map((b) => b.series);
      body.push(h('div', { class: 'grid2' },
        h('div', {}, h('h3', {}, 'Healthy donors, sorted cell types'), h('p', { class: 'note', style: 'margin:4px 0 8px' }, `Dot: mean of the samples of a population; line: lowest to highest sample. ${n.healthy_groups} populations of ${n.healthy_samples} samples in ${new Set(I.healthy.flatMap((sec) => sec.groups.map((i) => I.groups[i].series))).size} series; the same cell type from two series is two rows.` + (hno ? ` No value in ${plural(hno, 'population')}: their array lacks the CpGs.` : '')),
          hrows.length ? rowsChart(hrows, { min: 0, max: 1, unit: 'beta  samples', long: 38 }) : h('p', { class: 'empty' }, 'No healthy population has a value.')),
        h('div', {}, h('h3', {}, 'Patients, beside the controls of their own series'), legend([['', 'var(--case)', 'patients'], ['', 'var(--ctl)', 'controls of the same series']]),
          h('p', { class: 'note', style: 'margin:4px 0 8px' }, 'Patient groups of 10 or more: bar at the median, box over the middle half of the patients, line from the 5th to the 95th percentile. Sorted cells and smaller groups: dot at the mean, line over the range. ' +
            'Controls are what each row says: ' + I.blocks.filter((b) => b.controls.length).map((b) => `${b.series}, ${b.control}`).join('; ') + `. No control group: ${noCtl.join(', ')}.` +
            (pno ? ` No value in ${plural(pno, 'group')}` + (few ? ` (${few} with fewer than 10 patients measured)` : '') + '.' : '')),
          prows.length ? rowsChart(prows, { min: 0, max: 1, unit: 'beta  samples', long: 38 }) : h('p', { class: 'empty' }, 'No patient group has a value.'))));
      const cons = I.contrasts.map((c, k) => ({ c, d: dq(rec[o.contrast + 3 * k], -1, 1), code: rec[o.contrast + 3 * k + 1], q: qOf(rec[o.contrast + 3 * k + 1], L()), pass: rec[o.contrast + 3 * k + 2] })).filter((x) => x.pass !== 255);
      body.push(h('h3', {}, 'Patients against controls, where a test is fair'));
      if (cons.length) body.push(table([{ name: 'Patients', get: (r) => `${r.c.case} (n=${r.c.n_case})` }, { name: 'Controls', get: (r) => `${cap(r.c.control)} (n=${r.c.n_control})` }, { name: 'Series', get: (r) => r.c.series },
        { name: 'Difference in beta', num: 1, get: (r) => h('span', { class: 'pill ' + (r.pass === 1 ? 'up' : r.pass === 2 ? 'down' : '') }, signed(r.d)) }, { name: 'FDR', num: 1, get: (r) => fdrText(r.code, r.q) },
        { name: 'Counts', get: (r) => h('span', { class: r.pass ? 'yes' : 'no' }, r.pass ? 'yes' : 'no') }], cons),
        h('p', { class: 'note' }, `One promoter value per person, Welch t-test within the series, Benjamini-Hochberg over ${fmt(n.genes_tested)} genes; a contrast counts at ${ruleText()}. Tested only where patients and controls were sorted or sampled alike in one series: the other cohorts have no control group, a control of another cell fraction or batch, or only tissue without a neoplasm. ` +
          'The APL controls are marrow in remission, a mixture of normal cells: part of that difference is cell composition.' + (xl ? ` ${sym} is sex-linked: a difference here can come from the share of women in the two groups (${cons.map((r) => `${r.c.short}: ${pct(r.c.fem_case)} against ${pct(r.c.fem_control)}`).join('; ')}).` : '')));
      else body.push(h('p', { class: 'empty' }, `Not tested for ${sym}: the three series with a test were run on the 450k array, which has fewer than two CpGs at this promoter.`));
    } else body.push(h('p', {}, `No promoter value for ${sym}: fewer than ${R_.min_probes} usable CpGs lie from ${fmt(R_.upstream)} bp before to ${R_.downstream} bp after the start of its main transcript on either array. The single CpGs nearby are shown below. `, h('b', {}, 'A methylation value is not expression.')));
    if (T) {
      const P = L().probes, npr = T.list.filter((p) => p.prom).length;
      const det = h('details', { class: 'tbl' }, h('summary', {}, 'Show as table'));
      det.addEventListener('toggle', () => { if (det.open && det.children.length === 1) det.append(trackTable(gi, I, T)); });
      body.push(h('h3', {}, `Single CpGs within ${P.window / 1000} kb of the gene start, healthy sorted cell types`),
        h('div', { class: 'controls' }, ramp('0, unmethylated', '1, methylated', [0, 0.25, 0.5, 0.75, 1].map(seqCol)), legend([['sq', 'var(--accent)', 'CpG that counts in the promoter value'], ['sq', 'var(--sunk)', 'not on the array of that series']])),
        h('div', { class: 'scroll' }, trackChart(gi, I, T)), det,
        h('p', { class: 'note' }, `${plural(T.list.length, 'CpG')} in ${P.columns.length} populations (one series per cell type), in order along the gene, the side before the start on the left; columns are evenly spaced and the ruler shows where each CpG lies (chr${G.chrom[gi]}, ${T.minus ? 'minus' : 'plus'} strand, start at ${fmt(T.start)}, GRCh38). ` +
          `${npr} of them count in the promoter value (shaded span of the ruler). At most ${P.cap} per gene, the nearest to the start; values to the nearest ${(1 / P.scale).toFixed(2)}. Progenitors, promyelocytes and both red-cell populations were run on the 450k array, which lacks about half of the CpGs of EPIC.`));
    }
    body.push(h('p', { class: 'note' }, `Beta values as deposited by ${n.series} series (GEO, TCGA, TARGET; listed under Data), not normalized again here: small differences between two series are not differences between cell types. CpG positions and the list of unreliable probes: Zhou et al. 2017. An array reads about 2 to 3% of the CpGs of the genome.`));
    return card('DNA methylation', sub, ...body);
  }

  async function glance(gi) {
    if (sexLinked(gi)) return null;
    const rec = await layerRec(ID, gi);
    if (!rec) return null;
    const I = await info(), o = L().layout;
    const all = I.contrasts.map((c, k) => ({ c, d: dq(rec[o.contrast + 3 * k], -1, 1), code: rec[o.contrast + 3 * k + 1], q: qOf(rec[o.contrast + 3 * k + 1], L()), pass: rec[o.contrast + 3 * k + 2] })).filter((x) => x.pass !== 255);
    const hit = all.filter((x) => x.pass === 1 || x.pass === 2).sort((a, b) => Math.abs(b.d) - Math.abs(a.d));
    if (!hit.length) return null;
    const t = hit[0];
    return [ID, 'DNA methylation', `Promoter ${t.d > 0 ? 'more' : 'less'} methylated in ${t.c.short}`, `${signed(t.d)} in beta against ${t.c.control}, FDR ${fdrText(t.code, t.q)}; ${hit.length} of ${all.length} tested contrasts count (${ruleText()})`, PIC.fall(all.map((x) => ({ v: x.d, on: x.pass === 1 || x.pass === 2 })), `Change of the promoter in each of ${all.length} contrasts`)];
  }

  async function disease(name) {
    const I = await info(), D = I.disease[name];
    if (!D) return null;
    const cons = D.contrasts.map((id) => I.contrasts.find((c) => c.id === id)), T = cons.length ? await tops() : null, n = L().numbers;
    if (cons.length && !cons.some((c) => c.id === st.methylation_con)) st.methylation_con = cons[0].id;
    const cc = cons.find((c) => c.id === st.methylation_con), top = cc ? T.contrasts[cc.id] : null;
    const chips = (list) => (list.length ? h('div', { class: 'chips' }, list.map(([gi, d]) => geneLink(gi, `${G.symbol[gi]} ${signed(d)}`))) : h('p', { class: 'empty' }, 'None by the rule.'));
    const tested = new Set(I.contrasts.map((c) => c.case_group));
    const blockOf = (i) => I.blocks.find((b) => b.cases.includes(i)), ctlOf = (i) => { const b = blockOf(i), any = I.blocks.find((x) => x.series === b.series && x.controls.length); return any ? cap(any.control.split(';')[0]) : 'No control group'; };
    const total = D.groups.reduce((a, i) => a + I.groups[i].n, 0), reasons = Object.entries(D.no_test);
    const body = [];
    if (cc) body.push(
      h('div', { class: 'controls' }, select('Contrast', cons.map((c) => [c.id, `${c.case} against ${c.control} (${c.n_case} vs ${c.n_control}; ${c.up} higher, ${c.down} lower)`]), st.methylation_con, (v) => { st.methylation_con = +v; render(); }, 'methylation-contrast')),
      h('div', { class: 'grid2' }, h('div', {}, h('h3', {}, 'Promoter more methylated in patients'), chips(top.up)), h('div', {}, h('h3', {}, 'Promoter less methylated in patients'), chips(top.down))),
      h('p', { class: 'note' }, `${fmt(cc.tested)} promoters tested in series ${cc.series}: one value per person, Welch t-test, Benjamini-Hochberg. A promoter counts at ${ruleText()}: ${fmt(cc.up)} higher and ${fmt(cc.down)} lower in patients (${fmt(cc.fdr05)} at FDR 5% alone). ` +
        `Listed: at most the ${L().rule.top} with the strongest statistic in each direction, with the difference in beta. Left out: ${plural(cc.sex_out, 'gene')} of the X or Y chromosome that ${cc.sex_out === 1 ? 'passes' : 'pass'} the rule, because such promoters follow the share of women (${pct(cc.fem_case)} of these patients and ${pct(cc.fem_control)} of these controls carry the female pattern). ` +
        `Controls: ${cc.control}. ${cap(cc.note)}. More methylation at a promoter is not less expression of the gene: across the cell classes of the atlas the two are only weakly related (median correlation ${signed(n.rho_atlas, 3)}).`));
    body.push(h('h3', {}, cc ? 'All groups of this disease in the layer' : 'Groups of this disease in the layer'),
      table([{ name: 'Group', get: (i) => I.groups[i].name }, { name: 'Samples', num: 1, get: (i) => fmt(I.groups[i].n) }, { name: 'Series', get: (i) => (/^GSE\d+$/.test(I.groups[i].series) ? geoLink(I.groups[i].series) : I.groups[i].series) },
        { name: 'Material', get: (i) => `${I.groups[i].tissue}; ${I.groups[i].platform} array` }, { name: 'Controls of the series', get: (i) => ctlOf(i) }, { name: 'Tested', get: (i) => h('span', { class: tested.has(i) ? 'yes' : 'no' }, tested.has(i) ? 'yes' : 'no') }], D.groups),
      h('p', { class: 'note' }, `Joined to the single-cell condition ${name} by the name of the disease, not by patient: these are other people. Every gene page shows its promoter in these groups. ` +
        (reasons.length ? 'No list of genes for ' + reasons.map(([sr, why]) => `${sr} (${why})`).join('; ') + ': a difference there could not be told from the cell mixture or the batch.' : '')));
    return card('DNA methylation', `promoters on Illumina arrays: ${fmt(total)} samples of ${plural(D.groups.length, 'group')} with this disease`, ...body);
  }

  const overview = () => { const n = L().numbers;
    return ['Methylation', 'DNA methylation', `Promoter methylation of ${fmt(n.genes_with_value)} genes on Illumina arrays: ${n.healthy_groups} sorted populations of healthy donors and ${n.patient_groups} groups of patients (${fmt(n.patients)} samples of leukemia, lymphoma, MDS and MPN), with the single CpGs around each gene start.`, '#gene']; };

  (window.BDCA_LAYERS ||= []).push({ id: ID, title: 'DNA methylation', after: 'chrom', gene, glance, disease, overview });
})();
