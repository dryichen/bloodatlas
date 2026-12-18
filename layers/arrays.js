/* Layer `arrays`: bulk cohorts (microarray and RNA-seq series of GEO) in which patients and controls were measured together.
   Data: data/x/arrays (scripts/layers/arrays_export.py). Every comparison is a disease group against the controls of its own series;
   levels of different series are never put on one scale. Pages: a card on the gene page, a card on the disease page, #cohorts. */
(() => {
  const ID = 'arrays';
  const idx = () => json(M.layers[ID].index), lst = () => json(M.layers[ID].lists);
  const MARK = { ctl: '†', sex: '‡', approx: '≈', frac: '§' };
  const col = { up: () => divCol(0.85), down: () => divCol(-0.85), none: 'var(--other)' };
  const page = (d) => '#cohorts-' + d.slug;
  const stack = (...kids) => h('div', { style: 'display:flex;flex-direction:column;gap:12px;min-width:0' }, ...kids);

  /* one gene's bytes for one contrast: quartiles of both groups on the scale of the series, fold change, FDR */
  function read(r, X, c) {
    const o = X.offset + 2 * c.id, b = r[o], k = r[o + 1];
    const grp = (i) => [0, 1, 2].map((j) => dq(r[3 * i + j], X.groups[i].lo, X.groups[i].hi));
    const lfc = dq(b, -X.lfc_max, X.lfc_hi), q = qOf(k, X);
    /* a fold change beyond lfc_max is stored at the limit; the smallest FDR the byte can hold is 10^-(254 q_step) */
    const ft = !isFinite(lfc) ? '–' : b === 0 || b === 253 ? `${lfc > 0 ? '+' : '-'}${X.lfc_max} or beyond` : signed(lfc);
    const qt = k === 254 ? '< ' + Math.pow(10, -254 * X.q_step).toExponential(0) : fp(q);
    return { c, lfc, ft, q, qt, sig: k >= X.sig && k < 255, tested: k !== 255, pat: grp(c.cg), ctl: grp(c.kg) };
  }
  /* FDR of the lists: the source holds single precision, so a value below about 1e-45 arrives as 0 */
  const fq = (q) => (q === 0 ? '< 1e-44' : fp(q));
  const levels = (v) => (isFinite(v[1]) ? `${f2(v[1])} (${f2(v[0])} to ${f2(v[2])})` : '–');
  function why(X, c) {
    const acc = X.series[c.s].acc;
    if (acc === 'GSE13159') return 'fold change approximate: this series was deposited as rank-like values between 0 and 1, re-expressed here on a log2 scale (FDR does not depend on that)';
    if (acc === 'GSE5550') return 'the deposit is a generalized logarithm whose base is not stated: the difference may be in natural-log units (1.44 times smaller than log2)';
    return 'fold change not on a plain log2 scale: ' + c.unit;
  }
  /* what a reader must know before trusting a contrast: [mark, sentence] */
  function flags(X, c) {
    const out = [];
    if (!c.healthy) out.push([MARK.ctl, 'the comparison group is not called healthy: ' + c.controls]);
    if (c.sex === 'differs') out.push([MARK.sex, `the arms differ in sex (women: ${pct(c.fem_case)} of patients, ${pct(c.fem_ctl)} of controls), so sex-linked genes differ too`]);
    if (c.approx) out.push([MARK.approx, why(X, c)]);
    if (c.matched !== 'yes') out.push([MARK.frac, 'the arms are not the same cell fraction: ' + c.matched.replace(/^(no|partly): /, '')]);
    return out;
  }
  /* the same cautions in a few words, for a table cell; the controls are described once per control group, under the table */
  function cautions(c) {
    const out = [];
    if (!c.healthy) out.push(`${MARK.ctl} controls not called healthy`);
    if (c.sex === 'differs') out.push(`${MARK.sex} sex differs: women ${pct(c.fem_case)} of patients, ${pct(c.fem_ctl)} of controls`);
    else if (c.sex === 'unknown') out.push('sex of the samples not known');
    if (c.approx) out.push(`${MARK.approx} fold change approximate`);
    if (c.matched !== 'yes') out.push(`${MARK.frac} not the same cell fraction`);
    return out;
  }
  const wide = (px, ...kids) => h('div', { style: `min-width:${px}px` }, ...kids);
  const care = (c) => { const t = cautions(c); return t.length ? wide(150, t.join('; ')) : '–'; };
  const LIST = 'margin:0;padding-left:18px;display:flex;flex-direction:column;gap:4px';
  /* who the controls of the given contrasts are: one line per control group */
  function controlsList(X, ids) {
    const seen = new Map();
    for (const i of ids) {
      const c = X.contrasts[i];
      if (!seen.has(c.kg)) seen.set(c.kg, { c, frac: new Set() });
      if (c.matched !== 'yes') seen.get(c.kg).frac.add(c.matched.replace(/^(no|partly): /, ''));
    }
    return h('ul', { class: 'note keep', style: LIST }, [...seen.values()].map(({ c, frac }) => h('li', {}, `${X.series[c.s].acc}, ${c.nk} controls: ${c.controls}.`,
      c.healthy ? null : [' ', h('span', { class: 'pill' }, MARK.ctl + ' not called healthy')], frac.size ? ` ${MARK.frac} Not the same cell fraction as the patients: ${[...frac].join('; ')}.` : null)));
  }
  /* one sentence per series whose fold changes are not on a plain log2 scale */
  const approxNote = (X, ids) => [...new Set(ids.map((i) => X.contrasts[i]).filter((c) => c.approx).map((c) => `${MARK.approx} ${X.series[c.s].acc}: ${why(X, c)}.`))].join(' ');
  /* per series of a disease: higher or lower when at least one of its contrasts passes FDR 5% and all that pass agree (the rule of the lists) */
  function calls(d, R) {
    let up = 0, down = 0, n = 0, mixed = 0;
    for (const s of d.series) {
      const cs = d.contrasts.map((id) => R[id]).filter((x) => x.c.s === s && x.tested);
      if (!cs.length) continue;
      n++;
      const u = cs.some((x) => x.sig && x.lfc > 0), dn = cs.some((x) => x.sig && x.lfc < 0);
      if (u && dn) mixed++; else if (u) up++; else if (dn) down++;
    }
    return { up, down, n, mixed, rep: up >= 2 && !down ? 1 : down >= 2 && !up ? -1 : 0 };
  }
  function verdict(k) {
    if (!k.n) return h('span', { class: 'pill' }, 'not measured');
    if (k.rep > 0) return h('span', { class: 'pill up' }, `higher in ${k.up} of ${k.n} series`);
    if (k.rep < 0) return h('span', { class: 'pill down' }, `lower in ${k.down} of ${k.n} series`);
    if (k.up && k.down) return h('span', { class: 'pill' }, 'direction differs between series');
    if (k.up + k.down === 1) return h('span', { class: 'pill' }, k.n === 1 ? `${k.up ? 'higher' : 'lower'}; one series only` : `${k.up ? 'higher' : 'lower'} in 1 of ${k.n} series`);
    if (k.mixed) return h('span', { class: 'pill' }, 'direction differs between groups of one series');
    return h('span', { class: 'pill' }, k.n === 1 ? 'no difference; one series only' : `no difference in ${k.n} series`);
  }

  /* ---------------------------------------------------------------- gene page */
  function geneBody(gi, X, R, redraw) {
    const meas = R.filter((x) => x.tested), sig = meas.filter((x) => x.sig);
    const kinds = X.kinds.filter((k) => meas.some((x) => X.diseases[x.c.d].kind === k));
    let mode = st.arraysShow || 'sig';
    if (mode !== 'sig' && mode !== 'all' && !kinds.includes(mode)) mode = 'sig';
    const show = meas.filter((x) => (mode === 'sig' ? x.sig : mode === 'all' ? true : X.diseases[x.c.d].kind === mode));
    const pick = select('Show', [['sig', `Contrasts that pass FDR 5% (${sig.length})`], ['all', `All contrasts in which the gene is measured (${meas.length})`], { group: 'One kind of disease', options: kinds.map((k) => [k, k]) }],
      mode, (v) => { st.arraysShow = v; redraw(); }, 'arrays-show');
    const nd = new Set(sig.map((x) => x.c.d)).size, reps = X.diseases.map((d) => calls(d, R)).filter((k) => k.rep).length;
    const lead = h('p', {}, `${G.symbol[gi]} differs between patients and the controls of the same series in ${sig.length} of ${count(meas.length, 'contrast')} (${sig.filter((x) => x.lfc > 0).length} higher, ${sig.filter((x) => x.lfc < 0).length} lower in patients; FDR below 5%), `
      + `in ${nd} of ${count(new Set(meas.map((x) => x.c.d)).size, 'disease')}. In ${reps} disease${reps === 1 ? '' : 's'} two or more series agree in direction, by FDR 5% alone: a change of any size counts here, while a replicated finding also needs a twofold change.`);
    if (!show.length) return [lead, h('div', { class: 'controls' }, pick), h('p', { class: 'empty' }, 'No contrast passes FDR 5% for this gene. Choose "All contrasts" to see the fold changes that were measured.')];
    const rows = [], used = new Set(), trows = [];
    const narrow = matchMedia('(max-width: 820px)').matches;       /* where the labels wrap: the long text moves under the label */
    for (const [di, d] of X.diseases.entries()) {
      const xs = show.filter((x) => x.c.d === di);
      if (!xs.length) continue;
      rows.push({ group: [h('a', { href: page(d), style: 'color:inherit' }, d.name), ' ', verdict(calls(d, R))] });
      for (const x of xs) {
        const c = x.c, S = X.series[c.s], fl = flags(X, c);
        fl.forEach((f) => used.add(f[0]));
        const mk = fl.length ? ' ' + fl.map((f) => f[0]).join('') : '';
        rows.push({ label: `${S.acc} · ${c.name}`, sub: narrow ? `${c.tissue} · FDR ${x.qt} · ${c.nc} v ${c.nk}` : c.tissue, value: x.lfc, kind: 'bar', color: x.sig ? (x.lfc > 0 ? col.up() : col.down()) : col.none,
          text: narrow ? x.ft + mk : `${x.ft}  FDR ${x.qt}  ${c.nc} v ${c.nk}${mk}`,
          tip: [`log2 fold change ${x.ft}, FDR ${x.qt}`, [`${d.name}: ${c.name} (${S.acc}, ${S.platform}), ${c.tissue}`, `patients: median ${levels(x.pat)}, n=${c.nc}`, `controls: median ${levels(x.ctl)}, n=${c.nk}`,
            `controls: ${c.controls}`, 'levels on the scale of this series only; in brackets the quartiles', ...fl.map((f) => f[0] + ' ' + f[1])]] });
        trows.push([d, x]);
      }
    }
    const A = Math.max(2, Math.ceil(Math.max(...show.map((x) => Math.abs(x.lfc)))));
    const sexes = show.filter((x) => x.c.sex === 'differs').map((x) => `${X.series[x.c.s].acc} ${x.c.name}: ${pct(x.c.fem_case)} of patients, ${pct(x.c.fem_ctl)} of controls`);
    const marks = [[MARK.ctl, 'the comparison group is not healthy donors, or is not described as healthy'], [MARK.sex, 'the two arms differ in the share of women'],
      [MARK.approx, 'fold change approximate (GSE13159 was deposited as rank-like values; GSE5550 does not state the base of its logarithm)'], [MARK.frac, 'the arms are not the same cell fraction']].filter((m) => used.has(m[0]));
    const tb = table([{ name: 'Disease', get: ([d]) => h('a', { href: page(d) }, d.name) }, { name: 'Series', get: ([, x]) => X.series[x.c.s].acc },
      { name: ['Patient group; ', h('br'), 'tissue or cell fraction'], get: ([, x]) => wide(170, `${x.c.name}; ${x.c.tissue}`) },
      { name: 'Patients', num: 1, get: ([, x]) => x.c.nc }, { name: 'Level in patients', num: 1, get: ([, x]) => levels(x.pat) },
      { name: 'Controls', num: 1, get: ([, x]) => x.c.nk }, { name: 'Level in controls', num: 1, get: ([, x]) => levels(x.ctl) },
      { name: ['log2 fold ', h('br'), 'change'], num: 1, get: ([, x]) => x.ft + (x.c.approx ? ' ' + MARK.approx : '') }, { name: 'FDR', num: 1, get: ([, x]) => h('span', { class: x.sig ? 'yes' : 'no' }, x.qt) },
      { name: ['Read ', h('br'), 'with care'], get: ([, x]) => flags(X, x.c).map((f) => f[0]).join(' ') || '–' }], trows);
    return [lead, h('div', { class: 'controls' }, pick),
      legend([['sq', col.up(), 'higher in patients, FDR below 5%'], ['sq', col.down(), 'lower in patients, FDR below 5%'], ['sq', col.none, 'FDR 5% not passed']]),
      rowsChart(rows, { min: -A, max: A, zero: true, unit: 'log2 fold change · FDR · patients v controls', table: false }),
      marks.length ? h('p', { class: 'note keep' }, marks.map((m) => `${m[0]} ${m[1]}`).join('.  ') + '.') : null,
      items(topic('The numbers behind the bars', tb),
        topic('Who the controls are', controlsList(X, show.map((x) => x.c.id)), sexes.length ? h('p', {}, `Share of women, where the arms differ: ${sexes.join('; ')}.`) : null)),
      h('p', { class: 'note' }, 'Each row is one patient group against the controls measured in the same series (same platform, tissue and laboratory). Level: median of the group, in brackets its lower and upper quartile, on the scale of that series; levels cannot be compared between series. '
        + 'The fold change is the difference of the two means on the log2 scale, tested with Welch t and corrected over genes (FDR). A disease counts as repeating when the gene passes FDR 5%, whatever the size of the change, in at least two of its series in one direction and in none in the other. '
        + 'Nothing is adjusted for age, sex, treatment or the mix of cells in the sample. Source: series of the Gene Expression Omnibus; ', h('a', { href: '#cohorts' }, 'all diseases and series of this layer'), '.')];
  }
  async function gene(gi) {
    const [X, r] = await Promise.all([idx(), layerRec(ID, gi)]);
    if (!r) return null;
    const R = X.contrasts.map((c) => read(r, X, c));
    const title = 'Bulk cohorts: patients against the controls of the same series';
    if (!R.some((x) => x.tested)) return card(title, null, h('p', { class: 'empty' }, 'Not measured in these series: the arrays have no probe assigned to this gene alone and the RNA-seq tables do not hold it.'));
    const body = stack();
    const draw = () => { const y = scrollY; body.replaceChildren(...geneBody(gi, X, R, draw).filter(Boolean)); scrollTo(0, y); };
    draw();
    return card(title, `${X.numbers.contrasts} contrasts in ${X.numbers.series} microarray and RNA-seq series, ${X.numbers.diseases} diseases`, body);
  }
  async function glance(gi) {
    const [X, r] = await Promise.all([idx(), layerRec(ID, gi)]);
    if (!r) return null;
    const R = X.contrasts.map((c) => read(r, X, c)), meas = R.filter((x) => x.tested), sig = meas.filter((x) => x.sig);
    if (!meas.length) return null;
    if (!sig.length) return [ID, 'Bulk cohorts', `No difference in ${meas.length} contrasts`, 'patients against the controls of the same series; none passes FDR 5%'];
    const rep = X.diseases.filter((d) => calls(d, R).rep), best = sig.reduce((a, b) => (Math.abs(b.lfc) > Math.abs(a.lfc) ? b : a));
    return [ID, 'Bulk cohorts', `${sig.filter((x) => x.lfc > 0).length} up, ${sig.filter((x) => x.lfc < 0).length} down`,
      `of ${meas.length} contrasts at FDR 5%, any size; ` + (rep.length ? `two or more series agree in ${rep.slice(0, 3).map((d) => d.name).join(', ')}${rep.length > 3 ? ` and ${rep.length - 3} more` : ''}` : 'no disease with two series in agreement') + `; largest: ${X.diseases[best.c.d].name} ${best.ft} log2 (${X.series[best.c.s].acc})`, PIC.fall(meas.map((x) => ({ v: x.lfc, on: x.sig })), `Change in each of ${meas.length} contrasts, from most raised to most lowered; in color what passes`)];
  }

  /* ---------------------------------------------------------------- tables of series and contrasts */
  const geo = (S) => h('a', { href: S.url, rel: 'noopener' }, S.acc);
  const paper = (S) => (S.doi ? h('a', { href: 'https://doi.org/' + S.doi, rel: 'noopener', title: S.pub }, `${S.author} ${S.year}`) : 'no publication on record');
  function contrastTable(X, ids, withPaper) {
    const cols = [{ name: 'Series', get: (c) => geo(X.series[c.s]) }, { name: 'Platform', get: (c) => X.series[c.s].platform }, { name: 'Tissue or cell fraction', get: (c) => c.tissue }, { name: 'Patient group', get: (c) => c.name },
      { name: 'Patients', num: 1, get: (c) => fmt(c.nc) }, { name: 'Controls', num: 1, get: (c) => fmt(c.nk) },
      { name: 'Genes tested', num: 1, get: (c) => fmt(c.tested) }, { name: 'Higher, FDR 5%', num: 1, get: (c) => fmt(c.up) }, { name: 'Lower, FDR 5%', num: 1, get: (c) => fmt(c.down) },
      { name: 'Read with care', get: (c) => care(c) }];
    if (withPaper) cols.push({ name: 'Publication', get: (c) => paper(X.series[c.s]) });
    return [table(cols, ids.map((i) => X.contrasts[i])), h('h3', {}, 'Who the controls are'), controlsList(X, ids)];
  }

  /* ---------------------------------------------------------------- disease page of the single-cell layer */
  async function diseaseGlance(name) {
    const X = await idx(), d = X.diseases.find((x) => x.name === name);
    if (!d) return null;
    const best = d.contrasts.map((i) => X.contrasts[i]).reduce((a, b) => (b.up + b.down > a.up + a.down ? b : a));
    return ['The same disease in bulk cohorts with controls', 'Bulk cohorts', `${d.series.length} series, ${fmt(d.patients)} patients`,
      `against ${fmt(d.controls)} controls of the same series; ` + (best.up + best.down ? `most genes in ${X.series[best.s].acc}: ${fmt(best.up)} higher, ${fmt(best.down)} lower at FDR 5%` : 'no gene passes FDR 5%'), PIC.split([[d.patients, 'var(--case)'], [d.controls, 'var(--other)']], d.patients + d.controls, `${fmt(d.patients)} patients, ${fmt(d.controls)} controls`)];
  }
  async function disease(name) {
    const X = await idx();
    const d = X.diseases.find((x) => x.name === name);
    if (!d) return null;
    return card('The same disease in bulk cohorts with controls', `${d.series.length} series, ${fmt(d.patients)} patients and ${fmt(d.controls)} controls; joined by the name of the condition, not by patient`,
      contrastTable(X, d.contrasts, false),
      h('p', { class: 'note' }, 'Each row is one patient group against the controls measured in the same microarray or RNA-seq series: whole tissue or one sorted fraction, not single cells. '
        + 'A difference can come from the mix of cells in the sample as well as from a change inside a cell type; the single-cell cards above tell the two apart. ' + approxNote(X, d.contrasts)),
      h('p', {}, h('a', { href: page(d) }, `Genes that differ in ${d.name} in these cohorts, and which of them repeat between series`)));
  }

  /* ---------------------------------------------------------------- #cohorts and #cohorts-<disease> */
  function listCard(X, T, d) {
    const rep = d.series.length >= 2 ? T.disease[d.slug] : null;
    const opts = [];
    if (rep) opts.push(['rep', `Repeated: at least two of the ${d.series.length} series agree (${fmt(rep.n_up + rep.n_down)} genes)`]);
    d.contrasts.forEach((id) => { const c = X.contrasts[id]; opts.push([String(id), `${X.series[c.s].acc} · ${c.name}, ${c.tissue} (${c.nc} v ${c.nk}; ${count(c.sig, 'gene')})`]); });
    st.arraysPick ||= {};
    let cur = st.arraysPick[d.slug];
    if (!opts.some((o) => o[0] === cur)) cur = rep && rep.n_up + rep.n_down ? 'rep' : String([...d.contrasts].sort((a, b) => X.contrasts[b].sig - X.contrasts[a].sig)[0]);
    const pick = select('Genes of', opts, cur, (v) => { st.arraysPick[d.slug] = v; render(); }, 'arrays-pick');
    let body;
    if (cur === 'rep') {
      const cols = (dir) => [{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Series agreeing', num: 1, get: (r) => `${r[1]} of ${d.series.length}` },
        ...d.series.map((s, j) => ({ name: X.series[s].acc, num: 1, get: (r) => h('span', { class: r[3][j] === dir ? 'yes' : 'no' }, r[2][j] === null ? 'not measured' : signed(r[2][j]) + (X.series[s].approx ? ' ' + MARK.approx : '')) }))];
      body = [h('div', { class: 'grid2' },
        h('div', {}, h('h3', {}, `Higher in patients in two or more series: ${count(rep.n_up, 'gene')}`), table(cols(1), rep.up, { empty: 'No gene passes FDR 5% as higher in two series.' })),
        h('div', {}, h('h3', {}, `Lower in patients in two or more series: ${count(rep.n_down, 'gene')}`), table(cols(-1), rep.down, { empty: 'No gene passes FDR 5% as lower in two series.' }))),
      h('p', { class: 'note' }, `A gene is listed when it passes FDR 5%, whatever the size of the change, in at least two of the ${d.series.length} series in the same direction and in no series in the other direction; a series with several patient groups counts once, by the groups that pass. `
        + `Up to ${T.top} genes per direction are named, those with the most series agreeing first, then by the evidence (Welch t) in the series where it is weakest. The number under a series is the log2 fold change of its strongest contrast, in bold where that series passes. `
        + `Left out: ${rep.sex_out_up + rep.sex_out_down} sex-linked genes (Y chromosome, XIST, TSIX). ${fmt(rep.mixed)} genes pass in two series in opposite directions and are not listed. `
        + 'The series differ in tissue, cell fraction and controls (see the table above): a gene that repeats does so in spite of that, and a gene that does not may still be real in one fraction.'
        + (d.series.some((s) => X.series[s].approx) ? ` ${MARK.approx} approximate fold change (explained under the table above).` : ''))];
    } else {
      const c = X.contrasts[+cur], t = T.contrast[cur], S = X.series[c.s], fl = flags(X, c);
      const cols = [{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'log2 fold change', num: 1, get: (r) => signed(r[1]) + (c.approx ? ' ' + MARK.approx : '') }, { name: 'FDR', num: 1, get: (r) => fq(r[2]) }];
      body = [h('div', { class: 'grid2' },
        h('div', {}, h('h3', {}, `Higher in patients: ${count(t.n_up, 'gene')}`), table(cols, t.up, { empty: 'No gene passes FDR 5% as higher in patients.' })),
        h('div', {}, h('h3', {}, `Lower in patients: ${count(t.n_down, 'gene')}`), table(cols, t.down, { empty: 'No gene passes FDR 5% as lower in patients.' }))),
      h('p', { class: 'note' }, `${c.name} (${c.nc} patients) against ${c.nk} controls of ${S.acc}, ${c.tissue}; controls: ${c.controls}. ${fmt(c.sig)} of ${fmt(c.tested)} genes tested pass FDR 5% (Welch t on the log2 scale, corrected over genes); `
        + `up to ${T.top} per direction are named, the largest fold change first; an FDR too small for the stored precision is given as below 1e-44. Left out: ${t.sex_out} sex-linked genes (Y chromosome, XIST, TSIX) that pass. `
        + (fl.length ? 'Read with care: ' + fl.map((f) => f[1]).join('; ') + '. ' : '') + (c.sex === 'unknown' ? 'The sex of the samples is not known. ' : '')
        + (c.sig === 0 ? 'With no gene passing, this cohort shows no difference that survives correction; it does not show that there is none.' : ''))];
    }
    return card(`Genes that differ in ${d.name}`, 'only genes that pass FDR 5% are named', h('div', { class: 'controls' }, pick), ...body);
  }
  async function diseasePage(X, d) {
    const T = await lst();
    const acc = d.series.map((s) => X.series[s]);
    return [
      h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, `Bulk cohorts with controls · ${d.kind}`), h('h1', {}, d.name),
        h('p', { class: 'lede' }, `${d.series.length} series in which patients and controls were measured together: ${fmt(d.patients)} patients, ${fmt(d.controls)} controls, ${d.contrasts.length} contrast${d.contrasts.length > 1 ? 's' : ''}. `,
          d.sc ? ['This condition also has single-cell studies in the atlas: ', h('a', { href: '#disease-' + slug(d.name) }, 'its single-cell page'), '.'] : 'The atlas has no single-cell study of this condition: these cohorts are what it holds on it.')),
      h('p', {}, h('a', { href: '#cohorts' }, 'All diseases of this layer')),
      card('Series and contrasts', 'each patient group against the controls of its own series', contrastTable(X, d.contrasts, true),
        h('h3', {}, 'How each series was read'),
        h('ul', { class: 'note', style: LIST },
          acc.map((S) => h('li', {}, `${S.acc}, ${S.samples} samples used, ${fmt(S.genes)} genes measured: ${S.scale}${S.normalized ? '; ' + S.normalized : ''}.${S.note ? ' ' + cap(S.note) + '.' : ''}`))),
        h('p', { class: 'note' }, (approxNote(X, d.contrasts) ? approxNote(X, d.contrasts) + ' ' : '') + 'Titles of the publications and their DOIs are taken from PubMed.')),
      listCard(X, T, d),
    ];
  }
  async function cohorts(arg) {
    const X = await idx();
    const d = arg ? X.diseases.find((x) => x.slug === arg) || X.diseases.find((x) => x.slug.toLowerCase() === arg.toLowerCase()) : null;
    if (d) return diseasePage(X, d);
    const n = X.numbers;
    const row = (x) => { const ss = x.series.map((s) => X.series[s]); return { x, ss }; };
    const byKind = X.kinds.map((k) => [k, X.diseases.filter((x) => x.kind === k).map(row)]).filter(([, r]) => r.length);
    return [
      h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Microarray and RNA-seq series with their own controls'), h('h1', {}, 'Bulk cohorts with controls'),
        h('p', { class: 'lede' }, 'Blood and immune diseases, each compared with controls measured in the same series of the Gene Expression Omnibus. Select a disease for its series and the genes that differ.')),
      h('div', { class: 'tiles' }, tile(String(n.diseases), 'diseases', `${n.diseases_new} without a single-cell study here`), tile(String(n.series), 'series', `${n.microarray} microarray, ${n.rna_seq} RNA-seq`),
        tile(fmt(n.patients), 'patients', `${fmt(n.controls)} controls of the same series`), tile(String(n.contrasts), 'contrasts', 'patient group against own controls'),
        tile(`${n.checks_passed} of ${n.checks}`, 'known facts found', `${n.checks_failed} not found, ${n.checks_not_measured} not measured`)),
      ...byKind.map(([k, rows]) => card(k, `${rows.length} disease${rows.length > 1 ? 's' : ''}`,
        table([{ name: 'Disease', get: (r) => h('a', { href: page(r.x) }, r.x.name) }, { name: 'Series', get: (r) => r.ss.map((S) => S.acc).join(', ') }, { name: 'Platform', get: (r) => [...new Set(r.ss.map((S) => S.platform))].join(', ') },
          { name: 'Tissue or cell fraction', get: (r) => [...new Set(r.ss.map((S) => S.tissue))].join('; ') }, { name: 'Patients', num: 1, get: (r) => fmt(r.x.patients) }, { name: 'Controls', num: 1, get: (r) => fmt(r.x.controls) },
          { name: 'Contrasts', num: 1, get: (r) => r.x.contrasts.length }, { name: 'Single-cell studies here', get: (r) => (r.x.sc ? h('a', { href: '#disease-' + slug(r.x.name) }, 'yes') : h('span', { class: 'no' }, 'none')) }], rows))),
      card('How to read these cohorts', null,
        h('p', {}, 'A cohort here is one series in which a laboratory measured patients and controls on the same platform, from the same tissue or sorted cell fraction. A contrast is one patient group against the controls of its own series; no sample is compared across series.'),
        h('ul', { class: 'note', style: LIST }, M.layers[ID].limits.map((t) => h('li', {}, t))),
        h('p', { class: 'note' }, `Known facts looked for before any contrast was computed: ${n.checks_passed} of ${n.checks} found, ${n.checks_failed} not found, ${n.checks_not_measured} not measured; each is listed on the `, h('a', { href: '#benchmark' }, 'Benchmark page'), '. Sources and terms of use are on the ', h('a', { href: '#studies' }, 'Data page'), '.')),
      card('Series looked at and left out', 'a disease is in this layer only with five or more patients and five or more controls in one series, same tissue or cell fraction',
        table([{ name: 'Series', get: (r) => r.accession }, { name: 'What it holds', get: (r) => r.what }, { name: 'Why it is not used', get: (r) => r.why }], X.rejected)),
    ];
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Bulk cohorts with controls', after: 'bulk', gene, glance, disease, diseaseGlance, pages: { cohorts },
    overview: () => { const n = M.layers[ID].numbers, ex = ['Polycythemia vera', 'Acute promyelocytic leukemia', 'Juvenile myelomonocytic leukemia', 'Adult T-cell leukemia/lymphoma', 'Burkitt lymphoma'].filter((x) => M.layers[ID].new.includes(x));
      return ['Cohorts', 'Bulk cohorts with controls', `Patients against the controls of the same series in ${n.series} microarray and RNA-seq series (${fmt(n.patients)} patients, ${fmt(n.controls)} controls): ${n.diseases} diseases, ${n.diseases_new} of them without a single-cell study here`
        + (ex.length ? `, among them ${ex.slice(0, 4).join(', ')}.` : '.'), '#cohorts']; },
  });
  /* A page opened directly at #cohorts: the first render chooses its view before the layers are loaded and falls back to the overview.
     Draw again once the layers are in place (nothing happens when the page is already the right one). */
  if (/^#cohorts(-|$)/.test(location.hash)) {
    const again = () => { if (!PLUG.length) return setTimeout(again, 25); if (/^#cohorts(-|$)/.test(location.hash) && !lastKey.startsWith('cohorts|')) render(); };
    setTimeout(again, 0);
  }
})();
