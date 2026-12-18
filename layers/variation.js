/* Layer variation: expression against age and sex in healthy donors, per blood cell class.
   Written by scripts/layers/variation_export.py (its header gives the byte layout and the rule). Per class and term a gene record holds
   the estimate (two bytes), the FDR code, and the cohorts that can test the gene with the number of them that agree in direction.
   A result PASSES at FDR 5% when the class has two or more cohorts large enough to stand alone, every one of them that can test the
   gene has the sign of the pooled estimate, and at least two can test it. Classes resting on one cohort never pass: they are marked. */
(() => {
  const ID = 'variation';
  const L = () => M.layers[ID];
  const TERMS = { age: { o: 0, top: 'age_max', unit: 'log2 per decade' }, sex: { o: 4, top: 'sex_max', unit: 'log2 women / men' } };

  /* one entry per class: { g (class description), age: {...}, sex: {...} } */
  function read(rec) {
    const Lr = L();
    return Lr.groups.map((g, k) => {
      const r = { g };
      for (const [term, T] of Object.entries(TERMS)) {
        const o = k * Lr.bytes + T.o, v = rec[o] | (rec[o + 1] << 8), code = rec[o + 2], ac = rec[o + 3];
        const tested = ac !== 255, own = g[term].own, can = tested ? ac >> 3 : 0, agree = tested ? ac & 7 : 0;
        const sig = tested && code >= Lr.sig && code < 255;
        r[term] = { tested, own, can, agree, sig, est: v === 65535 ? NaN : (v / 65534) * 2 * Lr[T.top] - Lr[T.top], q: tested ? qOf(code, Lr) : NaN, floor: code === 254,
          pass: sig && own >= 2 && agree === can && can >= 2, lone: sig && own < 2 };
      }
      return r;
    });
  }
  const fq = (q) => (!isFinite(q) ? '–' : q >= 0.1 ? q.toFixed(2) : q >= 0.001 ? (q < 0.05 && q.toFixed(3) === '0.050' ? '0.049' : q.toFixed(3)) : q < 1e-300 ? '< 1e-300' : q.toExponential(1));
  const fdr = (x) => (!x.tested ? '–' : x.floor ? '< 1e-10' : fq(x.q));
  const verdict = (x) => (!x.tested ? 'not tested' : x.pass ? 'passes' : x.lone ? 'FDR 5%, one cohort' : x.sig ? (x.can < 2 ? 'FDR 5%, fewer than two cohorts can test it' : 'FDR 5%, cohorts disagree') : 'no');
  const nice = (v) => { const p = 10 ** Math.floor(Math.log10(v)); return Math.ceil(v / p - 1e-9) * p; };
  const faint = (c) => `color-mix(in srgb, ${c} 45%, var(--surface))`;
  const barCol = (x) => { const c = x.est > 0 ? 'var(--pos)' : 'var(--neg)'; return x.pass ? c : x.lone ? faint(c) : 'var(--other)'; };
  const classes = (rs, n = 3) => (rs.length <= n + 1 ? rs.map((r) => r.g.label).join(', ') : `${rs.length} classes (${rs.slice(0, n).map((r) => r.g.label).join(', ')} and ${rs.length - n} more)`);
  const pick = (rows, term, f) => rows.filter((r) => f(r[term])).sort((a, b) => Math.abs(b[term].est) - Math.abs(a[term].est));
  const linked = (gi) => (G.chrom[gi] === 'X' || G.chrom[gi] === 'Y' ? G.chrom[gi] : '');
  const plural = (n, one, many) => `${fmt(n)} ${n === 1 ? one : many || one + 's'}`;
  const rise = ([up, down]) => `${plural(up, 'gene rises', 'genes rise')} and ${fmt(down)} ${down === 1 ? 'falls' : 'fall'}`;
  const bullets = (items) => h('ul', { class: 'note', style: 'margin:0;padding-left:18px;display:flex;flex-direction:column;gap:4px' }, items.map((t) => h('li', {}, t)));

  function chart(rows, term) {
    const top = nice(Math.max(term === 'age' ? 0.1 : 0.25, ...rows.map((r) => Math.abs(r[term].est)).filter(isFinite)));
    const out = [];
    for (const l of M.lineages) {
      const rs = rows.filter((r) => r.g.lineage === l.name);
      if (!rs.length) continue;
      out.push({ group: l.name, color: linCol(l.name) });
      for (const r of rs) {
        const x = r[term], gt = r.g[term];
        out.push({ label: r.g.label, sub: x.own < 2 ? 'one cohort' : null, value: x.est, kind: 'bar', color: barCol(x), href: '#variation-' + slug(r.g.label),
          text: x.tested ? signed(x.est, 2) + (x.pass ? ' ✓' : '') : 'not tested',
          tip: [`${r.g.label}: ${x.tested ? signed(x.est, 3) + ' ' + TERMS[term].unit : 'not tested'}`, x.tested
            ? [`FDR ${fdr(x)}; ${verdict(x)}`, `same direction in ${x.agree} of ${x.can} cohorts that can test it alone`, `${fmt(gt.donors)} donors of ${plural(gt.cohorts, 'cohort')}` + (term === 'sex' ? ` (${fmt(gt.women)} women, ${fmt(gt.men)} men)` : `, ${gt.min} to ${gt.max} years`)]
            : ['below 1 count per million in more than nine tenths of the donors, or not measured in one of the cohorts']] });
      }
    }
    return rowsChart(out, { min: -top, max: top, zero: true, unit: TERMS[term].unit, table: false });
  }
  function numbers(rows, term) {
    return table([{ name: 'Cell class', get: (r) => h('a', { href: '#variation-' + slug(r.g.label) }, r.g.label) },
      { name: 'Donors', num: 1, get: (r) => fmt(r.g[term].donors) }, { name: 'Cohorts', num: 1, get: (r) => r.g[term].cohorts },
      { name: TERMS[term].unit, num: 1, get: (r) => (r[term].tested ? h('span', { class: 'pill ' + (r[term].pass ? (r[term].est > 0 ? 'up' : 'down') : '') }, signed(r[term].est, 3)) : '–') },
      { name: 'FDR', num: 1, get: (r) => fdr(r[term]) }, { name: 'Same direction', num: 1, get: (r) => (r[term].tested ? `${r[term].agree} of ${r[term].can}` : '–') },
      { name: 'Result', get: (r) => h('span', { class: r[term].pass ? 'yes' : 'no' }, verdict(r[term])) }], rows);
  }
  /* what a term says for this gene, in one sentence */
  function sentence(rows, term, gi) {
    const up = pick(rows, term, (x) => x.pass && x.est > 0), down = pick(rows, term, (x) => x.pass && x.est < 0), lone = pick(rows, term, (x) => x.lone), split = pick(rows, term, (x) => x.sig && !x.pass && !x.lone);
    const words = term === 'age' ? ['rises in', 'falls in', 'With age'] : ['higher in women in', 'higher in men in', 'Women against men'];
    const parts = [up.length ? `${words[0]} ${classes(up)}` : null, down.length ? `${words[1]} ${classes(down)}` : null].filter(Boolean);
    let t = parts.length ? `${words[2]}: ${parts.join('; ')}.` : `${words[2]}: no class passes.`;
    if (lone.length) t += ` FDR 5% in ${classes(lone)}, where one cohort stands alone and nothing can be confirmed.`;
    if (split.length) t += ` FDR 5% in ${classes(split)}, but the cohorts do not agree in direction.`;
    if (term === 'sex' && linked(gi) && (up.length || down.length || lone.length)) t += ` ${G.symbol[gi]} lies on chromosome ${linked(gi)}: a difference between the sexes is expected there and says nothing about the cell class.`;
    return { up, down, lone, split, text: t };
  }

  async function geneCard(gi) {
    const rec = await layerRec(ID, gi);
    if (!rec) return null;
    const rows = read(rec), Lr = L(), n = Lr.numbers;
    if (!rows.some((r) => r.age.tested || r.sex.tested)) return null;
    const A = sentence(rows, 'age', gi), S = sentence(rows, 'sex', gi);
    return card('Age and sex in healthy donors', `blood of ${fmt(n.donors)} healthy adults, ${n.age_low} to ${n.age_high} years, ${n.cohorts} cohorts`,
      h('p', { style: 'margin:0' }, A.text), h('p', { style: 'margin:0' }, S.text),
      h('div', { class: 'grid2' }, h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Per decade of age'), chart(rows, 'age')), h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Women against men'), chart(rows, 'sex'))),
      legend([['sq', 'var(--pos)', 'passes ✓: rises, or higher in women'], ['sq', 'var(--neg)', 'passes ✓: falls, or higher in men'], ['sq', faint('var(--pos)'), 'FDR 5% in a class resting on one cohort'], ['sq', 'var(--other)', 'does not pass']]),
      h('details', { class: 'tbl' }, h('summary', {}, 'FDR, donors and cohorts per class'),
        h('h3', { style: 'margin:10px 0 6px' }, 'Per decade of age'), numbers(rows, 'age'), h('h3', { style: 'margin:14px 0 6px' }, 'Women against men'), numbers(rows, 'sex')),
      h('p', { class: 'note' }, `A result passes when it reaches FDR 5% in the model of all cohorts and every cohort large enough to stand alone (30 donors of the class) that can test the gene points the same way, at least two of them. `
        + `The model holds the capture pool or the cohort, age, sex and the depth of each donor's sum. It compares people of different ages; it does not follow anyone over time, and a shift between subsets inside a class reads as a change of the class. `,
        h('a', { href: '#variation' }, 'All classes, ranked genes and the changing mix of blood cells')));
  }

  async function glance(gi) {
    const rec = await layerRec(ID, gi);
    if (!rec) return null;
    const rows = read(rec), A = sentence(rows, 'age', gi), S = sentence(rows, 'sex', gi);
    if (!A.up.length && !A.down.length && !S.up.length && !S.down.length) return null;
    const brief = (rs) => (rs.length === 1 ? rs[0].g.label : rs.length + ' classes');
    const one = (rs, term) => `${rs[0].g.label} ${signed(rs[0][term].est, 2)} (${rs[0][term].agree} of ${rs[0][term].can} cohorts)`;
    const head = [], sub = [];
    if (A.up.length && A.down.length) head.push(`Changes with age in ${A.up.length + A.down.length} classes`);
    else if (A.up.length) head.push(`Rises with age in ${brief(A.up)}`);
    else if (A.down.length) head.push(`Falls with age in ${brief(A.down)}`);
    if (S.up.length || S.down.length) { const w = S.up.length >= S.down.length; head.push(`${head.length ? 'higher' : 'Higher'} in ${w ? 'women' : 'men'} in ${brief(w ? S.up : S.down)}`); }
    const a = [...A.up, ...A.down].sort((x, y) => Math.abs(y.age.est) - Math.abs(x.age.est)), s = [...S.up, ...S.down].sort((x, y) => Math.abs(y.sex.est) - Math.abs(x.sex.est));
    if (a.length) sub.push(`log2 per decade: ${one(a, 'age')}`);
    if (s.length) sub.push(`log2 women over men: ${one(s, 'sex')}` + (linked(gi) ? `, expected on chromosome ${linked(gi)}` : ''));
    return [ID, 'Age and sex', head.join('; '), sub.join('; ') + '; healthy donors, FDR 5% and every cohort in the same direction'];
  }

  /* ------------------------------------------------------------------ the page #variation */
  const cohortsOf = (x) => `${x[3]} of ${x[4]}`;
  function geneTable(list, unit, one) {
    return table([{ name: 'Gene', get: (x) => h('a', { href: gh(x[0]) }, G.symbol[x[0]]) },
      { name: unit, num: 1, get: (x) => signed(x[1], 3), bar: (x) => x[1], color: (x) => (one ? 'var(--other)' : x[1] > 0 ? 'var(--pos)' : 'var(--neg)') },
      { name: 'FDR', num: 1, get: (x) => fq(x[2]) }, { name: 'Same direction', num: 1, get: (x) => cohortsOf(x) }], list, { empty: one ? 'No gene reaches FDR 5%.' : 'No gene passes.' });
  }
  const chipList = (list) => (list.length ? h('div', { class: 'chips' }, list.map((x) => geneLink(x[0], `${G.symbol[x[0]]} ${signed(x[1], 2)}`))) : h('p', { class: 'empty' }, 'None.'));
  const oneNote = (g, term) => h('p', { class: 'note' }, h('b', {}, 'One cohort. '), `${g.label} has ${g[term].own === 1 ? 'one cohort' : 'no cohort'} large enough to stand alone (30 donors of the class)` + (g[term].cohorts > g[term].own ? ` among the ${g[term].cohorts} in the model` : '')
    + '. The direction cannot be checked in a second cohort, so nothing passes here: the genes below reach FDR 5% and are waiting for a second cohort.');

  function compChart(rows, term, unit) {
    const top = nice(Math.max(0.1, ...rows.map((r) => Math.abs(r[term].est))));
    const out = [];
    for (const l of M.lineages) {
      const rs = rows.filter((r) => r.lineage === l.name);
      if (!rs.length) continue;
      out.push({ group: l.name, color: linCol(l.name) });
      for (const r of rs) { const x = r[term];
        out.push({ label: r.label, value: x.est, kind: 'bar', color: x.passed ? (x.est > 0 ? 'var(--pos)' : 'var(--neg)') : 'var(--other)', text: signed(x.est, 2) + (x.passed ? ' ✓' : ''),
          tip: [`${r.label}: ${signed(x.est, 3)} ${unit}`, [`FDR ${fq(x.fdr)}; same direction in ${x.agree} of ${r.cohorts} cohorts`, x.passed ? 'passes' : x.fdr < 0.05 ? 'FDR 5%, but the cohorts do not agree' : 'does not pass', `median share ${pct(r.share, r.share < 0.01 ? 2 : 1)} of blood mononuclear cells; ${fmt(r.donors)} donors`]] }); }
    }
    return rowsChart(out, { min: -top, max: top, zero: true, unit, table: false });
  }

  let drawn = false;
  async function page(arg) {
    drawn = true;
    const Lr = L(), n = Lr.numbers, P = await json(Lr.page);
    const total = (g) => g.age.n_pass[0] + g.age.n_pass[1];
    const named = bySlug(Lr.groups, arg, (x) => x.label);
    if (named && arg !== st.variationArg) { st.variationArg = arg; st.variationCls = named.label; }
    const g = Lr.groups.find((x) => x.label === st.variationCls) || Lr.groups.reduce((a, b) => (total(b) > total(a) ? b : a));
    const by = st.variationBy === 't' ? '_t' : '', E = P.lists[g.label], A = E.age, S = E.sex;
    const sexPass = (x) => x.sex.n_pass.rest + x.sex.n_pass.x + x.sex.n_pass.y;
    const opts = M.lineages.map((l) => ({ group: l.name, options: Lr.groups.filter((x) => x.lineage === l.name).map((x) => [x.label, `${x.label} · ` + (x.age.own < 2 ? 'one cohort' : `${fmt(total(x))} with age, ${fmt(sexPass(x))} by sex`)]) })).filter((o) => o.options.length);
    if (arg && !named) return notFound('Cell class', arg, select('Cell class', [CHOOSE, ...opts], '', (v) => v && (location.hash = '#variation-' + slug(v)), 'variation-class'));
    const controls = h('div', { class: 'controls' }, select('Cell class', opts, g.label, (v) => { st.variationCls = v; render(); }, 'variation-class'),
      h('div', { class: 'seg', role: 'group', 'aria-label': 'Order of the lists' }, [['Largest difference first', ''], ['Strongest evidence first', 't']].map(([t, v]) => h('button', { type: 'button', 'aria-pressed': String((st.variationBy || '') === v), onclick: () => { st.variationBy = v; render(); } }, t))));
    const shown = (list, all) => (all > list.length ? `the ${list.length} ${by ? 'with the strongest evidence' : 'largest'} of ${fmt(all)}` : plural(list.length, 'gene'));
    const comp = P.composition, split = (term) => comp.rows.filter((r) => r[term].fdr < 0.05 && !r[term].passed);
    const splitText = (term) => (split(term).length ? split(term).map((r) => `${r.label} (${r[term].agree} of ${r.cohorts})`).join(', ') : 'none');
    const checks = Lr.checks || [];
    return [
      h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Healthy variation'), h('h1', {}, 'Age and sex in healthy blood'),
        h('p', { class: 'lede' }, `How the expression of a gene in a blood cell class changes with the age of a healthy person and differs between women and men: ${fmt(n.donors)} healthy adults from ${n.age_low} to ${n.age_high} years, ${n.cohorts} cohorts, ${n.classes} cell classes. `
          + 'A result is called only when it reaches FDR 5% and every cohort that can test the gene points the same way.')),
      h('div', { class: 'tiles' }, tile(fmt(n.donors), 'healthy adults', `${n.cohorts} cohorts, ${n.cohorts_own} large enough to stand alone`), tile(fmt(n.age_pass), 'results with age', `of ${fmt(n.age_sig)} at FDR 5%; gene and class pairs`),
        tile(fmt(n.sex_pass_autosomal), 'sex differences outside X and Y', `and ${fmt(n.sex_pass_linked)} on X or Y, as expected`), tile(`${n.comp_age_pass} of ${n.comp_classes}`, 'class shares that move with age', `${n.comp_sex_pass} differ between women and men`)),
      controls,
      card(`With age: ${g.label}`, `${fmt(g.age.donors)} donors of ${plural(g.age.cohorts, 'cohort')}, ${g.age.min} to ${g.age.max} years (median ${g.age.median}); ${fmt(g.age.genes)} genes tested`,
        A.one ? oneNote(g, 'age') : null,
        h('div', { class: 'grid2' }, h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Rise with age'), geneTable(A['up' + by], 'log2 per decade', A.one)), h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Fall with age'), geneTable(A['down' + by], 'log2 per decade', A.one))),
        h('p', { class: 'note' }, (A.one ? `${rise(A.n_sig)} at FDR 5%.` : `${rise(A.n_pass)}: they pass, out of ${fmt(g.age.sig)} at FDR 5%. Shown: ${shown(A['up' + by], A.n_pass[0])} and ${shown(A['down' + by], A.n_pass[1])}.`)
          + ` Left out of the lists and counted: ${plural(A.left_out, 'gene')} of another lineage (free RNA) and ${plural(A.left_out_linked, 'gene')} on X or Y; each keeps its numbers on its gene page. An estimate of \u22120.1 is a fall of 7% per decade.`)),
      card(`Women against men: ${g.label}`, `${fmt(g.sex.women)} women and ${fmt(g.sex.men)} men of ${plural(g.sex.cohorts, 'cohort')}; ${fmt(g.sex.genes)} genes tested`,
        S.one ? oneNote(g, 'sex') : null,
        h('div', { class: 'grid2' }, h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Higher in women, outside X and Y'), geneTable(S['women' + by], 'log2 women / men', S.one)), h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Higher in men, outside X and Y'), geneTable(S['men' + by], 'log2 women / men', S.one))),
        h('p', { class: 'note' }, `Outside the sex chromosomes ${S.one ? `${fmt(S.n_sig.rest)} genes reach FDR 5%` : `${fmt(S.n_pass.rest)} genes pass, out of ${fmt(S.n_sig.rest)} at FDR 5%`}; ${plural(S.left_out, 'gene')} of another lineage left out and counted.`),
        h('h3', {}, 'On the sex chromosomes: expected'),
        h('p', { class: 'note' }, 'Genes on X and Y differ between the sexes by construction: Y genes exist in men only, XIST is made where there are two X chromosomes, and some X genes escape inactivation. They confirm that the recorded sex of the donors is right; they say nothing about the cell class, and are kept apart for that reason. Numbers are log2 women over men.'),
        h('div', { class: 'grid3' }, h('div', {}, h('p', { class: 'note', style: 'margin:0 0 6px' }, `X, higher in women (${S.x_women.length})`), chipList(S.x_women)), h('div', {}, h('p', { class: 'note', style: 'margin:0 0 6px' }, `X, higher in men (${S.x_men.length})`), chipList(S.x_men)),
          h('div', {}, h('p', { class: 'note', style: 'margin:0 0 6px' }, `Y (${S.y_men.length + S.y_women.length})`), chipList([...S.y_men, ...S.y_women])))),
      card('The mix of blood cells with age and sex', `share of a class among the blood mononuclear cells of a donor; ${fmt(n.comp_donors)} donors of ${n.comp_cohorts} cohorts`,
        h('div', { class: 'grid2' }, h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Per decade of age'), compChart(comp.rows, 'age', 'log-odds per decade')), h('div', {}, h('h3', { style: 'margin-bottom:8px' }, 'Women against men'), compChart(comp.rows, 'sex', 'log-odds women / men'))),
        legend([['sq', 'var(--pos)', 'passes ✓: larger share with age, or in women'], ['sq', 'var(--neg)', 'passes ✓: smaller share with age, or in women'], ['sq', 'var(--other)', 'does not pass']]),
        table([{ name: 'Cell class', get: (r) => h('a', { href: '#cells-' + slug(r.label) }, r.label) }, { name: 'Median share', num: 1, get: (r) => pct(r.share, r.share < 0.01 ? 2 : 1) },
          { name: 'Per decade', num: 1, get: (r) => h('span', { class: 'pill ' + (r.age.passed ? (r.age.est > 0 ? 'up' : 'down') : '') }, signed(r.age.est, 3)) }, { name: 'FDR', num: 1, get: (r) => fq(r.age.fdr) }, { name: 'Cohorts agreeing', num: 1, get: (r) => `${r.age.agree} of ${r.cohorts}` },
          { name: 'Women / men', num: 1, get: (r) => h('span', { class: 'pill ' + (r.sex.passed ? (r.sex.est > 0 ? 'up' : 'down') : '') }, signed(r.sex.est, 3)) }, { name: 'FDR', num: 1, get: (r) => fq(r.sex.fdr) }, { name: 'Cohorts agreeing', num: 1, get: (r) => `${r.sex.agree} of ${r.cohorts}` }], comp.rows),
        h('p', { class: 'note' }, `Log-odds of a cell being of the class, against age and sex with the capture pool as batch; +0.69 doubles the odds. A class passes at FDR 5% with every cohort agreeing in direction (${comp.cohorts.join('; ')}). `
          + `FDR 5% without that agreement, shown as not passing: with age ${splitText('age')}; between the sexes ${splitText('sex')}. Shares are relative: when one class shrinks, the others grow. Cohorts of sorted cells are not used here.`)),
      card('Every class', 'what could be tested, and what passes', table([{ name: 'Cell class', get: (x) => h('a', { href: '#variation-' + slug(x.label) }, x.label) },
        { name: 'Donors', num: 1, get: (x) => fmt(x.age.donors) }, { name: 'Cohorts', num: 1, get: (x) => x.age.cohorts }, { name: 'Standing alone', num: 1, get: (x) => x.age.own }, { name: 'Ages', num: 1, get: (x) => `${x.age.min} to ${x.age.max}` },
        { name: 'Genes tested', num: 1, get: (x) => fmt(x.age.genes) }, { name: 'Age: FDR 5%', num: 1, get: (x) => fmt(x.age.sig) }, { name: 'Age: pass', num: 1, get: (x) => (x.age.own < 2 ? h('span', { class: 'no' }, 'one cohort') : `${fmt(x.age.n_pass[0])} up, ${fmt(x.age.n_pass[1])} down`) },
        { name: 'Sex: FDR 5%', num: 1, get: (x) => fmt(x.sex.sig) }, { name: 'Sex: pass outside X and Y', num: 1, get: (x) => (x.sex.own < 2 ? h('span', { class: 'no' }, 'one cohort') : fmt(x.sex.n_pass.rest)) },
        { name: 'On X or Y', num: 1, get: (x) => (x.sex.own < 2 ? h('span', { class: 'no' }, 'one cohort') : fmt(x.sex.n_pass.x + x.sex.n_pass.y)) }], Lr.groups),
        h('p', { class: 'note' }, `Select a class to see its genes. "Standing alone": cohorts with 30 donors of the class, each fitted by itself to check the direction. ${n.classes_one} classes rest on one such cohort and cannot pass.`)),
      card('Cohorts', 'healthy donors only; each collection site of a consortium is a cohort', table([{ name: 'Cohort', get: (c) => c.name }, { name: 'Chemistry', get: (c) => c.assay }, { name: 'Donors', num: 1, get: (c) => fmt(c.donors) }, { name: 'Women', num: 1, get: (c) => fmt(c.women) }, { name: 'Men', num: 1, get: (c) => fmt(c.men) },
        { name: 'Ages', num: 1, get: (c) => `${c.age_min} to ${c.age_max}` }, { name: 'Stands alone', get: (c) => h('span', { class: c.own ? 'yes' : 'no' }, c.own ? 'yes' : 'no') }, { name: 'Publication', get: (c) => (c.doi ? h('a', { href: 'https://doi.org/' + c.doi, rel: 'noopener' }, c.doi) : '–') }], P.cohorts)),
      card('How it was done, and what it cannot say', 'open a line to read it',
        items(topic('How it was done', bullets([`Counts are summed per donor and cell class (at least 20 cells) from the full files of each cohort, not from the sampled reference. Model: ${Lr.model}.`,
          `The rule: ${Lr.rule}. Cohorts large enough to stand alone have 30 donors of the class.`])), topic('What it cannot say', bullets(Lr.limits))),
        checks.length ? h('p', { class: 'note' }, `${checks.filter((c) => c.passed).length} of ${checks.length} facts written down before the models were run were found; the others are shown as observed on the `, h('a', { href: '#benchmark' }, 'Benchmark page'), '.') : null),
    ];
  }

  /* The router picks the view before the layers are loaded, so a first load of #variation (a shared link, a reload) would show the
     overview. Once the layers are in place, draw the page that was asked for; nothing happens when the router already did. */
  if (/^#variation(-|$)/.test(location.hash)) { const again = () => { if (drawn) return; if (PLUG.some((x) => x.id === ID)) render(); else setTimeout(again, 30); }; setTimeout(again, 0); }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Age and sex', after: 'ref',
    gene: (gi) => geneCard(gi),
    glance: (gi) => glance(gi),
    overview: () => { const n = L().numbers; return ['Variation', 'Age and sex in healthy donors', `How expression in ${n.classes} blood cell classes changes per decade of age and differs between women and men, in ${fmt(n.donors)} healthy adults of ${n.cohorts} cohorts; a result counts at FDR 5% when every cohort agrees in direction. With the changing mix of blood cells.`, '#variation']; },
    pages: { variation: page },
  });
})();
