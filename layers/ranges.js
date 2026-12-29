/* Layer ranges: how a gene in a cell class is spread over healthy people, cohort by cohort.
   Written by scripts/layers/ranges_export.py (its header gives the byte layout). Every cell of large healthy cohorts is mapped with the
   frozen reference model, as patients' cells are; one person gives one value per class (the counts of the baseline draws added,
   log2(CPM + 1)). A group is a cohort and a class in which 20 people or more have 20 cells or more: five percentiles over people.
   Cohorts are never pooled: method and laboratory differ, so a difference between two cohorts is not a finding. */
(() => {
  const ID = 'ranges';
  const L = () => M.layers[ID];
  const PAGE = 'x/ranges/page.json';
  const nice = (v) => { const p = 10 ** Math.floor(Math.log10(v)); return Math.ceil(v / p - 1e-9) * p; };

  /* the groups of one gene: { cohort (index), cls, people, q: [5th, 25th, median, 75th, 95th] or null when the cohort does not measure the gene } */
  function read(rec) {
    const Lr = L(), B = Lr.bytes;
    const gs = Lr.groups.map((g, k) => { const v = [0, 1, 2, 3, 4].map((j) => rec[k * B + j]); return { ...g, q: v[2] === 255 ? null : v.map((x) => dq(x, 0, Lr.top)) }; });
    const icc = {};
    Lr.stable.forEach((s, k) => { const b = rec[Lr.groups.length * B + k]; icc[s.cls] = b === 255 ? NaN : b / Lr.icc_scale; });
    return { gs, icc };
  }
  const classesOf = (gs) => CLS.filter((c) => gs.some((g) => g.cls === c));
  /* the class in which the gene is highest in healthy people (median, largest cohort that holds the class). A class that two cohorts or more
     hold is preferred when the gene is about as high there (within one log2 unit), so that the card opens on a comparison between cohorts */
  function topClass(gs) {
    let best = null, wide = null;
    for (const c of classesOf(gs)) {
      const of = gs.filter((x) => x.cls === c && x.q).sort((a, b) => b.people - a.people), g = of[0];
      if (g && (!best || g.q[2] > best.q[2])) best = g;
      if (g && of.length > 1 && (!wide || g.q[2] > wide.q[2])) wide = g;
    }
    return wide && best && wide.q[2] >= best.q[2] - 1 ? wide : best;
  }
  const span = (q) => `${f2(q[0])} to ${f2(q[4])}`;
  const tipOf = (g, name) => [`${name}: median ${f2(g.q[2])}`, [`90% of people between ${span(g.q)}`, `half of them between ${f2(g.q[1])} and ${f2(g.q[3])}`, `${fmt(g.people)} healthy people with 20 cells of the class or more`]];

  async function geneCard(gi) {
    const Lr = L(), raw = await layerRec(ID, gi);
    if (!raw) return null;
    const { gs, icc } = read(raw), cls = classesOf(gs);
    if (!gs.some((g) => g.q)) return null;
    const top = topClass(gs);
    const cur = cls.includes(st.rangesCls) ? st.rangesCls : top.cls;
    const coh = Lr.cohorts.map((c, k) => ({ ...c, k })).filter((c) => gs.some((g) => g.cohort === c.k));
    const one = coh.find((c) => c.key === st.rangesCohort) || coh.reduce((a, b) => (b.people > a.people ? b : a));
    const byClass = st.rangesBy === 'class';
    const max = Math.max(1, nice(Math.max(...gs.filter((g) => g.q).map((g) => g.q[4]))));
    const row = (g, label, sub, href) => (g.q ? { label, sub, href, value: g.q[2], lo: g.q[0], hi: g.q[4], q1: g.q[1], q3: g.q[3], kind: 'box', color: 'var(--ref)', text: span(g.q), tip: tipOf(g, label) }
      : { label, sub, href, value: NaN, text: 'not measured', tip: [label, ['The cohort does not measure this gene: it is not in the gene list of its files.']] });
    const rows = [];
    if (byClass) {
      for (const l of M.lineages) { const rs = gs.filter((g) => g.cohort === one.k && classLin(g.cls) === l.name); if (!rs.length) continue;
        rows.push({ group: l.name, color: linCol(l.name) }); rs.forEach((g) => rows.push(row(g, g.cls, `${fmt(g.people)} people`, '#cells-' + slug(g.cls)))); }
    } else gs.filter((g) => g.cls === cur).forEach((g) => rows.push(row(g, Lr.cohorts[g.cohort].name, `${fmt(g.people)} people, ${Lr.cohorts[g.cohort].assay}`)));
    const opts = M.lineages.map((l) => ({ group: l.name, options: cls.filter((c) => classLin(c) === l.name) })).filter((o) => o.options.length);
    const r = icc[cur], sp = Lr.stable.find((s) => s.cls === cur);
    return card('Healthy range', `${fmt(Lr.numbers.people)} healthy people of ${Lr.numbers.cohorts} cohorts, every cell mapped; one value per person`,
      h('div', { class: 'controls' },
        h('div', { class: 'seg', role: 'group', 'aria-label': 'What the rows are' }, [['One class, every cohort', ''], ['One cohort, every class', 'class']].map(([t, v]) => h('button', { type: 'button', 'aria-pressed': String((st.rangesBy || '') === v), onclick: () => { st.rangesBy = v; render(); } }, t))),
        byClass ? select('Cohort', coh.map((c) => [c.key, `${c.name} · ${fmt(c.people)} people`]), one.key, (v) => { st.rangesCohort = v; render(); }, 'ranges-cohort')
          : select('Cell class', opts, cur, (v) => { st.rangesCls = v; render(); }, 'ranges-class')),
      rowsChart(rows, { min: 0, max, unit: 'log2(CPM + 1)' }),
      !byClass && isFinite(r) && sp ? h('p', {}, h('b', {}, pct(r)), ` of the differences between blood draws lie between people; the rest is change within one person over two years (${cur}, ${sp.people} people drawn three times or more).`) : null,
      h('p', { class: 'note' }, 'Line: median over people. Box: the middle half. Whiskers: 5th to 95th percentile. One person is one value: the counts of their cells of the class, as log2(CPM + 1). Cohorts stay apart, because method and laboratory differ; a difference between two cohorts is not a finding. ',
        h('a', { href: '#ranges' }, 'The cohorts'), '.'));
  }
  async function glance(gi) {
    const raw = await layerRec(ID, gi);
    if (!raw) return null;
    const { gs } = read(raw), g = topClass(gs);
    if (!g) return null;
    const n = gs.filter((x) => x.cls === g.cls && x.q).length;
    return [ID, 'Healthy range', `${g.cls}: ${span(g.q)} log2 CPM in 90% of healthy people`, `median ${f2(g.q[2])} over ${fmt(g.people)} people (${L().cohorts[g.cohort].name})` + (n > 1 ? `; ${n} cohorts hold the class` : '')];
  }

  /* ------------------------------------------------------------------ the page #ranges */
  let drawn = false;
  async function page() {
    drawn = true;
    const Lr = L(), n = Lr.numbers, P = await json(PAGE);
    const shown = P.cohorts.filter((c) => c.shown), hidden = P.cohorts.filter((c) => !c.shown);
    const withShares = shown.filter((c) => P.shares.some((s) => P.cohorts[s.cohort].key === c.key));
    const sc = withShares.find((c) => c.key === st.rangesShareCohort) || withShares.find((c) => c.key === 'sound_life') || withShares[0];
    const shareRows = [];
    if (sc) {
      const ss = P.shares.filter((s) => P.cohorts[s.cohort].key === sc.key);
      for (const l of M.lineages) { const rs = ss.filter((s) => classLin(s.cls) === l.name).sort((a, b) => CLS.indexOf(a.cls) - CLS.indexOf(b.cls)); if (!rs.length) continue;
        shareRows.push({ group: l.name, color: linCol(l.name) });
        rs.forEach((s) => shareRows.push({ label: s.cls, href: '#cells-' + slug(s.cls), value: s.q[2] * 100, lo: s.q[0] * 100, hi: s.q[4] * 100, q1: s.q[1] * 100, q3: s.q[3] * 100, kind: 'box', color: 'var(--ref)',
          text: `${pcs(s.q[2])} (${pcs(s.q[0])} to ${pcs(s.q[4])})`, tip: [`${s.cls}: median ${pcs(s.q[2])}`, [`90% of people between ${pcs(s.q[0])} and ${pcs(s.q[4])}`, `${fmt(s.people)} people of the cohort`]] })); }
    }
    const shareMax = nice(Math.max(1, ...shareRows.filter((r) => isFinite(r.hi)).map((r) => r.hi)));
    const stab = P.shares.filter((s) => s.icc !== null && P.cohorts[s.cohort].key === Lr.stable_cohort), stabRows = [];
    for (const l of M.lineages) { const rs = stab.filter((s) => classLin(s.cls) === l.name).sort((a, b) => b.icc - a.icc); if (!rs.length) continue;
      stabRows.push({ group: l.name, color: linCol(l.name) }); rs.forEach((s) => stabRows.push({ label: s.cls, value: s.icc, kind: 'bar', text: pct(s.icc), tip: [`${s.cls}: ${pct(s.icc)}`, ['of the differences between draws lie between people']] })); }
    const checks = Lr.checks || [], ok = checks.filter((c) => c.passed).length;
    const ages = (c) => (isFinite(c.age[0]) ? (c.age[1] < 2 ? `${Math.round(c.age[0] * 12)} to ${Math.round(c.age[1] * 12)} months` : `${Math.floor(c.age[0])} to ${Math.floor(c.age[1])} years`) : '–');
    return [
      plate([h('span', { class: 'eyebrow' }, 'Healthy donors'), h('h1', {}, 'Healthy range'),
        h('p', { class: 'lede' }, `${fmt(n.people)} healthy people with every cell mapped: how far a gene in a cell class, and the mix of cells, differ from one healthy person to the next.`),
        figureRow([fmt(n.people), 'healthy people', `${n.cohorts} cohorts; ${fmt(n.people_new)} of the people are not in the reference`], [fmt(n.cells), 'cells mapped', `${pct(n.labeled / n.cells)} receive a class`],
          [fmt(n.groups), 'ranges per gene', `${n.classes} cell classes; a range needs ${Lr.min_people} people`])],
        Lr.ages ? h('div', { class: 'platepic big' }, peopleBox(), h('div', { class: 'pcap' }, h('p', {}, h('i', { class: 'dot', style: `background:${PERSON}` }), 'one person, at their age', n.repeat_people ? [h('i', { class: 'dot', style: `background:${PERSON_AGAIN}` }), `drawn three times or more: ${fmt(n.repeat_people)} people, ${fmt(n.sound_life_draws)} draws over two years`] : null))) : null, true),
      card('Cohorts', 'healthy people only; each cohort is read by itself',
        table([{ name: 'Cohort', get: (c) => [h('b', {}, c.name), h('br'), h('small', {}, `${cap(c.who)}; ${c.tissue}, ${c.assay}`)] }, { name: 'People', num: 1, get: (c) => fmt(c.people) }, { name: 'Ages', get: ages },
          { name: 'Draws', num: 1, get: (c) => fmt(c.draws) }, { name: 'Cells', num: 1, get: (c) => fmt(c.cells) }, { name: 'Given a class', num: 1, get: (c) => pct(c.labeled / c.cells) },
          { name: 'Classes with a range', num: 1, get: (c) => c.classes || '–' }, { name: 'Publication', get: pubLink }, { name: 'Deposit', get: dataLink }], shown, { all: true }),
        h('p', { class: 'note keep' }, n.in_reference.length ? `${shown.filter((c) => c.in_reference).map((c) => c.name.replace(', all cells', '')).join(' and ')}: the same people as in the reference, which holds a sample of their cells; here every cell is read, and a person is counted once. ` : '',
          'A cohort under 20 people has no range of its own; its people and cells are counted. ', hidden.length ? `Mapped and not shown: ${hidden.map((c) => `${c.name} (${c.assay})`).join(', ')}; the rule it had to meet was written beforehand and is on the ` : '', hidden.length ? h('a', { href: '#benchmark' }, 'Benchmark page') : null, hidden.length ? '.' : '')),
      sc ? card('The mix of cells in healthy people', `share of a class among the cells of a person that received a class; ${sc.name}`,
        h('div', { class: 'controls' }, select('Cohort', withShares.map((c) => [c.key, `${c.name} · ${fmt(c.people)} people`]), sc.key, (v) => { st.rangesShareCohort = v; render(); }, 'ranges-share-cohort')),
        rowsChart(shareRows, { min: 0, max: shareMax, unit: '% of cells', digits: 1 }),
        h('p', { class: 'note' }, 'Line: median over people. Box: the middle half. Whiskers: 5th to 95th percentile. Classes that half of the people hold are listed. Shares are relative: when one class is larger, the others are smaller.')) : null,
      stabRows.length ? card('A person stays themself', `share of the differences between draws that lie between people; ${fmt(n.repeat_people)} people drawn three times or more`,
        rowsChart(stabRows, { min: 0, max: 1, tick: (t) => pct(t), unit: 'between people' }),
        h('p', { class: 'note' }, 'Intraclass correlation of the share of each class over the baseline draws of one person (the draw seven days after a vaccination is left out). Near 100%: people differ and each stays where they are. Near 0%: the draws of one person differ as much as two people do.')) : null,
      checks.length ? card('Checks written before the run', `${ok} of ${checks.length} came out as expected`,
        table([{ name: 'Check', get: (c) => c.check }, { name: 'Expected', get: (c) => c.expected }, { name: 'Observed', get: (c) => c.observed }, { name: 'As expected', get: (c) => h('span', { class: c.passed ? 'yes' : 'no' }, c.passed ? 'yes' : 'no') }], checks, { all: true }),
        h('p', { class: 'note' }, Lr.check_note)) : null,
      card('How it was done', null,
        h('p', {}, 'Every cell is mapped with the frozen reference model, exactly as a patient\'s cell is: no fine-tuning, a class is kept when the classifier and the reference neighbors agree, and a group of cells that does not carry the markers of its lineage loses its label. '
          + `Raw counts are summed per person, draw and class; a sum counts with 20 cells. A range is given where ${Lr.min_people} people of one cohort have a value. No test against patients is made here.`
          + (shown.some((c) => /probe/i.test(c.assay)) ? ' The cohort read with probes entered after a test of its own (last row of the checks); its values are never set against those of another method.' : '')),
        P.search && P.search.length ? more('Cohorts that were looked at for this part', table([{ name: 'Deposit', get: (r) => r.accession.split(' (')[0] }, { name: 'Decision', get: (r) => cap(r.decision) }, { name: 'Why', get: (r) => r.reason }], P.search, { all: true })) : null),
    ];
  }
  if (/^#ranges(-|$)/.test(location.hash)) { const again = () => { if (drawn) return; if (PLUG.some((x) => x.id === ID)) render(); else setTimeout(again, 30); }; setTimeout(again, 0); }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Healthy range', after: 'ref',
    gene: geneCard,
    glance,
    overview: () => { const n = L().numbers; return ['Healthy', 'Healthy range', `${fmt(n.people)} healthy people of ${n.cohorts} cohorts with every cell mapped (${fmt(n.cells)} cells): how far a gene in a cell class differs from one healthy person to the next.`, '#ranges']; },
    pages: { ranges: page },
  });
})();
