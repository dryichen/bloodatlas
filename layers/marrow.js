/* Marrow states: every gene in the states of the Bone Marrow Reference Map (healthy marrow, the authors' annotation),
   and the two tests of whether the states can be given to patients' cells (they cannot, so no disease card). */
(() => {
  const ID = 'marrow', L = () => M.layers[ID];
  const GCOL = ['var(--s1)', 'var(--s3)', 'var(--s4)', 'var(--s2)', 'var(--s5)', 'var(--s6)', 'var(--other)'];      // the colors of the atlas's own lineages
  const states = () => L().states.map(([name, group, cls, donors, cells, studies], k) => ({ k, name, group, cls, donors, cells, studies }));
  const gcol = (g) => GCOL[L().groups.indexOf(g)] || 'var(--other)';
  const read = (r, k) => { const W = L().width, V = L().vmax, o = k * W; return { med: dq(r[o], 0, V), q1: dq(r[o + 1], 0, V), q3: dq(r[o + 2], 0, V), frac: dq(r[o + 3], 0, 1), n: r[o + 4] === 255 ? 0 : r[o + 4] }; };
  const UNIT = 'log1p(counts per 10,000)';
  async function values(gi) {
    const r = await layerRec(ID, gi); if (!r) return null;
    const S = states().map((s) => ({ ...s, ...read(r, s.k) }));
    return S.some((s) => isFinite(s.med)) ? S : null;
  }

  /* ---------------------------------------------------------------- gene page */
  async function geneCard(gi) {
    const S = await values(gi); if (!S) return null;
    const n = L().numbers, sym = G.symbol[gi], have = S.filter((s) => isFinite(s.med)), top = [...have].sort((a, b) => b.med - a.med || b.frac - a.frac);
    const sub = `healthy marrow in ${S.length} states, ${n.donors} donors`;
    const src = h('p', { class: 'note' }, `States as annotated by the authors of the Bone Marrow Reference Map (${fmt(n.cells)} cells, ${n.donors} donors, ${n.studies} studies). Line: median over donors of the mean of ${UNIT} in the cells of a state; box: quartiles over donors. `
      + 'Other cells and other donors than the class chart above, so compare states with each other. No patient\'s cell is given one of these states: ', h('a', { href: '#marrow--Tests' }, 'the tests and their outcome'), '.');
    if (!(top[0].med > 0)) return card('Marrow states', sub, h('p', {}, `${sym} has a median of zero in every one of the ${have.length} states in which it was measured.`), src);
    const mx = Math.max(1, Math.ceil(Math.max(...have.map((s) => s.q3)) * 2) / 2);
    const rows = [];
    for (const g of L().groups) {
      rows.push({ group: g, color: gcol(g) });
      for (const s of S.filter((x) => x.group === g)) rows.push({ label: s.name, value: s.med, q1: s.q1, q3: s.q3, kind: 'box', color: gcol(g), text: isFinite(s.med) ? s.med.toFixed(2) : 'not measured',
        tip: isFinite(s.med) ? `${s.name}: median ${s.med.toFixed(2)} (quartiles ${s.q1.toFixed(2)} to ${s.q3.toFixed(2)}) over ${s.n} donors; a count in ${pct(s.frac)} of the cells` : `${s.name}: not measured` });
    }
    const few = have.filter((s) => s.n < s.donors).length;
    return card('Marrow states', sub,
      h('p', {}, `${sym} is highest in `, h('b', {}, top[0].name), ` (${top[0].med.toFixed(2)})`, top[1] && top[1].med > 0 ? `, then ${top.slice(1, 3).filter((s) => s.med > 0).map((s) => `${s.name} (${s.med.toFixed(2)})`).join(' and ')}` : '', '.'),
      rowsChart(rows, { min: 0, max: mx, unit: UNIT, digits: 2, fold: 0.1 }),
      few ? h('p', { class: 'note' }, `One or more studies of the map did not measure ${sym}: ${few} of the values rest on fewer donors than the state has (hold the pointer over a row).`) : null, src);
  }
  async function glance(gi) {
    const S = await values(gi); if (!S) return null;
    const top = S.filter((s) => isFinite(s.med)).sort((a, b) => b.med - a.med)[0];
    return top.med > 0 ? [ID, 'Marrow states', top.name, `highest of ${S.length} states of healthy marrow`, PIC.bars(S.map((x) => (isFinite(x.med) ? x.med : 0)), (k) => (S[k] === top ? 'var(--link)' : 'var(--other)'), `Median level in ${S.length} marrow states`)] : null;
  }

  /* ---------------------------------------------------------------- #marrow */
  function index() {
    const n = L().numbers, S = states(), F = L().families, c = L().control, r = n.rule;
    const head = h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Marrow states'), h('h1', {}, `Healthy marrow in ${S.length} states`),
      h('p', { class: 'lede' }, `${fmt(n.cells)} cells of ${n.donors} donors, in the states their authors annotated for the Bone Marrow Reference Map: three kinds of stem and multipotent cell where the atlas has one class, four of granulocyte-monocyte progenitor, six steps from erythroid progenitor to erythroblast.`));
    const eg = ['HLF', 'AVP', 'MPO', 'GATA1', 'DNTT', 'IRF8', 'KLF1', 'CEBPE'].filter((x) => x in SYM);
    const ok = (f) => (f.passed ? h('b', {}, 'passes') : 'fails');
    const p2 = (x) => (x === null || x === undefined ? '–' : pct(x));
    return [head,
      card('The states', 'by branch, in the order of maturation as their authors name them', h('div', { class: 'tiles' },
        tile(String(S.length), 'states shown', `of ${n.states_in_map} in the map`), tile(fmt(n.cells), 'cells', 'healthy marrow'), tile(String(n.donors), 'donors', `${n.studies} studies`), tile(fmt(n.genes), 'genes with a value', 'on every gene page')),
        h('p', {}, 'Open a gene to see it in every state: ', h('span', { class: 'chips', style: 'display:inline-flex' }, eg.map((x) => geneLink(SYM[x]))), '.'),
        table([{ name: 'State', get: (s) => h('span', { style: 'white-space:nowrap' }, h('span', { class: 'sw', style: `display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:7px;background:${gcol(s.group)}` }), s.name) }, { name: 'Branch', get: (s) => s.group },
          { name: 'Atlas class it belongs to', get: (s) => s.cls || '–' }, { name: 'Donors', num: 1, get: (s) => fmt(s.donors) }, { name: 'Cells', num: 1, get: (s) => fmt(s.cells) }, { name: 'Studies', num: 1, get: (s) => fmt(s.studies) }], S),
        h('p', { class: 'note' }, `A donor counts for a state with ${n.min_cells} cells or more, and a state is shown with ${n.min_donors} such donors or more; ${n.not_shown.join(', ')} ${n.not_shown.length === 1 ? 'is' : 'are'} not shown. "Atlas class": the class of the 52 into which the atlas folds the state; empty when the cells of a state spread over several classes.`)),
      tests(n, F, [
        h('p', {}, `The atlas labels patients' cells with 52 classes. To go further, a classifier over the states of the map was trained on the same frozen model, and a cell kept a state only when the classifier gave it ${pct(n.p_min)} or more and the state belonged to the cell's class. `
          + `It was tested on the ${n.unseen_donors} donors of the map that the model had never seen (${fmt(n.unseen_cells)} cells) and with each of the ${n.studies} studies left out in turn.`),
        h('p', {}, `Rule, fixed before the first run: ${pct(r.accuracy)} of the assigned cells right, ${pct(r.coverage)} of the cells assigned, every state ${pct(r.precision)} precise, ${pct(r.left_out)} in the left-out studies. `, h('b', {}, `${n.passed.length} of ${F.length} families pass, and none of the progenitor families.`)),
        table([{ name: 'Atlas class', get: (f) => h('b', {}, f.family) }, { name: 'States inside it', get: (f) => f.states.join(', ') }, { name: 'Cells of unseen donors', num: 1, get: (f) => fmt(f.unseen_cells) },
          { name: 'Assigned', num: 1, get: (f) => p2(f.coverage) }, { name: 'Right', num: 1, get: (f) => p2(f.accuracy) }, { name: 'Least precise state', num: 1, get: (f) => p2(f.lowest_precision) },
          { name: 'Left-out studies', num: 1, get: (f) => p2(f.left_out) }, { name: 'Outcome', get: ok }, { name: 'Why not', get: (f) => f.why_not || '–' }], F),
        h('details', {}, h('summary', {}, 'State by state'), table([{ name: 'Atlas class', get: (x) => x[0] }, { name: 'State', get: (x) => x[1] }, { name: 'Cells of unseen donors', num: 1, get: (x) => fmt(x[2]) }, { name: 'Given this state', num: 1, get: (x) => fmt(x[3]) },
          { name: 'Of those, right', num: 1, get: (x) => p2(x[4]) }, { name: 'Of the state, found', num: 1, get: (x) => p2(x[5]) }, { name: 'Most often in truth', get: (x) => x[6] || '–' }], L().per_state)),
        h('p', {}, `The ${n.passed.length} families that pass (${n.passed.join(', ')}) were then looked at in the healthy controls of the disease studies. Among CD4 memory T cells of the marrow, the share called central memory is ${c.map[0]} to ${c.map[1]} in the ${c.map[2]} studies of the map and `,
          h('b', {}, `${c.studies[0]} to ${c.studies[1]} in the controls of ${c.studies[2]} disease studies`), ': a split that holds inside the map follows the study outside it. No state is therefore given to any patient\'s cell, and the atlas has no disease comparison at this resolution.'),
        h('p', { class: 'note' }, `"Right" counts every cell the atlas labeled with the class, also those whose class label was itself wrong. The classifier was run on ${fmt(n.query_cells)} cells of ${n.query_studies} disease studies for the look at their controls; none of those calls is kept. `
          + 'A model trained on the marrow map itself, on counts instead of the atlas\'s shared space, was tried next: ', h('a', { href: '#marrow--Second-test' }, 'the second test'), '.')]),
    ];
  }

  /* one question, three tests, each under a rule fixed before its run: the outcome in three lines, the full record behind each */
  function tests(n, F, first) {
    const Mo = L().model, Hs = L().hsc;
    const rows = [['First', 'A classifier over the states, in the shared space of the atlas', `${n.passed.length} of ${F.length} classes can be split; none of the progenitor classes`],
      ['Second', 'A model trained on the gene counts of the marrow map itself', `${Mo.passed.length} of ${F.length} classes; every progenitor class better, none passes`],
      ['Third', `The stem cell alone, in ${Hs.people} people no test had read`, `${pct(Hs.right)} of the calls right where ${pct(Hs.rule.precision)} was asked`]];
    const full = (anchor, label, body) => { const d = topic(label, body); d.dataset.anchor = anchor; return d; };
    return card('Tests', 'can a patient\'s cell be given one of these states?',
      h('p', {}, h('b', {}, 'Not reliably, so it is not done. '), 'Tried three times, each under a rule fixed before the run. The states are shown for healthy marrow only.'),
      table([{ name: 'Test', get: (x) => h('b', {}, x[0]) }, { name: 'What was tried', get: (x) => x[1] }, { name: 'Result', get: (x) => x[2] }, { name: 'Used', get: () => h('span', { class: 'no' }, 'no') }], rows),
      items(full('Test', 'First test in full', first), full('Second-test', 'Second test in full', secondTest()), full('Third-test', 'Third test in full', thirdTest()),
        L().classmodel ? full('Class-model', 'A marrow-only model for the 52 classes', classModel()) : null));
  }

  /* another question: would a model trained on marrow cells alone name the 52 classes better in marrow? Read once; short of its mark */
  function classModel() {
    const c = L().classmodel;
    return [h('p', {}, `A separate question: would a model trained on the marrow cells of the reference alone name the ${M.numbers.ref_classes} classes better in marrow? On the ${c.donors} marrow donors the frozen model never saw `
      + `(${fmt(c.cells)} cells) it is right for `, h('b', {}, pct(c.second, 1)), ` of the cells against ${pct(c.first, 1)}, and better in ${c.donors_better} of the ${c.donors} donors. `
      + `The rule fixed beforehand asked for ${Math.round(c.need * 100)} points, so the labels are not changed.`)];
  }

  /* the model trained on the counts of the map: same rule, a second hurdle planned ahead, and the same model read on the donors it was trained on */
  function secondTest() {
    const n = L().numbers, Mo = L().model, H = Mo.hurdle, F = Mo.families, r = n.rule;
    const p2 = (x) => (x === null || x === undefined ? '–' : pct(x));
    const prog = F.filter((f) => Mo.progenitor.includes(f.family));
    const list = (a) => (a.length > 1 ? `${a.slice(0, -1).join(', ')} and ${a[a.length - 1]}` : a.join(''));
    const meets = (f) => f.same[0] >= r.accuracy && f.same[1] >= r.coverage && f.same[2] !== null && f.same[2] >= r.precision;
    const stuck = prog.filter((f) => !meets(f)), held = prog.filter(meets);
    const same = (a) => list(a.map((f) => `${f.family} (${p2(f.same[0])} right, least precise state ${p2(f.same[2])})`));
    const calls = Math.min(...Mo.per_state.filter((x) => H.cleared.includes(x[0])).map((x) => x[3]));
    return [
      h('p', {}, `The first test worked in the atlas's shared space, which was built to tell 52 classes of six tissues apart. The second reads the genes themselves: ${fmt(Mo.genes)} genes that tell the states apart between donors, `
        + `chosen among the ${fmt(Mo.genes_shared)} that all ${n.studies} studies of the map measured. Three kinds of model were trained on the counts. ${Mo.selection_donors} of the ${Mo.training_donors} training donors were set aside to choose between them, `
        + `and the one chosen (${Mo.chosen}) was then read once on the ${n.unseen_donors} unseen donors, under the rule of the first test.`),
      table([{ name: 'Candidate', get: (c) => (c.chosen ? h('b', {}, `${c.name} (chosen)`) : c.name) }, { name: 'Progenitor families meeting the conditions', num: 1, get: (c) => `${c.meeting} of ${prog.length}` },
        { name: 'Mean share right in them', num: 1, get: (c) => p2(c.mean_right) }, { name: 'Right over all states', num: 1, get: (c) => p2(c.all_states) }], Mo.candidates),
      h('p', { class: 'note' }, 'Read on the donors set aside for the choice. "Mean share right": over the progenitor families, a family with fewer than half of its cells assigned counting as zero.'),
      h('p', {}, h('b', {}, `Every progenitor family is split better than in the first test, and none passes. `), `${Mo.passed.length} of ${F.length} families pass (${Mo.passed.join(', ')}).`),
      table([{ name: 'Atlas class', get: (f) => h('b', {}, f.family) }, { name: 'First test: right', num: 1, get: (f) => p2(f.before[0]) }, { name: 'First test: assigned', num: 1, get: (f) => p2(f.before[1]) },
        { name: 'Right', num: 1, get: (f) => h('b', {}, p2(f.accuracy)) }, { name: 'Assigned', num: 1, get: (f) => p2(f.coverage) }, { name: 'Least precise state', num: 1, get: (f) => p2(f.lowest_precision) },
        { name: 'Left-out studies', num: 1, get: (f) => p2(f.left_out) }, { name: 'Outcome', get: (f) => (f.passed ? h('b', {}, 'passes') : 'fails') }, { name: 'Why not', get: (f) => f.why_not || '–' }], F),
      h('details', {}, h('summary', {}, 'State by state'), table([{ name: 'Atlas class', get: (x) => x[0] }, { name: 'State', get: (x) => x[1] }, { name: 'Cells of unseen donors', num: 1, get: (x) => fmt(x[2]) }, { name: 'Given this state', num: 1, get: (x) => fmt(x[3]) },
        { name: 'Of those, right', num: 1, get: (x) => p2(x[4]) }, { name: 'Of the state, found', num: 1, get: (x) => p2(x[5]) }, { name: 'Most often in truth', get: (x) => x[6] || '–' }], Mo.per_state)),
      h('h3', { style: 'margin:20px 0 6px' }, 'The same model on the donors it was trained on'),
      h('p', {}, `The same model, trained on four fifths of the cells of the training donors and read on the other fifth of the same donors (${fmt(Mo.same.cells)} cells), meets no new donor. `,
        stuck.length ? `${same(stuck)} ${stuck.length > 1 ? 'fall' : 'falls'} short of the rule even there: the border between these neighboring states cannot be read off the genes as the authors of the map drew it, whoever the donor. ` : '',
        held.length ? `${same(held)} ${held.length > 1 ? 'meet' : 'meets'} the conditions there: what ${held.length > 1 ? 'they lose' : 'it loses'} is lost to the new donor or study. ` : '',
        'This look was made after the test and is no part of the rule.'),
      h('h3', { style: 'margin:20px 0 6px' }, 'The families that pass, in healthy control marrows'),
      h('p', {}, `Planned before the first run, because CD4 memory T cells failed here in the first test: in every disease study with ${H.arm} control donors or more (${H.donor_cells} assigned cells of the family each), the median share of every state must lie within ${H.tolerance} of the range that the map's own studies show with their authors' labels. `
        + `${H.read} of the ${H.studies} studies with control marrows were read (${H.studies - H.read} hold fewer than ${pct(H.min_genes)} of the model's genes): ${fmt(H.cells)} cells of ${H.donors} donors, ${fmt(H.assigned)} of them given a state. `
        + (H.left_out ? `${H.left_out} control donors of one study are themselves donors of the map and were left out. ` : ''),
        h('b', {}, `${H.cleared.length} of the ${H.families.length} families ${H.cleared.length === 1 ? 'clears' : 'clear'} it${H.cleared.length ? `: ${H.cleared.join(', ')}` : ''}.`)),
      table([{ name: 'Atlas class', get: (x) => h('b', {}, x[0]) }, { name: 'State', get: (x) => x[1] }, { name: 'Share in the map\'s studies', num: 1, get: (x) => `${x[2].toFixed(2)} to ${x[3].toFixed(2)}` }, { name: 'Studies', num: 1, get: (x) => x[4] },
        { name: 'Share in control marrows', num: 1, get: (x) => `${x[5].toFixed(2)} to ${x[6].toFixed(2)}` }, { name: 'Studies', num: 1, get: (x) => x[7] }, { name: 'Studies outside', num: 1, get: (x) => (x[8] ? h('b', {}, String(x[8])) : '0') }], H.rows),
      h('p', {}, 'No state is given to any patient\'s cell. ', H.cleared.length ? `${list(H.cleared)} ${H.cleared.length > 1 ? 'are the splits that clear' : 'is the one split that clears'} both hurdles; it rests on as few as ${calls} cells given one of its states in the unseen donors, and it is not used.` : ''),
      h('p', { class: 'note' }, 'The shares of neighboring stages also follow how a marrow sample was prepared (sorted CD34-positive cells, density separation), so the second hurdle cannot tell a model that fails from a preparation that differs. A family that does not clear it is not used either way.')];
  }

  /* only the stem cell named among the cells labeled HSC/MPP: a rule of its own, donors no earlier test had read */
  function thirdTest() {
    const n = L().numbers, Hs = L().hsc, r = Hs.rule, U = L().model.per_state.find((x) => x[1] === 'HSC').slice(3, 5);   // calls and share right of "HSC" in the second test
    const p2 = (x) => (x === null || x === undefined ? '–' : pct(x));
    const most = Hs.donors.slice(0, 2), wrong = Hs.wrong.slice(0, 2);
    const judged = Hs.left_out.filter((x) => x[1] >= r.min_calls);
    return [
      h('p', {}, `In the second test the family HSC/MPP failed on its multipotent progenitors, while the calls "HSC" were ${p2(U[1])} right in the ${n.unseen_donors} unseen donors. So a coarser question was put: name only the stem cell, and leave every other cell of the class as "HSC/MPP". `
        + `Those ${n.unseen_donors} donors had been read twice by then, so ${Hs.people} people were drawn from the donors that no test had read, and the model of the second test was refitted without them. `
        + `${Hs.withheld.length} genes by which the stem cell is known (${Hs.withheld.join(', ')}) were never given to it, to keep them as a witness for new studies.`),
      h('p', {}, `Rule, fixed before the run: ${p2(r.precision)} of the cells called HSC right over all new donors and half of the stem cells found; no donor with ${r.min_calls} calls or more below ${p2(r.donor_low)}, and their median ${p2(r.donor_median)}; `
        + `with each study left out in turn, a median of ${p2(r.left_out_median)} and no study below ${p2(r.left_out_low)}. `,
        h('b', {}, `${p2(Hs.right)} of the ${fmt(Hs.called)} calls are right. The stem cell is not named in any patient's cell.`)),
      table([{ name: 'Study of the new donor', get: (x) => h('b', {}, x[0]) }, { name: 'Cells labeled HSC/MPP', num: 1, get: (x) => fmt(x[1]) }, { name: 'HSC among them in the map', num: 1, get: (x) => p2(x[2]) },
        { name: 'Called HSC', num: 1, get: (x) => p2(x[3]) }, { name: 'Calls', num: 1, get: (x) => fmt(x[4]) }, { name: 'Of those, right', num: 1, get: (x) => h('b', {}, p2(x[5])) }, { name: 'Of the HSC, found', num: 1, get: (x) => p2(x[6]) }], Hs.donors),
      h('p', { class: 'note' }, `Donors with ${r.min_calls} calls or more; ${Hs.small_donors} of the ${Hs.people} people have fewer and count only in the pooled figure. Median over these donors ${p2(Hs.donor_median)}, lowest ${p2(Hs.donor_low)}.`),
      h('p', {}, `The model finds nearly every stem cell (${p2(Hs.found)}) and calls too many. In the two donors with most cells of the class it calls ${most.map((x) => p2(x[3])).join(' and ')} of them HSC where the authors of the map have ${most.map((x) => p2(x[2])).join(' and ')}; `
        + `the wrong calls are ${wrong.map((x) => `${x[0]} (${fmt(x[1])})`).join(' and ')} in the map. Where a donor has few such cells the calls are right more often and fewer stem cells are found.`),
      table([{ name: 'Study left out', get: (x) => h('b', {}, x[0]) }, { name: 'Calls', num: 1, get: (x) => fmt(x[1]) }, { name: 'Of those, right', num: 1, get: (x) => p2(x[2]) }, { name: 'Of the HSC, found', num: 1, get: (x) => p2(x[3]) },
        { name: 'Right when the model has the five genes', num: 1, get: (x) => p2(x[4]) }], Hs.left_out),
      h('p', { class: 'note' }, `Median over the ${judged.length} studies ${p2(Hs.left_out_median)}, lowest ${p2(Hs.left_out_low)}: this part of the rule is met. Leaving the ${Hs.withheld.length} genes out is not what fails the test: the last column is the model of the second test, which had them. `
        + `The ${p2(U[1])} of the second test came from ${n.unseen_donors} donors with ${fmt(U[0])} calls.`),
      h('p', {}, 'A second hurdle in the control marrows of the disease studies, with the withheld genes as the witness, was planned and, as the rule says, not read after the first failed.')];
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Marrow states', after: 'ref',
    gene: (gi) => geneCard(gi),
    glance: (gi) => glance(gi),
    overview: () => { const n = L().numbers; return ['Marrow', 'Marrow states', `Every gene in ${n.states} states of healthy marrow, from HSC and two kinds of multipotent progenitor to the last erythroblast: ${fmt(n.cells)} cells of ${n.donors} donors, as annotated for the Bone Marrow Reference Map.`, '#marrow']; },
    pages: { marrow: () => index() },
  });
})();
