/* Clonal cells. Two parts.
   1  Which B cells of a patient belong to the clone, by light-chain restriction: a rule fixed before its test, shown only
      for the half that passed (mature B-cell neoplasms).
   2  The clone against the same person's normal B cells or plasma cells, gene by gene, on a truth per cell that the atlas
      did not make (sequenced receptors, or the submitters' labels).
   Summaries over people; nothing per person. */
(() => {
  const ID = 'clones', L = () => M.layers[ID], X = () => L().contrast;
  const UP = 'var(--pos)', DOWN = 'var(--neg)', NS = 'var(--other)';
  const shares = () => L().shares.map(([study, disease, tissue, patients, found, med, q1, q3, kappa, lam, cells]) => ({ study, disease, tissue, patients, found, med, q1, q3, kappa, lam, cells }));
  const groups = () => X().groups.map(([study, inAtlas, disease, tissue, half, truth, people, clonal, normal, tested, up, down, marked], k) => ({ k, study, inAtlas, disease, tissue, half, truth, people, clonal, normal, tested, up, down, marked }));
  const sname = (id) => studyName(id);
  const HALVES = [['B cells', 'B'], ['plasma cells', 'plasma']];
  const chart = (S, byDisease) => {
    const rows = [];
    for (const d of [...new Set(S.map((x) => x.disease))]) {
      if (byDisease) rows.push({ group: d, color: 'var(--case)' });
      for (const x of S.filter((y) => y.disease === d)) rows.push({ label: sname(x.study), sub: `${x.tissue}, ${count(x.patients, 'patient', 'patients')}`, value: x.med, q1: x.q1, q3: x.q3, kind: 'box', color: 'var(--case)', text: pct(x.med, 1),
        href: byDisease ? '#disease-' + slug(d) : null, tip: [`${d}, ${x.tissue}`, [`median ${pct(x.med, 1)} of a patient's B cells are clonal (quartiles ${pct(x.q1, 1)} to ${pct(x.q3, 1)})`, `clone found in ${x.found} of ${x.patients} patients: kappa ${x.kappa}, lambda ${x.lam}`, `${fmt(x.cells)} B cells called`]] });
    }
    return rowsChart(rows, { min: 0, max: 1, unit: 'share of B cells that is clonal', digits: 2, tick: (v) => pct(v) });
  };
  const rule = () => `A cluster of a patient's B cells is clonal when at least ${pct(L().numbers.restricted)} of its cells that show a light chain show the same one; healthy B cells are a mix of kappa and lambda.`;

  /* ---------------------------------------------------------------- one gene in every group */
  async function read(gi) {
    const r = await layerRec(ID, gi); if (!r) return null;
    const V = X().vmax, Xm = X().lmax, Gs = groups();
    const c = Gs.map((g) => { const qb = r[4 * g.k + 3], lfc = dq(r[4 * g.k + 2], -Xm, Xm);
      return { ...g, nv: dq(r[4 * g.k], 0, V), cv: dq(r[4 * g.k + 1], 0, V), lfc, q: qOf(qb, X()), floor: qb === 254, pass: qb >= X().sig && qb < 255 && Math.abs(lfc) >= 1 }; });
    return c.some((x) => isFinite(x.lfc)) ? { c, flag: r[4 * Gs.length] } : null;
  }
  const lfcText = (x) => (isFinite(x.lfc) ? (Math.abs(x.lfc) >= X().lmax - 0.05 ? (x.lfc > 0 ? '> +' : '< −') + X().lmax : signed(x.lfc)) : 'not tested');
  const qText = (x) => (isFinite(x.q) ? (x.floor ? '< ' + Math.pow(10, -254 * X().q_step).toExponential(0) : fdr(x.q)) : '–');
  /* per kind of cell: in how many groups and studies the gene passes, and whether all point one way */
  const tally = (d, half) => { const c = d.c.filter((x) => x.half === half), p = c.filter((x) => x.pass), tested = c.filter((x) => isFinite(x.lfc));
    const dir = p.length && p.every((x) => x.lfc > 0) ? 1 : p.length && p.every((x) => x.lfc < 0) ? -1 : 0, lf = p.map((x) => x.lfc).sort((a, b) => a - b);
    return { half, c, p, tested, dir, studies: new Set(p.map((x) => x.study)).size, med: lf.length ? lf[Math.floor(lf.length / 2)] : NaN }; };
  const leadLine = (sym, t) => (t.p.length
    ? h('p', {}, `${sym} is `, h('b', {}, t.dir > 0 ? 'raised' : t.dir < 0 ? 'lowered' : 'changed in both directions'), ` in clonal ${t.half} in `, h('b', {}, `${t.p.length} of ${t.tested.length} groups`), `, ${t.studies === 1 ? 'one study' : t.studies + ' studies'}.`)
    : t.tested.length ? h('p', {}, `${sym} does not pass in clonal ${t.half} (${t.tested.length} groups).`) : null);

  async function geneCard(gi) {
    const d = await read(gi); if (!d) return null;
    const sym = G.symbol[gi], n = X().numbers, T = HALVES.map(([name]) => tally(d, name)).filter((t) => t.tested.length);
    if (!T.some((t) => t.p.length)) return null;      // nothing passes: the gene's page stays shorter
    const mx = Math.min(X().lmax, Math.max(2, Math.ceil(Math.max(...d.c.map((x) => Math.abs(x.lfc)).filter(isFinite))))), rows = [];
    for (const t of T) {
      rows.push({ group: `Clonal ${t.half} against the same person's normal ${t.half}` });
      for (const x of t.c) rows.push({ label: x.disease, sub: `${x.people} people, ${sname(x.study)}`, value: x.lfc, kind: 'bar', color: !x.pass ? NS : x.lfc > 0 ? UP : DOWN,
        text: isFinite(x.lfc) ? lfcText(x) + (x.pass ? '' : ' n.s.') : 'not tested',
        tip: isFinite(x.lfc) ? [`${x.disease}: log2 change ${lfcText(x)}, FDR ${qText(x)}`, [`${sname(x.study)}: ${x.people} people, ${fmt(x.clonal)} clonal and ${fmt(x.normal)} normal cells`, `mean log2(CPM + 1): clone ${f2(x.cv)}, normal ${f2(x.nv)}`, `truth per cell: ${X().truths[x.truth]}`]] : 'too little expression on both sides to be tested' });
    }
    return card('Clone against normal cells', `inside one person; ${n.people} people, ${n.studies} studies`, T.map((t) => leadLine(sym, t)),
      d.flag ? h('p', { class: 'note keep' }, h('b', {}, 'Marked: '), 'an immunoglobulin gene. The clone is defined by its receptor, so this difference is the definition, not a finding.') : null,
      rowsChart(rows, { min: -mx, max: mx, zero: true, unit: 'log2 change, clone against normal', digits: 2 }),
      h('p', { class: 'note' }, `Each person's clonal cells against the same person's normal cells of the same kind (DESeq2, paired by person); a gene passes at FDR 5% and a twofold change, gray bars do not pass. Which cell is clonal comes from sequenced receptors or from the submitters, never from the atlas's own call. `,
        h('a', { href: '#clones' }, 'Groups, checks and limits'), '.'));
  }
  async function glance(gi) {
    const d = await read(gi); if (!d || d.flag) return null;
    const T = HALVES.map(([name]) => tally(d, name)).filter((t) => t.p.length && t.dir).sort((a, b) => b.studies - a.studies || b.p.length - a.p.length);
    if (!T.length) return null;
    const t = T[0];
    return [ID, 'Clone against normal', `${t.dir > 0 ? 'Raised' : 'Lowered'} in clonal ${t.half}`, `${t.p.length} of ${t.tested.length} groups, ${t.studies === 1 ? 'one study' : t.studies + ' studies'}; median log2 change ${signed(t.med)}, inside the same person`, PIC.split([[t.p.length, t.dir > 0 ? 'var(--pos)' : 'var(--neg)']], t.tested.length, `${t.p.length} of ${t.tested.length} groups`)];
  }

  /* ---------------------------------------------------------------- ranked lists */
  const geneCols = (others) => [{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Change, log2', num: 1, get: (r) => signed(r[1]) }, { name: 'FDR', num: 1, get: (r) => fdr(r[2]) }, { name: 'Also passes in', num: 1, get: (r) => `${r[3]} of ${others}` }];
  const twoLists = (T, g, n) => { const part = (s) => (T.lists.find((t) => t.group === g.k && t.direction === s) || { genes: [] }).genes.slice(0, n), others = groups().filter((o) => o.half === g.half).length - 1;
    return h('div', { class: 'cols' }, [[1, 'Raised in the clone'], [-1, 'Lowered in the clone']].map(([s, t]) => h('div', {}, h('h3', { style: 'margin:0 0 6px;padding-top:6px' }, t), part(s).length ? table(geneCols(others), part(s)) : h('p', { class: 'empty' }, 'None passes.')))); };
  const groupNote = (g) => `${g.people} people, ${fmt(g.clonal)} clonal and ${fmt(g.normal)} normal ${g.half}; ${fmt(g.tested)} genes tested, ${fmt(g.up)} raised and ${fmt(g.down)} lowered. Truth per cell: ${X().truths[g.truth]}.` + (g.inAtlas ? '' : ' This study is read for this comparison only; it is not one of the atlas\'s studies.');

  async function diseaseCard(name) {
    const S = shares().filter((x) => x.disease === name), Gs = groups().filter((g) => g.disease === name), out = [];
    if (S.length) { const n = S.reduce((a, x) => a + x.patients, 0), f = S.reduce((a, x) => a + x.found, 0);
      out.push(card('Clonal B cells', 'the share of a patient\'s B cells that belongs to the clone, by light chain',
        h('p', {}, 'A clone was found in ', h('b', {}, `${f} of ${n} patients`), `, ${S.length === 1 ? 'one study' : S.length + ' studies'}.`),
        chart(S, false),
        h('p', { class: 'note' }, rule() + ' Box: quartiles over patients, line: median; samples before treatment. Clonal is not the same as malignant. ', h('a', { href: '#clones' }, 'The rule and its test'), '.'))); }
    if (Gs.length) { const T = await json(X().tops), n = Gs.reduce((a, g) => a + g.people, 0);
      out.push(card('Clone against normal cells', `what sets the clone apart from the same person's normal ${Gs[0].half}`,
        h('p', {}, h('b', {}, `${n} people`), `, ${Gs.length === 1 ? 'one study' : Gs.length + ' studies'}: each person's clonal ${Gs[0].half} against their own normal ${Gs[0].half}.`),
        Gs.length === 1 ? [twoLists(T, Gs[0], 10), h('p', { class: 'note' }, `${sname(Gs[0].study)}: ${groupNote(Gs[0])}`)] : items(...Gs.map((g) => topic([`${g.people} people: ${fmt(g.up)} raised, ${fmt(g.down)} lowered `, h('small', { style: 'font-weight:400;color:var(--ink3)' }, sname(g.study))], twoLists(T, g, 10), h('p', { class: 'note keep' }, groupNote(g))))),
        h('p', { class: 'note' }, 'Paired by person, so sex, age and handling cancel. A gene passes at FDR 5% and a twofold change; immunoglobulin genes are left out because the receptor defines the clone. The normal cells of a patient are a mixture of states, so a gene of a cell state can differ as much as a gene of the neoplasm. ',
          h('a', { href: '#clones' }, 'All groups and what holds across studies'), '.'))); }
    return out.length ? out : null;
  }

  async function index() {
    const n = L().numbers, S = shares(), Gs = groups(), xn = X().numbers, T = await json(X().tops), pu = X().purity;
    const head = h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Clonal cells'), h('h1', {}, 'The clone inside a patient\'s sample'),
      h('p', { class: 'lede' }, 'Which B cells belong to the clone, and what sets clonal cells apart from the same person\'s normal ones.'));
    const Tt = L().test.map(([study, half, truth, nPos, sens, nNeg, spec, judged, cover, ok]) => ({ study, half, truth, nPos, sens, nNeg, spec, judged, cover, ok }));
    const cons = (half) => { const col = [{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: 'Studies', num: 1, get: (r) => r[2] }, { name: 'Groups', num: 1, get: (r) => r[1] }, { name: 'Median change, log2', num: 1, get: (r) => signed(r[3]) }];
      return h('div', { class: 'cols' }, [['+1', 'Raised in the clone'], ['-1', 'Lowered in the clone']].map(([s, t]) => h('div', {}, h('h3', { style: 'margin:0 0 6px;padding-top:6px' }, t), (T.consensus[half + s] || []).length ? table(col, T.consensus[half + s].slice(0, 10)) : h('p', { class: 'empty' }, 'No gene passes in two studies.')))); };
    const eg = ['LEF1', 'ROR1', 'BCL2', 'CD19', 'NCAM1', 'CCND1'].filter((x) => x in SYM);
    /* how much of this agreement chance alone gives (layer "evidence"): the reason these lists are leads and not "replicated findings" */
    const chanceNote = () => { const k = M.layers.evidence && M.layers.evidence.kinds.clone; if (!k) return null; const one = k.first || k;
      return h('p', { class: 'note keep' }, h('b', {}, 'Two studies are a lead, three a finding. '), `With the genes of every study shuffled, about ${fmt(Math.round(one.shuffled))} of ${fmt(one.found)} agreements between two studies arise by chance. `,
        k.adopted && k.rule === 2 ? [`In plasma cells, ${fmt(k.findings)} genes hold in three studies or more with none against, where chance gives none: these are `, h('a', { href: '#evidence' }, 'replicated findings'), '.'] : 'A gene in three studies or more is the stronger lead.'); };
    return [head,
      card('What it holds', null, h('div', { class: 'tiles' }, tile(String(xn.people), 'people compared', `clone against their own normal cells, ${xn.studies} studies`), tile(fmt(xn.passing), 'genes pass', 'in at least one group'),
        tile(String(n.patients), 'patients with a clonal share', `${n.studies} studies of B-cell neoplasms`), tile(`${n.b_passed} of ${n.b_checks}`, 'checks passed', 'the call of clonal B cells')),
        h('p', {}, 'Every gene page shows the gene in each group: ', h('span', { class: 'chips', style: 'display:inline-flex' }, eg.map((x) => h('a', { href: '#gene-' + x }, x))), '.')),
      card('Clone against normal cells', 'inside one person: clonal cells against the same person\'s normal cells of the same kind',
        table([{ name: 'Condition', get: (g) => h('b', {}, g.disease) }, { name: 'Study', get: (g) => sname(g.study) + (g.inAtlas ? '' : ' *') }, { name: 'Cells', get: (g) => g.half }, { name: 'People', num: 1, get: (g) => g.people },
          { name: 'Clonal cells', num: 1, get: (g) => fmt(g.clonal) }, { name: 'Normal cells', num: 1, get: (g) => fmt(g.normal) }, { name: 'Raised', num: 1, get: (g) => fmt(g.up) }, { name: 'Lowered', num: 1, get: (g) => fmt(g.down) }], Gs, { all: true }),
        h('p', { class: 'note' }, `Each person with ${xn.min_arm} cells or more on both sides; groups of ${xn.min_people} people or more; DESeq2 paired by person, FDR 5% and a twofold change. Which cell is clonal comes from the heavy chain sequenced in the same cells (CLL and monoclonal B-cell lymphocytosis) or from the submitters' label of each cell, never from the atlas's own call. * A study read for this comparison only; it is not one of the atlas's studies. ${xn.checks_passed} of ${xn.checks} checks written before the run passed; they are on the `, h('a', { href: '#benchmark' }, 'Benchmark page'), '.')),
      card('What holds across studies', 'genes that pass the same way in two studies or more', items(
        ...HALVES.map(([name, key]) => { const hv = X().halves[key]; return topic(`Clonal ${name}: ${fmt(hv.two_studies_same)} genes in two studies or more`, cons(key),
          h('p', { class: 'note keep' }, `${hv.people} people in ${hv.groups} groups of ${hv.studies} studies. Of ${fmt(hv.two_studies)} genes that pass in two studies or more, ${fmt(hv.two_studies_same)} point the same way in all of them. Listed: the most studies first, then the largest change.`)); }),
        chanceNote())),
      card('Largest changes', 'genes that pass, group by group', items(...Gs.map((g) => topic([`${g.disease}: ${fmt(g.up)} raised, ${fmt(g.down)} lowered `, h('small', { style: 'font-weight:400;color:var(--ink3)' }, `${g.people} people, ${sname(g.study)}`)], twoLists(T, g, xn.top), h('p', { class: 'note keep' }, groupNote(g) + ` ${g.marked === 1 ? '1 immunoglobulin gene passes and is' : g.marked + ' immunoglobulin genes pass and are'} not listed.`))))),
      card('Clonal share by condition', 'the share of a patient\'s B cells that is clonal, by light chain', chart(S, true),
        h('p', { class: 'note' }, `${rule()} Box: quartiles over patients, line: median. A patient counts with ${n.min_cells} called B cells or more, a group with three patients or more. Clonal is not the same as malignant: in monoclonal B-cell lymphocytosis the clone is not a cancer.`)),
      card('The test of the call', 'studies the rule had never read, each with a truth for every cell',
        table([{ name: 'Study', get: (r) => h('b', {}, sname(r.study)) }, { name: 'Cells', get: (r) => r.half }, { name: 'Truth', get: (r) => r.truth }, { name: 'Clonal cells found', num: 1, get: (r) => pct(r.sens, 1) },
          { name: 'Normal cells left alone', num: 1, get: (r) => pct(r.spec, 1) + (r.judged ? '' : ` (${fmt(r.nNeg)} cells)`) }, { name: 'Cells judged', num: 1, get: (r) => fmt(r.nPos + r.nNeg) }, { name: 'Result', get: (r) => (r.ok ? 'passed' : h('b', {}, 'failed')) }], Tt),
        h('p', {}, 'B cells: ', h('b', {}, `${n.b_passed} of ${n.b_checks} checks passed`), ', shown. Plasma cells: ', h('b', {}, `${n.plasma_passed} of ${n.plasma_checks}`), ', one failed, ', h('b', {}, 'not shown'), '.'),
        h('p', { class: 'note' }, `The rule, the test studies and the pass marks were written down before any test study was run (checksum ${L().prereg.sha256.slice(0, 12)}, logged ${L().prereg.logged.slice(0, 10)}); no threshold was changed afterward. One plasma-cell truth study held no immunoglobulin genes and was replaced by an amendment logged before the replacement was read (checksum ${L().amendment.sha256.slice(0, 12)}). Among ${fmt(n.fp_cells)} B cells and plasma cells of controls and of patients without a B-cell neoplasm, in ${n.fp_groups} groups, the highest share called clonal was ${pct(n.fp_worst, 1)}. Every check is on the `, h('a', { href: '#benchmark' }, 'Benchmark page'), '.')),
      card('What is not called, and why', null, items(
        topic('Plasma cells', `On the replacement truth study the rule found ${pct(Tt.find((r) => !r.ok).sens, 1)} of the clonal plasma cells but left alone only ${pct(n.plasma_specificity, 1)} of ${fmt(n.plasma_specificity_cells)} normal ones, where 90% was required. A normal plasma cell that sits in a cluster filled by the clone takes the clone's call. By the rule fixed beforehand the plasma-cell call is not adopted and not shown.`),
        L().percell ? topic('A call for every plasma cell', (() => { const q = L().percell; return `A second rule asks every plasma cell which light-chain V gene it shows; it works only where the library reads that gene (five-prime). Written down before its test (checksum ${q.sha256.slice(0, 12)}): none of ${fmt(q.control_cells)} plasma cells of ${q.controls} healthy adults was called clonal, and all ${q.normal_cells} truly normal cells of treated patients were called normal, but ${q.normal_needed} were required and no public study gives a truth for clonal cells that had not been read. Not judged, so not adopted and not shown.`; })()) : null,
        topic('A cell that is not called clonal is not thereby normal', `Where receptors were sequenced, the cells called clonal are right (median ${pct(pu.clone_median, 1)} over ${pu.samples} samples), but a median of ${pct(pu.other_median)} of the B cells left uncalled carry the clone's receptor, and half or more in ${pu.other_half} samples. This is why the comparison above takes both sides from receptors or from the submitters.`),
        topic('Other neoplasms', 'Myeloid and T-cell neoplasms make no light chain, precursor B cells of B-ALL not yet, and Hodgkin cells have lost theirs. These keep the submitters\' own flags.'),
        topic('Studies that cannot be called', L().not_called.map(([study, , why]) => `${sname(study)}: ${why}.`).join(' ')),
        topic('A missed clone', 'A clone of fewer than about 20 cells in a sample, or one whose cells show too few light-chain counts, is not found.'))),
    ];
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Clone against normal cells', after: 'disease',
    gene: (gi) => geneCard(gi),
    glance: (gi) => glance(gi),
    disease: (name) => diseaseCard(name),
    overview: () => { const n = X().numbers; return ['Clones', 'Clonal cells', `The clone against the same person's normal cells in ${n.people} people of ${n.studies} studies, gene by gene; and which B cells of a patient belong to the clone.`, '#clones']; },
    pages: { clones: () => index() },
  });
})();
