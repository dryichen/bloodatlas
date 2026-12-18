/* Layer `pathways`: gene sets (MSigDB Hallmark, Reactome) in the disease contrasts of the single-cell layer.
   Data: data/x/pathways (scripts/29_pathway_layer.py, scripts/layers/pathways_export.py).
   The rule, the same on every page: within a study a set is raised or lowered when patients and controls differ in it donor by donor
   (FDR 5%) and its shift is larger than that of random gene sets of the same size and expression level (FDR 5%); across studies a set is
   consistent when three or more studies could test it, it moves the same way in all, and passes the second test in all.
   Pages: a card and a line of "At a glance" on the gene page, a card on the disease page, #pathways and #pathways-<set>. */
(() => {
  const ID = 'pathways';
  const L = () => M.layers[ID];
  const COLL = ['Hallmark', 'Reactome'];
  const up = () => divCol(0.85), down = () => divCol(-0.85);
  const stack = (...kids) => h('div', { style: 'display:flex;flex-direction:column;gap:14px;min-width:0' }, ...kids);
  const page = (s) => '#pathways-' + s.slug;
  const outLink = (s) => (s.coll === 0 ? `https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_${s.slug.slice(2).replace(/-/g, '_')}.html` : `https://reactome.org/content/detail/${s.slug}`);
  const RULE = 'A set counts within a study when two things hold: patients and controls differ in it donor by donor (Welch test on one score per donor, FDR 5%), and its shift is larger than that of random gene sets of the same size and expression level (FDR 5%).';

  let SETS = null, PASS = null, CON = null;
  async function sets() {
    if (!SETS) { const J = await json(L().sets); SETS = J.sets.map((r, j) => ({ j, slug: r[0], name: r[1], coll: r[2], top: r[3], n: r[4], up: r[5], down: r[6], dis: r[7], cons: r[8] })); }
    return SETS;
  }
  const contrasts = () => (CON ||= new Map(M.contrasts1.map((c) => [c.id, c])));
  /* every within-study result that passes: { c: contrast, s: set index, shift, q, n: genes behind it, genes: up to six of them } */
  async function passes() {
    if (PASS) return PASS;
    const X = L(), b = new Uint8Array(await bin(X.passes)), con = contrasts(), all = [];
    for (let o = 0; o + X.rec <= b.length; o += X.rec) {
      const c = con.get(b[o] | (b[o + 1] << 8)); if (!c) continue;
      const genes = []; for (let k = 0; k < X.lead; k++) { const g = b[o + 8 + 2 * k] | (b[o + 9 + 2 * k] << 8); if (g !== 65535) genes.push(g); }
      all.push({ c, s: b[o + 2] | (b[o + 3] << 8), shift: dq(b[o + 4], -X.shift_max, X.shift_max), q: qOf(b[o + 5], X), floor: b[o + 5] === 254, n: b[o + 6], genes });
    }
    const bySet = new Map(), byDisease = new Map();
    for (const r of all) { (bySet.get(r.s) || bySet.set(r.s, []).get(r.s)).push(r); (byDisease.get(r.c.disease) || byDisease.set(r.c.disease, []).get(r.c.disease)).push(r); }
    return (PASS = { all, bySet, byDisease });
  }
  const repl = async () => (await json(L().repl)).map((r) => ({ disease: r[0], label: r[1], s: r[2], studies: r[3], within: r[4], dir: r[5], median: r[6], least: r[7] }));
  const qText = (r) => (r.floor ? '< ' + Math.pow(10, -254 * L().q_step).toExponential(0) : fp(r.q));
  const dirPill = (d) => h('span', { class: 'pill ' + (d > 0 ? 'up' : 'down') }, d > 0 ? 'raised' : 'lowered');
  const setLink = (s, n = 58) => h('a', { href: page(s), title: s.name }, s.name.length > n ? s.name.slice(0, n - 1).trimEnd() + '…' : s.name);
  const behind = (r) => (r.n ? h('span', {}, r.genes.flatMap((g, k) => [k ? ', ' : '', h('a', { href: gh(g) }, G.symbol[g])]), r.n > r.genes.length ? ` and ${r.n - r.genes.length} more` : '')
    : h('span', { class: 'no' }, 'no single gene passes'));
  /* the largest shifts of a list of results as bars, raised first */
  function shiftChart(rows, S, label, n = 10) {
    const pick = (d) => rows.filter((r) => Math.sign(r.shift) === d).sort((a, b) => Math.abs(b.shift) - Math.abs(a.shift)).slice(0, n);
    const u = pick(1), dn = pick(-1), mx = Math.max(0.5, ...[...u, ...dn].map((r) => Math.abs(r.shift)));
    const row = (r) => ({ label: S[r.s].name, sub: label(r), two: !!label(r), value: r.shift, kind: 'bar', color: r.shift > 0 ? up() : down(), href: page(S[r.s]), text: signed(r.shift),
      tip: [S[r.s].name, [`${r.c.disease}, ${r.c.label}`, `${studyName(r.c.study)}: ${r.c.n_case} patients, ${r.c.n_control} controls`, `shift ${signed(r.shift)} log2, FDR ${qText(r)}`, r.n ? `${r.n} of its genes pass the gene test` : 'no single gene passes the gene test']] });
    const out = [];
    if (u.length) out.push({ group: `Raised in patients${rows.filter((r) => r.shift > 0).length > n ? `, the ${n} largest shifts` : ''}`, color: up() }, ...u.map(row));
    if (dn.length) out.push({ group: `Lowered in patients${rows.filter((r) => r.shift < 0).length > n ? `, the ${n} largest shifts` : ''}`, color: down() }, ...dn.map(row));
    return rowsChart(out, { min: -Math.ceil(mx * 10) / 10, max: Math.ceil(mx * 10) / 10, zero: true, unit: 'log2', table: false });
  }
  const resultCols = (S, first, donors = true) => [...first,
    ...(donors ? [{ name: 'Patients', num: 1, get: (r) => fmt(r.c.n_case) }, { name: 'Controls', num: 1, get: (r) => fmt(r.c.n_control) }] : []),
    { name: 'Shift, log2', num: 1, get: (r) => signed(r.shift) }, { name: 'FDR', num: 1, get: (r) => qText(r) }, { name: 'Genes of the set that pass the gene test', get: behind }];

  /* ---------------------------------------------------------------- gene page */
  async function memberOf(gi) {
    const r = await layerRec(ID, gi); if (!r) return [];
    const S = await sets(), out = [];
    for (let j = 0; j < S.length; j++) if ((r[j >> 3] >> (j & 7)) & 1) out.push(S[j]);
    return out;
  }
  async function geneCard(gi) {
    const mine = await memberOf(gi); if (!mine.length) return null;
    const P = await passes(), n = L().numbers, sym = G.symbol[gi];
    mine.sort((a, b) => b.up + b.down - (a.up + a.down) || a.name.localeCompare(b.name));
    const where = (s) => {
      const by = new Map(); for (const r of P.bySet.get(s.j) || []) { const k = r.c.disease; by.set(k, (by.get(k) || 0) + 1); }
      const top = [...by].sort((a, b) => b[1] - a[1]).slice(0, 3);
      return top.length ? h('span', {}, top.flatMap(([d, k], i) => [i ? ', ' : '', h('a', { href: '#disease-' + slug(d) }, d), ` (${k})`]), by.size > 3 ? ` and ${by.size - 3} more` : '') : h('span', { class: 'no' }, 'none');
    };
    /* results in which this gene is one of the named genes behind the set */
    const named = (s) => (P.bySet.get(s.j) || []).filter((r) => r.genes.includes(gi)).length;
    const cols = [{ name: 'Gene set', get: (s) => setLink(s) }, { name: 'Source', get: (s) => COLL[s.coll] }, { name: 'Genes', num: 1, get: (s) => fmt(s.n) },
      { name: 'Raised', num: 1, get: (s) => fmt(s.up) }, { name: 'Lowered', num: 1, get: (s) => fmt(s.down) },
      { name: `${sym} among the named genes`, num: 1, get: (s) => { const k = named(s); return k ? fmt(k) : '–'; } },
      { name: 'Diseases with most results (classes)', get: where }];
    const nh = mine.filter((s) => s.coll === 0).length, moved = mine.filter((s) => s.up + s.down).length, first = mine.slice(0, 12);
    return card('Pathways', 'the gene sets this gene belongs to, and where they move in patients',
      h('p', {}, `${sym} belongs to ${nh} Hallmark set${nh === 1 ? '' : 's'} and ${mine.length - nh} Reactome pathway${mine.length - nh === 1 ? '' : 's'} of the ${fmt(n.sets)} that are tested. `
        + (moved ? `${moved} of them ${moved === 1 ? 'is' : 'are'} raised or lowered in at least one of the ${fmt(n.tier1)} within-study contrasts. ` : 'None of them is raised or lowered in a within-study contrast. ')
        + 'Raised and Lowered count contrasts: one disease, one study, one cell class.'),
      table(cols, first),
      mine.length > first.length ? h('details', { class: 'tbl' }, h('summary', {}, `All ${mine.length} sets`), table(cols, mine)) : null,
      h('p', { class: 'note' }, `${RULE} A set that moves says nothing about a single gene in it: the column "${sym} among the named genes" counts the results in which ${sym} itself passes the gene test and is one of the six largest changes in the direction of the set. `
        + `Gene sets: MSigDB Hallmark ${n.hallmark_release} and Reactome release ${n.reactome_release}; sets of ${n.min_set} to ${n.max_set} genes.`));
  }
  async function glance(gi) {
    const mine = await memberOf(gi); if (!mine.length) return null;
    const nh = mine.filter((s) => s.coll === 0).length, top = [...mine].sort((a, b) => b.up + b.down - (a.up + a.down))[0];
    return [ID, 'Pathways', `${mine.length} gene set${mine.length === 1 ? '' : 's'}` + (nh ? `, ${nh} Hallmark` : ''),
      top.up + top.down ? `most often moved: ${top.name}, raised in ${top.up} and lowered in ${top.down} within-study contrasts` : 'none of them moves in a within-study contrast'];
  }

  /* ---------------------------------------------------------------- disease page */
  async function diseaseCard(name) {
    const S = await sets(), P = await passes(), R = (await repl()).filter((r) => r.disease === name);
    const mine = P.byDisease.get(name) || [], n = L().numbers;
    const tested = M.contrasts1.filter((c) => c.disease === name);
    if (!tested.length && !R.length) return null;
    const body = h('div', { style: 'display:contents' });
    const draw = () => {
      const kids = [];
      if (!tested.length) kids.push(h('p', { class: 'empty' }, 'No study of this disease has controls of its own that can be used, so no set is tested between donors here. What independent studies agree on is listed below.'));
      else if (!mine.length) kids.push(h('p', { class: 'empty' }, `No gene set passes in the ${tested.length} within-study contrast${tested.length === 1 ? '' : 's'} of this disease (${new Set(tested.map((c) => c.label)).size} cell classes, ${new Set(tested.map((c) => c.study)).size} stud${new Set(tested.map((c) => c.study)).size === 1 ? 'y' : 'ies'}).`));
      else {
        const by = new Map(); for (const r of mine) by.set(r.c.label, (by.get(r.c.label) || 0) + 1);
        const classes = [...by].sort((a, b) => b[1] - a[1]);
        st.pathwaysClass ||= {};
        let cur = st.pathwaysClass[name]; if (!by.has(cur)) cur = classes[0][0];
        const rows = mine.filter((r) => r.c.label === cur).sort((a, b) => Math.abs(b.shift) - Math.abs(a.shift));
        const many = new Set(rows.map((r) => r.c.study)).size > 1;
        const nu = mine.filter((r) => r.shift > 0).length;
        kids.push(h('p', {}, `${fmt(mine.length)} set results pass in ${by.size} of the ${new Set(tested.map((c) => c.label)).size} cell classes that have a within-study contrast (${fmt(nu)} raised, ${fmt(mine.length - nu)} lowered in patients). `
          + 'Sets overlap, and one group of genes can move many of them: read neighboring rows as one result.'),
          h('div', { class: 'controls' }, select('Cell class', classes.map(([c, k]) => [c, `${c} (${k} set${k === 1 ? '' : 's'})`]), cur, (v) => { st.pathwaysClass[name] = v; draw(); }, 'pathways-class')),
          shiftChart(rows, S, (r) => (many ? studyName(r.c.study) : '')),
          ((cols) => more('The results as a table', [h('p', { class: 'note keep' }, (many ? '' : `${cur}: ${fmt(rows[0].c.n_case)} patients against ${fmt(rows[0].c.n_control)} controls of the same study (${studyName(rows[0].c.study)}). `)
            + (rows.length > 30 ? `The 30 largest shifts of ${fmt(rows.length)} results in this class:` : '')), table(cols, rows.slice(0, 30)),
            rows.length > 30 ? h('details', { class: 'tbl' }, h('summary', {}, `All ${fmt(rows.length)} results in this class`), table(cols, rows)) : null]))(
            resultCols(S, [{ name: 'Gene set', get: (r) => setLink(S[r.s]) }, { name: 'Source', get: (r) => COLL[S[r.s].coll] }, ...(many ? [{ name: 'Study', get: (r) => studyName(r.c.study) }] : [])], many)));
      }
      if (R.length) {
        const rr = [...R].sort((a, b) => b.studies - a.studies || Math.abs(b.median) - Math.abs(a.median));
        kids.push(more(`Consistent across studies (${fmt(R.length)})`,
          table([{ name: 'Cell class', get: (r) => h('a', { href: '#cells-' + slug(r.label) }, r.label) }, { name: 'Gene set', get: (r) => setLink(S[r.s]) }, { name: 'Source', get: (r) => COLL[S[r.s].coll] },
            { name: 'Direction', get: (r) => dirPill(r.dir) }, { name: 'Studies', num: 1, get: (r) => fmt(r.studies) }, { name: 'Of them with own controls, passing', num: 1, get: (r) => fmt(r.within) },
            { name: 'Median shift, log2', num: 1, get: (r) => signed(r.median) }, { name: 'Smallest shift, log2', num: 1, get: (r) => f2(r.least) }], rr.slice(0, 25)),
          rr.length > 25 ? h('p', { class: 'note keep' }, `The 25 results with the most studies and the largest shifts are listed, of ${fmt(rr.length)}; the page of a gene set lists every disease and class in which it is consistent.`) : null,
          h('p', { class: 'note keep' }, 'Consistent: three or more studies could test the set in this class, it moves the same way in every one, and in every one its shift is larger than that of random gene sets (FDR 5%). Studies without usable controls of their own are compared with the pooled healthy reference and count only here.')));
      }
      kids.push(h('p', { class: 'note' }, `${RULE} Shift: mean log2 fold change of the set's genes, each taken relative to genes of the same expression level. Gene sets: MSigDB Hallmark and Reactome, ${fmt(n.sets)} sets of ${n.min_set} to ${n.max_set} genes. `,
        h('a', { href: '#pathways' }, 'All gene sets'), '.'));
      body.replaceChildren(...kids.flat().filter(Boolean));
    };
    draw();
    return card('Pathways', 'gene sets raised or lowered in patients, class by class', body);
  }

  /* ---------------------------------------------------------------- #pathways and #pathways-<set> */
  async function index() {
    const S = await sets(), n = L().numbers;
    const head = h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Pathways'), h('h1', {}, 'Gene sets in the disease contrasts'),
      h('p', { class: 'lede' }, `${fmt(n.sets)} gene sets of MSigDB Hallmark and Reactome, tested in ${fmt(n.tier1)} comparisons of patients with the controls of their own study, class by class and donor by donor.`));
    st.pathwaysShow ||= 'moved'; st.pathwaysText ||= '';
    const holder = h('div', { style: 'display:contents' });
    const cols = [{ name: 'Gene set', get: (s) => setLink(s, 70) }, { name: 'Source', get: (s) => COLL[s.coll] }, { name: 'Part of', get: (s) => s.top || '–' }, { name: 'Genes', num: 1, get: (s) => fmt(s.n) },
      { name: 'Raised', num: 1, get: (s) => fmt(s.up) }, { name: 'Lowered', num: 1, get: (s) => fmt(s.down) }, { name: 'Diseases', num: 1, get: (s) => fmt(s.dis) }, { name: 'Consistent across studies', num: 1, get: (s) => fmt(s.cons) }];
    const draw = () => {
      const t = st.pathwaysText.trim().toLowerCase(), m = st.pathwaysShow;
      const rows = S.filter((s) => (m === 'moved' ? s.up + s.down + s.cons > 0 : m === 'hallmark' ? s.coll === 0 : m === 'reactome' ? s.coll === 1 : true) && (!t || (s.name + ' ' + s.top + ' ' + s.slug).toLowerCase().includes(t)))
        .sort((a, b) => b.up + b.down - (a.up + a.down) || a.name.localeCompare(b.name));
      holder.replaceChildren(h('p', { class: 'note' }, `${fmt(rows.length)} set${rows.length === 1 ? '' : 's'}` + (rows.length > 300 ? ', the 300 that move most often listed; narrow the list with the filter.' : '.')),
        table(cols, rows.slice(0, 300), { empty: 'No gene set matches.', find: false }));
    };
    const box = h('input', { type: 'search', id: 'pathways-filter', placeholder: 'interferon, MHC, R-HSA-913531 …', value: st.pathwaysText, autocomplete: 'off', spellcheck: 'false', oninput: (e) => { st.pathwaysText = e.target.value; draw(); } });
    draw();
    const top = [...S].sort((a, b) => b.up + b.down - (a.up + a.down)).slice(0, 14), mx = Math.max(...top.map((s) => Math.max(s.up, s.down)));
    const most = rowsChart([{ group: 'Contrasts in which the set is raised', color: up() }, ...top.filter((s) => s.up).sort((a, b) => b.up - a.up).slice(0, 10).map((s) => ({ label: s.name, value: s.up, kind: 'bar', color: up(), href: page(s), text: fmt(s.up) })),
      { group: 'Contrasts in which the set is lowered', color: down() }, ...[...S].sort((a, b) => b.down - a.down).slice(0, 6).map((s) => ({ label: s.name, value: s.down, kind: 'bar', color: down(), href: page(s), text: fmt(s.down) }))],
      { min: 0, max: Math.ceil(mx / 20) * 20, unit: 'contrasts', digits: 0, table: false });
    return [head,
      card('What was tested', null, h('div', { class: 'tiles' },
        tile(fmt(n.sets), 'gene sets', `${n.hallmark} Hallmark, ${fmt(n.reactome)} Reactome`), tile(fmt(n.tier1), 'within-study contrasts', `${n.contrasts_with_a_set} with at least one set`),
        tile(fmt(n.results), 'set results that pass', `${fmt(n.raised)} raised, ${fmt(n.lowered)} lowered`), tile(fmt(n.consistent), 'consistent across studies', `${n.consistent_pairs} pairs of disease and class`)),
        h('p', {}, RULE),
        more('How a set is tested', h('ul', { class: 'note', style: 'margin:0;padding-left:18px;display:flex;flex-direction:column;gap:6px' },
          h('li', {}, `The comparison is with genes that could have been in a set: the ${fmt(n.annotated_genes)} genes that at least one of the two sources has annotated (a median of ${fmt(n.median_universe)} of them are tested in a contrast), without sex-linked genes and without the genes of another lineage for that class.`),
          h('li', {}, `A set is tested in a contrast only when the cell class expresses at least half of its genes (and at least ten): a pathway of which a T cell expresses only the cytoskeletal genes is not that pathway there. A median of ${fmt(n.median_sets_tested)} sets are tested in a contrast.`),
          h('li', {}, `And with genes of the same expression level: the tested genes are put into ${n.bins} bins by level, and both tests work within the bins. Curated sets hold well-expressed genes, and in many contrasts the fold change follows the level.`),
          h('li', {}, 'The shift is the mean log2 fold change of the set\'s genes, each relative to the genes of its bin. The donor is the unit of the first test, so the correlation between the genes of a set does not enter.'),
          h('li', {}, 'A study without usable controls of its own is compared with the pooled healthy reference. Study and disease cannot be told apart there, so no test between donors is made and such a result is never shown alone; it counts toward consistency across three or more studies.'),
          h('li', {}, 'Sets overlap: the Reactome hierarchy repeats genes at several levels, and one group of genes (interferon-stimulated genes, ribosomal proteins, the proteasome) can move dozens of sets at once.'))),
        h('p', { class: 'note' }, 'The method was checked with shuffled labels, random gene sets and textbook results; the checks and their outcome, the one that failed included, are on the ', h('a', { href: '#benchmark' }, 'Benchmark page'), '.')),
      card('Sets that move most often', `number of the ${fmt(n.tier1)} within-study contrasts in which the set passes`, most,
        h('p', { class: 'note' }, 'Most contrasts are of infection and inflammation in blood, so interferon and antigen-presentation sets lead. A contrast is one disease, one study, one cell class.')),
      card('All gene sets', 'press a column title to sort',
        h('div', { class: 'controls' }, h('label', { class: 'f' }, 'Filter by name, part of Reactome or identifier', box),
          select('Show', [['moved', 'Sets with a result'], ['hallmark', 'Hallmark'], ['reactome', 'Reactome'], ['all', `All ${fmt(S.length)} sets`]], st.pathwaysShow, (v) => { st.pathwaysShow = v; draw(); }, 'pathways-show')),
        holder,
        h('p', { class: 'note' }, 'Raised and Lowered count within-study contrasts in which the set passes; Diseases counts the diseases among them. Sources: ',
          ext('https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp', `MSigDB Hallmark ${n.hallmark_release}`), ' and ', ext('https://reactome.org', `Reactome release ${n.reactome_release}`), ', both CC BY 4.0.'))];
  }
  async function setPage(arg) {
    const S = await sets(), s = S.find((x) => x.slug.toLowerCase() === String(arg).toLowerCase());
    if (!s) return [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Gene set'), h('h1', {}, 'No such gene set'), h('p', { class: 'lede' }, h('a', { href: '#pathways' }, 'All gene sets')))];
    const [P, R, MEM] = await Promise.all([passes(), repl(), json(L().members)]);
    const rows = (P.bySet.get(s.j) || []).slice().sort((a, b) => Math.abs(b.shift) - Math.abs(a.shift)), rr = R.filter((r) => r.s === s.j), genes = MEM[s.j], n = L().numbers;
    const head = h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Gene set'), h('h1', {}, s.name),
      h('p', { class: 'lede' }, `${COLL[s.coll]}${s.top && s.top !== s.name ? ', part of ' + s.top : ''}. ${fmt(s.n)} of its genes are in the atlas. `, ext(outLink(s), s.coll === 0 ? 'The set at MSigDB' : `${s.slug} at Reactome`)));
    /* per disease: classes in which the set is raised or lowered */
    const by = new Map(); for (const r of rows) { const o = by.get(r.c.disease) || by.set(r.c.disease, { up: new Set(), down: new Set() }).get(r.c.disease); (r.shift > 0 ? o.up : o.down).add(r.c.label); }
    const dis = [...by].map(([d, o]) => ({ d, up: o.up.size, down: o.down.size })), mx = Math.max(1, ...dis.map((x) => Math.max(x.up, x.down)));
    const bars = (key, color, title) => { const xs = dis.filter((x) => x[key]).sort((a, b) => b[key] - a[key]); return xs.length ? [{ group: title, color: color }, ...xs.map((x) => ({ label: x.d, value: x[key], kind: 'bar', color: color, href: '#disease-' + slug(x.d), text: fmt(x[key]) }))] : []; };
    const out = [head];
    out.push(card('Where it moves', 'within-study contrasts in which the set passes',
      rows.length ? h('p', {}, `Raised in ${fmt(s.up)} and lowered in ${fmt(s.down)} of the ${n.tier1} within-study contrasts, in ${s.dis} disease${s.dis === 1 ? '' : 's'}.`) : null,
      rows.length ? rowsChart([...bars('up', up(), 'Raised in patients: number of cell classes'), ...bars('down', down(), 'Lowered in patients: number of cell classes')], { min: 0, max: mx, unit: 'classes', digits: 0, table: false }) : null,
      table(resultCols(S, [{ name: 'Disease', get: (r) => h('a', { href: '#disease-' + slug(r.c.disease) }, r.c.disease) }, { name: 'Cell class', get: (r) => r.c.label }, { name: 'Study', get: (r) => studyName(r.c.study) }]), rows,
        { empty: 'This set passes in no within-study contrast.' }),
      h('p', { class: 'note' }, RULE + ' Shift: mean log2 fold change of the set\'s genes, each relative to genes of the same expression level.')));
    if (rr.length) out.push(card('Consistent across studies', 'three or more studies, the same direction in every one',
      table([{ name: 'Disease', get: (r) => h('a', { href: '#disease-' + slug(r.disease) }, r.disease) }, { name: 'Cell class', get: (r) => r.label }, { name: 'Direction', get: (r) => dirPill(r.dir) },
        { name: 'Studies', num: 1, get: (r) => fmt(r.studies) }, { name: 'Of them with own controls, passing', num: 1, get: (r) => fmt(r.within) }, { name: 'Median shift, log2', num: 1, get: (r) => signed(r.median) },
        { name: 'Smallest shift, log2', num: 1, get: (r) => f2(r.least) }], rr.sort((a, b) => b.studies - a.studies || Math.abs(b.median) - Math.abs(a.median))),
      h('p', { class: 'note' }, 'Studies without usable controls of their own are compared with the pooled healthy reference and count only here.')));
    /* the genes: those named behind a result first, with the number of results */
    const hits = new Map(); for (const r of rows) for (const g of r.genes) hits.set(g, (hits.get(g) || 0) + 1);
    const named = [...hits].sort((a, b) => b[1] - a[1]), rest = genes.filter((g) => !hits.has(g)).sort((a, b) => G.symbol[a].localeCompare(G.symbol[b]));
    out.push(card('Genes of the set', `${fmt(genes.length)} genes in the atlas`,
      named.length ? stack(h('p', { class: 'note' }, 'Named behind a result above, with the number of results in which the gene is one of the six largest changes that pass the gene test:'),
        h('div', { class: 'chips' }, named.map(([g, k]) => geneLink(g, `${G.symbol[g]} ${k}`)))) : null,
      stack(named.length ? h('p', { class: 'note' }, 'The other genes of the set:') : null, h('div', { class: 'chips' }, rest.map((g) => geneLink(g)))),
      h('p', { class: 'note' }, `Membership as the source lists it${s.coll === 0 ? ` (MSigDB Hallmark ${n.hallmark_release}, by gene symbol)` : ` (Reactome release ${n.reactome_release}, by Ensembl gene, lower levels of the hierarchy included)`}; genes outside the atlas's gene axis are left out.`)));
    return out;
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Pathways', after: 'disease',
    gene: (gi) => geneCard(gi),
    glance: (gi) => glance(gi),
    disease: (name) => diseaseCard(name),
    overview: () => { const n = L().numbers; return ['Pathways', 'Pathways', `${fmt(n.sets)} gene sets of Hallmark and Reactome in ${fmt(n.tier1)} comparisons of patients with the controls of their own study: a set counts when donors differ in it and when it moves more than random genes of the same expression level.`, '#pathways']; },
    pages: { pathways: (arg) => (arg ? setPage(arg) : index()) },
  });
})();
