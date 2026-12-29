/* Replicated findings: what holds for a gene in two cohorts or more, with none against. One rule over four kinds of
   comparison the atlas computes (single cells, clone against normal, bulk cohorts, survival). The gene page leads with
   these; a page of its own lists them by context; and every gene has a plain file for assistants and scripts. */
(() => {
  const ID = 'evidence', L = () => M.layers[ID];
  const UP = 'var(--pos)', DOWN = 'var(--neg)';
  /* shown: the findings of the context are listed as replicated (its kind reached the mark; for single cells under the third rule, the context itself did) */
  const ctxs = () => L().contexts.map(([kind, condition, context, cohorts, up, down, shown, chance, state], k) => ({ k, kind, condition, context, cohorts, up, down, chance, state: state || '', shown: shown === undefined ? !!L().kinds[kind].adopted : !!shown }));
  const WORD = { sc: ['studies', 'Single cells'], clone: ['studies', 'Clone against normal'], bulk: ['series', 'Bulk cohorts'], surv: ['cohorts', 'Survival'] };
  const dirWord = (f) => (f.kind === 'surv' ? (f.effect > 0 ? 'Shorter survival' : 'Longer survival') : f.effect > 0 ? 'Raised' : 'Lowered');
  const where = (f) => (f.kind === 'sc' ? `${f.condition}, ${f.context}` : f.kind === 'clone' ? cap(f.context) : f.kind === 'bulk' ? `${f.condition}, bulk` : `${f.condition}, higher expression`);
  const effText = (f) => (f.kind === 'surv' ? `median z ${signed(f.effect, 1)}` : `median log2 change ${signed(f.effect)}`);
  const stateText = (c) => (/^(not )?confirmed$/.test(c.state) ? ` The findings of release v1.5 here were looked up in cohorts read later: ${c.state}.` : c.state ? ' Not yet tested in cohorts read later.' : '');
  const sentence = (sym, f) => `${sym}: ${dirWord(f).toLowerCase()} in ${where(f)}; ${f.n} of ${f.tested} ${WORD[f.kind][0]} that tested it agree, none against; ${effText(f)}.`;

  async function read(gi) {
    const r = await layerRec(ID, gi); if (!r) return null;
    const K = L().k, W = L().w || 4, C = ctxs(), out = [];      // a finding takes W bytes; with five, the context has two (low byte first)
    for (let j = 0; j < K; j++) { const o = W * j, ci = W > 4 ? r[o] | (r[o + 1] << 8) : r[o]; if (ci === (W > 4 ? 65535 : 255)) break; const c = C[ci], hi = c.kind === 'surv' ? L().z_max : L().lfc_max;
      out.push({ ...c, n: r[o + W - 3], tested: r[o + W - 2], effect: dq(r[o + W - 1], -hi, hi) }); }
    return { list: out, total: r[W * K] };
  }
  const fileOf = (gi) => `${L().api.dir}/${gh(gi).slice(6)}.json`;

  /* ---------------------------------------------------------------- the lead of a gene page */
  async function strip(gi, jump) {
    const d = await read(gi); if (!d) return null;
    const n = L().numbers, box = h('div', { class: 'repl' + (d.total ? '' : ' none') });
    const head = h('div', { class: 'replhead' }, h('b', {}, d.total ? [h('span', { class: 'big' }, d.total), ` replicated finding${d.total > 1 ? 's' : ''}`] : 'No replicated finding'),
      h('span', {}, d.total ? 'seen in two cohorts or more, none against' : 'no difference of twofold or more passes the rule in two cohorts'), h('a', { href: '#evidence' }, 'The rule'));
    const chip = (f) => { const a = h('a', { class: 'rf ' + (f.effect > 0 ? 'up' : 'down'), href: gh(gi), onclick: (e) => { e.preventDefault(); jump(L().kinds[f.kind].panel); } },
      h('i', {}, f.kind === 'surv' ? (f.effect > 0 ? '−' : '+') : f.effect > 0 ? '▲' : '▼'), h('span', {}, h('b', {}, dirWord(f)), ` · ${where(f)}`), h('em', {}, `${f.n}/${f.tested}`));
      tipOn(a, () => [`${dirWord(f)} in ${where(f)}`, [`${f.n} of ${f.tested} ${WORD[f.kind][0]} that tested it agree; none shows the opposite`, effText(f), L().kinds[f.kind].name, f.state ? `release v1.5's findings here, in cohorts read later: ${f.state}` : null].filter(Boolean)]); return a; };
    const SHOW = 4, chips = d.list.map(chip);
    const more = chips.length > SHOW ? h('button', { type: 'button', class: 'mini', onclick: (e) => { box.classList.add('all'); e.currentTarget.remove(); } }, `${d.total - SHOW} more`) : null;
    chips.slice(SHOW).forEach((c) => c.classList.add('extra'));
    box.append(head);        // append() would write a missing node out as the word "null"
    if (d.total) box.append(h('div', { class: 'rfs' }, chips, more, d.total > d.list.length ? h('span', { class: 'rfnote' }, `and ${d.total - d.list.length} ${L().api ? "in the gene's file" : 'not listed here'}`) : null));
    box.dataset.findings = n.findings;
    return box;
  }

  /* the same numbers as text: for a note, a message, or an assistant */
  async function asText(gi) {
    const rec = await fetch(fileOf(gi)).then((r) => { if (!r.ok) throw new Error('HTTP ' + r.status); return r.json(); });
    const s = rec.gene.symbol, base = location.href.split('#')[0], out = [`# ${s} in the Blood Disease Cell Atlas`, '', `Source: ${base}${rec.gene.page} (built ${rec.built}; ${rec.gene.ensembl}). Numbers are computed from public data; research use.`, ''];
    const hr = rec.healthy_reference.highest;
    out.push('## Healthy reference', hr.length ? `Highest in ${hr.map(([c, v]) => `${c} (${v})`).join(', ')}; ${rec.healthy_reference.unit}, ${rec.healthy_reference.classes} classes.` : 'Not detected in any class.', '');
    out.push('## Replicated: two cohorts or more agree, none against');
    if (rec.replicated.length) for (const f of rec.replicated) out.push(`- ${f.direction} in ${f.condition}, ${f.context} (${f.kind}): ${f.cohorts_that_agree} of ${f.cohorts_that_tested} cohorts; ${'median_z' in f ? 'median z ' + f.median_z : 'median log2 change ' + f.median_log2_change}; ${f.cohorts.map(([c, v]) => `${c} ${v > 0 ? '+' : ''}${v}`).join(', ')}${f.context_tested_in_new_cohorts ? `; release v1.5's findings of this context in cohorts read later: ${f.context_tested_in_new_cohorts}` : ''}`);
    else out.push('- none: no difference of twofold or more passes the rule in two cohorts. Most conditions rest on one cohort, so this is not evidence of no change.');
    const sc = rec.single_cell;
    out.push('', `## Single cells, patients against controls of the same study (${sc.passes})`, `${sc.passing} of ${sc.tested} comparisons pass.` + (sc.strongest.length ? ' Strongest:' : ''));
    for (const r of sc.strongest.slice(0, 10)) out.push(`- ${r[1]}, ${r[2]} (${r[0]}, ${r[4]} patients, ${r[5]} controls): log2 change ${r[6] > 0 ? '+' : ''}${r[6]}, FDR ${r[7]}${r[8] ? '; read with care: a gene of another lineage, RNA of another population can carry it' : ''}`);
    const cl = rec.clone_against_normal.groups;
    if (cl.length) { out.push('', '## Clonal cells against the same person\'s normal cells'); for (const r of cl) out.push(`- ${r[1]}, ${r[2]} (${r[0]}, ${r[3]} people): log2 change ${r[4] > 0 ? '+' : ''}${r[4]}, FDR ${r[5]}${r[6] ? '' : ', does not pass'}`); }
    const bk = rec.bulk_cohorts;
    if (bk.strongest.length) { out.push('', `## Bulk cohorts, patients against controls of the same series (${bk.passes})`, `${bk.passing} of ${bk.tested} comparisons pass. Strongest:`);
      for (const r of bk.strongest.slice(0, 8)) out.push(`- ${r[2]}, ${r[1]} (${r[0]}, ${r[3]} patients, ${r[4]} controls): ${r[7] === 'log2' ? 'log2 change' : `change (${r[7]})`} ${r[5] > 0 ? '+' : ''}${r[5]}, FDR ${r[6]}`); }
    const su = rec.survival.cohorts;
    if (su.length) { out.push('', '## Survival, Cox z per standard deviation of expression (above 0: shorter survival)'); for (const r of su) out.push(`- ${r[1]}, ${r[2]} (${r[0]}, ${r[3]} patients, ${r[4]} events): z ${r[5] > 0 ? '+' : ''}${r[5]}`); }
    out.push('', `Full record: ${base}${fileOf(gi)}`);
    return out.join('\n');
  }
  function aiTools(gi) {
    if (!L().api) return null;
    const flash = (b, t) => { const old = b.textContent; b.textContent = t; setTimeout(() => (b.textContent = old), 1800); };
    return h('div', { class: 'aitools' },
      h('button', { type: 'button', class: 'mini', title: 'Copy this gene\'s evidence as text, with every number and its source, to paste into a note or an AI assistant', onclick: async (e) => { const b = e.currentTarget;
        try { b.disabled = true; await navigator.clipboard.writeText(await asText(gi)); flash(b, 'Copied'); } catch (err) { console.error(err); flash(b, 'Could not copy'); } finally { b.disabled = false; } } }, 'Copy for AI'),
      h('a', { class: 'btn mini', href: fileOf(gi), target: '_blank', rel: 'noopener', title: 'The same numbers as one plain file' }, 'JSON'));
  }

  /* the leading genes of one context, raised and lowered side by side */
  const cols = (kind) => [{ name: 'Gene', get: (r) => geneLink(r[0]) }, { name: cap(WORD[kind][0]), num: 1, get: (r) => `${r[1]} of ${r[2]}`, dots: (r) => [r[1], r[2]] }, { name: kind === 'surv' ? 'Median z' : 'Median log2 change', num: 1, get: (r) => signed(r[3], kind === 'surv' ? 1 : 2), bar: (r) => r[3], color: (r) => (r[3] > 0 ? UP : DOWN) }];
  const listsOf = (T) => (c) => h('div', { class: 'grid2' }, [['up', c.kind === 'surv' ? 'Shorter survival with higher expression' : 'Raised'], ['down', c.kind === 'surv' ? 'Longer survival with higher expression' : 'Lowered']].map(([key, t]) =>
    h('div', {}, h('h3', {}, t), T[c.k][key].length ? table(cols(c.kind), T[c.k][key]) : h('p', { class: 'empty' }, 'None.'))));

  /* ---------------------------------------------------------------- the lead of a disease page: what holds for this condition */
  const ofDisease = (name) => ctxs().filter((c) => c.condition === name && c.shown && c.up + c.down > 0).sort((a, b) => b.up + b.down - a.up - a.down);
  const DTITLE = 'What holds in more than one cohort';
  const part = (c) => (c.kind === 'bulk' ? 'bulk series' : c.kind === 'surv' ? 'survival' : c.context);
  function diseaseGlance(name) {
    const cs = ofDisease(name), kinds = L().kinds;
    if (cs.length) { const n = cs.reduce((s, c) => s + c.up + c.down, 0), c = cs[0];
      return [DTITLE, 'Replicated', `${fmt(n)} finding${n > 1 ? 's' : ''}`, `${cs.length > 1 ? `${cs.length} contexts; most in ${part(c)}` : cap(part(c))}: ${fmt(c.up)} raised, ${fmt(c.down)} lowered in ${c.cohorts} ${WORD[c.kind][0]}, none against`, PIC.split([[cs.reduce((q, x) => q + x.up, 0), 'var(--pos)'], [cs.reduce((q, x) => q + x.down, 0), 'var(--neg)']], n, 'Raised and lowered in patients')]; }
    const all = ctxs().filter((c) => c.condition === name);
    const why = all.some((c) => c.shown) ? 'two cohorts cover it, and no gene passes the rule in both'
      : all.some((c) => c.kind === 'sc') ? (kinds.sc.adopted ? 'two single-cell cohorts cover it; their agreement stays under five times chance' : 'two single-cell cohorts cover it; single cells are not shown as replicated in this build')
        : 'no two cohorts with controls of their own cover this condition';
    return ['#evidence', 'Replicated', 'No finding yet', why];
  }
  async function disease(name) {
    const cs = ofDisease(name); if (!cs.length) return null;
    const T = await json(L().tops), n = L().numbers, lists = listsOf(T), body = h('div', {}), total = cs.reduce((s, c) => s + c.up + c.down, 0);
    const label = (c) => (c.kind === 'bulk' ? 'Bulk series' : c.kind === 'surv' ? 'Survival' : c.kind === 'clone' ? cap(c.context) : c.context);
    const show = (ck) => { const c = cs.find((x) => x.k === +ck) || cs[0];
      body.replaceChildren(lists(c), h('p', { class: 'note keep' }, `${label(c)}: ${fmt(c.up)} ${c.kind === 'surv' ? 'with shorter' : 'raised'}, ${fmt(c.down)} ${c.kind === 'surv' ? 'with longer survival' : 'lowered'} in ${c.cohorts} ${WORD[c.kind][0]}; none shows the opposite.${stateText(c)} The first ${n.top} each way. `, h('a', { href: '#evidence' }, 'The rule and every condition'), '.')); };
    show(cs[0].k);
    return card(DTITLE, 'Two cohorts or more agree, none against',
      cs.length > 1 ? h('div', { class: 'controls' }, select('Kind and cell class', cs.map((c) => [c.k, `${label(c)} (${fmt(c.up + c.down)} findings, ${c.cohorts} ${WORD[c.kind][0]})`]), cs[0].k, show, 'ev-disease')) : null, body,
      h('p', { class: 'note' }, 'Each cohort must pass on its own at FDR 5% and a twofold change. '
        + (cs.some((c) => c.kind === 'bulk') ? 'Bulk series read whole tissue or one sorted fraction: a difference can come from the mix of cells in the sample as well as from a change inside a cell type. ' : '')
        + 'Listed: the most cohorts first, then the largest effect; loci without a gene name are in the release table only.'));
  }

  /* the confirmation test: the findings of one release in cohorts read after it; it shows or hides nothing.
     A second reading (c.second) holds only the contexts the first could not reach: each context is judged once. */
  function again() {
    const c = L().confirm; if (!c) return null;
    const s2 = c.second, b = c.both || { judged: c.judged, confirmed: c.confirmed, open: c.contexts - c.judged };
    const pc = (x) => (x == null ? '–' : (100 * x).toFixed(x < 0.1 ? 1 : 0) + '%');
    const row = (reading) => ([condition, context, findings, cohorts, pairs, hold, share, chance, fdr, state, now]) => ({ condition, context, findings, cohorts, pairs, hold, share, chance, fdr, state, now, reading });
    const later = new Set((s2 ? s2.rows : []).map((r) => r[0] + '|' + r[1]));
    const rows = c.rows.filter((r) => !later.has(r[0] + '|' + r[1])).map(row('first')).concat(s2 ? s2.rows.map(row('second')) : []);
    const judged = rows.filter((r) => r.state !== 'not tested yet'), open = rows.filter((r) => r.state === 'not tested yet');
    const pill = (r) => h('span', { class: 'pill' + (r.state === 'confirmed' ? ' ok' : '') }, r.state);
    const cohorts = c.cohorts.concat(s2 ? s2.cohorts : []);
    return card('Tested again in new cohorts', `${b.confirmed} of ${b.judged} contexts confirmed, ${open.length} not tested yet`,
      h('p', {}, `The ${fmt(c.findings)} single-cell findings of release v1.5 were frozen and then looked up once in cohorts that had not been read: ${c.new_cohorts} at first`
        + (s2 ? `, and the ${s2.new_cohorts} added with release v1.9 for the ${s2.contexts} contexts the first could not reach` : '') + '. A finding holds when the new patients differ the same way (t of 2 or more).'),
      L().kinds.sc.rule3 ? h('p', { class: 'note keep' }, (({ conditions: d, cohorts: k }) => `Why it was needed: the rule behind the list above had been judged through ${d.join(' and ')} and ${k === 1 ? 'one new cohort' : k + ' new cohorts'} alone.`)(L().kinds.sc.rule3.judged_on)) : null,
      judged.length ? table([{ name: 'Condition', get: (r) => h('b', {}, r.condition) }, { name: 'Cell class', get: (r) => r.context }, { name: 'New cohorts', num: 1, get: (r) => r.cohorts }, { name: 'Hold', num: 1, get: (r) => `${fmt(r.hold)} of ${fmt(r.pairs)}` },
        { name: 'Share', num: 1, get: (r) => pc(r.share) }, { name: 'By chance', num: 1, get: (r) => pc(r.chance) }, { name: 'FDR', num: 1, get: (r) => (r.fdr < 0.001 ? '< 0.001' : r.fdr.toFixed(3)) },
        ...(s2 ? [{ name: 'Reading', get: (r) => r.reading }] : []), { name: 'Outcome', get: pill }, ...(judged.some((r) => !r.now) ? [{ name: 'In the list today', get: (r) => (r.now ? 'yes' : 'no') }] : [])], judged) : null,
      h('p', { class: 'note' }, 'Confirmed: the share that holds is at least twice that of the 100 genes of most similar expression in the same comparison, at FDR 5%. A new cohort counts with five people or more on each side. ',
        ...(s2 ? ['Each plan was logged before its cohorts were read (', cited(c.file), ', ', cited(s2.file), ')'] : ['The plan was logged before the cohorts were looked for (', cited(c.file), ')']),
        '; the outcome changes nothing about which findings are listed. Findings that are new since v1.5 were not part of the test.'
        + (judged.some((r) => !r.now) ? ' A confirmed context can be missing from the list today: among twenty cohorts two agree by chance far more often than among three, and the list asks for five times that count.' : '')),
      s2 && s2.whole.length ? more('A condition as a whole, second reading', table([{ name: 'Condition', get: (r) => h('b', {}, r[0]) }, { name: 'Contexts judged', num: 1, get: (r) => r[1] }, { name: 'Hold', num: 1, get: (r) => `${fmt(r[3])} of ${fmt(r[2])}` },
        { name: 'Share', num: 1, get: (r) => pc(r[4]) }, { name: 'By chance', num: 1, get: (r) => pc(r[5]) }, { name: 'P', num: 1, get: (r) => (r[6] < 0.001 ? '< 0.001' : r[6].toFixed(3)) },
        { name: 'Twice chance and P < 0.01', get: (r) => (r[7] ? 'yes' : 'no') }], s2.whole)) : null,
      more('Cohort by cohort', table([{ name: 'Condition', get: (r) => r[0] }, { name: 'Cell class', get: (r) => r[1] }, { name: 'Study', get: (r) => studyName(r[2]) }, { name: 'Patients', num: 1, get: (r) => r[3] }, { name: 'Controls', num: 1, get: (r) => r[4] },
        { name: 'Hold', num: 1, get: (r) => `${fmt(r[7])} of ${fmt(r[6])}` }, { name: 'By chance', num: 1, get: (r) => pc(r[8]) }, { name: 'Counted', get: (r) => r[5] }], cohorts)),
      open.length ? more(`${open.length} contexts not tested yet`, table([{ name: 'Condition', get: (r) => r.condition }, { name: 'Cell class', get: (r) => r.context }, { name: 'Findings', num: 1, get: (r) => fmt(r.findings) }], open)) : null);
  }

  /* ---------------------------------------------------------------- the page of the layer */
  async function index() {
    const n = L().numbers, C = ctxs(), T = await json(L().tops), kinds = L().kinds, lists = listsOf(T);
    const section = (kind) => { const cs = C.filter((c) => c.kind === kind && c.shown && c.up + c.down > 0).sort((a, b) => b.up + b.down - a.up - a.down), k = kinds[kind];
      const out = C.filter((c) => c.kind === kind && !c.shown).sort((a, b) => b.up + b.down - a.up - a.down);
      if (!cs.length) return card(WORD[kind][1], null, h('p', { class: 'empty' }, 'No context with a finding.'));
      const name = (c) => (kind === 'clone' ? cap(c.context) : c.condition + (kind === 'sc' ? ', ' + c.context : '')), body = h('div', {});
      const show = (ck) => { const c = cs.find((x) => x.k === +ck) || cs[0];
        body.replaceChildren(lists(c), h('p', { class: 'note keep' }, `${name(c)}: ${fmt(c.up)} ${kind === 'surv' ? 'with shorter' : 'raised'}, ${fmt(c.down)} ${kind === 'surv' ? 'with longer survival' : 'lowered'} in ${c.cohorts} ${WORD[kind][0]}.${stateText(c)} The most cohorts first, then the largest effect; the first ${n.top} each way.`)); };
      show(cs[0].k);
      const numWord = (x) => ['no', 'one', 'two', 'three', 'four'][x] || String(x);
      const byChance = k.shuffled >= 1 ? `${fmt(Math.round(k.shuffled))} findings arise by chance against ${fmt(k.findings)} found: about one in ${Math.round(k.findings / k.shuffled)} may be a coincidence.`
        : `no finding arises by chance in the median of ${k.shuffles} shuffles, against ${fmt(k.findings)} found.`;
      return card(WORD[kind][1], `${fmt(k.findings)} findings in ${fmt(k.genes)} genes` + (cs.length > 1 ? `, ${cs.length} contexts` : `, ${name(cs[0]).toLowerCase()}`),
        cs.length > 1 ? h('div', { class: 'controls' }, select('Condition and cell class', cs.map((c) => [c.k, `${name(c)} (${fmt(c.up + c.down)} findings, ${c.cohorts} ${WORD[kind][0]})`]), cs[0].k, show, 'ev-' + kind)) : null, body,
        h('p', { class: 'note' }, `${k.name}. A cohort supports a finding at ${k.passes}; ${numWord(k.need)} cohorts or more must support it, and ${k.against}. ${cap(numWord(k.contexts))} context${k.contexts === 1 ? ' has' : 's have'} that many cohorts. With the genes of every cohort shuffled, ${byChance}`
          + (k.rule === 2 ? ' This kind missed the mark under the first rule and is shown under a second one that was written down before it was computed.' : '') + (k.extra ? ' ' + k.extra : '')),
        out.length ? more(`${out.length} contexts that are not kept`, table([{ name: 'Condition', get: (c) => c.condition }, { name: 'Cell class', get: (c) => c.context }, { name: cap(WORD[kind][0]), num: 1, get: (c) => c.cohorts },
          { name: 'Agreements', num: 1, get: (c) => fmt(c.up + c.down) }, { name: 'By chance', num: 1, get: (c) => fmt(Math.round(c.chance)) }], out)) : null); };
    const eg = (n.examples || ['CD19', 'LEF1', 'IFI27', 'MPO', 'NCAM1', 'ISG15']).filter((x) => x in SYM);
    const head = plate([h('span', { class: 'eyebrow' }, 'Replicated findings'), h('h1', {}, 'What holds in more than one cohort'),
      h('p', { class: 'lede' }, 'A difference seen in one study is a lead. Here: every difference that two cohorts or more show in the same direction, and none in the other.'),
      h('p', { class: 'small' }, 'Every gene page leads with its findings: ', h('span', { class: 'chips', style: 'display:inline-flex' }, eg.map((x) => h('a', { href: '#gene-' + x }, x)))),
      figureRow([fmt(n.findings), 'findings', `${fmt(n.three)} of them in three cohorts or more`], [fmt(n.genes), 'genes', `with a finding, of ${fmt(G.symbol.length)}`], [String(n.contexts), 'contexts', 'a condition and a cell class, or a condition, with two cohorts or more'], [fmt(Math.round(n.shuffled)), 'expected by chance', `median of ${n.shuffles} shuffles`])],
      h('div', { class: 'platepic big' }, findBox(), h('div', { class: 'pcap' }, h('p', {}, h('i', { class: 'dot', style: 'background:#ff7a96' }), 'raised in patients', h('i', { class: 'dot', style: 'background:#7aa2ff' }), 'lowered. One point per finding, one disc per condition.'))), true);
    return [head,
      card('The rule', null, items(
        topic('A finding', 'Two cohorts or more show the difference in one direction and none shows the opposite. Each cohort must pass on its own: FDR 5% and at least a twofold change. For the clone against normal cells, three studies must agree.'),
        topic('A cohort', 'A study of single cells, a bulk series, or a patient cohort with follow-up. Two deposits of the same people count once. Cohorts are different people, not always different laboratories.'),
        topic('What is left out', 'Sex-linked genes; in single cells, genes of another lineage for the cell class (free RNA); in the clone comparison, immunoglobulin genes, because the receptor defines the clone.'),
        topic('What a finding is not', 'A replicated difference, not a cause: two cohorts can share a treatment or an age range. And no finding is not no change: most conditions rest on one cohort.'))),
      kinds.sc.adopted ? section('sc') : null, again(),
      ...['clone', 'bulk', 'surv'].filter((k) => kinds[k].adopted).map(section),
      card('Every kind against chance', 'what is shown, and what is not',
        table([{ name: 'Kind of comparison', get: (r) => h('b', {}, r.name) }, { name: 'A cohort supports at', get: (r) => r.passes }, { name: 'Cohorts agree', num: 1, get: (r) => fmt(r.found) }, { name: 'By chance', num: 1, get: (r) => fmt(Math.round(r.shuffled)) },
          { name: 'Times chance', num: 1, get: (r) => (r.shuffled >= 1 ? (r.found / r.shuffled).toFixed(1) : 'over ' + n.mark) }, { name: 'Shown', get: (r) => (r.shown ? 'yes' : h('b', {}, 'no')) }],
          Object.values(kinds).flatMap((k) => k.rows.map((r) => ({ name: k.name, ...r }))), { all: true }),
        more('How the rules were fixed and judged', h('p', { class: 'note keep' }, cited(L().story)))),
      L().api ? card('For AI and scripts', 'the same numbers as plain files', h('p', {}, 'One file per gene, read without a browser: ', h('a', { href: fileOf(SYM.CD19 ?? 0), target: '_blank', rel: 'noopener' }, fileOf(SYM.CD19 ?? 0)), '. ',
        h('a', { href: 'llms.txt', target: '_blank', rel: 'noopener' }, 'llms.txt'), ' says what the files hold and how to cite them; ', h('a', { href: L().api.index, target: '_blank', rel: 'noopener' }, 'the index'), ' lists the rules and every context.'),
        h('p', { class: 'note' }, `${fmt(L().api.files)} gene files. A gene is named by its symbol as HGNC writes it, or by its Ensembl id. Each entry names its study or cohort, the number of people, the effect and the false discovery rate, so that a statement made from it can be checked. On a gene page, "Copy for AI" puts the same record on the clipboard as text.`)) : null,
    ];
  }

  (window.BDCA_LAYERS ||= []).push({
    id: ID, title: 'Replicated findings',
    strip, aiTools, disease, diseaseGlance,
    overview: () => { const n = L().numbers, c = L().confirm; return ['Evidence', 'Replicated findings', `${fmt(n.findings)} differences that two cohorts or more show the same way and none the other, in ${fmt(n.genes)} genes; each gene page leads with its own.`
      + (c ? ` Looked up in cohorts read later, ${(c.both || c).confirmed} of ${(c.both || c).judged} cell contexts were confirmed.` : ''), '#evidence']; },
    pages: { evidence: () => index() },
  });
})();
