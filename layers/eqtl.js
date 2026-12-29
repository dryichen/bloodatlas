/* Layer `eqtl`: variants that change the expression of a gene in blood and immune cells, and the GWAS signals that meet them.
   Data under data/x/eqtl (scripts/layers/eqtl_export.py; its header gives the byte layout): per gene a record of bytes,
   index.json (cell groups, datasets, studies, traits), g/NNN.json (trait links per gene), t/NN.json (genes per trait). */
(() => {
  const ID = 'eqtl';
  const L = () => M.layers[ID], N = () => L().numbers;
  const index = () => json(L().index);
  const links = async (gi) => (await json(`${L().gene_dir}/${pad3(Math.floor(gi / L().gene_chunk))}.json`))[gi] || { a: [], b: [] };
  const u16 = (b, o) => b[o] | (b[o + 1] << 8);
  const u32 = (b, o) => (b[o] | (b[o + 1] << 8) | (b[o + 2] << 16) | (b[o + 3] << 24)) >>> 0;
  const plural = (n, one, many) => `${fmt(n)} ${n === 1 ? one : many || one + 's'}`;
  const share = (x) => Math.round(x * 100) + '%';
  const CTX = { resting: 'Unstimulated cells', stimulated: 'Stimulated cells', other: 'Other samples' };

  /* ---- the record of one gene */
  async function read(gi) {
    const b = await layerRec(ID, gi);
    if (!b) return null;
    if (b[0] === 255) return { none: true };
    const Lr = L(), slots = [];
    Lr.slots.forEach((sl, k) => {
      const o = Lr.head + k * Lr.slot;
      if (b[o] === 255) return;
      const has = b[o + 1] > 0;
      slots.push({ sl, tested: b[o], ncs: b[o + 1], nst: b[o + 2], ds: has ? b[o + 3] : -1, pip: dq(b[o + 4], 0, 1), size: u16(b, o + 5), up: !!(b[o + 7] & 1), more: !!(b[o + 7] & 4), mlp: b[o + 8],
        rs: has ? u32(b, o + 9) : 0, chr: b[o + 13], pos: u32(b, o + 14), ref: b[o + 18], alt: b[o + 19], dist: u16(b, o + 20) });
    });
    return { tested: b[0], ncs: b[1], nst: b[2], t1: b[3], t2: b[4], t2o: b[5], notListed: b[6], below: b[7], slots };
  }

  /* ---- small texts */
  const chrName = (c) => (c <= 22 ? String(c) : c === 23 ? 'X' : c === 24 ? 'Y' : 'MT');
  const single = (v) => v >= 1 && v <= 4;
  function change(r) {
    if (r.ref === 255 || r.alt === 255) return '';
    if (single(r.ref) && single(r.alt)) return ' ACGT'[r.ref] + '>' + ' ACGT'[r.alt];
    const a = single(r.ref) ? 1 : r.ref - 100, b = single(r.alt) ? 1 : r.alt - 100;
    return b > a ? `insertion of ${plural(b - a, 'base')}` : a > b ? `deletion of ${plural(a - b, 'base')}` : `substitution of ${plural(a, 'base')}`;
  }
  const where = (r) => `chr${chrName(r.chr)}:${fmt(r.pos)}`;
  const rsLink = (rs) => h('a', { href: 'https://www.ncbi.nlm.nih.gov/snp/' + rs, rel: 'noopener' }, rs);
  const variant = (r) => h('span', { title: `${where(r)}, GRCh38${r.more ? '; the catalog lists more than one rsID for it' : ''}` }, r.rs ? rsLink('rs' + r.rs) : where(r), ' ', h('small', {}, change(r)));
  const distance = (r) => (r.dist === 65535 ? '–' : r.dist < 10 ? 'under 1 kb' : fmt(Math.round(r.dist / 10)) + ' kb');
  const pText = (v) => { if (v === 255) return '–'; if (v === 254) return `< 1e-${Math.round(L().p_max)}`; const x = dq(v, 0, L().p_max); return x >= 3 ? '1e-' + Math.round(x) : fp(Math.pow(10, -x)); };
  const gwasP = (x) => (x === null || x === undefined ? '–' : x >= 300 ? '< 1e-300' : '1e-' + Math.round(x));
  const studyText = (label) => label.replace(/_/g, ' ');
  function condition(d) {      // d = [id, study, group, context index, context, condition, donors, kind, sample group]
    if (d[4] === 'stimulated' && d[5] === 'naive') return 'activated (per its publication)';
    if (d[5] === 'naive' || d[5].toLowerCase() === 'untreated') return d[4] === 'resting, cultured' ? 'unstimulated, cultured' : 'unstimulated';
    return d[5].replace(/_/g, ' ');
  }
  const datasetText = (X, k) => { const d = X.datasets[k]; return `${studyText(X.studies[d[1]].study)} · ${condition(d)} · ${fmt(d[6])} donors${d[7] === 'single-cell' ? ' · single cell' : ''}`; };
  const cellsOf = (X, mask) => X.groups.filter((_, i) => mask & (1 << i));
  const cellsText = (X, mask, onlyStim) => { const g = cellsOf(X, mask); return short(g.join(', ') + (onlyStim ? ' (stimulated cells only)' : ''), 64); };
  const traitLink = (X, t) => h('a', { href: `#${ID}-${X.traits[t][11]}` }, cap(X.traits[t][0]));
  const kindOf = (X, t) => X.categories[X.traits[t][1]];
  const goesWith = (d) => (d === null || d === undefined ? h('span', { class: 'pill' }, 'not stated') : d > 0.5 ? h('span', { class: 'pill up' }, 'higher trait or risk') : d < -0.5 ? h('span', { class: 'pill down' }, 'lower trait or risk') : h('span', { class: 'pill' }, 'mixed'));
  const tenth = () => { const n = N(), r = n.median_single_cell / n.median_bulk; return r > 0.08 && r < 0.125 ? 'about a tenth' : `about ${share(r)}`; };
  const powerNote = () => { const n = N(); return `Single-cell datasets find ${tenth()} of the genes that bulk datasets of the same size find (median ${fmt(n.median_single_cell)} against ${fmt(n.median_bulk)} genes with a credible set at 100 to 300 donors)`; };

  /* ---- (a) where a nearby variant changes the expression of the gene */
  function signalBlock(gi, R, X) {
    const n = N(), sym = G.symbol[gi], out = [];
    const cols = [
      { name: 'Cells', get: (r) => r.sl.group },
      { name: 'Datasets with a signal', num: 1, get: (r) => `${r.ncs} of ${r.tested}` },
      { name: 'Studies', num: 1, get: (r) => r.nst },
      { name: 'Largest dataset with a signal', get: (r) => datasetText(X, r.ds) },
      { name: 'Lead variant', get: (r) => variant(r) },
      { name: 'From the gene start', num: 1, get: (r) => distance(r) },
      { name: 'PIP', num: 1, get: (r) => f2(r.pip) },
      { name: 'Variants in the set', num: 1, get: (r) => (r.size === 65535 ? '–' : fmt(r.size)) },
      { name: 'Alternative allele', get: (r) => h('span', { class: 'pill ' + (r.up ? 'up' : 'down') }, r.up ? 'raises expression' : 'lowers expression') },
      { name: 'P', num: 1, get: (r) => pText(r.mlp) },
    ];
    out.push(h('h3', {}, 'Where a nearby variant changes its expression'),
      h('p', { class: 'note' }, `An expression QTL is a variant near a gene whose alleles go with different amounts of its RNA. Fine-mapping turns each signal into a credible set: the group of variants that holds the causal one with 95% probability. The lead variant is the member with the highest posterior probability (PIP). ${fmt(n.datasets)} datasets of ${n.studies} studies, ${n.donors_min} to ${fmt(n.donors_max)} donors each; a row is one cell group, and its variant is the lead of the strongest credible set in the largest dataset that has one.`),
      h('div', { class: 'tiles' }, tile(`${R.ncs} of ${R.tested}`, 'datasets with a credible set', `of the datasets that tested ${sym}`), tile(fmt(R.nst), R.nst === 1 ? 'study with a credible set' : 'studies with a credible set'),
        tile(fmt(R.t1), R.t1 === 1 ? 'trait linked by tier 1' : 'traits linked by tier 1', 'a GWAS lead variant in a credible set'), tile(fmt(R.t2), R.t2 === 1 ? 'trait linked by tier 2' : 'traits linked by tier 2', 'colocalization, firmer set')));
    if (!R.ncs) out.push(h('p', { class: 'empty' }, `No credible set for ${sym} in any of the ${R.tested} datasets that tested it.`));
    for (const c of Object.keys(CTX)) {
      const all = R.slots.filter((r) => r.sl.context === c), rows = all.filter((r) => r.ncs > 0), without = all.filter((r) => !r.ncs);
      if (!all.length) continue;
      out.push(h('p', { class: 'note' }, h('b', {}, CTX[c] + '. '),
        c === 'resting' ? 'Cells measured as they were taken, or kept in culture without a stimulus.' : c === 'stimulated' ? 'Cells exposed to a stimulus in culture (the dataset names it).' : 'Samples that are neither: whole blood of patients with sepsis, and precursors of macrophages grown from iPS cells.',
        without.length ? ` Tested without a credible set: ${without.map((r) => `${r.sl.group} (${plural(r.tested, 'dataset')})`).join(', ')}.` : ''));
      if (rows.length) out.push(table(cols, rows));
    }
    out.push(h('p', { class: 'note' }, `The direction is that of the alternative allele of the reference genome in the dataset named; effect sizes are in the units of each dataset and are not compared. ${powerNote()}, so a missing row or a low count says little about a cell type, and nothing here is a statement about cell-type specificity. Macrophages (iPSC-derived) were grown from induced pluripotent stem cells and are not primary cells; the whole blood of patients with sepsis is kept apart from that of healthy donors. One study (DICE) is counted as stimulated because its publication describes activated CD4 T cells, although the catalog labels its datasets as unstimulated.`));
    return out;
  }

  /* ---- (b) the GWAS signals that meet an expression signal of the gene */
  const byKind = (X, rows, strength) => [...rows].sort((p, q) => X.traits[p[0]][1] - X.traits[q[0]][1] || strength(q) - strength(p));
  const fold = (cols, rows, n, word) => [table(cols, rows.slice(0, n)), rows.length > n ? h('details', { class: 'tbl' }, h('summary', {}, `All ${fmt(rows.length)} ${word}`), table(cols, rows)) : null];
  function tier1Cols(gi, X) {
    const sym = G.symbol[gi];
    return [
      { name: 'Trait', get: (r) => traitLink(X, r[0]) }, { name: 'Kind', get: (r) => kindOf(X, r[0]) },
      { name: 'Lead variants', num: 1, get: (r) => r[1] }, { name: 'Best PIP', num: 1, get: (r) => f2(r[2]) },
      { name: 'Strongest variant', get: (r) => (r[11] ? h('span', { title: `in ${datasetText(X, r[12])}; the credible set has ${plural(r[13], 'variant')}; its alternative allele ${r[14] ? 'raises' : 'lowers'} expression of ${sym}` }, rsLink(r[11])) : '–') },
      { name: 'Cells', get: (r) => cellsText(X, r[5], r[6]) }, { name: 'Datasets', num: 1, get: (r) => r[3] }, { name: 'Studies', num: 1, get: (r) => r[4] },
      { name: 'GWAS P', num: 1, get: (r) => gwasP(r[7]) },
      { name: 'Gene by position', get: (r) => (r[8] ? 'this gene' : h('span', {}, h('span', { class: 'pill' }, 'not this gene'), r[10].length ? [' filed under ', r[10].map((g, k) => [k ? ', ' : '', h('a', { href: gh(g) }, G.symbol[g])])] : ' filed under a gene outside the atlas',
        r[9] ? ` (${sym} is listed for the trait through another variant)` : '')) },
    ];
  }
  function tier2Cols(X) {
    return [
      { name: 'Trait', get: (r) => traitLink(X, r[0]) }, { name: 'Kind', get: (r) => kindOf(X, r[0]) },
      { name: 'GWAS loci', num: 1, get: (r) => r[2] }, { name: 'Best H4', num: 1, get: (r) => f2(r[3]) },
      { name: 'Cells', get: (r) => cellsText(X, r[6], r[8]) }, { name: 'Datasets', num: 1, get: (r) => r[4] }, { name: 'Studies', num: 1, get: (r) => r[5] },
      { name: 'Higher expression goes with', get: (r) => goesWith(r[7]) },
      { name: 'Tier 1 for the same trait', get: (r) => (r[10] === 2 ? h('span', { class: 'yes' }, 'yes') : r[10] === 1 ? 'below the rule' : h('span', { class: 'no' }, 'no')) },
      { name: 'Listed here by position', get: (r) => (r[9] ? 'yes' : h('span', { class: 'pill' }, 'no')) },
    ];
  }
  function traitBlock(gi, R, X, K) {
    const n = N(), sym = G.symbol[gi], out = [];
    const a = byKind(X, K.a, (r) => r[2]), firm = byKind(X, K.b.filter((r) => r[1] === 1), (r) => r[3]), other = byKind(X, K.b.filter((r) => r[1] === 0), (r) => r[3]);
    const linked = new Set([...a, ...firm].map((r) => r[0])), notListed = new Set([...a, ...firm].filter((r) => !r[9]).map((r) => r[0]));
    out.push(h('h3', {}, 'GWAS signals that meet an expression signal of this gene'));
    if (!linked.size && !other.length) {
      out.push(h('p', { class: 'empty' }, `No lead variant of a blood trait, blood disease, immune-mediated disease or infection sits in a credible set of ${sym} with a posterior probability of ${n.pip} or more, and no GWAS signal colocalizes with one at H4 of ${n.h4} or more.`
        + (R.below ? ` For ${plural(R.below, 'trait')} a lead variant is a member of a credible set below that rule; they are not listed.` : '')));
      return out;
    }
    out.push(h('p', {}, h('b', {}, `${plural(linked.size, 'trait')} linked to ${sym} through its expression. `),
      notListed.size ? `For ${notListed.size === linked.size ? (linked.size === 1 ? 'it' : 'all of them') : fmt(notListed.size) + ' of them'}, the Human genetics card does not list ${sym}: by position the signal belongs to another gene, and the expression signal is what points here.`
        : linked.size ? `The Human genetics card already lists ${sym} for ${linked.size === 1 ? 'it' : 'all of them'} by position; the expression signal is a second kind of evidence for the same gene.` : ''));
    out.push(h('p', { class: 'note' }, h('b', {}, 'Tier 1: a GWAS lead variant inside a credible set. '), `Counted when a lead variant that the GWAS Catalog reports for the trait (P at or below 5e-8) is a member of a credible set of ${sym} with a posterior probability of ${n.pip} or more in that set. This is an overlap of a reported lead variant with a fine-mapped expression signal. It is not a colocalization test: the GWAS signal itself is not fine-mapped here, and ${share(n.t1_share_variants_with_more_than_one_gene)} of such variants sit in the credible sets of more than one gene.`));
    if (a.length) out.push(...fold(tier1Cols(gi, X), a, 10, 'traits of tier 1'));
    else out.push(h('p', { class: 'empty' }, `No trait at this rule.${R.below ? ` For ${plural(R.below, 'trait')} a lead variant is a member of a credible set of ${sym} with a lower probability; they are not listed.` : ''}`));
    out.push(h('p', { class: 'note' }, h('b', {}, 'Tier 2: colocalization. '), `The Open Targets Platform (release ${n.ot_release}) fine-maps the GWAS itself and compares each of its signals with the expression signals of the same datasets. Counted at a posterior probability of one shared causal variant (H4) of ${n.h4} or more. Listed here: GWAS that were fine-mapped from their summary statistics. A colocalization says that the two signals probably share a causal variant. It does not show that ${sym} mediates the trait: ${share(n.t2_share_loci_with_more_than_one_gene)} of the GWAS loci colocalize with more than one gene.`));
    if (firm.length) out.push(...fold(tier2Cols(X), firm, 10, 'traits of tier 2'));
    else out.push(h('p', { class: 'empty' }, 'No colocalization with a GWAS that was fine-mapped from summary statistics.'));
    if (other.length) out.push(h('details', { class: 'tbl' }, h('summary', {}, `${plural(other.length, 'further trait')} whose colocalization rests on the Platform's other fine-mapping (from the lead variant and linkage disequilibrium, without summary statistics): the weaker kind`), table(tier2Cols(X), other)));
    out.push(h('p', { class: 'note' }, `"Higher expression goes with": the sign of the trait effect relative to the expression effect at the shared variants, averaged over the datasets; it is an association at those variants, not an effect of the RNA on the trait. Traits are blood diseases, immune-mediated diseases, blood-cell traits and infections, in that order. `,
      h('a', { href: '#' + ID }, 'All traits, datasets and studies'), '.'));
    return out;
  }

  async function gene(gi) {
    const R = await read(gi);
    if (!R) return null;
    const n = N(), sym = G.symbol[gi];
    const src = `eQTL Catalogue ${n.release}; NHGRI-EBI GWAS Catalog; Open Targets Platform ${n.ot_release}`;
    if (R.none) return card('Expression QTL', src, h('p', { class: 'empty' }, `${sym} was not tested in any of the ${fmt(n.datasets)} datasets: too little of its RNA in these cells, or not among the genes they quantify. That is no value, not an absence of genetic control.`));
    const [X, K] = await Promise.all([index(), links(gi)]);
    return card('Expression QTL', src, ...signalBlock(gi, R, X), ...traitBlock(gi, R, X, K));
  }

  async function glance(gi) {
    const R = await read(gi);
    if (!R || R.none || !(R.t1 + R.t2)) return null;
    const [X, K] = await Promise.all([index(), links(gi)]);
    const a = K.a, firm = K.b.filter((r) => r[1] === 1), names = new Set([...a, ...firm].map((r) => r[0]));
    const best = [...names].sort((p, q) => X.traits[p][1] - X.traits[q][1] || (a.some((r) => r[0] === q) + firm.some((r) => r[0] === q)) - (a.some((r) => r[0] === p) + firm.some((r) => r[0] === p)))[0];
    const b1 = a.find((r) => r[0] === best), b2 = firm.find((r) => r[0] === best);
    const head = `${plural(names.size, 'trait')} linked through expression`;
    const detail = [`${X.traits[best][0]}: ${[b1 ? `lead variant in a credible set (PIP ${f2(b1[2])})` : null, b2 ? `colocalization (H4 ${f2(b2[3])})` : null].filter(Boolean).join(' and ')}`,
      R.notListed ? `for ${plural(R.notListed, 'trait')} this is not the gene the signal is filed under by position` : 'the same gene as by position'].join('; ');
    return [ID, 'Expression QTL', head, detail, PIC.units([[names.size, 'var(--link)']], head)];
  }

  function overview() {
    const n = N();
    return ['Genetics', 'Expression QTL and GWAS', `Fine-mapped expression signals of ${fmt(n.genes_with_cs)} genes in ${fmt(n.datasets)} datasets of blood and immune cells. For ${fmt(n.linked_pairs)} pairs of a gene and a trait, a GWAS lead variant sits in such a signal or the two colocalize; ${fmt(n.linked_pairs_not_listed)} of these pairs are not found by position.`, '#' + ID];
  }

  /* ---- pages: #eqtl (traits, studies) and #eqtl-<trait> (the genes of one trait) */
  function rules() {
    const n = N();
    return card('How a gene is linked to a trait', 'two tiers, kept apart',
      h('div', { class: 'tiles' }, tile(fmt(n.leads_supported), 'GWAS lead variants in a credible set', `of ${fmt(n.gwas_lead_variants)}, at PIP ${n.pip} or more`), tile(fmt(n.t1_pairs), 'gene and trait pairs, tier 1', `${fmt(n.t1_genes)} genes`),
        tile(fmt(n.t2_pairs), 'gene and trait pairs, tier 2', `${fmt(n.t2_genes)} genes; firmer set`), tile(fmt(n.linked_pairs_not_listed), 'linked pairs not found by position', `of ${fmt(n.linked_pairs)} linked by either tier`)),
      h('p', { class: 'note' }, h('b', {}, 'Tier 1. '), `A lead variant that the GWAS Catalog reports for the trait (P at or below 5e-8) is a member of a credible set of the gene's expression, with a posterior probability of ${n.pip} or more in that set. An overlap of a reported lead variant with a fine-mapped expression signal is not a colocalization test: the GWAS signal is not fine-mapped, and ${share(n.t1_share_variants_with_more_than_one_gene)} of such variants sit in the credible sets of more than one gene.`),
      h('p', { class: 'note' }, h('b', {}, 'Tier 2. '), `The Open Targets Platform fine-maps the GWAS and compares each signal with the expression signals of the same datasets (${n.t2_datasets_covered} of the ${n.datasets} are in its release ${n.ot_release}); a pair counts at H4 of ${n.h4} or more. The firmer set uses GWAS fine-mapped from summary statistics; ${fmt(n.t2_pairs_other)} further pairs rest on fine-mapping from the lead variant and linkage disequilibrium and are marked. A colocalization does not show that the gene mediates the trait: ${share(n.t2_share_loci_with_more_than_one_gene)} of the GWAS loci colocalize with more than one gene.`),
      h('p', { class: 'note' }, `By position: the gene a lead variant lies in, or the nearer of its two neighbors, as the Human genetics card of a gene shows it. ${powerNote()}: that a gene has no signal in a cell type says little, and no statement about cell-type specificity is made.`));
  }
  async function vIndex() {
    const X = await index(), n = N();
    const traits = X.traits.map((t, k) => ({ t, k })).filter((x) => x.t[12] > 0);
    const tcols = [
      { name: 'Trait', get: (r) => h('a', { href: `#${ID}-${r.t[11]}` }, cap(r.t[0])) }, { name: 'Kind', get: (r) => X.categories[r.t[1]] },
      { name: 'GWAS lead variants', num: 1, get: (r) => fmt(r.t[2]) }, { name: 'In a credible set at the rule', num: 1, get: (r) => fmt(r.t[4]) },
      { name: 'Genes by position', num: 1, get: (r) => fmt(r.t[5]) }, { name: 'Genes by tier 1', num: 1, get: (r) => fmt(r.t[6]) }, { name: 'of which not by position', num: 1, get: (r) => fmt(r.t[7]) },
      { name: 'Genes by tier 2, firmer set', num: 1, get: (r) => fmt(r.t[8]) }, { name: 'Genes by tier 2, any', num: 1, get: (r) => fmt(r.t[9]) },
    ];
    const scols = [
      { name: 'Study', get: (r) => studyText(r.study) }, { name: 'Cells', get: (r) => short(r.groups.map((g) => X.groups[g]).join(', '), 60) },
      { name: 'Datasets', num: 1, get: (r) => r.datasets }, { name: 'of which stimulated', num: 1, get: (r) => r.stimulated }, { name: 'Donors, largest dataset', num: 1, get: (r) => fmt(r.donors) },
      { name: 'Measured', get: (r) => `${r.kind}, ${r.quant.replace('ge', 'RNA-seq')}` }, { name: 'What the samples are', get: (r) => short(r.note || 'primary cells', 90) },
      { name: 'Publication', get: (r) => (r.doi ? h('a', { href: 'https://doi.org/' + r.doi, rel: 'noopener', title: r.title }, r.doi) : 'none listed') },
    ];
    const gcols = [{ name: 'Cells', get: (r) => r.group }, { name: 'Condition', get: (r) => CTX[r.context] }, { name: 'Datasets', num: 1, get: (r) => r.datasets }, { name: 'Studies', num: 1, get: (r) => r.studies },
      { name: 'Donors, largest dataset', num: 1, get: (r) => fmt(r.donors) }, { name: 'Measured', get: (r) => r.kind }];
    return [
      h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Human genetics'), h('h1', {}, 'Expression QTL and GWAS'),
        h('p', { class: 'lede' }, `Which gene does an association signal act through? Position names the nearest gene. Here a signal is tied to a gene when it meets a variant that changes that gene's expression in blood or immune cells: ${fmt(n.credible_sets)} fine-mapped expression signals of ${fmt(n.genes_with_cs)} genes in ${fmt(n.datasets)} datasets, set against the lead variants of ${fmt(n.traits)} blood and immune traits.`)),
      rules(),
      card('Traits', `${fmt(traits.length)} of ${fmt(n.traits)} traits with at least one linked gene; select one for its genes`, table(tcols, traits),
        h('p', { class: 'note' }, 'Blood diseases first, then immune-mediated diseases, blood-cell traits and infections; within a kind by the number of cataloged lead variants. "In a credible set at the rule": lead variants that are members of a credible set of any gene with a posterior probability at or above the rule.')),
      card('Studies', `${n.studies} studies of the eQTL Catalogue ${n.release}, uniformly processed there`, table(scols, X.studies),
        h('p', { class: 'note' }, `Fine-mapping by SuSiE, done by the catalog. Left out: IBDverse, whose table does not say whether a cell type came from gut biopsies or from blood. Ancestry was assigned by the catalog for ${n.ancestry_studies} of the studies only; ${share(n.ancestry_european)} of those donors are of European ancestry.`)),
      card('Cell groups and conditions', `${fmt(n.datasets_resting)} unstimulated, ${fmt(n.datasets_stimulated)} stimulated and ${fmt(n.datasets_other)} other datasets`, table(gcols, L().slots),
        h('p', { class: 'note' }, 'Macrophages (iPSC-derived) were grown from induced pluripotent stem cells and are not counted with primary macrophages. Whole blood of patients with sepsis is kept apart from that of healthy donors. Other samples also hold the precursors of iPSC-derived macrophages.')),
    ];
  }
  async function vTrait(arg) {
    const X = await index(), n = N();
    const t = X.traits.findIndex((x) => x[11].toLowerCase() === arg.toLowerCase());
    if (t < 0) return [h('div', { class: 'head' }, h('h1', {}, 'Trait not found'), h('p', { class: 'lede' }, `No trait named ${arg}. `, h('a', { href: '#' + ID }, 'All traits'), '.'))];
    const T = X.traits[t];
    let all = [], gone = false;
    if (T[10] >= 0) {
      if (!L().trait_dir) gone = true;                        /* a copy of the data served without the trait files */
      else try { all = (await json(`${L().trait_dir}/${String(T[10]).padStart(2, '0')}.json`))[t] || []; } catch (e) { gone = true; }
    }
    if (gone) {
      return [h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, 'Human genetics'), h('h1', {}, cap(T[0])),
        h('p', { class: 'lede' }, `${X.categories[T[1]]}; ${fmt(T[2])} lead variants in the GWAS Catalog, ${fmt(T[6])} genes linked by tier 1 and ${fmt(T[9])} by tier 2.`)),
      card('The gene list of this trait is not in this copy of the data', 'every gene page keeps its own links',
        h('p', { class: 'note' }, 'The copy served here leaves the per-trait files out; the Data page says what else it leaves out. Open a gene to see the traits linked to it, or ',
          h('a', { href: '#' + ID }, 'the table of all traits'), '.'))];
    }
    const show = st.eqtlShow || 'all';
    const rows = all.filter((r) => (show === 'new' ? !r[9] : show === 'both' ? r[1] > 0 && r[4] > 0 : show === 'firm' ? r[1] > 0 || r[4] === 1 : true));
    const cols = [
      { name: 'Gene', get: (r) => geneLink(r[0]) },
      { name: 'Tier 1: lead variants in a credible set', num: 1, get: (r) => (r[1] ? r[1] : '–') }, { name: 'Best PIP', num: 1, get: (r) => (r[1] ? f2(r[2]) : '–') },
      { name: 'Tier 2: colocalizing GWAS loci', num: 1, get: (r) => (r[4] ? r[5] : '–') }, { name: 'Best H4', num: 1, get: (r) => (r[4] ? f2(r[6]) : '–') },
      { name: 'GWAS fine-mapped from', get: (r) => (r[4] === 1 ? 'summary statistics' : r[4] === 2 ? h('span', { class: 'no' }, 'lead variant and LD (weaker)') : '–') },
      { name: 'Higher expression goes with', get: (r) => (r[4] ? goesWith(r[8]) : '–') },
      { name: 'Cells', get: (r) => cellsText(X, r[10], false) },
      { name: 'Listed by position', get: (r) => (r[9] ? 'yes' : h('span', { class: 'pill' }, 'no')) },
    ];
    const both = all.filter((r) => r[1] > 0 && r[4] > 0).length, fresh = all.filter((r) => !r[9]).length, FIRST = 150;
    const rest = rows.slice(FIRST), more = rest.length ? h('details', { class: 'tbl', ontoggle: (e) => { const d = e.currentTarget; if (d.open && d.children.length < 2) d.append(table(cols, rest)); } }, h('summary', {}, `The other ${fmt(rest.length)} genes`)) : null;
    return [
      h('div', { class: 'head' }, h('span', { class: 'eyebrow' }, X.categories[T[1]]), h('h1', {}, cap(T[0])),
        h('p', { class: 'lede' }, `Genes tied to this trait because one of its association signals meets a variant that changes the gene's expression in blood or immune cells. `, h('a', { href: '#' + ID }, 'All traits and the rules'), '.')),
      h('div', { class: 'tiles' }, tile(fmt(T[2]), 'GWAS lead variants', `${fmt(T[4])} in a credible set at PIP ${n.pip} or more`), tile(fmt(T[5]), 'genes by position', 'Human genetics card'),
        tile(fmt(T[6]), 'genes by tier 1', `${fmt(T[7])} not by position`), tile(fmt(T[8]), 'genes by tier 2', `firmer set; ${fmt(T[9])} with the weaker kind`), tile(fmt(both), 'genes by both tiers')),
      card('Genes linked through expression', `${plural(all.length, 'gene')}; ${all.length === 1 ? (fresh ? 'not listed' : 'also listed') : `${fmt(fresh)} of them not listed`} for this trait by position`,
        h('div', { class: 'controls' }, select('Show', [['all', 'every linked gene'], ['both', 'linked by both tiers'], ['firm', 'tier 1, or tier 2 from summary statistics'], ['new', 'not listed by position']], show, (v) => { st.eqtlShow = v; render(); }, 'eqtl-show')),
        table(cols, rows.slice(0, FIRST), { empty: 'No gene with this choice.' }), more,
        h('p', { class: 'note' }, `Tier 1: a lead variant of the trait is a member of a credible set of the gene's expression with a posterior probability of ${n.pip} or more; an overlap, not a colocalization test. Tier 2: a fine-mapped signal of the trait colocalizes with an expression signal of the gene at H4 of ${n.h4} or more (Open Targets Platform ${n.ot_release}); it does not show that the gene mediates the trait, and ${share(n.t2_share_loci_with_more_than_one_gene)} of GWAS loci colocalize with more than one gene. Genes linked by both tiers come first, then by the strength of the evidence; every gene listed meets one of the two rules. Genes of the X chromosome are kept: an association signal is not an expression contrast between groups of people. ${powerNote()}, so the cells named are those in which a signal was found, not the only ones in which the gene is controlled.`)),
    ];
  }
  const page = (arg) => (arg ? vTrait(arg) : vIndex());

  (window.BDCA_LAYERS ||= []).push({ id: ID, title: 'Expression QTL', after: 'genetics', gene, glance, overview, pages: { [ID]: page } });
  /* A page opened directly at #eqtl: the first render chooses its view before the layers are loaded and falls back to the overview.
     Draw again once the layers are in place (nothing happens when the page is already the right one). */
  if (/^#eqtl(-|$)/.test(location.hash)) {
    const again = () => { if (!PLUG.length) return setTimeout(again, 25); if (/^#eqtl(-|$)/.test(location.hash) && !lastKey.startsWith(ID + '|')) render(); };
    setTimeout(again, 0);
  }
})();
