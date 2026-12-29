/* Layer `targets`: is the protein at the cell surface, and which drugs act on it.
   Data under data/x/targets (scripts/layers/targets_export.py): 3 bytes per gene, finder.json, drugs.json. */
(() => {
  const L = () => M.layers.targets;
  const CSPA = ['not found', 'found, high confidence', 'found, putative', 'found, but called unspecific'];
  const UNI = ['not placed at the cell membrane with an extracellular domain or a GPI anchor', 'cell membrane, with an extracellular domain', 'cell membrane, held by a GPI anchor', 'cell membrane, with an extracellular domain and a GPI anchor'];
  const plural = (n, one, many) => `${fmt(n)} ${n === 1 ? one : many || one + 's'}`;

  async function drugsOf(gi) {
    const D = await json(L().detail);
    return (D.genes[gi] || []).map(([d, m]) => { const x = D.drugs[d];
      return { name: D.names[d], kind: D.modalities[x[0]], mech: D.mechanisms[m], all: x[1], bi: x[2], blood: x[3], nbi: x[4], ind: x[5].map(([a, r]) => [D.diseases[a], D.labels[r]]), lab: D.labels }; });
  }
  const stage = (lab, r) => (r < 0 ? '–' : r === 10 ? h('span', { class: 'yes' }, lab[r]) : lab[r]);

  function surfaceBlock(gi, b) {
    if (b[0] === 255) return [h('h3', {}, 'At the cell surface?'), h('p', { class: 'empty' }, `${G.symbol[gi]} is not a protein-coding gene: there is no surface call.`)];
    const verdict = b[0] === 2 ? 'Yes, by both sources.' : b[0] === 1 ? 'Yes, by one of the two sources.' : 'Not called a surface protein.';
    const rows = [
      { src: 'Cell Surface Protein Atlas', what: 'proteins captured from the surface of 41 human cell types and read by mass spectrometry', says: CSPA[b[1]], yes: b[1] === 1 },
      { src: 'UniProt, reviewed entry', what: 'where the protein is annotated to be, and how it sits in the membrane', says: UNI[b[2]], yes: b[2] > 0 },
    ];
    return [h('h3', {}, 'At the cell surface?'),
      h('p', {}, h('b', {}, verdict), ' A source counts when the atlas holds the protein in its high-confidence set, or when UniProt places it at the cell membrane with an extracellular domain or a GPI anchor.'),
      table([{ name: 'Source', get: (r) => r.src }, { name: 'What it holds', get: (r) => r.what }, { name: `${G.symbol[gi]}`, get: (r) => r.says }, { name: 'Counts', get: (r) => h('span', { class: r.yes ? 'yes' : 'no' }, r.yes ? 'yes' : 'no') }], rows),
      h('p', { class: 'note' }, 'Where the protein can be, not on which blood cell it is: for that see the surface-protein and expression cards above. The atlas sees glycoproteins of the cell types it sampled, so a protein it missed is not thereby inside the cell. A third list, the predicted surfaceome SURFY, is not used in this release.')];
  }

  function drugBlock(gi, ds) {
    const n = L().numbers;
    if (!ds.length) return [h('h3', {}, 'Drugs that act on it'), h('p', { class: 'empty' }, `No drug in clinical development names ${G.symbol[gi]} in its curated mechanism of action (${fmt(n.targets)} genes have one).`)];
    const cols = [
      { name: 'Drug', get: (r) => r.name },
      { name: 'Kind of molecule', get: (r) => r.kind },
      { name: 'Mechanism', get: (r) => short(r.mech, 60) },
      { name: 'Highest phase, any disease', get: (r) => stage(r.lab, r.all) },
      { name: 'Highest phase, blood or immune disease', get: (r) => stage(r.lab, r.bi) },
      { name: 'Blood and immune indications', get: (r) => (r.ind.length ? short(r.ind.slice(0, 3).map(([d, st_]) => `${d} (${st_})`).join('; ') + (r.nbi > 3 ? `; and ${r.nbi - 3} more` : ''), 110) : '–') },
    ];
    const first = ds.slice(0, 12), rest = ds.slice(12);
    const ab = ds.filter((d) => d.blood === 10).length, abi = ds.filter((d) => d.bi === 10).length, aa = ds.filter((d) => d.all === 10).length;
    return [h('h3', {}, 'Drugs that act on it'),
      h('div', { class: 'tiles' }, tile(fmt(ds.length), ds.length === 1 ? 'drug in clinical development' : 'drugs in clinical development', 'that name this protein in their mechanism'),
        tile(fmt(aa), 'approved for any disease'), tile(fmt(abi), 'approved for a blood or immune disease', `${fmt(ab)} for a blood disease`)),
      h('p', { class: 'note' }, 'Ordered by the highest phase reached in a blood or immune disease, then in any disease. A phase belongs to the drug in a disease, whatever its targets.'),
      table(cols, first),
      rest.length ? h('details', { class: 'tbl' }, h('summary', {}, `Show the other ${fmt(rest.length)} drugs`), table(cols, rest)) : null,
      h('p', { class: 'note' }, `Open Targets Platform ${n.release}, mechanisms of action curated in ChEMBL. A target is a protein named in the mechanism of the drug: that a drug is approved is not proof that this protein explains its effect, and an antibody-drug conjugate also lists the target of its payload. Blood or immune disease: blood cancers, non-malignant blood disorders (thrombosis and bleeding included) and immune-mediated diseases, as the disease ontology of the source files them. The highest phase ever reached is shown; a later withdrawal is not. Mechanisms that the source inferred with a language model are left out.`)];
  }

  async function gene(gi) {
    const b = await layerRec('targets', gi);
    if (!b) return null;
    const ds = await drugsOf(gi);
    return card('Drugs and cell surface', 'is the protein at the cell surface, and which drugs act on it', ...surfaceBlock(gi, b), ...drugBlock(gi, ds));
  }

  async function glance(gi) {
    const b = await layerRec('targets', gi);
    if (!b) return null;
    const F = await json(L().finder), d = F.drugs.genes[gi] || [];
    if (b[0] === 255 && !d.length) return null;
    const best = [...d].sort((x, y) => y[2] - x[2] || y[1] - x[1]);
    const abi = d.filter((x) => x[2] >= 4).length, aa = d.filter((x) => x[1] >= 4).length;
    const surf = b[0] === 2 ? 'Surface protein' : b[0] === 1 ? 'Surface protein (one source)' : 'Not called surface';
    const drug = abi ? `${plural(abi, 'drug')} approved in blood or immune disease` : aa ? `${plural(aa, 'drug')} approved, none in blood or immune disease` : d.length ? `${plural(d.length, 'drug')} in trials` : 'no drug';
    const srcs = [b[1] === 1 ? 'Cell Surface Protein Atlas' : null, b[2] > 0 ? 'UniProt' : null].filter(Boolean).join(' and ');
    const detail = [b[0] > 0 ? `at the cell surface by ${srcs}` : b[0] === 0 ? 'neither source places it at the cell surface' : null,
      d.length ? `${best.slice(0, 3).map((x) => F.drugs.names[x[0]]).join(', ')}${d.length > 3 ? ` and ${d.length - 3} more` : ''} act on it by their stated mechanism` : 'no drug in clinical development names it in its mechanism'].filter(Boolean).join('; ');
    return ['targets', 'Drugs and surface', `${surf}; ${drug}`, detail];
  }

  function overview() {
    const n = L().numbers;
    return ['Targets', 'Drugs and surface proteins', `Drugs in clinical development for ${fmt(n.targets)} genes by their curated mechanism of action, ${fmt(n.targets_approved_blood_immune)} of them with a drug approved in a blood or immune disease; and ${fmt(n.surface_two + n.surface_one)} proteins placed at the cell surface by mass spectrometry or annotation.`, '#targets'];
  }

  const B = (window.BDCA_LAYERS ||= []);
  B.push({ id: 'targets', title: 'Drugs and surface', after: 'func', gene, glance, overview });
  /* the perturbation card comes after this one whichever of the two scripts arrives first */
  const a = B.findIndex((x) => x.id === 'targets'), p = B.findIndex((x) => x.id === 'perturb');
  if (p >= 0 && p < a) B.splice(a, 0, B.splice(p, 1)[0]);
})();
