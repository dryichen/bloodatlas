# The contexts that the first confirmation could not reach: a second reading, in cohorts added on 2026-12-29

Written 2026-12-29, before any cohort added in this round was mapped by the atlas's own path, assembled or compared
(`06_map_queries.py`, `07_assemble.py`, `08_contrasts.py` had not been run on them). Checksums and time are in
`confirm2.sha256`.

## Why

`confirm1.md` looked up the 1,979 single-cell findings of release v1.5 once in cohorts that were new at release v1.6.
Ten of the 40 shown contexts could be judged (nine confirmed, one not). Thirty stayed **not tested yet** because no
new cohort compared them: COVID-19 in 14 cell classes, systemic lupus erythematosus in 13, influenza in 2, Sjogren
syndrome in 1 (`confirm2_contexts_to_test.tsv`, 1,411 findings). That judgment was made once and stands.

This round adds cohorts that the atlas has not compared: 29 cohorts that had served as test cohorts of the transfer
project (`scripts/geo_studies_tests.py`), among them seventeen with COVID-19 and one with lupus. This file fixes how
the thirty contexts are read in them.

## What is known about these cohorts when this is written

They were accepted on their records, mapped with the frozen reference model, summed per person and class, and read
once by the transfer project's frozen model, which gives **one number per person**; the readings by cohort are known
(patients are told from controls in most of them). **No comparison of single genes between their patients and their
controls has been computed or seen**, by that project or by this one. The frozen list of findings is unchanged since
2026-12-21.

## What is tested, and how

Everything as in `confirm1.md`, with these three differences and no other:

- **Contexts**: the thirty of `confirm2_contexts_to_test.tsv` only. The ten contexts judged before are not read again.
- **Cohorts**: **new** when the study is not in `studies_v1.8.txt` (the 181 studies of releases v1.6 to v1.8) and
  shares no people with one that is.
- **Files**: `confirm2_{result.json,contexts.tsv,pairs.tsv,cohorts.tsv}`.

Unchanged: the findings (`frozen_v1.5_single_cell.tsv`); a pair (one finding in one new cohort that compared the
finding's condition and cell class, patients against controls of the same study, and tested the gene); a pair holds
with t of at least 2 in the finding's direction; chance is the share of the 100 genes nearest in expression in the
same comparison that hold in the same direction; 10,000 draws (seed 11); a context is judged when at least one new
cohort has five people or more in each arm there and at least five pairs; **confirmed** when the share that holds is
at least twice the share by chance and P passes FDR 5% over the contexts judged here; otherwise **not confirmed**;
without a judged cohort **not tested yet**.

**For a condition as a whole** (COVID-19; lupus): over its judged contexts together, at least twice the share by
chance and P < 0.01.

## Judgment, once, at the first build with these cohorts

`scripts/46b_confirm2.py` uses the functions of `46_confirm.py` unchanged and refuses to run a second time. It decides
nothing about what is shown: `prereg3.md` stands and is applied to every context with all its cohorts. Every shown
context carries its state from the first or the second reading, with the counts, and a context that is not confirmed
is named.

A cohort of this round is accepted or refused on its records and its build before its comparison is computed, and is
not removed afterwards for what the comparison shows.
