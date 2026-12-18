# Do the single-cell findings shown in release v1.5 hold in cohorts not yet read?

Written 2026-12-21, after release v1.5 and before any study beyond its 174 was searched for in this round, built,
mapped or compared. The checksums and the time are in `confirm1.sha256`. What is known when this is written: the
counts of v1.5, and the list of series examined and refused in earlier rounds (`coverage_round9_refused.tsv`,
`coverage_round10_refused.tsv`: records only, no comparison).

## Why

The third rule (`prereg3.md`) was judged on 611 findings that are all in COVID-19 and all rest on one new cohort
(`result4.md`). It was then applied to every context, as written. Nothing independent has yet tested the 996 shown
findings of the five other conditions: sepsis 509, systemic lupus erythematosus 288, influenza 134, smouldering
myeloma 59, Sjogren syndrome 6. This file fixes such a test.

**It is not a further rule for what counts as replicated.** `prereg3.md` stands: with cohorts added, it is applied to
every context with all its cohorts, once per build, and nothing below shows or hides a finding.

## What is tested

- The findings: `frozen_v1.5_single_cell.tsv`, the 1,979 single-cell findings of v1.5 with their direction. The list
  is not changed.
- The cohorts: **new** when the study is not in `studies_v1.5.txt` and shares no people with one that is.
- A pair: one frozen finding in one new cohort that has a comparison of its own (patients against controls of the
  same study, `08_contrasts.py` unchanged) in the finding's condition and cell class, and tested the gene.
- A pair **holds** when the change is in the finding's direction with t of at least 2 in that direction (Welch test
  over people, as stored).

## What it is measured against

For each pair, genes tested in the same comparison with the same expression: the 100 genes nearest in mean log2 CPM
over the people of that comparison, without frozen findings of the context and without sex-linked genes. The count
by chance is the mean share of those genes that hold **in the same direction**. A comparison distorted by batch, in
which a large part of all genes moves one way, therefore raises its own bar.

10,000 draws (seed 11), each taking one of its 100 genes for every pair, give the P value (one-sided).

## Judgment, once, at the first build with a new cohort

- **A context is judged** when at least one new cohort has five people or more in each arm there and at least five
  pairs. Cohorts with fewer people are reported and not counted.
- **Confirmed**: the share that holds is at least twice the share by chance, and P passes FDR 5% over the judged
  contexts. Otherwise **not confirmed**. Contexts without a judged cohort: **not tested yet**.
- **For the findings outside COVID-19 as a whole**: over the judged contexts of all other conditions together, at
  least twice the share by chance and P < 0.01. It is stated for the conditions that hold a confirmed context of their
  own, by name, and for no other.

Consequences, whatever the outcome: every shown context carries its state (confirmed, not confirmed, not tested yet)
on the page and in the files for assistants, with the counts. The sentence that the third rule rests on COVID-19 and
one cohort stays; the outcome of this test is written next to it. A context that is not confirmed is named.

## Which cohorts are looked for

First the five conditions other than COVID-19 that hold shown findings; then second or further cohorts, with controls,
for conditions that have one or two; then the myeloid and clonal area, whose search was cut short. Preferred: five
people or more in each arm. COVID-19 cohorts are not looked for. The eight conditions for a study in
`scripts/readers4/README.md` hold unchanged, and so does the commitment of `prereg3.md`: a study is accepted or
refused on its records and its build before its comparison is computed, and is not removed afterwards for what the
comparison shows.

One condition is widened, before the search, because it concerns the paper trail and not the data: a series whose
GEO record carries no PubMed id is admitted when a peer-reviewed publication cites its accession in its text or its
data statement. Preprints alone stay out.
