# Replicated findings on the enlarged cohort sets: judged once, under the rules already fixed

Written 2026-12-19, after cohorts were added and before the layer was run on them. Its sha256 and the time it was
logged are in `reopen1.sha256`. `prereg2.md` ends: "Only new cohorts reopen the question for a kind that misses."
This is that reopening.

## What was added

- **Single cells.** 58 studies (the keys listed in `scripts/geo_studies_haem4.py`), read by the atlas's own steps;
  the comparison of patients against controls of the same study is recomputed by the same script.
- **Bulk series with controls.** 43 to 70 series (`scripts/18_array_cohorts.py`); two more were built and refused:
  GSE73040, a second series of a laboratory already held, and GSE7186, whose values the submitters centred per gene
  within each hospital (found by the layer's check that a gene is measured in all groups of a series or in none).
- **Survival.** 7 to 19 cohorts (`scripts/10b_geo_survival.py`); three more were built and held back (GSE9782,
  GSE32918, GSE34861), reasons in `data/cohort/geo/survival/refused.tsv`.
- **Clone against the same person's normal cells.** No study added: its truth per cell comes from named studies.

## What is known when this is written

- The counts of `result.md` and `result2.md` on the earlier cohorts.
- For the new bulk series and survival cohorts: the facts from the literature written down for each before it was
  computed, and whether it shows them; for bulk also the rank correlation between series of one disease.
- One choice was made after seeing those facts: GSE32918 is held back because it shows none of the three facts every
  other cohort of its disease shows. The other cohorts left out were left out for what their records say.
- The bulk layer was rebuilt and its own checks were read, among them the number of genes it lists as repeated
  within a disease (FDR 5% in two series). That is not the count of either rule and was not set against shuffles.
- No count of findings, under either rule, has been computed on the enlarged sets.

## The rule

Nothing is changed. Single cells: the first rule and its mark (five times the shuffled count). Bulk, clone and
survival: the second rule of `prereg2.md` as written there (what supports, what is against, N cohorts, 50 shuffles,
five times the shuffled count and at least 20 findings). The first rule is counted for those kinds as before and
decides nothing.

Each kind is judged alone, once, on the enlarged set. A kind that reaches the mark is shown as replicated; a kind
that misses it is not, and that holds for single cells and the clone as well, which were shown before. Both outcomes
are reported with their counts. The facts read back are those named in `prereg2.md`; none is added.

No other rule will be tried on these cohorts.
