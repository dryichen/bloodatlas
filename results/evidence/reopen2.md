# Replicated findings in single cells on the cohorts added on 2026-12-29: the adopted rule, applied as written

Written 2026-12-29, after the cohorts were accepted on their records and before any of them was mapped by the atlas's
own path, assembled or compared (`06_map_queries.py`, `07_assemble.py` and `08_contrasts.py` had not been run on them).
Its sha256 and the time it was logged are in `reopen2.sha256`.

## What was added

- **Single cells.** 29 cohorts with patients and healthy controls of their own (`scripts/geo_studies_tests.py`):
  eighteen accepted for the second test of the transfer project and eleven from its first test, all of infection or
  immune-mediated disease. They were accepted on their records under that project's rules, which are stricter than
  the atlas's own, and built before any gene was compared. What is read of each cohort (its healthy controls and every
  condition of an atlas kind with three patients or more at baseline) is fixed in `scripts/51_adopt_test_cohorts.py`
  and listed in `results/atlas_round13_adopted_{second,first}.tsv`.
- **Healthy cohorts** (`results/healthy/plan.md`) are a part of their own: they hold no patients, enter no comparison
  and no count of this file.
- **Bulk series, survival cohorts, the clone.** Nothing added; nothing is judged again.

## What is known when this is written

- The counts of `result5.md` on the 181 studies of release v1.8 and the judgment of `rule3_judgment.json`.
- For the new cohorts: one number per person from the frozen model of the transfer project, and how well that number
  tells patients from controls in each cohort. No comparison of single genes between their patients and controls has
  been computed or seen.
- No count of findings, under any rule, has been computed on the enlarged set.

## The rule

Nothing is changed and nothing is judged anew. The third rule was adopted on 2026-12-21 (`prereg3.md`: "From then on
it is applied to every context with all its cohorts and all its findings, new or not"). It is applied to the enlarged
set exactly so: a context is kept when its findings number at least five times the median of its own 50 shuffles;
findings of kept contexts are shown as replicated; contexts not kept are listed with their counts and shown nowhere as
replicated. A context that was kept in release v1.8 and is not kept on the enlarged set is no longer shown, and is
named in the result with its counts; the same holds the other way round. The counts under the first rule are reported
beside them and decide nothing.

Whether the findings frozen at release v1.5 hold in these cohorts is a separate reading with its own plan
(`confirm2.md`), made once.

No other rule will be tried on these cohorts. A cohort is not removed after its comparison has been computed for what
the comparison shows.
