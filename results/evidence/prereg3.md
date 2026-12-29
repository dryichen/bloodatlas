# Replicated findings in single cells: contexts judged one at a time, on cohorts not yet read

Written 2026-12-21, before any study beyond the 155 of release v1.4 was searched for, built or mapped. Its sha256 and
the time it was logged are in `prereg3.sha256`. The 155 studies held when this was written are listed in
`studies_before_rule3.txt` (one study id per line; its sha256 is logged in the same file). Anything added later is
marked as added later.

## What is known when this is written

`result3.md`: on the cohorts of release v1.4 the first rule gives single cells 2,603 agreements against 553 by
chance (4.7 times, under the mark of five), and single cells are not shown as replicated. One context, plasma cells
in multiple myeloma, holds 971 of them where shuffled studies give about 436; the other 204 contexts together hold
1,632 against about 103.

That is why a rule that judges each context alone cannot be judged on these cohorts: it was thought of after their
counts were read, and its outcome on them is known. `reopen1.md` ends "No other rule will be tried on these
cohorts", and none is. This file fixes such a rule for cohorts that are **not yet in the atlas**, and says how it is
judged on them alone.

## What stays as it is

What a cohort is (a study; two deposits of the same people count once), what a context is (condition x cell class,
two cohorts or more), what a vote is (FDR 5% and a twofold change one way in at least one comparison of the context
and none the other way), what a finding is (two cohorts or more vote one way and none the other way), the genes left
out (sex-linked; genes of another lineage for the class) and the effect are those of the first rule. The mark stays
five times the count by chance.

## The rule: a context is judged against its own shuffles

- **Shuffles.** Per cohort, the genes it tested are shuffled; 50 shuffles, one random generator with seed 3 for the
  whole kind, contexts in sorted order.
- **A context is kept** when its findings number at least five times the median of its own 50 shuffles (a median
  under 1 counts as 1; so at least five findings).
- **By chance, for the whole procedure.** The same selection is run on each shuffle: in shuffle j a context is kept
  when its count in shuffle j is at least five times the median of its counts in the 49 other shuffles (under 1
  counts as 1). The counts of the contexts kept in shuffle j are summed; the median of the 50 sums is the count by
  chance.
- **The kind passes** when the findings of the kept contexts number at least five times that count by chance (under
  1 counts as 1) and at least 20.

## How it is judged: only on what new cohorts bring

A cohort is **new** when none of its studies is in `studies_before_rule3.txt` and it shares no people with a study
that is (`same_people_as`).

The judgment counts only **findings in which at least one of the cohorts that vote in the finding's direction is
new**, in the data and in every shuffle alike (a cohort stays new or old when its genes are shuffled). Contexts
without a new cohort hold no such finding and do not enter. Kept contexts, the count by chance and the mark are
computed on those counts exactly as written above.

It is judged **once**, at the first build after this note that holds a new cohort with a comparison of its own,
whatever the number of new cohorts.

- **Reaches the mark:** the rule is adopted for single cells. From then on it is applied to every context with all
  its cohorts and all its findings, new or not: findings of kept contexts are shown as replicated, contexts not kept
  are listed with their counts and shown nowhere as replicated. The count against chance of the whole kind under the
  rule is reported next to the judgment.
- **Misses the mark, or fewer than 20 such findings:** single cells stay not shown as replicated. No further rule is
  tried on the cohorts of that build; only cohorts added after it reopen the question.

Both outcomes are reported with their counts, and the counts under the first rule on the enlarged set are reported
beside them and decide nothing.

## Which cohorts enter

A study is accepted or refused on its records and its build (tissue, method, raw counts, sample sheet, people,
publication: the eight rules of `scripts/readers4/README.md`, and the review of the built file), **before its
comparison against its controls is computed**. Once a study's comparison has been computed it is not removed for
what the comparison shows: a comparison that looks distorted is kept with a caution and counted. A study removed
after that point for a fault in its records (wrong people, wrong labels) is named in the result with the reason.

## The other kinds

Bulk, clone and survival are not touched by this file. If cohorts of those kinds are added in the same build, each
is judged again under its rule as fixed in `prereg2.md`, as in `reopen1.md`.

## Read back afterward, not part of the mark

If the rule is adopted: interferon-induced genes raised in at least one cell class of systemic lupus erythematosus
(IFI27, IFI44L or ISG15), and plasma cells in multiple myeloma reported as kept or not kept with their counts.
