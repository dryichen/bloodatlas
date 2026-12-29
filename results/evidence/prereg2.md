# Replicated findings, second rule for the three kinds the first rule could not show

Written 2026-12-19, before any number under this rule was computed. Its sha256 and the time it was logged are in
`prereg2.sha256`. Anything added later is marked as added later.

## What is known when this is written

The first rule (`result.md`): two cohorts or more vote one way and none the other. Counted against the same votes
with every cohort's genes shuffled, and asked to reach five times that count:

- single cells, patients against controls of the same study: 1,416 against 76. Shown. Not touched by this file.
- bulk series: 25,325 against 16,536 (1.5 times). Not shown.
- clone against the same person's normal cells: 687 against 148 (4.6 times). Not shown.
- overall survival: 519 against 159 (3.3 times). Not shown.

Nothing else has been computed: no count by number of cohorts, by size of change or under another threshold.

## Why these three missed, and the one change made to each

- **Bulk.** A series of a hundred patients passes thousands of genes at FDR 5%, most of them by a small change. The
  single-cell rule asks for a twofold change as well. Change: a series supports a finding only at **FDR 5% and at
  least a twofold change** (|log2 change| >= 1), and only if its change is on an exact log2 scale (`effect_scale`
  "log2"; 74 of 91 comparisons).
- **Clone.** It already asks for FDR 5% and twofold. Change: **three studies or more** must support the finding.
  B cells have two studies and therefore cannot have a finding; plasma cells have four.
- **Survival.** P < 0.05 is passed by one gene in twenty by construction. Change: a cohort supports a finding only
  at **FDR 5% within the cohort** (Benjamini-Hochberg over the genes the cohort measured, two-sided P from z).

## The rule, the same shape for all three

- **Support.** A cohort supports "raised" (or "lowered"; for survival "shorter" or "longer") when at least one of
  its comparisons of the context passes the mark above in that direction.
- **Against.** Any comparison of any cohort of the context that is significant in the opposite direction at the
  loose mark, whatever its size or scale: bulk and clone FDR 5%; survival P < 0.05 (|z| > 1.96). One such comparison
  and the gene has no finding in that direction in that context.
- **Finding.** At least N cohorts support one direction and nothing is against it. N = 2 for bulk and survival,
  N = 3 for clone. A context counts when it has N cohorts or more. For survival this replaces "every cohort that
  measured the gene agrees".
- Cohorts, contexts, genes left out (sex-linked everywhere; immunoglobulin genes in the clone) and the effect
  (median over the supporting cohorts of each cohort's strongest supporting comparison) are those of the first rule.

## By chance, and the mark

Per cohort, the genes it tested are shuffled, support and against moving together; 50 shuffles; the findings of each
shuffle are counted over all contexts of the kind; the median is the count by chance.

A kind is **shown** when its findings are at least **five times** that median (a median under 1 counts as 1) and
there are at least **20** findings. Each kind is judged alone, once.

A kind that reaches the mark joins the replicated findings on gene pages, the list page, the gene files and the
release table, named by its kind and its rule. A kind that misses it stays as it is now: counted on the page of the
layer, shown nowhere as replicated. Both outcomes are reported with their counts.

Read back afterward, not part of the mark: ROR1 and LEF1 raised in CLL in bulk; CD19 lowered in clonal plasma cells.
If a kind is shown and such a fact is missing, the check is shown as failed.

## What will not be done

No third rule will be tried on these cohorts. Only new cohorts reopen the question for a kind that misses.
