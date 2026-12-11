# Choosing the species that go into each branch dataset

> **Decided:** species are picked by the median bin height of their paranome Ks distribution, within
> the distance budget, not by BUSCO/TransRate. The datasets of all shards run so far were built this way. This page is
> kept as the record of why; it was written before the decision. Its figures were updated in December 2026: they
> compare the BUSCO/TransRate picks with the picks in use, which also follow the outgroup rule
> ([`abcd_selection_method.md`](abcd_selection_method.md)), so they measure both changes together. The outgroup rule
> alone changes little: on the earlier bin heights it changed the B or C representatives of 45 of the 2354 branches
> (1.9%), so the figures are essentially those of the bin-height criterion. They come from
> `others/compare_selection_tables.py`.

**The decision:** keep picking representatives by assembly quality, or pick them by the Ks
distribution itself. Below: what changes, what it costs, and what is still unknown.

## The setting

The 1KP paper inferred whole-genome multiplications across 1178 species and 2354 branches. We
re-examine each branch with ksrates. A branch cannot be analysed with 1178 species, so each gets
a small dataset: clade **A** below the test branch (up to 4 species), and the sibling clades met
walking to the root, **B**, **C**, **D** (up to 2 each). A clade can hold hundreds of species and
we take two, so each clade needs a representative chosen for it.

## What changed

**Before:** representatives were ranked by `0.8 x BUSCO percentile + 0.2 x TransRate percentile`.

**Now:** they are ranked by the **median bin height** of the species' own paranome Ks
distribution — the median of the 20 weighted-node bar heights over Ks 0.5–2.5. For B, C and D a
candidate must also fall inside a **distance budget**, so the ortholog Ks peak that anchors the
rate adjustment is still measurable.

The reason for the change is simple: BUSCO and TransRate score the *assembly*. What the analysis
needs is a species whose *Ks distribution* can carry it, and a sparse paranome shows no peak
whether or not a WGM happened. Median bin height measures that directly. Validated against 64
distributions labelled blind by eye, it reaches **AUC 0.892**; below 25 a distribution was judged
unreadable, 25–40 doubtful, above 40 usable. (These are on node weights recomputed over the
plotted Ks range; on the earlier, about 22% lower values built from the stored weights, the
thresholds were 20 and 30.)

The budget rests on a calibration of 124 species pairs whose ortholog Ks peak was measured:
`expected Ks = (path / 0.4531) ^ 1.266`, where *path* is the branch-length distance in the
concatenated protein tree. Median error 7.7% below Ks 2.

## What it costs

The selection criterion changes for every clade, so most datasets change:

- **72.3%** of the 2354 branches get a different species in at least one of A/B/C/D
- of 1742 distinct datasets, only **359** are unchanged

Nothing computed so far is lost: paralog Ks is stored per species and ortholog Ks per species
pair, so regrouping species into different datasets reuses all of it. (When this was decided, no
per-dataset ksrates pipeline had been run yet.)

## What it buys

Where the new rule actually changes the pick, it improves it clearly:

| | median bin height (A/B/C/D) | representatives below 25 |
|---|---|---|
| branches where the pick changed | 89–93 → **99–108** | 1354 → 1100 |
| **all branches** | 86–89 → **90–97** | 17.1% → **15.6%** |

The second row is the honest headline: across the whole survey the gain is about **1.5
percentage points** of unusable representatives. The reason is not that the criterion is weak but
that most clades offer no choice — 40% of B/C/D slots contain exactly one candidate species.
Optimising over a set of size one changes nothing.

The effect is even across the tree, not concentrated anywhere: 71% of angiosperm branches change,
79% of algal, 80% of fern, 66% of gymnosperm, 74% of bryophyte; only the lycophytes, a small
clade, change less (41%).

## A finding that belongs in the paper either way

About **620 clade-A representatives — 13% of the survey — sit below bin height 25 under both
strategies** (on branches whose old A representatives were all below 25 too). Their paranome Ks distribution is, by our own validated threshold, unreadable,
and no selection rule can repair it: the clade contains nothing better. This is a property of the
1KP transcriptome set, and those branches should carry a caveat whichever strategy is used.

## The argument that does not depend on bin height

The new strategy also produces something the old one cannot: a **reliability flag** per branch.

Ortholog Ks peaks measured over long distances are not measurements. Past a path distance of
about 1.0 the ortholog distribution is a flat smear against the cutoff, and the reported "peak" is
wherever the density estimator lands. Every branch is still analysed — 1KP made WGM calls on
exactly these deep branches, and a method that declines to analyse them cannot check them — but
the output is flagged: **90.7% reliable, 5.2% borderline, 4.1% unreliable.**

The flag belongs to the *rate adjustment*, not to the WGM call: clade A's own paranome does not
care how distant the outgroup is. The caveat is "branch assignment uncertain", not "WGM call
invalid".

The BUSCO/TransRate strategy never looks at path distance and so cannot produce this column at
all. If it is kept, the flag has to come from somewhere else.

## What is still unknown

Median bin height is a *predictor* of a usable Ks distribution, not the outcome. Whether the new
datasets give better ksrates results can only be settled by running branches both ways.

One such experiment was run when this was written: the sister-rate test. Within a sister clade
all candidates split from A at the same moment, so after rate adjustment they must all return the
same divergence — any spread between them is error. Six branches were run with a ladder of 5–6
candidates each, spanning the range the budget argues over. An earlier version of this test, at
distances already saturated, had found a **19% systematic offset** between slow and fast relatives
that should have agreed. The ladder showed that the spread follows the distance from the sister to
the outgroup, which the budget did not constrain (median deviation 1.8% below Ks 2, 9.1% above
2.7); this led to the outgroup rule (section 5.5 of
[`ortholog_ks_path_distance_calibration.md`](ortholog_ks_path_distance_calibration.md)).

## In short

The new strategy measures the right thing and adds a reliability flag the old one cannot provide.
Its effect on the survey as a whole is modest, because most clades leave no room to choose. The
cost of adopting it is re-cutting the dataset list, which is cheap at this stage and gets more
expensive once the full run starts.
