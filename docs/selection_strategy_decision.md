# Choosing the species that go into each branch dataset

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
plotted Ks range. The figures below were measured on the earlier, about 22% lower values built
from the stored weights, where the thresholds were 20 and 30.)

The budget rests on a calibration of 124 species pairs whose ortholog Ks peak was measured:
`expected Ks = (path / 0.4531) ^ 1.266`, where *path* is the branch-length distance in the
concatenated protein tree. Median error 7.7% below Ks 2.

## What it costs

The selection criterion changes for every clade, so most datasets change:

- **72.5%** of the 2354 branches get a different species in at least one of A/B/C/D
- of 1742 distinct datasets, only **352** are unchanged

Nothing computed so far is lost: paralog Ks is stored per species and ortholog Ks per species
pair, so regrouping species into different datasets reuses all of it. No per-dataset ksrates
pipeline has been run yet.

## What it buys

Where the new rule actually changes the pick, it improves it clearly:

| | median bin height | representatives below 20 |
|---|---|---|
| branches where the pick changed | 70 → **79–86** | 18–21% → 14–18% |
| **all branches** | 68 → **70–78** | 18.5% → **17.1%** |

The second row is the honest headline: across the whole survey the gain is about **1.4
percentage points** of unusable representatives. The reason is not that the criterion is weak but
that most clades offer no choice — 40% of B/C/D slots contain exactly one candidate species.
Optimising over a set of size one changes nothing.

The effect is even across the tree, not concentrated anywhere: 71% of angiosperm branches change,
78% of algal, 77% of fern, 69% of gymnosperm.

## A finding that belongs in the paper either way

About **800 clade-A representatives — roughly 17% of the survey — sit below bin height 20 under
both strategies.** Their paranome Ks distribution is, by our own validated threshold, unreadable,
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

One such experiment is running now. Within a sister clade all candidates split from A at the same
moment, so after rate adjustment they must all return the same divergence — any spread between
them is error. Six branches are being run with a ladder of 5–6 candidates each, spanning the
range the budget argues over. An earlier version of this test, at distances already saturated,
found a **19% systematic offset** between slow and fast relatives that should have agreed, which
is why the question is being asked properly.

## In short

The new strategy measures the right thing and adds a reliability flag the old one cannot provide.
Its effect on the survey as a whole is modest, because most clades leave no room to choose. The
cost of adopting it is re-cutting the dataset list, which is cheap at this stage and gets more
expensive once the full run starts.
