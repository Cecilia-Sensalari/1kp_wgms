# Reading the branch Ks plots automatically

> **Work in progress, round 1 of 3.** Rule-based calls from the ELMM and LMM fits ksrates already makes. Round 2 (a
> classifier that flags unreliable fits, trained on hand labels) and round 3 (a learned peak caller) are not started.
> Thresholds were set once, on the fern shard (earlier species picks), by looking at the 20 branches where 1KP places
> a WGM. The rules themselves are still under review. The results below leave out saturated outgroups
> (`--max-outgroup-ks 2.5`, see "Saturated outgroups").

## Why

Each branch is tested with the plots of its A, B and C species (see
[`dataset_generation_summary.md`](dataset_generation_summary.md)). The fern shard alone has 641 plots for 146 branches,
and the full survey will have about 10000, too many to read by eye. ksrates fits two mixture models to every paralog
distribution, the exponential-lognormal mixture (ELMM) and the lognormal mixture (LMM), but its own interpretation goes
only to a log. The scripts in `code/1kp_wgms/interpret_ks/` read those fits and call a WGM per branch.

## What a WGM on the tested branch looks like

The event happened after A split from B and before the A species split from each other. In the plot of an A species
it is therefore a paralog peak between two lines: the **red** line (the tested node, where A splits into its two child
clades) and the **dark blue** line (A|B). The window W is this interval widened by the uncertainty of each line (see
below), so a peak just older than A|B still counts. It is read in each plot, so the rate adjustment of that plot carries
over. For a tip branch (a single A species) there is no red line, and W starts at 0.

## Reading the runs

`collect_runs.py` reads, for every branch of the shard, the plot of each of its A, B and C species. Each run is read
once, even when several branches share it.

**Which run belongs to a branch.** A dataset holds one run per focal species. Its plot colours each divergence line by
the role of that node for the branch (tested node, A|B, (A+B)|C, nodes inside A, B or C). When a species is focal for
several branches of one dataset and those need different colours, the dataset has one run per colour list, named
`<species>.b<first branch>`. The scripts compute the colour list a branch needs from its tree and its A, B and C
species, and take the run whose config has exactly that `divergence_colors`. The A species are split by the two child
clades of the tested node, read from the same tree; a tip branch has one child clade.

**The peaks.** From each run, the best model of each mixture:
- ELMM: the model ksrates names as best in `elmm_<sp>_parameters.txt` (lowest BIC if missing), and within that model
  the initialisation with the lowest BIC. Its lognormal components are the peaks; the weight of the exponential is
  kept as a run value;
- LMM: the model with the lowest BIC.

Each component gives its mode `exp(mu - sd^2)` in Ks, its SD in ln Ks and its weight, and the ln Ks distance to the
closest component of the other model. That distance decides later whether a peak is strong. The BIC gap to the next
model is recorded too, but not used yet.

**The lines.** The adjustment table has one row per node and sister species. Node N takes the role of the Nth colour in
the config, so no tree is needed to know which line is the tested node and which is A|B. With `--max-outgroup-ks`, the
lines are rebuilt from the trios of `adjustment_table_<sp>_all.tsv` instead (see "Saturated outgroups").

**How much data.** The median bin height of the species' paralog Ks histogram over Ks 0.5-2.5 (bins of 0.1), with the
weights recomputed from the `.ks.tsv` (see "Too little data" below). It is a property of the species, not of the run.

## The rules

**What counts as a peak.** A lognormal component of the best ELMM or LMM model with:
- weight >= 0.10, or >= 0.05 when it is strong (see below). The weight is the share of the paranome in the
  component, set by how many duplicates an event left; two independent models finding the same small component make
  it unlikely to be a fitting artefact, one model alone does not;
- SD <= 0.8 on the ln Ks scale, i.e. one SD either side multiplies or divides Ks by at most 2.2. Components wider
  than that on the ln scale are background, mostly LMM components fitting the steep young slope that the ELMM fits
  with its exponential. On the linear Ks axis of the plots they look like a spike at Ks 0 with a long tail, not like a
  wide hump: in the fern runs all their modes are below 0.3 and their centres `exp(mu)` mostly below 0.4;
- mode between 0.1 and 3 (younger is noise, older is saturated).

The exponential component of the ELMM is never a peak, since it only absorbs the low-Ks noise. A peak is **strong**
when the other model has a peak within 0.15 ln Ks. The peak position is the mode, `exp(mu - sd^2)`, the estimator the
configs use. The SD in the LMM table is in fact a variance, and the scripts take its square root.

**Where a line is, and how uncertain.** A node with several sister species has one line per sister. Its position is
their mean, and its SD combines their SDs from the adjustment table with their spread. The uncertainty used is that SD,
but at least 10% of the Ks. The table SDs are often below 0.01 and leave out the error of the adjustment itself, which
the calibration puts at about 8%.

When the sister lines of a node disagree (say A|B at 0.5 from one B sister and 1.5 from another), the adjustment has
failed for some of them, and their mean may lie where no sister puts the node. The calls still use that mean, whose SD
includes the spread; the disagreement itself is only reported, in the `sister_lines_disagree` column. The limit is a
ratio of 1.4 between the outermost sisters, 3 SD for two estimates that each carry the 8% error (the 99th percentile in
the fern runs is 1.42). Lines below Ks 0.1 are not checked. `call_branches.py` lists them for every shard, in
`call_branches_summary.txt`. Most disagreements came from saturated outgroups: leaving those out (next section) brings
the branches with disagreeing lines from 4 to 1 in the ferns, 9 to 4 in the lycophytes, 2 to 0 in the bryophytes and
119 to 50 in the algae.

**Saturated outgroups.** Each sister line is the mean of several trios (focal, sister, outgroup), one per outgroup.
When the outgroup is far from the focal and sister species, both their ortholog distributions to it are saturated, and
their difference, the rate correction, is mostly noise. Over all trios of the four shards, a trio lands within a few
percent of the other trios of its sister line while its outgroup distance (the larger of the two ortholog modes,
`Ks_Focal + Ks_Out` and `Ks_Sister + Ks_Out`) is below 2; from 2 to 2.5 it starts to drift (14% of the trios more than
20% off), above 2.5 about half are (trio SDs 0.09-0.43 against below 0.02). Example: in lycophyte branch 631 WAFT's
A|B line with sister ULKT is 0.28-0.29 with the Huperzia outgroups and 0.51-0.73 with the Isoetes ones (ortholog Ks
about 3.3 to every Lycopodiales species); their mean, 0.45, is what the plot shows.

With `collect_runs.py --max-outgroup-ks 2.5`:
- a trio with a saturated outgroup is left out when its sister line has another trio, and a sister line on saturated
  outgroups only is left out of its node when another sister line is not;
- a line resting on saturated outgroups only is kept as ksrates draws it, and marked `saturated` in `runs_lines.tsv`;
- an (A+B)|C line so marked is left out, and the C check with it (reason `no_C_check`): it is only needed for the C
  check, and saturated (A+B)|C lines are common;
- a tested node or A|B line so marked, in an informative A species or a B species, gives the reason
  `lines_saturated`, which makes a WGM call `wgm_weak`.

Both reasons are reported on every call. The plots are not changed: they still show the lines of ksrates, with the
saturated trios. The lines resting on saturated outgroups only are common outside the ferns (A|B sister lines: algae
92%, lycophytes 65%, bryophytes 16%, ferns 8%), so leaving out the unnecessary trios changes few calls, and the flags
matter more.

**The three checks.**
1. **A.** Every A child clade has a species with a peak in W. A peak in W in one child clade only contradicts the
   tree: that plot puts the event before the split of A, while the other clade lacks it (see `A_inconsistent`).
2. **B.** No B species shares the peak. B peaks clearly younger than A|B are B's own events and are ignored. For an
   older B peak, the question is whether it is the same event as the A peak, which is tested by its distance above
   the A|B line (below).
3. **C.** The same check against the (A+B)|C line.

**Why a shared peak sits at the same distance above the line, not at the same ratio.** In each plot a divergence line
is at 2 x the Ks the focal lineage accumulated since the split, and a paralog peak at 2 x the Ks it accumulated since
the duplication. For an event before the A|B split, call the ancestral stretch from the duplication to the split s,
and what A and B accumulated after the split a and b:

    peak_A = 2(s + a), line_A = 2a   ->   peak_A - line_A = 2s
    peak_B = 2(s + b), line_B = 2b   ->   peak_B - line_B = 2s

The ancestral stretch is one branch, with the same Ks in both lineages. So a B peak shares the A peak when the two
distances above their own A|B line agree, within the uncertainty of the two lines plus 15% of the larger distance.
The ratio peak/line is the same only when A and B evolve at the same rate. In the tree ferns, about 5x slower than
their leptosporangiate sisters, a ratio test cannot find a shared peak at all.

The check is made per peak. A branch keeps its call if one A peak is unique to A, even when another A peak is shared.

**How sharply the window can place a peak.** A WGM peak starts as a spike and widens as its copies accumulate
substitutions, roughly in proportion to its Ks: the strong fern peaks have a median lognormal SD of 0.37 in ln Ks,
a width at half height of about 0.9 x their mode. A peak therefore cannot be placed more sharply than the window is
long relative to its age, which is reported for every call as

    window_rel = (A|B - red) / A|B

in each A plot, the share of the lineage's Ks since the A|B split that lies on the tested branch (1 on a tip
branch; the median over the readable A species in `branch_calls.tsv`). A short internal branch gives a low value and
a weak placement whatever the peak looks like: a limit of the data, not of the fit. It is reported, not used in the
calls. The `uninformative` branches with a collapsed window are all below 0.2, some negative (the red line above A|B,
lines in the wrong order). In the ferns every `wgm_supported` branch has `window_rel` >= 0.88.

**Too little data.** A species is thin below a median bin height of 25, the unusable threshold of the labelled
species. The weights are recomputed from the `.ks.tsv` over the plotted Ks range (`calib_common.weighted_paralog_ks`),
never read from it. No fern species is thin (the lowest is 48); in the lycophytes only JOJQ is (20), and it is not
an A or B species of any branch; in the bryophytes 8 of 83 species are. In the algae 207 of 240 species are thin
(median 13.6), so the limit of 25 leaves most algae branches untested; whether algae need a limit of their own is
open.

## Calls

| Call | Meaning |
|---|---|
| `wgm_supported` | every A child clade has a strong peak in W that neither B nor C shares, and A and B have enough data |
| `wgm_weak` | as above, with weaker evidence; the `reasons` column says which: `one_model_only`, `one_A_child_clade_uninformative`, `B_thin`, `no_B`, `lines_saturated` |
| `A_inconsistent` | the unshared peak is in W in one A child clade only, while the other clade has data and no peak there. The A plots disagree on their shared history: an imprecise adjustment on a short branch, or a peak missing from the other clade |
| `on_child` | no peak in W, but a peak clearly younger than the tested node (below W) in one A child clade only, the other clade having data and none. Consistent with the tree: the event is below the tested branch, and is tested by the datasets of the branches below |
| `older_shared` | every A peak in W is shared with B or C (the event is older than the tested branch) |
| `no_wgm` | no peak in W; the reason `A_peak_older_than_AB` marks a strong peak in every A child clade between the upper end of W and (A+B)\|C, widened by its uncertainty. The reason `peak_above_AB_not_in_B` marks a peak just above W (at most 50% above A\|B, `--just-above-ab`) in every A child clade that no readable B species shows at the shared position: A puts the event just before the A\|B split, B says it is not shared. Either the event is on the tested branch and its peak sits somewhat too old, or B (or its adjustment) misses it. To be checked by eye |
| `uninformative` | no A species can be read: the red and A\|B lines overlap within their uncertainty, or too little data |

`no_C_check` and `lines_saturated` (see "Saturated outgroups") can be added to any call.

## Results

All four shards so far, species picks with the recomputed bin heights (`shards_recomputed_weights/`), lines without
saturated outgroups (`--max-outgroup-ks 2.5`). Outputs are in `ks_analysis/1kp/interpretation/<lineage>/`; the earlier
outputs, with all trios, are in `<lineage>_include_saturated_adjustments/`.

| Call | Fern (146 branches) | Lycophyte (44) | Bryophyte (148) | Alga (467) |
|---|---|---|---|---|
| no_wgm | 86 (11 with `A_peak_older_than_AB`) | 24 (3) | 88 (7) | 12 (0) |
| uninformative | 31 | 5 | 38 | 417 |
| A_inconsistent | 9 | 4 | 3 | 2 |
| older_shared | 6 | 2 | 5 | 4 |
| on_child | 0 | 0 | 1 | 0 |
| wgm_supported | 7 | 1 | 1 | 2 |
| wgm_weak | 7 (1 with `lines_saturated`) | 8 (7 with `lines_saturated`) | 12 (4) | 30 (27) |

Branches with `lines_saturated`: ferns 4, lycophytes 20, bryophytes 12, algae 385. Leaving out the saturated trios
changed 3, 6, 2 and 8 calls; most of the change is from `wgm_supported` to `wgm_weak` (18 to 11 over the four shards).

**Why branches are uninformative.** In the ferns and lycophytes every one is a short internal branch (`window_overlap`,
`window_rel` < 0.2): Ks cannot place an event on a branch that short, a limit of the data, not of the rules. In the
bryophytes 33 are, and 5 rest on thin A species. In the algae 347 of the 417 have thin A species only, and most also
rest on saturated lines (342): the algae are both thinly sampled transcriptomes and old, distant lineages.

**Against the branches where 1KP places a WGM** (54):

| Outcome | Fern (20) | Lycophyte (8) | Bryophyte (11) | Alga (15) |
|---|---|---|---|---|
| agree | 9: EQUIα, MARAα, AZOLα, LONCα, LINDα, PTERα, CERAα, ADIAα, ASNIα | 5: LYCOβ, LYAPα, PHYDα, ISTEα+β, SEKRα | 3: FRULα, SPPAα, BUAPα | 6: MIKUα, MEBRα, CYBRα, STOMα+β, MIFIα, COSUα |
| inconsistent A plots | 6: PSILα+β, OPHIα, OSMNα, HYMEα, CYATβ, CYATγ | 0 | 0 | 0 |
| shifted to a neighbouring branch | 3: SCEPα, LYGOα (`older_shared`), VILIα (our WGM on the parent) | 2: HUSQβ (`older_shared`, shared with B species WAFT), LYCOα (our WGM on the parent, `peak_above_AB_not_in_B`) | 3: RLINβ, PHPAα, PHFOα (`older_shared`) | 0 |
| not tested | 1: OSMNβ | 0 | 3: LEIAα (A thin), LEIAβ, DISCα | 8: SAJAα, TECOα, ERISα, BTERα, CHROα, PTANα, NUEIα, COTIα |
| 1KP only | 1: CYATα (`peak_above_AB_not_in_B`) | 1: HUSQα | 2: SCHLα, ENSTα | 1: CHMOα |

WGMs we call where 1KP has none on or next to the branch: fern 745 (`wgm_weak`); lycophyte 618, 646, 653 (`wgm_weak`);
bryophyte 493, 513, 514, 526, 536, 545 (`wgm_weak`); 23 in the algae, all `wgm_weak` except 260.

**Not every agreement is equally solid.** Only 7 of the 23 agreements are `wgm_supported`: MARAα, LONCα, LINDα, CERAα,
ADIAα, LYAPα and SPPAα. All alga agreements are `wgm_weak`.
- **One model only.** Fern AZOLα, PTERα, ASNIα, lycophyte PHYDα, ISTEα+β, SEKRα, bryophyte FRULα, BUAPα and alga MIKUα,
  MEBRα, CYBRα, COSUα rest on a peak found by one model only. Such peaks are not reproducible: the datasets refitted
  after an I/O failure lost two of them (fern branches 734 and 756, which changed from `A_inconsistent` to `no_wgm`
  with identical lines), while all `wgm_supported` calls stayed the same.
- **Saturated lines.** EQUIα, LYCOβ, ISTEα+β, SEKRα and five of the alga agreements rest on tested node or A|B lines
  adjusted with saturated outgroups only.
- **Old splits in the lycophytes.** Several lycophyte A|B lines lie at Ks 3-3.7, so W spans almost the whole plot and
  any old peak falls in it. ISTEα+β (W 0-4.1, ELMM and LMM peaks at 2.27 vs 2.69 and 2.14 vs 2.92), SEKRα and the
  three lycophyte calls without a 1KP WGM rest on peaks around Ks 1.6-2.3, near saturation.

**`peak_above_AB_not_in_B`** marks 12 branches: fern 676, 696, 700, 703, 727, 746, 748, 776; lycophyte 624, 634;
bryophyte 494; alga 411. 1KP places a WGM on the branch itself for two of them (CYATα, LYCOα), on the parent branch for
four (PSILα+β, LYGOα, ASNIα, HUSQα: B should then share the peak, and does not show it), and nowhere near for the six
others, four of which rest on one model only. The pattern does not decide between the readings, so it is a review flag,
not a call.

**LYCOα (lycophyte branch 634).** The four A species have a strong peak at 0.39-0.57. With all trios their A|B line
lies right on it (0.42-0.56); without the Isoetes outgroups it is at 0.26-0.38, and the peak lies just above it. The
Huperzia trios agree closely and put ULKT, the B species, about 3x faster than the A species since the split (as do the
unadjusted ortholog Ks to Huperzia: 1.16 for ULKT, 0.72 for WAFT). A shared event would then show in ULKT at about
1.17; ULKT has no peak there, and its own peak at 0.47 lies far below its A|B line (1.04), an independent ULKT event.
So A puts the event just before the split and B says it is not shared. The three peaks near 0.44 (A, ULKT, and C
species CBAE) are then independent events. An event on the tested branch whose peak sits somewhat too old fits both
plots, and is 1KP's placement; this reading rests on the Huperzia trios.

**CYATβ and CYATα (fern branches 702, 703).** On 702 the window is short (red line 0.26, A|B 0.35 in the plot of
GANB, `window_rel` 0.24). GANB has a small peak inside it (0.30-0.31, both models), while UWOD and PNZO, the other A
child clade, have none: `A_inconsistent`. On 703, GANB's own tip branch, the same peak lies just above the A|B line of
that dataset (0.26): `no_wgm` with `A_peak_older_than_AB` and `peak_above_AB_not_in_B`. Read together, a GANB-only
event placed slightly too old by the adjustment of a short branch is as likely as an event on 702 that UWOD and PNZO do
not show.

## Running it

```bash
cd code/1kp_wgms/interpret_ks
python3 collect_runs.py    # ~1 min; peaks, lines and data amount per run
python3 call_branches.py   # seconds; thresholds are options, see --help
python3 compare_1kp.py     # seconds
```

Defaults point to the fern shard. For another shard, pass `--branches` and `--out` / `--tables`; they are read from the
current directory, so give full paths:

```bash
K=/group/esb/cesen/1kp/ks_analysis/1kp
python3 collect_runs.py  --branches $K/shards_recomputed_weights/<lineage>/focal_branch_to_dataset.tsv --out $K/interpretation/<lineage>
python3 call_branches.py --branches $K/shards_recomputed_weights/<lineage>/focal_branch_to_dataset.tsv --tables $K/interpretation/<lineage>
python3 compare_1kp.py   --tables $K/interpretation/<lineage>
```

`interpret_ks/run_interpretation.sh <lineage> [max outgroup Ks]` runs the three in a row with these paths, using the
venv `/group/esb/cesen/1kp/.venv`. The results above were made with

```bash
bash code/1kp_wgms/interpret_ks/run_interpretation.sh <lineage> 2.5
```

which passes `--max-outgroup-ks 2.5` to `collect_runs.py`. Without it, the lines are those of the plots, and nothing is
marked saturated.

The window columns of `branch_calls.tsv` span the windows of the readable A species (each plot has its own). The outputs
of each shard are in `ks_analysis/1kp/interpretation/<lineage>/`:
- `branch_calls.tsv`: one row per branch;
- `branch_evidence.tsv`: one row per branch and focal species, with its lines and peaks;
- `call_branches_summary.txt`: the call counts and the branches with disagreeing sister lines;
- `compare_1kp.tsv` and `compare_1kp_summary.txt`: the comparison, with the evidence of every 1KP branch;
- `runs*.tsv`: the collected fits.

The run of a focal species is found by matching the colour list of its config. The top-level `focal_colorings.tsv` is
overwritten by each new shard, so it is not used.

## Open

- The thresholds were set on 20 branches. Round 2 replaces "strong = both models agree" with a learned reliability.
- `on_child` (a peak below the tested node in one child clade only) occurs once, in the bryophytes.
- The outgroup limit of 2.5 is read off the survey of all trios (drift from 2, large above 2.5); 2 would be stricter.
  The plots still show the lines with the saturated trios, so a plot and its call can disagree where a trio was left
  out. Leaving out unnecessary saturated trios could become an option of ksrates itself (off by default), so the plots
  match; leaving out saturated (A+B)|C lines stays specific to these branch datasets.
- What to do with branches whose tested node or A|B line rests on saturated outgroups only (`lines_saturated`, most
  algae and many lycophyte branches): for now they are kept, with WGM calls capped at `wgm_weak`.
- The 50% bound of `peak_above_AB_not_in_B` is a choice.
- The 15% width term of the sharing test is a choice, not a fitted value.
- "Strong" (ELMM and LMM peaks within `--match-ln` 0.15 ln Ks, about 16%) is a choice too, and needs justifying. The
  two models are fitted to the same data, so agreement shows a peak survives a change of model, not that it is
  replicated. The ELMM models the young region with its exponential, the LMM with extra lognormals. Measured against
  a null (each peak against the other model's peaks of a random run of the same shard), agreement is far above chance
  below Ks 1 (fern ELMM 0.79-0.88 vs 0.12), where it removes the LMM components that stand in for the exponential.
  It is only modestly above chance at Ks 1-2 (about 0.5 vs 0.25) and barely at 2-3 (0.5-0.7 vs 0.3-0.55), where the
  components crowd. Ferns show a dip in the ELMM-LMM distances at 0.10-0.15; bryophytes and algae do not.
- Peaks younger than Ks 0.1 are ignored, so a very recent WGM is missed. Below 0.1 the ELMM exponential takes most of
  the signal, and lowering the limit would mostly add noise unless the young peak is clearly apart from it.
