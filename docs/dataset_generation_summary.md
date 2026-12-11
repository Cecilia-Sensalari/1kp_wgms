# How the per-branch Ks datasets are designed

## Aim

To find out whether a whole-genome multiplication (WGM) happened on a given branch of the plant tree, we compare the Ks distribution of the species below that branch with that of close and more distant relatives that lack the putative event. ksrates does this for a small set of species placed on a phylogeny, so it cannot be run on all ~1178 species of the 1KP tree at once. Instead we build one small **dataset** (a few species and the tree that relates them) for every branch of the 1KP species tree, so that every branch is tested with the same design.

## Starting material

- The rooted ASTRAL species tree of the 1KP project: 1178 species, fully bifurcating, 2354 branches excluding the root.
- A measure of how much Ks data each species carries: the median bin height of its own paranome Ks distribution (see "Choosing the species within a clade"). Earlier versions of this document used assembly quality instead (BUSCO and TransRate); that strategy is still implemented and is described below.

## The dataset of one branch

For each branch we take the clade below it, called **A**, and the sister clades met while walking from the branch toward the root, called **B**, **C** and **D**. B is the sister of A, C is the sister of the node above, D the next one up. Datasets built on branches positioned near the root of the 1KP phylogeny have fewer than three older clades, and the trees are smaller.

```
        ┌=== A   (tested branch for WGM)
     ┌──┤
     │  └─── B   (closest relatives)
  ┌──┤
  │  └────── C   (older relatives)
──┤
  └───────── D   (older relatives and outgroup)
```

From each clade we keep a few representatives, not all species. From A we take two species from each of its two child clades (up to 4); from each of B, C and D we take two, one from each of the two child clades of that sister clade (a sister clade with only one or two species is taken whole). A dataset therefore has between 4 and 10 species. If a child clade is too small to supply its two species, that part of the tree is simply left with fewer. The pruned tree of these species is what ksrates receives.

The roles of the clades:
- **A, B and C are focal species.** ksrates is run once for each of them. The plot of a focal species shows its paralog Ks distribution (the candidate WGM) together with its ortholog Ks distributions against the other species of the dataset, which date the divergences. B gives the closest comparison without the putative event, and C adds depth to the plot to relate the signal to the putative WGM on the tested branch.
- **D is an outgroup only.** It is not analysed itself; it helps to correct the Ks values for differences in evolutionary rate between lineages.

## Choosing the species within a clade

> **Work in progress.** The strategy described in this section became the default on 2026-10-30,
> replacing the quality-score one further down. It has not been run end to end, nor agreed on. Both are
> implemented in `make_branch_subtrees.py` and selected with `--selection`; `paranome` is the
> default. The measurements behind it are in
> [`ortholog_ks_path_distance_calibration.md`](ortholog_ks_path_distance_calibration.md), and
> the argument for the change in
> [`selection_strategy_decision.md`](selection_strategy_decision.md).

Where a clade has more species than we want from it, the representatives are chosen to be:
1. **Phylogenetically balanced.** When we need two species from a clade, we take one from each of its two sub-clades, so that the two come from different lineages and not from close neighbours. Where a sub-clade contains several species, it is in turn split into its own two sub-clades, and so on, until one species has to be chosen.
2. **Carrying enough Ks data.** Where one species has to be chosen from a group of species, we take the one with the highest **median bin height** of its own paranome Ks distribution.

**Median bin height** is the median of the 20 bar heights of the node-weighted paralog Ks histogram between Ks 0.5 and 2.5, at the 0.1 bin width ksrates uses. It measures the thing the analysis actually needs: whether there are enough paralog pairs in the Ks range where a WGM peak would appear for a peak to be visible at all. A species can have an excellent assembly and still have a thin paranome. Scored against 64 distributions labelled by eye without knowledge of the number, it separates usable from unusable with an AUC of 0.892; below 25 the distribution is unusable, 25 to 40 is borderline, above 40 is usable. The node weights are always recomputed from the Ks values over the Ks range of the plot (0.005 to 5), so that every duplication node sums to 1 within it, as in the ksrates plots. Until 2026-11-17 the bin heights were built from the weight column stored in the Ks files, which also counts the pairs above Ks 5; that made them 7-54% lower (median 22%) and gave the thresholds 20 and 30. The figures in the next paragraphs were measured on those older values.

**The B, C and D clades carry a second constraint**, because for them the species also has to sit at a divergence we can still measure. Each candidate's expected ortholog Ks with the A species is predicted from the path distance in the concatenated protein tree, `expected Ks = (path / 0.4531) ^ 1.266`, and only candidates inside a **budget** are considered: `budget = max(2.0, lowest expected Ks in the clade + 0.5)`. The floor of 2.0 keeps the choice well inside the range where ortholog Ks peaks are measurable (they stop being measurable past Ks 2.7); the `+ 0.5` term is what allows a deep clade, in which every candidate is already saturated, to still contribute a species. Within the budget, the pick is again the highest median bin height.

**The outgroup of a candidate is checked as well.** The rate adjustment of a species X by an outgroup O does not use one Ks value but three: `Ks_adjusted = ( Ks(A,X) + Ks(A,O) - Ks(X,O) ) / 2`. The third is *subtracted*, and it moves when the candidate moves, so a budget on `Ks(A,X)` alone does not keep it measurable. The clades are therefore chosen oldest first - D, then C, then B - and a candidate must also keep its distance to every already-chosen outgroup inside the measurable range (a path of 1.0, an expected Ks of 2.7). ksrates averages the adjustment over all available outgroups, so one unmeasurable trio spoils the mean instead of being ignored, which is why every outgroup has to clear and not just one.

Both conditions limit the same thing - how far the representative may sit from A. The first comes from wanting a close relative, the second from needing the outgroup term to exist; a candidate has to satisfy both, so the budget becomes the smaller of the two.

Where no candidate in the clade clears it, the least bad one is taken - fewest saturated outgroups first, then bin height - and the branch is flagged rather than dropped, so every branch still gets a dataset. The columns `B_outgroup_term`, `C_outgroup_term` and `D_outgroup_term` record this as `ok`, or `saturated:D`, or `saturated:D;partly:C` when the picked representatives do not all fail in the same way. **375 branches (16%) have a B whose subtracted term cannot be made measurable by any choice, and 347 (15%) the same for C** - all of them reported as reliable before this check existed. Adding it changed the representatives of only 45 branches, because in the rest no better candidate exists.

**Each candidate also receives a reliability flag** from its path distance to the A species: *reliable* up to path 1.0, *borderline* up to 1.5, *unreliable* beyond. Over the 2354 branches, 90.7% of the picks are reliable, 5.2% borderline and 4.1% unreliable. The flag does not choose anything; it records how much the ortholog Ks peak of that pair can be trusted in the rate adjustment that follows.

**What changes against the quality score.** 72.5% of the 2354 branches select at least one different species, and only 352 of the 1742 dataset ids survive (1755 are new). The datasets that change get more Ks data: among them the median bin height of the A representative rises from 70 to 79, and of the D representative from 72 to 86, while the share of picks below the unusable threshold of 20 falls from 18-21% to 14-18%. The change is uniform across lineages (69-78% of branches in every major group except the lycophytes, which have few species to choose between). What it cannot fix: about 800 A representatives, some 17%, are below bin height 20 under *both* strategies, because no species in those clades has a better paranome. Those branches are flagged, and the pipeline runs them anyway.

### The earlier strategy: assembly quality

Used with `--selection quality`. Kept because the decision to drop it has not been taken.

**Quality score of a transcriptome**: 0.8 x the percentile of its BUSCO value + 0.2 x the percentile of its TransRate score, both ranked over all transcriptomes.

We use percentiles (the share of species with a lower value) and not the raw values because BUSCO (30 to 98%) and TransRate (0.01 to 0.39) are on very different scales. Rescaling the raw values to a common range would let a few extreme assemblies decide how spread out the other species are, so that one measure could count more or less than its weight says. Percentiles always spread the species evenly, so the weights 0.8 and 0.2 mean what they say. The percentile also puts both measures on the same 0 to 1 scale, and it ranks the species almost like rescaled raw values do (rank correlation 0.98). The price is that small differences between species in the crowded middle of the range are enlarged.

**BUSCO and TransRate are not correlated.** Over the 1147 transcriptomes that have both values, the rank correlation between them is -0.10 (Pearson 0.07), which is practically none: a good BUSCO says nothing about the TransRate of the same assembly. Each measure therefore adds information, and the weights 0.8 and 0.2 are a choice, not something the data decides. We checked how much this choice matters by repeating the selection of all 2354 branches with other rules: BUSCO alone, no genome advantage, and several weaker or stronger TransRate contributions. Between 14% and 35% of the branches select at least one different species depending on the rule, and between 59% and 84% of the 1742 datasets are identical to the current ones. We kept the 0.8 and 0.2 weights. We did not find a published recipe for combining the two measures: studies generally report them side by side or use TransRate as a filter before ranking by BUSCO.

**Quality score of a genome-based species**: TransRate cannot be computed, since it needs sequencing reads. We measured their BUSCO (eukaryota set, complete and fragmented genes) on their protein-coding sequences, following the 1KP procedure as closely as the available software allows, and placed it among the BUSCO values of the transcriptomes, so that it gets a BUSCO percentile on the same scale (the share of species with a lower value). Their score is the BUSCO percentile alone, with no TransRate term. This is a convention, and it slightly favours good genomes: a transcriptome with the same BUSCO percentile B and an average TransRate scores about 0.8 x B + 0.1, so a genome scores higher than it whenever B is above 0.5, by up to 0.1. As a result a genome is usually chosen when the group of species it belongs to offers one (genomes with a low BUSCO, such as Pinta and Chlva, are the exceptions). In the final table 734 of the 1742 datasets contain at least one genome-based species, and every genome-based species appears in at least 3 datasets.

## The same dataset from different branches

Two neighbouring branches can lead to exactly the same set of species. For example, the two sister branches below a node each have the other as B, and share the same older clades. Their datasets contain the same species and the same tree, only the species in the A and B roles are exchanged.

```
 Branch 1 tests X                    Branch 2 tests Y

       ┌=== X  = A                         ┌─── X  = B
    ┌──┤                                ┌──┤
    │  └─── Y  = B                      │  └=== Y  = A
 ┌──┤                                ┌──┤
 │  └────── C                        │  └────── C
─┤                                  ─┤
 └───────── D                        └───────── D

          same species, same tree, only the roles of X and Y are swapped
```

A ksrates analysis depends only on the tree and on the focal species, and not on which branch we are testing, so running it twice would give identical results. We therefore identify a dataset by its species content, generate and compute it once, and keep a separate record of which branches it serves and which species are the A, B and C species of each of them.

Of the 2354 branches, this gives 1742 distinct datasets (a set of species and its tree). Each dataset needs one analysis per focal species, which is 9608 analyses in total. Without the merging, every branch would have its own dataset and 12050 analyses would be needed, 2442 of them (20%) repeating an analysis already done for another branch. In the sister-branch example, both branches read the same analyses, with the roles of the two species exchanged.

## From datasets to Ks values and plots

**Two stages: first compute the Ks values, then read them.** For every dataset and every focal species a ksrates configuration is prepared, and the work then runs in two stages.

1. *Computing.* All the Ks values that the datasets need are computed first, once, and stored in a shared database: the paralog Ks values of each species (one computation per species) and the ortholog Ks values of each pair of species (one per pair). A species or pair that occurs in many datasets is computed only once, the computations run in parallel on the cluster.
2. *Reading.* The ksrates analysis of each dataset and focal species then just reads the Ks values from the database, adjusts the divergences for the differences in evolutionary rate between lineages, and draws the plots. It starts only after the first stage has finished.

**Colours in the Ks plots and trees.** The divergence lines in the Ks plots are coloured by the role of the divergence in the tested branch, so that the same divergence has the same colour in every plot of that branch: the divergence at the tested branch itself, where the A species split into their two child clades, is red, and the divergences below it, among the species of one child clade, are light red; the one between A and B is dark blue, divergences inside B are a lighter blue, the one between A+B and C is dark gold and those inside C are a lighter gold. The split of the outgroup D is not drawn. When two branches that share a dataset give a node a different role, the plots of the species concerned are made once for each of them: this adds 649 analyses to the 9608 mentioned earlier, for a total of 10257 analyses.

<p align="center"><img src="dataset_colours.svg" alt="Colours of the divergences by their role in the tested branch" width="800"></p>

**Interpreting a branch.** For a branch we read the plots of its A and B species, and C for more depth. The evidence is combined: for example, the plot of an A species shows a peak that is not shared with B, and the plot of a B species shows no such peak shared with A. This part needs to be automated and to be further developed.

## For discussion

- The BUSCO values of the genome species are not exactly comparable with the ones of the 1KP transcriptomes: the exact BUSCO version used by 1KP is not stated, and BUSCO was applied to annotated gene models of genomes and not to predicted proteins of an assembly.
- The quality score only decides which species represent a clade. A species with a good score can still give a poor Ks distribution, so the score is a proxy for data quality and not a guarantee for the Ks analysis. This is the observation that led to the paranome strategy above.
- **Open (work in progress):** whether to drop clade D from the datasets. Every C-role saturation and about a fifth of the B-role ones are caused by the distance to D; dropping it would clear roughly 60% of them, at the price of a three-clade dataset. D stays in for now.
- **Open (work in progress):** whether to adopt the paranome strategy. It has not been run end to end, and regenerating the datasets under it keeps only 352 of the 1742 existing dataset ids, replacing the rest with 1755 new ones. No Ks values are lost by that: Ks is stored per species and per pair in the Ks database, not per dataset.
- Genomes are chosen as representatives in most datasets where they are available (734 of 1742). Is this preference acceptable, or should genomes and transcriptomes compete on equal terms?
- The whole pipeline, from the Ks estimation to the plots and tree figures, is so far tested on two eudicots datasets before the full run.

## A real example

The example is dataset 3f941c03, with five legumes: *Phaseolus vulgaris* (genome), *Glycine soja* (KEGA), *Bituminaria bituminosa* (TVSH), *Codariocalyx motorius* (SUAK) and *Apios americana* (NXOH, the outgroup D). The dataset serves two sister branches:
- **Branch 2352:** A is *Glycine soja* and *Bituminaria bituminosa*, B is *Phaseolus vulgaris*, C is *Codariocalyx motorius*.
- **Branch 2351:** A is *Phaseolus vulgaris*, B is *Glycine soja* and *Bituminaria bituminosa*, C is *Codariocalyx motorius*.

We follow one species, *Bituminaria bituminosa* (TVSH), which is an A species for branch 2352 and a B species for branch 2351. In each tree figure the tested branch is the thick red one and the species of the plot has a pale box.

**TVSH as an A species, branch 2352.**

![Tree with branch lengths in Ks units, branch 2352, TVSH as focal species](figures/example_TVSH_A_b2352_tree.png)

![Rate-adjusted mixed Ks distribution of TVSH, branch 2352](figures/example_TVSH_A_b2352_plot.png)

**TVSH as a B species, branch 2351.**

![Tree with branch lengths in Ks units, branch 2351, TVSH as focal species](figures/example_TVSH_B_b2351_tree.png)

![Rate-adjusted mixed Ks distribution of TVSH, branch 2351](figures/example_TVSH_B_b2351_plot.png)

How to read them:
- The grey distribution is the same in both plots, since it belongs to the species. Only the colours of the divergence lines change with the role of each divergence. The divergence with *Glycine soja* is red (inside A) for branch 2352 and light blue (inside B) for branch 2351. The divergence with *Phaseolus vulgaris* is dark blue in both, since it separates A from B whichever way round they are. The divergence with *Codariocalyx motorius* is dark gold in both.
- The distribution has a clear peak at a Ks of about 0.6, and all the divergences, between 0.21 and 0.30 after the adjustment, lie to the left of it. The duplications that make the peak are therefore older than the divergence of these species from each other: they are shared by all of them and are not specific to either tested branch.
