#!/usr/bin/env python3
"""Compare two focal_branch_to_dataset.tsv tables, branch by branch.

Written to answer the first question anyone will ask about switching the selection strategy:
how much actually changes. It reports, per clade role, how many branches keep exactly the same
species, how the datasets regroup, and - since the whole argument for the paranome strategy is
that it picks species whose Ks distribution can carry the analysis - how the median bin height
of the chosen representatives moves.

    python3 compare_selection_tables.py OLD.tsv NEW.tsv

Needs only the standard library plus calib_common for the bin heights and lineages, so it runs
outside the ksrates container (unlike make_branch_subtrees.py, which needs ete3).
"""

from __future__ import annotations

import argparse
import collections
import csv
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "calibration"))
import calib_common as C

ROLES = ("A_species", "B_species", "C_species", "D_species")
# Median bin height below which a paranome Ks distribution was judged unreadable, and doubtful, by the blind labels
# (weights recomputed over the plotted Ks range; on the earlier stored weights they were 20 and 30)
UNREADABLE, DOUBTFUL = 25, 40


def read(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {row["traversal_order"]: row for row in rows}


def members(row, role):
    return tuple(s for s in row.get(role, "").split(",") if s)


def bin_height_summary(rows, role, bins):
    values = [bins[s] for row in rows for s in members(row, role) if s in bins]
    return statistics.median(values) if values else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("old")
    ap.add_argument("new")
    args = ap.parse_args()

    old, new = read(args.old), read(args.new)
    shared = sorted(set(old) & set(new), key=int)
    print(f"branches: {len(old)} old, {len(new)} new, {len(shared)} in both")
    only_old, only_new = set(old) - set(new), set(new) - set(old)
    if only_old or only_new:
        print(f"  only in old: {len(only_old)}   only in new: {len(only_new)}")

    bins = C.median_bin_heights()
    lineages = C.groups()

    print(f"\n{'role':<12}{'identical':>11}{'changed':>9}{'med binH old':>14}{'med binH new':>14}")
    changed_branches = set()
    for role in ROLES:
        # Only branches where the role exists at all: a branch near the root has no D clade,
        # and counting those as "identical" would inflate every percentage.
        present = [b for b in shared if members(old[b], role) or members(new[b], role)]
        same = sum(1 for b in present
                   if set(members(old[b], role)) == set(members(new[b], role)))
        changed_branches.update(b for b in present
                                if set(members(old[b], role)) != set(members(new[b], role)))
        pct = 100 * same / len(present) if present else 0
        lo = bin_height_summary([old[b] for b in present], role, bins)
        hi = bin_height_summary([new[b] for b in present], role, bins)
        print(f"{role:<12}{same:>7} ({pct:4.1f}%){len(present) - same:>9}"
              f"{(f'{lo:.0f}' if lo else '-'):>14}{(f'{hi:.0f}' if hi else '-'):>14}")

    # The medians above are diluted by the branches the strategy did not touch, which are the
    # majority. Where it DID change the pick is where its claim has to be tested, so the same
    # comparison is repeated over those branches alone, and against the thresholds that matter.
    print(f"\n{'role':<12}{'changed':>9}{'med binH old':>14}{'med binH new':>14}"
          f"{f'picks <{UNREADABLE}':>12}{f'picks <{DOUBTFUL}':>12}   (changed branches only)")
    for role in ROLES:
        present = [b for b in shared if members(old[b], role) or members(new[b], role)]
        diff = [b for b in present
                if set(members(old[b], role)) != set(members(new[b], role))]
        if not diff:
            continue
        before = [bins[s] for b in diff for s in members(old[b], role) if s in bins]
        after = [bins[s] for b in diff for s in members(new[b], role) if s in bins]
        unreadable = f"{sum(v < UNREADABLE for v in before)} -> {sum(v < UNREADABLE for v in after)}"
        doubtful = f"{sum(v < DOUBTFUL for v in before)} -> {sum(v < DOUBTFUL for v in after)}"
        print(f"{role:<12}{len(diff):>9}{statistics.median(before):>14.0f}"
              f"{statistics.median(after):>14.0f}{unreadable:>12}{doubtful:>12}")

    # The same over all branches: the effect on the survey as a whole, diluted by the clades that offer no choice
    print(f"\n{'role':<12}{'picks':>7}{'med binH old':>14}{'med binH new':>14}"
          f"  {f'share <{UNREADABLE}':>16}   (all branches)")
    for role in ROLES:
        present = [b for b in shared if members(old[b], role) or members(new[b], role)]
        before = [bins[s] for b in present for s in members(old[b], role) if s in bins]
        after = [bins[s] for b in present for s in members(new[b], role) if s in bins]
        if not before or not after:
            continue
        share = (f"{100 * sum(v < UNREADABLE for v in before) / len(before):.1f}% -> "
                 f"{100 * sum(v < UNREADABLE for v in after) / len(after):.1f}%")
        print(f"{role:<12}{len(after):>7}{statistics.median(before):>14.0f}"
              f"{statistics.median(after):>14.0f}  {share:>16}")
    slots_old = [bins[s] for b in shared for role in ROLES for s in members(old[b], role) if s in bins]
    slots_new = [bins[s] for b in shared for role in ROLES for s in members(new[b], role) if s in bins]
    print(f"{'all roles':<12}{len(slots_new):>7}{statistics.median(slots_old):>14.0f}"
          f"{statistics.median(slots_new):>14.0f}"
          f"  {f'{100 * sum(v < UNREADABLE for v in slots_old) / len(slots_old):.1f}% -> ' f'{100 * sum(v < UNREADABLE for v in slots_new) / len(slots_new):.1f}%':>16}")

    # Clade A representatives that stay below the unreadable threshold whichever table is used: the clade has nothing
    # better, so no selection rule can repair them
    stuck = sum(
        1 for b in shared for s in members(new[b], "A_species")
        if s in bins and bins[s] < UNREADABLE
        and all(bins.get(o, 0) < UNREADABLE for o in members(old[b], "A_species"))
    )
    a_new = sum(len(members(new[b], "A_species")) for b in shared)
    print(f"\nA representatives below {UNREADABLE} in the new table, on branches whose old A representatives are all "
          f"below {UNREADABLE} too: {stuck} of {a_new} ({100 * stuck / max(a_new, 1):.1f}%)")

    print(f"\nbranches whose species set changed in at least one role: "
          f"{len(changed_branches)} of {len(shared)} "
          f"({100 * len(changed_branches) / max(len(shared), 1):.1f}%)")

    ids_old = {old[b].get("dataset_id") for b in shared}
    ids_new = {new[b].get("dataset_id") for b in shared}
    print(f"distinct dataset_id over those branches: {len(ids_old)} old, {len(ids_new)} new, "
          f"{len(ids_old & ids_new)} unchanged")

    if changed_branches:
        counts = collections.Counter(
            lineages.get(members(new[b], "A_species")[0], "?")
            for b in changed_branches if members(new[b], "A_species"))
        # A share on its own says nothing: algae are a large part of this tree. What matters is
        # the share among CHANGED branches against the share among all of them.
        base = collections.Counter(
            lineages.get(members(new[b], "A_species")[0], "?")
            for b in shared if members(new[b], "A_species"))
        print("\nchanged branches by lineage of the first A species:")
        print(f"  {'lineage':<12}{'changed':>8}{'of all':>8}{'rate':>8}")
        for group in C.GROUP_ORDER:
            if base.get(group):
                rate = 100 * counts.get(group, 0) / base[group]
                print(f"  {group:<12}{counts.get(group, 0):>8}{base[group]:>8}{rate:>7.1f}%")

    levels = collections.Counter(row.get("rate_adjustment_reliability", "")
                                 for row in new.values())
    if any(levels.get(l) for l in C.RELIABILITY_LEVELS):
        total = sum(levels.values()) or 1
        print("\nrate-adjustment reliability in the new table:")
        for level in (*C.RELIABILITY_LEVELS, ""):
            if levels.get(level):
                name = level or "(empty)"
                print(f"  {name:<12}{levels[level]:>6}  ({100 * levels[level] / total:4.1f}%)")


if __name__ == "__main__":
    main()
