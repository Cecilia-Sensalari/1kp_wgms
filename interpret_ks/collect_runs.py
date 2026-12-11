#!/usr/bin/env python3
"""Collect the ELMM / LMM peaks and the rate-adjusted divergence lines of every ksrates run of a shard.

For every branch of the shard and every focal species (A, B, C) of the branch, this finds the run that draws the plot
of that species for that branch (the run whose config has the branch's colour list), and reads, once per run:
  - the lognormal components of the best ELMM model and of the best LMM model, as peaks (mode in Ks, weight); the
    exponential component of the ELMM only absorbs the low-Ks noise and is not a peak;
  - the rate-adjusted Ks of each divergence node, with the role of the node in the branch (tested node, A|B, ...),
    taken from the divergence_colors of the run config;
  - the median bin height of the species' paralog Ks distribution, with the weights recomputed as ksrates does.

Outputs (in --out):
  branch_runs.tsv   branch, focal species, its clade (A/B/C), its A child clade (1/2, A only), run
  runs.tsv          one row per run: species, data amount, chosen models and their BIC gaps
  runs_peaks.tsv    one row per run, model and component: mode, ln mean/SD, weight, ln distance to the closest
                    component of the other model
  runs_lines.tsv    one row per run and divergence node: role, adjusted Ks, SD, sister species, and whether it rests on
                    saturated outgroups only (--max-outgroup-ks)

Usage:  collect_runs.py [--branches shards_recomputed_weights/fern/focal_branch_to_dataset.tsv] [--out interpretation/fern]
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import pandas as pd

from common import (
    ANALYSIS_DIR,
    ROLE_KEYS,
    a_child_clades,
    branch_groups,
    config_path,
    divergence_palette,
    find_run,
    ksrates_species_name,
    load_newick,
    load_paralog_ks,
    median_bin_height,
    node_roles,
    rate_adjustment_dir,
    read_adjustment,
    read_branch_table,
    read_config_colors,
    read_elmm,
    read_lmm,
    lognormal_mode,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--branches", type=Path, default=ANALYSIS_DIR / "shards_recomputed_weights/fern/focal_branch_to_dataset.tsv")
    parser.add_argument("--out", type=Path, default=ANALYSIS_DIR / "interpretation/fern")
    parser.add_argument(
        "--max-outgroup-ks", type=float, default=None,
        help="rebuild the divergence lines without the trios whose outgroup is further than this (Ks) from the focal "
        "or sister species, when the line has other trios, and mark lines that rest on such trios only as saturated "
        "(default: lines as ksrates draws them, none marked)",
    )
    return parser.parse_args()


def peaks_of(components: pd.DataFrame, model: str, run: str) -> pd.DataFrame:
    peaks = components.copy()
    peaks["mode"] = [lognormal_mode(m, s) for m, s in zip(peaks["ln_mean"], peaks["ln_sd"])]
    peaks = peaks.sort_values("mode").reset_index(drop=True)
    peaks.insert(0, "component", range(1, len(peaks) + 1))
    peaks.insert(0, "model", model)
    peaks.insert(0, "run", run)
    return peaks


def main() -> None:
    args = parse_args()
    palette = divergence_palette()
    role_of_color = dict(zip(palette, ROLE_KEYS))

    branch_rows, runs = [], {}
    for row in read_branch_table(args.branches):
        branch, dataset = row["traversal_order"], row["dataset_id"]
        groups = branch_groups(row)
        tree = load_newick(row["newick_tree"])
        children = a_child_clades(tree, groups[0])
        for clade, members in zip("ABC", groups):
            for focal in sorted(members):
                colors = [palette[ROLE_KEYS.index(role)] for role in node_roles(tree, focal, groups)]
                run_dir = find_run(dataset, focal, colors)
                if run_dir is None:
                    print(f"WARNING: branch {branch}: no run of {focal} in dataset {dataset} with colours {colors}", file=sys.stderr)
                    continue
                run = f"{dataset}/{run_dir.name}"
                runs[run] = (run_dir, focal)
                child = next((i + 1 for i, c in enumerate(children) if focal in c), "") if clade == "A" else ""
                branch_rows.append(
                    {"branch": branch, "dataset": dataset, "focal": focal, "clade": clade, "a_child_clade": child, "run": run}
                )

    run_rows, peak_tables, line_tables, ks_cache = [], [], [], {}
    for run, (run_dir, focal) in sorted(runs.items()):
        species = ksrates_species_name(focal)
        rate_dir = rate_adjustment_dir(run_dir)
        paralogs_dir = rate_dir / "paralogs_analyses"
        try:
            elmm, elmm_info = read_elmm(paralogs_dir, species)
            lmm, lmm_info = read_lmm(paralogs_dir, species)
            lines = read_adjustment(rate_dir, species, args.max_outgroup_ks)
        except FileNotFoundError as error:
            print(f"WARNING: run {run}: {error}", file=sys.stderr)
            continue

        dataset = run.split("/")[0]
        colors = read_config_colors(config_path(dataset, run_dir.name))
        if len(colors) != len(lines):
            print(f"WARNING: run {run}: {len(colors)} colours for {len(lines)} divergence nodes", file=sys.stderr)
        lines["role"] = [role_of_color.get(colors[n - 1], "") if n <= len(colors) else "" for n in lines["node"]]
        lines.insert(0, "run", run)
        line_tables.append(lines)

        peaks = pd.concat([peaks_of(elmm, "ELMM", run), peaks_of(lmm, "LMM", run)], ignore_index=True)
        for model, other in (("ELMM", "LMM"), ("LMM", "ELMM")):
            other_modes = peaks.loc[peaks["model"] == other, "mode"].values
            mask = peaks["model"] == model
            peaks.loc[mask, "partner_ln_distance"] = [
                min((abs(math.log(m) - math.log(o)) for o in other_modes), default=float("nan"))
                for m in peaks.loc[mask, "mode"]
            ]
        peak_tables.append(peaks)

        if species not in ks_cache:
            ks = load_paralog_ks(species)
            ks_cache[species] = (median_bin_height(ks), len(ks))
        run_rows.append(
            {
                "run": run,
                "dataset": dataset,
                "focal": focal,
                "species": species,
                "median_bin_height": round(ks_cache[species][0], 2),
                "n_ks": ks_cache[species][1],
                "elmm_model": elmm_info["model"],
                "elmm_bic_gap": round(elmm_info["bic_gap_to_next_model"], 2),
                "elmm_exponential_weight": round(elmm_info["exponential_weight"], 4),
                "lmm_model": lmm_info["model"],
                "lmm_bic_gap": round(lmm_info["bic_gap_to_next_model"], 2),
            }
        )

    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(branch_rows).to_csv(args.out / "branch_runs.tsv", sep="\t", index=False)
    pd.DataFrame(run_rows).to_csv(args.out / "runs.tsv", sep="\t", index=False)
    pd.concat(peak_tables).round(5).to_csv(args.out / "runs_peaks.tsv", sep="\t", index=False)
    pd.concat(line_tables).round(5).to_csv(args.out / "runs_lines.tsv", sep="\t", index=False)
    print(
        f"{len(branch_rows)} (branch, focal species) rows, {len(runs)} runs found, {len(run_rows)} read; "
        f"tables in {args.out}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
