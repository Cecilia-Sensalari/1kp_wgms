#!/usr/bin/env python3
"""Call a WGM per branch from the ELMM / LMM peaks of its A, B and C species (tables of collect_runs.py).

A WGM on the tested branch happened after A split from B and before the A species split from each other, so in the
plot of an A species it gives a paralog peak between the red line (the tested node, where A splits into its two child
clades) and the dark blue line (A|B). This window W is read in each plot itself, so the rate adjustment of that plot
carries over. For a tip branch (a single A species) there is no red line and W starts at 0.

The evidence is read in three steps:
  1. A: is there a peak in W, in at least one species of EACH child clade of the tested node? A peak in W in one child
     clade only contradicts the tree: that plot puts the event before the split of A, the other clade lacks it.
  2. B: does B show the same peak? B lacks the event if it happened on the tested branch. For an event shared by A
     and B, the stretch from the duplication to the A|B split is one ancestral branch, so the peak sits the same
     distance in Ks above the A|B line in both plots: peak_A - line_A = peak_B - line_B. A B peak that does, and is
     not clearly younger than A|B, means the A peak is the older event shared by A and B.
  3. C: the same check against the (A+B)|C line, for an event shared with C.

A peak is an ELMM or LMM lognormal component (never the ELMM exponential) with SD in ln Ks <= --max-ln-sd and mode in
[--min-mode, --max-mode]. It is "strong" when the other model has a peak within --match-ln (in ln Ks). It needs a
weight >= --min-weight, or >= --min-weight-strong when strong (small peaks both models agree on, as on short branches).
A divergence line counts with an uncertainty of its SD, but at least --line-rel-tol of its Ks. A node with several
sister species is at their mean. When its sister lines lie more than --sister-ratio apart, the rate adjustment failed
for some of them and the mean may be where no sister puts the node: such lines are listed in sister_lines_disagree,
but the calls do not use them.

Call classes:
  wgm_supported   every A child clade has a strong peak in W, B and C do not share it, A and B have enough data
  wgm_weak        as above, but some evidence is weaker (one model only, B thin or missing, one A child clade thin,
                  tested node or A|B line on saturated outgroups only)
  A_inconsistent  the peak is in W in one A child clade only, the other clade has data and no peak there: the A plots
                  disagree on their shared history (imprecise adjustment on a short branch, or missing data)
  older_shared    the A peak is shared with B (event on the branch above) or with C (older still)
  on_child        no peak in W, but a peak clearly younger than the tested node in one A child clade only, the other
                  clade has data and none: consistent with the tree, the event is below the tested branch
  no_wgm          no peak in W in any informative A species; reason A_peak_older_than_AB when every informative A
                  child clade has a strong peak between the A|B and (A+B)|C lines (an event on the branch above);
                  reason peak_above_AB_not_in_B when every informative A child clade has a peak just above W (at most
                  --just-above-ab above A|B) that no readable B species shows at the shared position: A and B
                  disagree on whether the event is older than their split, to be checked by eye
  uninformative   no A species is informative: too little Ks data, or the red and A|B lines overlap within their SDs

Outputs (in --tables): branch_calls.tsv (one row per branch), branch_evidence.tsv (one row per branch and focal
species, with its lines and peaks) and call_branches_summary.txt (the call counts and the branches with disagreeing
sister lines, as printed).

With tables from collect_runs.py --max-outgroup-ks, lines resting on saturated outgroups only are marked. An (A+B)|C
line so marked is left out, and the C check with it (reason no_C_check). A tested node or A|B line so marked, in an
informative A species or a B species, gives the reason lines_saturated, which makes a WGM call wgm_weak. Both reasons
are reported on every call.

Usage:  call_branches.py [--branches shards_recomputed_weights/fern/focal_branch_to_dataset.tsv] [--tables interpretation/fern]
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from common import ANALYSIS_DIR, read_branch_table


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--branches", type=Path, default=ANALYSIS_DIR / "shards_recomputed_weights/fern/focal_branch_to_dataset.tsv")
    parser.add_argument("--tables", type=Path, default=ANALYSIS_DIR / "interpretation/fern", help="collect_runs.py output")
    parser.add_argument("--min-weight", type=float, default=0.10, help="minimum weight of a peak component")
    parser.add_argument(
        "--min-weight-strong", type=float, default=0.05,
        help="minimum weight of a component that the other model also finds (within --match-ln)",
    )
    parser.add_argument("--min-mode", type=float, default=0.10, help="peaks younger than this are ignored (Ks)")
    parser.add_argument("--max-mode", type=float, default=3.0, help="peaks older than this are ignored (saturation, Ks)")
    parser.add_argument(
        "--max-ln-sd", type=float, default=0.8,
        help="broader components (SD in ln Ks) are background, not peaks: in the fern runs all of them sit near Ks 0",
    )
    parser.add_argument(
        "--line-rel-tol", type=float, default=0.10,
        help="uncertainty of a divergence line: its SD, but at least this fraction of its Ks (the SDs of the "
        "adjustment table, often < 0.01, leave out the error of the adjustment itself)",
    )
    parser.add_argument("--match-ln", type=float, default=0.15, help="ELMM and LMM peaks closer than this agree (ln Ks)")
    parser.add_argument(
        "--shared-rel", type=float, default=0.15,
        help="a B (C) peak shares the A peak when their distances above the A|B ((A+B)|C) line differ by less than "
        "the uncertainty of the two lines plus this fraction of the larger distance",
    )
    parser.add_argument(
        "--thin", type=float, default=25.0,
        help="species with a median bin height below this have too little Ks data (the unusable threshold of the "
        "labelled species, see docs/make_branch_subtrees.md)",
    )
    parser.add_argument(
        "--sister-ratio", type=float, default=1.4,
        help="sister lines of one node further apart than this ratio are reported (3 SD for two estimates with the "
        "8%% adjustment error of the calibration)",
    )
    parser.add_argument(
        "--just-above-ab", type=float, default=0.5,
        help="a no_wgm branch gets the reason peak_above_AB_not_in_B when every informative A child clade has a peak "
        "above W but at most this fraction above the A|B line, and no readable B species shows it at the shared "
        "position",
    )
    return parser.parse_args()


def fmt_peaks(peaks: pd.DataFrame) -> str:
    return ";".join(
        f"{m}:{k:.2f}(w{w:.2f}{'*' if s else ''})"
        for m, k, w, s in zip(peaks["model"], peaks["mode"], peaks["weight"], peaks["strong"])
    )


def qualifying_peaks(peaks: pd.DataFrame, args: argparse.Namespace) -> pd.DataFrame:
    keep = peaks[
        (peaks["weight"] >= min(args.min_weight, args.min_weight_strong))
        & (peaks["ln_sd"] <= args.max_ln_sd)
        & (peaks["mode"] >= args.min_mode)
        & (peaks["mode"] <= args.max_mode)
    ].copy()
    strong = []
    for _, peak in keep.iterrows():
        other = keep[keep["model"] != peak["model"]]
        strong.append(bool(len(other)) and bool((np.abs(np.log(other["mode"]) - math.log(peak["mode"])) <= args.match_ln).any()))
    keep["strong"] = strong
    return keep[(keep["weight"] >= args.min_weight) | (keep["strong"] & (keep["weight"] >= args.min_weight_strong))]


def line(lines: pd.DataFrame, role: str, rel_tol: float) -> Optional[pd.Series]:
    """The divergence line of a role, with "err" = max(SD, rel_tol x Ks)."""
    rows = lines[lines["role"] == role]
    if not len(rows):
        return None
    found = rows.iloc[0].copy()
    found["err"] = max(found["sd"], rel_tol * found["ks"])
    # tables of collect_runs.py without --max-outgroup-ks have no saturated column: no line is marked
    found["saturated"] = bool(found.get("saturated", False))
    return found


def disagreeing_lines(focal: str, s: dict, args: argparse.Namespace) -> List[str]:
    """The lines of a species whose sister lines lie more than --sister-ratio apart (ignoring lines below --min-mode)."""
    roles = ("tested", "AB", "ABC") if s["clade"] == "A" else ("AB",) if s["clade"] == "B" else ("ABC",)
    return [
        f"{role}:{focal}({s[role]['ks_min']:.2f}-{s[role]['ks_max']:.2f})"
        for role in roles
        if s[role] is not None
        and s[role]["ks_min"] >= args.min_mode
        and s[role]["ks_max"] > args.sister_ratio * s[role]["ks_min"]
    ]


def shares(
    a_peaks: List[float], a_line: Optional[pd.Series], other_peaks: pd.DataFrame, other_line: Optional[pd.Series],
    rel: float,
) -> List[str]:
    """Peaks of a B (C) species as far above the A|B ((A+B)|C) line as an A peak is above it, not younger than it.

    The distance is compared in Ks, not as a ratio: the stretch from a shared duplication to the split is one ancestral
    branch, with the same Ks in both lineages, however fast each evolved after the split.
    """
    if a_line is None or other_line is None:
        return []
    found = []
    for q in other_peaks["mode"]:
        if q < other_line["ks"] - other_line["err"]:
            continue
        for p in a_peaks:
            above_a, above_other = p - a_line["ks"], q - other_line["ks"]
            tol = a_line["err"] + other_line["err"] + rel * max(abs(above_a), abs(above_other))
            if abs(above_a - above_other) <= tol:
                found.append(f"{q:.2f}")
                break
    return found


def main() -> None:
    args = parse_args()
    branch_runs = pd.read_csv(args.tables / "branch_runs.tsv", sep="\t", dtype=str)
    runs = pd.read_csv(args.tables / "runs.tsv", sep="\t").set_index("run")
    all_peaks = pd.read_csv(args.tables / "runs_peaks.tsv", sep="\t")
    all_lines = pd.read_csv(args.tables / "runs_lines.tsv", sep="\t")
    peaks_by_run = {run: qualifying_peaks(group, args) for run, group in all_peaks.groupby("run")}
    lines_by_run = {run: group for run, group in all_lines.groupby("run")}
    empty_peaks = qualifying_peaks(all_peaks.iloc[0:0], args)

    calls, evidence = [], []
    for row in read_branch_table(args.branches):
        branch = row["traversal_order"]
        members = branch_runs[branch_runs["branch"] == branch]
        species: Dict[str, dict] = {}
        for _, member in members.iterrows():
            run = member["run"]
            lines = lines_by_run.get(run, all_lines.iloc[0:0])
            mbh = float(runs.loc[run, "median_bin_height"]) if run in runs.index else float("nan")
            species[member["focal"]] = {
                "clade": member["clade"],
                "child": member["a_child_clade"] if isinstance(member["a_child_clade"], str) else "",
                "run": run,
                "mbh": mbh,
                "thin": not mbh >= args.thin,
                "peaks": peaks_by_run.get(run, empty_peaks),
                "tested": line(lines, "tested", args.line_rel_tol),
                "AB": line(lines, "AB", args.line_rel_tol),
                "ABC": line(lines, "ABC", args.line_rel_tol),
            }
            # an (A+B)|C line on saturated outgroups only is left out: it only serves the C check, which is skipped
            abc = species[member["focal"]]["ABC"]
            species[member["focal"]]["ABC_dropped"] = abc is not None and abc["saturated"]
            if species[member["focal"]]["ABC_dropped"]:
                species[member["focal"]]["ABC"] = None

        # 1. A: peaks in W per informative species, each with its child clade
        a_hits: List[dict] = []
        clades: Dict[str, Dict[str, bool]] = {}
        for focal, s in species.items():
            if s["clade"] != "A":
                continue
            tested, ab = s["tested"], s["AB"]
            s["overlap"] = ab is None or (tested is not None and ab["ks"] - tested["ks"] < tested["err"] + ab["err"])
            s["informative"] = not s["thin"] and not s["overlap"]
            if ab is not None:
                low = tested["ks"] - tested["err"] if tested is not None else 0.0
                high = ab["ks"] + ab["err"]
                s["window"] = (low, high)
                # share of the lineage's Ks since the A|B split that lies on the tested branch (1 on a tip branch)
                s["window_rel"] = (ab["ks"] - tested["ks"]) / ab["ks"] if tested is not None and ab["ks"] > 0 else 1.0
                in_w = s["peaks"][(s["peaks"]["mode"] > low) & (s["peaks"]["mode"] < high)]
                abc = s["ABC"]
                oldest = abc["ks"] + abc["err"] if abc is not None else high
                above = s["peaks"][
                    (s["peaks"]["mode"] >= high) & (s["peaks"]["mode"] < oldest) & s["peaks"]["strong"]
                ]
                # just older than A|B, whatever the model agreement: checked against B for peak_above_AB_not_in_B
                just_above = s["peaks"][
                    (s["peaks"]["mode"] >= high) & (s["peaks"]["mode"] <= ab["ks"] * (1 + args.just_above_ab))
                ]
                # clearly younger than the tested node: an event below the tested branch
                young = s["peaks"][s["peaks"]["mode"] < low] if tested is not None else s["peaks"].iloc[0:0]
            else:
                s["window"] = s["window_rel"] = None
                in_w = above = just_above = young = s["peaks"].iloc[0:0]
            s["in_w"], s["young"] = in_w, young
            clade = clades.setdefault(
                s["child"],
                {"informative": False, "hit": False, "strong": False, "above": False, "young": False, "just_above": []},
            )
            if s["informative"]:
                clade["informative"] = True
                clade["above"] |= bool(len(above))
                clade["young"] |= bool(len(young))
                clade["just_above"] += [(m, s["AB"]) for m in just_above["mode"]]
                a_hits += [
                    {"child": s["child"], "mode": m, "strong": st, "AB": s["AB"], "ABC": s["ABC"], "shared_by": []}
                    for m, st in zip(in_w["mode"], in_w["strong"])
                ]

        # 2-3. B and C: which A peaks do they share?
        shared = {"B": set(), "C": set()}
        for focal, s in species.items():
            if s["clade"] not in ("B", "C"):
                continue
            role = "AB" if s["clade"] == "B" else "ABC"
            found = []
            for hit in a_hits:
                found_here = shares([hit["mode"]], hit[role], s["peaks"], s[role], args.shared_rel)
                if found_here:
                    hit["shared_by"].append(focal)
                    shared[s["clade"]].add(focal)
                found += found_here
            s["shared"] = sorted(set(found))

        # child clades with a peak in W that neither B nor C shares
        for hit in a_hits:
            if not hit["shared_by"]:
                clades[hit["child"]]["hit"] = True
                clades[hit["child"]]["strong"] |= bool(hit["strong"])
        informative_clades = [c for c in clades.values() if c["informative"]]
        hit_clades = [c for c in informative_clades if c["hit"]]
        # the tested node and A|B lines the call rests on (informative A species, B species), when on saturated
        # outgroups only; and C checks skipped for lack of an (A+B)|C line that is not saturated
        flags = []
        if any(
            (s["clade"] == "A" and s.get("informative") and any(s[r] is not None and s[r]["saturated"] for r in ("tested", "AB")))
            or (s["clade"] == "B" and s["AB"] is not None and s["AB"]["saturated"])
            for s in species.values()
        ):
            flags.append("lines_saturated")
        if any(s["ABC_dropped"] for s in species.values()):
            flags.append("no_C_check")
        reasons = []
        if not informative_clades:
            a_species = [s for s in species.values() if s["clade"] == "A"]
            if all(s["thin"] for s in a_species):
                reasons.append("A_thin")
            if any(s["overlap"] for s in a_species):
                reasons.append("window_overlap")
            call = "uninformative"
        elif not a_hits:
            young_clades = [c for c in informative_clades if c["young"]]
            if young_clades and len(young_clades) < len(informative_clades):
                call = "on_child"
            else:
                call = "no_wgm"
                if all(c["above"] for c in informative_clades):
                    reasons.append("A_peak_older_than_AB")
                # A puts the event just before the A|B split, but B, which would then share it, does not show it: an
                # event on the tested branch placed slightly too old, or B (or its adjustment) missing it. For review.
                b_readable = [s for s in species.values() if s["clade"] == "B" and not s["thin"] and s["AB"] is not None]
                if b_readable and all(c["just_above"] for c in informative_clades) and not any(
                    shares([m], ab_a, s["peaks"], s["AB"], args.shared_rel)
                    for c in informative_clades for m, ab_a in c["just_above"] for s in b_readable
                ):
                    reasons.append("peak_above_AB_not_in_B")
        elif not hit_clades:
            call = "older_shared"
            reasons += [f"shared_with_{clade}:{','.join(sorted(focals))}" for clade, focals in shared.items() if focals]
        elif len(hit_clades) < len(informative_clades):
            call = "A_inconsistent"
        else:
            if len(informative_clades) < len(clades):
                reasons.append("one_A_child_clade_uninformative")
            if not all(c["strong"] for c in hit_clades):
                reasons.append("one_model_only")
            b_species = [s for s in species.values() if s["clade"] == "B"]
            if not b_species:
                reasons.append("no_B")
            elif all(s["thin"] for s in b_species):
                reasons.append("B_thin")
            if "lines_saturated" in flags:
                reasons.append("lines_saturated")
            call = "wgm_weak" if reasons else "wgm_supported"
        # reported on every call; only lines_saturated weakens a WGM call (above)
        reasons += [f for f in flags if f not in reasons]

        disagree = [d for focal, s in species.items() for d in disagreeing_lines(focal, s, args)]
        unshared = [hit["mode"] for hit in a_hits if not hit["shared_by"]]
        a_modes = unshared or [hit["mode"] for hit in a_hits]
        # reported window: the span of the windows of the species the call rests on, unless none can be read
        a_windows = [s for s in species.values() if s["clade"] == "A" and s.get("window")]
        readable = [s for s in a_windows if s["informative"]] or a_windows
        windows = [s["window"] for s in readable]
        window_rel = [s["window_rel"] for s in readable]
        calls.append(
            {
                "branch": branch,
                "dataset": row["dataset_id"],
                "call": call,
                "reasons": ",".join(reasons),
                "A_child_clades_hit": f"{len(hit_clades)}/{len(clades)}",
                "A_peak_ks": round(float(np.median(a_modes)), 3) if a_modes else "",
                "window_low": round(float(min(w[0] for w in windows)), 3) if windows else "",
                "window_high": round(float(max(w[1] for w in windows)), 3) if windows else "",
                "window_rel": round(float(np.median(window_rel)), 3) if window_rel else "",
                "sister_lines_disagree": ",".join(disagree),
                "A_min_bin_height": min((s["mbh"] for s in species.values() if s["clade"] == "A"), default=""),
                "rate_adjustment_reliability": row["rate_adjustment_reliability"],
                "B_outgroup_term": row["B_outgroup_term"],
                "C_outgroup_term": row["C_outgroup_term"],
            }
        )
        for focal, s in species.items():
            evidence.append(
                {
                    "branch": branch,
                    "focal": focal,
                    "clade": s["clade"],
                    "a_child_clade": s["child"],
                    "run": s["run"],
                    "median_bin_height": s["mbh"],
                    "tested_ks": round(s["tested"]["ks"], 3) if s["tested"] is not None else "",
                    "tested_sd": round(s["tested"]["sd"], 3) if s["tested"] is not None else "",
                    "AB_ks": round(s["AB"]["ks"], 3) if s["AB"] is not None else "",
                    "AB_sd": round(s["AB"]["sd"], 3) if s["AB"] is not None else "",
                    "ABC_ks": round(s["ABC"]["ks"], 3) if s["ABC"] is not None else "",
                    "sister_lines_disagree": ",".join(disagreeing_lines(focal, s, args)),
                    "saturated_lines": ",".join(
                        [r for r in ("tested", "AB") if s[r] is not None and s[r]["saturated"]]
                        + (["ABC"] if s["ABC_dropped"] else [])
                    ),
                    "window_rel": round(s["window_rel"], 3) if s.get("window_rel") is not None else "",
                    "informative": s.get("informative", ""),
                    "peaks_in_window": fmt_peaks(s["in_w"]) if "in_w" in s else "",
                    "peaks_below_tested": fmt_peaks(s["young"]) if "young" in s else "",
                    "shared_with_A": ",".join(s.get("shared", [])),
                    "peaks": fmt_peaks(s["peaks"]),
                }
            )

    calls = pd.DataFrame(calls)
    calls.to_csv(args.tables / "branch_calls.tsv", sep="\t", index=False)
    pd.DataFrame(evidence).to_csv(args.tables / "branch_evidence.tsv", sep="\t", index=False)
    flagged = calls[calls["sister_lines_disagree"] != ""]
    lines = [
        calls["call"].value_counts().to_string(),
        "",
        f"{len(flagged)} branches with sister lines more than {args.sister_ratio}x apart (not used in the calls):",
    ]
    if len(flagged):
        lines.append(flagged[["branch", "call", "sister_lines_disagree"]].to_string(index=False))
    (args.tables / "call_branches_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
