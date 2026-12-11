#!/usr/bin/env python3
"""Compare the branch calls of call_branches.py with the WGMs placed by the 1KP paper (2019).

The 1KP placements are the WGM_label tags of the annotated rooted species tree (the manual_fixes version). Its branches
are numbered as traversal_order is: preorder, root skipped, counting from 1. A call is positive when it is
wgm_supported or wgm_weak. Per branch:
  agree_wgm       1KP and we place a WGM on the branch
  agree_none      neither does
  shifted         one of the two places it here and the other on the parent or a child branch, or our call on the
                  branch itself points there (older_shared: the branch above; on_child: a branch below)
  1kp_only        1KP places a WGM here, we find nothing on or next to it
  ours_only       we call a WGM here, 1KP has none on or next to it
  inconsistent    our call is A_inconsistent: the A plots disagree, so they neither support nor contradict 1KP
  not_tested      our call is uninformative

Outputs (in --tables): compare_1kp.tsv (one row per branch) and compare_1kp_summary.txt (counts, the confusion table,
and the branches with a 1KP WGM with their evidence rows).

Usage:  compare_1kp.py [--tables interpretation/fern] [--tree <annotated tree>]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from common import ANALYSIS_DIR, TREE_1KP, load_newick

POSITIVE = {"wgm_supported", "wgm_weak"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tables", type=Path, default=ANALYSIS_DIR / "interpretation/fern", help="call_branches.py output")
    parser.add_argument("--tree", type=Path, default=TREE_1KP)
    return parser.parse_args()


def tree_branches(path: Path):
    """traversal_order -> (1KP WGM labels, parent traversal_order, children traversal_order)."""
    tree = load_newick(path.read_text(encoding="utf-8"), newick_format=1)
    index = {}
    for node in tree.traverse("preorder"):
        if not node.is_root():
            index[node] = len(index) + 1
    branches = {}
    for node, order in index.items():
        label = getattr(node, "WGM_label", "")
        branches[order] = (
            label.replace("_", ",") if label else "",
            index.get(node.up, 0),
            [index[child] for child in node.children],
        )
    return branches


def outcome(call: str, wgm_here: bool, ours_near: bool, kp_near: bool, kp_parent: bool, kp_child: bool) -> str:
    positive = call in POSITIVE
    if call == "uninformative":
        return "not_tested"
    if call == "A_inconsistent":
        return "inconsistent"
    if wgm_here and positive:
        return "agree_wgm"
    if wgm_here:
        return "shifted" if ours_near else "1kp_only"
    if positive:
        return "shifted" if kp_near else "ours_only"
    if (call == "older_shared" and kp_parent) or (call == "on_child" and kp_child):
        return "shifted"
    return "agree_none"


def main() -> None:
    args = parse_args()
    calls = pd.read_csv(args.tables / "branch_calls.tsv", sep="\t", dtype={"branch": int}, keep_default_na=False)
    evidence = pd.read_csv(
        args.tables / "branch_evidence.tsv", sep="\t", dtype={"branch": int, "a_child_clade": str}, keep_default_na=False
    )
    branches = tree_branches(args.tree)
    call_of = dict(zip(calls["branch"], calls["call"]))

    rows = []
    for _, row in calls.iterrows():
        branch = row["branch"]
        label, parent, children = branches[branch]
        neighbours = [parent] + children
        kp_parent = bool(parent and branches[parent][0])
        kp_child = any(branches[c][0] for c in children)
        ours_near = any(call_of.get(n) in POSITIVE for n in neighbours) or (
            (row["call"] == "older_shared") or (row["call"] == "on_child")
        )
        rows.append(
            {
                "branch": branch,
                "call": row["call"],
                "wgm_1kp": label,
                "wgm_1kp_parent": branches[parent][0] if parent else "",
                "wgm_1kp_children": ",".join(branches[c][0] for c in children if branches[c][0]),
                "outcome": outcome(row["call"], bool(label), ours_near, kp_parent or kp_child, kp_parent, kp_child),
                "reasons": row["reasons"],
                "A_peak_ks": row["A_peak_ks"],
                "window": f"{row['window_low']}-{row['window_high']}",
                "rate_adjustment_reliability": row["rate_adjustment_reliability"],
            }
        )
    table = pd.DataFrame(rows)
    table.to_csv(args.tables / "compare_1kp.tsv", sep="\t", index=False)

    with_wgm = table[table["wgm_1kp"] != ""]
    lines = [
        f"{len(table)} branches, {len(with_wgm)} with a 1KP WGM",
        "",
        "Outcomes:",
        table["outcome"].value_counts().to_string(),
        "",
        "Our call against 1KP (WGM on the branch or not):",
        pd.crosstab(table["call"], table["wgm_1kp"] != "", colnames=["1KP WGM"]).to_string(),
        "",
        "Branches with a 1KP WGM:",
        with_wgm.to_string(index=False),
    ]
    for branch in with_wgm["branch"]:
        lines += ["", f"--- branch {branch} ({branches[branch][0]})"]
        lines.append(
            evidence[evidence["branch"] == branch]
            .drop(columns=["branch", "run", "peaks"])
            .to_string(index=False)
        )
    (args.tables / "compare_1kp_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines[:16]))


if __name__ == "__main__":
    main()
