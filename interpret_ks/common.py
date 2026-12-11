"""Shared helpers for reading the ksrates runs of the branch datasets: paths, divergence roles, mixture-model tables.

The interpretation scripts of this folder (collect_runs.py, call_branches.py, compare_1kp.py) all need to find the run
of a focal species for a branch, to know the role of each divergence line in its plot (tested node, A|B, ...), and to
read its ELMM / LMM fits and its rate-adjusted divergences. This module holds those readers, so that the scripts only
hold their own logic.

Run with /software/shared/apps/x86_64/python/3.11.4/bin/python3 (pandas, numpy) with ete3 importable.
"""

from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

CODE_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CODE_DIR / "run_ksrates_raw"))
sys.path.insert(0, str(CODE_DIR / "others" / "calibration"))
from calib_common import BIN_HI, BIN_LO, BIN_WIDTH, N_BINS, PARALOG_MAX_KS, weighted_paralog_ks  # noqa: E402
from ksrates_batch_common import ksrates_species_name  # noqa: E402
from make_focal_colorings import ROLES, focal_colors  # noqa: E402

ROOT = Path("/group/esb/cesen/1kp")
ANALYSIS_DIR = ROOT / "ks_analysis/1kp"
DATASETS_DIR = ANALYSIS_DIR / "datasets"
PARALOG_DIR = ANALYSIS_DIR / "paralog_runs/paralog_distributions"
TREE_1KP = (
    ROOT / "source_data/3.phylogenetic_tree/1kp_trees/"
    "astral_trees_33_percent-FAA_estimated_species_tree.rooted.wgm_suptab3_mrca.nhx.manual_fixes.tree"
)
NEXTFLOW_CONFIG = CODE_DIR / "batch_ksrates/nextflow.config"

# Short names of the roles of make_focal_colorings.ROLES, in the same order
ROLE_KEYS = ("inside_A_below", "tested", "inside_B", "AB", "inside_C", "ABC")


def divergence_palette(path: Path = NEXTFLOW_CONFIG) -> List[str]:
    """Colours of the roles (ROLES order), from divergence_palette in the nextflow config of the batch wrapper."""
    match = re.search(r'divergence_palette\s*=\s*"([^"]+)"', path.read_text())
    if not match:
        sys.exit(f"ERROR: no divergence_palette in {path}")
    palette = [color.strip() for color in match.group(1).split(",")]
    if len(palette) != len(ROLES):
        sys.exit(f"ERROR: divergence_palette in {path} has {len(palette)} colours, expected {len(ROLES)}")
    return palette


def split_species(value: str) -> List[str]:
    return [item for item in value.split(",") if item]


def read_branch_table(path: Path) -> List[Dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def branch_groups(row: Dict[str, str]) -> Tuple[Set[str], Set[str], Set[str]]:
    return tuple(set(split_species(row[f"{clade}_species"])) for clade in "ABC")


def load_newick(newick: str, newick_format: int = 9):
    from ete3 import Tree

    return Tree(newick, format=newick_format)


def node_roles(tree, focal: str, groups: Tuple[Set[str], Set[str], Set[str]]) -> List[str]:
    """Role key of each divergence node of a focal species, closest first (= Node 1, 2, ... of the adjustment table)."""
    return list(focal_colors(tree, focal, groups, list(ROLE_KEYS)))


def a_child_clades(tree, a_species: Set[str]) -> List[Set[str]]:
    """The A species split by the two child clades of the tested node; a single clade for a tip branch."""
    if len(a_species) == 1:
        return [set(a_species)]
    node = tree.get_common_ancestor(*a_species)
    return [set(child.get_leaf_names()) & a_species for child in node.children]


# --------------------------------------------------------------------------------------------- run folders
def config_path(dataset: str, run_name: str) -> Path:
    return DATASETS_DIR / dataset / "configs" / f"config_{dataset}_{run_name}.txt"


def read_config_colors(config: Path) -> List[str]:
    for line in config.read_text().splitlines():
        if line.strip().startswith("divergence_colors"):
            return [color.strip() for color in line.split("=", 1)[1].split(",") if color.strip()]
    return []


def find_run(dataset: str, focal: str, colors: Sequence[str]) -> Optional[Path]:
    """Run folder of a focal species of a dataset for one branch.

    A (dataset, focal species) that has different colour lists for different branches is split in runs named
    <species>.b<first branch>; the run of a branch is the one whose config has the branch's colour list.
    """
    species = ksrates_species_name(focal)
    config_dir = DATASETS_DIR / dataset / "configs"
    candidates = sorted(config_dir.glob(f"config_{dataset}_{species}.txt")) + sorted(
        config_dir.glob(f"config_{dataset}_{species}.b*.txt")
    )
    for config in candidates:
        run_name = config.name[len(f"config_{dataset}_"): -len(".txt")]
        if config == config_path(dataset, run_name) and read_config_colors(config) == list(colors):
            return DATASETS_DIR / dataset / run_name
    return None


def rate_adjustment_dir(run_dir: Path) -> Path:
    species = run_dir.name.split(".b")[0]
    return run_dir / "rate_adjustment" / species


# ------------------------------------------------------------------------------------------- mixture models
def lognormal_mode(mean: float, sd: float) -> float:
    """Mode in Ks of a component fitted on ln Ks (distribution_peak_estimate = mode in the configs)."""
    return math.exp(mean - sd ** 2)


def read_elmm(paralogs_dir: Path, species: str) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Lognormal components of the best ELMM model, and model-level values.

    The best model is the one ksrates names in the .txt log ("Number N is the best model"), or the lowest BIC; within
    that model the initialization with the lowest BIC. The exponential component only absorbs the low-Ks noise and is
    not returned as a component; its weight is a model-level value.
    """
    table = pd.read_csv(paralogs_dir / f"elmm_{species}_parameters.tsv", sep="\t")
    best_model = None
    log = paralogs_dir / f"elmm_{species}_parameters.txt"
    if log.exists():
        match = re.search(r"Number (\d+) is the best model", log.read_text())
        if match:
            best_model = int(match.group(1))
    if best_model is None:
        best_model = int(table.loc[table["BIC"].idxmin(), "Model"])
    model = table[table["Model"] == best_model]
    best = model.loc[model["BIC"].idxmin()]
    if pd.isna(best["Initialization"]):
        rows = model
    else:
        rows = model[model["Initialization"] == best["Initialization"]]
    components = pd.DataFrame(
        {"ln_mean": rows["Normal_Mean"].values, "ln_sd": rows["Normal_SD"].values, "weight": rows["Normal_Weight"].values}
    )
    sorted_bic = np.sort(table.groupby("Model")["BIC"].min().values)
    info = {
        "model": best_model,
        "initialization": best["Initialization"],
        "bic": float(best["BIC"]),
        "bic_gap_to_next_model": float(sorted_bic[1] - sorted_bic[0]) if len(sorted_bic) > 1 else float("nan"),
        "exponential_rate": float(best["Exponential_Rate"]),
        "exponential_weight": float(best["Exponential_Weight"]),
    }
    return components, info


def read_lmm(paralogs_dir: Path, species: str) -> Tuple[pd.DataFrame, Dict[str, float]]:
    """Components of the lowest-BIC LMM model. Its Normal_SD column holds a variance (ksrates writes covariances_)."""
    table = pd.read_csv(paralogs_dir / f"lmm_{species}_parameters_paranome.tsv", sep="\t")
    best_model = table.loc[table["BIC"].idxmin(), "Model"]
    rows = table[table["Model"] == best_model]
    components = pd.DataFrame(
        {"ln_mean": rows["Normal_Mean"].values, "ln_sd": np.sqrt(rows["Normal_SD"].values), "weight": rows["Normal_Weight"].values}
    )
    sorted_bic = np.sort(table.groupby("Model")["BIC"].min().values)
    info = {
        "model": int(best_model),
        "bic": float(rows["BIC"].iloc[0]),
        "bic_gap_to_next_model": float(sorted_bic[1] - sorted_bic[0]) if len(sorted_bic) > 1 else float("nan"),
    }
    return components, info


def sister_lines_without_saturated(rate_dir: Path, species: str, max_out_ks: float) -> pd.DataFrame:
    """Sister lines rebuilt from the trios of adjustment_table_<sp>_all.tsv, leaving out saturated outgroups.

    A trio is saturated when its outgroup is further than max_out_ks from the focal or the sister species (the larger
    of the two ortholog modes Ks_Focal + Ks_Out and Ks_Sister + Ks_Out). Its estimate is then mostly noise, so it is
    left out, unless every trio of the sister line is saturated: the line is then kept as ksrates draws it, and marked
    saturated. A sister line is the mean of its trios, with SD sqrt(sum SD^2) / n, as in adjustment_table_<sp>.tsv.
    """
    trios = pd.read_csv(rate_dir / f"adjustment_table_{species}_all.tsv", sep="\t")
    out_ks = np.maximum(trios["Ks_Focal"] + trios["Ks_Out"], trios["Ks_Sister"] + trios["Ks_Out"])
    trios["ok"] = out_ks <= max_out_ks
    rows = []
    for (node, sister), group in trios.groupby(["Node", "Sister_Species"], sort=False):
        saturated = not group["ok"].any()
        used = group if saturated else group[group["ok"]]
        sds = used["Adjusted_Mode_SD"].astype(float).values
        rows.append(
            {
                "Node": node,
                "Sister_Species": sister,
                "Adjusted_Mode_Mean": float(used["Adjusted_Mode"].astype(float).mean()),
                "Adjusted_Mode_Mean_SD": math.sqrt(float(np.sum(sds ** 2))) / len(sds),
                "saturated": saturated,
            }
        )
    return pd.DataFrame(rows)


def read_adjustment(rate_dir: Path, species: str, max_out_ks: Optional[float] = None) -> pd.DataFrame:
    """One row per divergence node: rate-adjusted Ks and its SD, over the sister species of that node.

    A node with several sister species has one line per sister in the plot; the node position is their mean and its
    SD combines their own SDs with their spread.

    With max_out_ks, the sister lines are rebuilt without saturated outgroups (sister_lines_without_saturated), and a
    sister line resting on saturated outgroups only is left out of the node when another sister line is not. The node
    is "saturated" when all its sister lines are. Without it, the node is as in adjustment_table_<sp>.tsv and never
    marked saturated.
    """
    if max_out_ks is None:
        table = pd.read_csv(rate_dir / f"adjustment_table_{species}.tsv", sep="\t")
        table["saturated"] = False
    else:
        table = sister_lines_without_saturated(rate_dir, species, max_out_ks)
    rows = []
    for node, group in table.groupby("Node"):
        saturated = bool(group["saturated"].all())
        if not saturated:
            group = group[~group["saturated"]]
        means = group["Adjusted_Mode_Mean"].astype(float).values
        sds = group["Adjusted_Mode_Mean_SD"].astype(float).values
        spread = float(np.var(means)) if len(means) > 1 else 0.0
        rows.append(
            {
                "node": int(node),
                "ks": float(np.mean(means)),
                "sd": math.sqrt(float(np.mean(sds ** 2)) + spread),
                "ks_min": float(np.min(means)),
                "ks_max": float(np.max(means)),
                "sisters": ",".join(group["Sister_Species"].astype(str)),
                "saturated": saturated,
            }
        )
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------- paralog Ks values
def load_paralog_ks(species: str, max_ks: float = PARALOG_MAX_KS) -> pd.DataFrame:
    """Paralog Ks values of a species with their node weights recomputed over [0.005, max_ks], as ksrates does for
    its plots and fits (calib_common.weighted_paralog_ks; the weight columns stored in the .ks.tsv are not used)."""
    path = PARALOG_DIR / f"wgd_{species}" / f"{species}.ks.tsv"
    return pd.DataFrame(weighted_paralog_ks(str(path), max_ks=max_ks), columns=["Family", "Node", "Ks", "weight"])


def median_bin_height(ks: pd.DataFrame) -> float:
    """Median of the weighted bar heights over Ks 0.5-2.5 (bin 0.1): how much Ks data a peak there can rest on."""
    heights, _ = np.histogram(ks["Ks"], bins=N_BINS, range=(BIN_LO, BIN_HI), weights=ks["weight"])
    assert math.isclose((BIN_HI - BIN_LO) / N_BINS, BIN_WIDTH)
    return float(np.median(heights))
