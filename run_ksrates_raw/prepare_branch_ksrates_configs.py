#!/usr/bin/env python3
"""Prepare per-dataset ksrates configs and ortholog-pair workloads.

Each dataset is an independent ksrates analysis - its own tree and its own focal-species
selection - whether that's one of many systematically-generated subtrees of one big backbone
tree, or a handful of entirely unrelated, independently-curated datasets (e.g. "grasses",
"asterids") that happen to share some species and want to use the same centralized database.

The script expects two small TSV files:

1. A species metadata table with at least:
      species    fasta_filename
   Optional columns:
      latin_name    gff_filename    gff_feature    gff_attribute    collinearity

2. A dataset table with at least:
      dataset_id    newick_tree
   Optional columns:
      focal_species    target_species

ksrates does not accept an underscore or a space in an informal species name, so every species name read from the two tables is shortened to the part before the first underscore (a genome species `Phavu_v1.0` is called `Phavu` in configs, pair files and commands; its version stays in the latin name). The 4-letter transcriptome IDs are unchanged. The dataset directories keep the dataset id, which is computed from the original names.

By default, every leaf in a dataset's tree becomes a focal species. If the
``focal_species`` column is present, only those comma/semicolon/space-separated
species are used as focal species for that dataset.

The normal workflow is:

    python prepare_branch_ksrates_configs.py \
        --datasets subtree_datasets.tsv \
        --colorings focal_colorings.tsv \
        --species-metadata species_metadata.tsv \
        --out-dir ksrates_setup \
        --max-outgroups 4

This script does not run 'ksrates init'. The Nextflow wrapper (batch_ksrates/main.nf, option --run_init)
runs it for the configs whose column init_done in config_manifest.tsv is no, and then runs this script
again to collect the ortholog pairs from the init output.

The wrapper can either trust ksrates' complete ``ortholog_pairs_<focal>`` output
(``--pair-scope init-pairs``), or derive a smaller pair set from selected
``ortholog_trios_<focal>`` rows (``--pair-scope target-trios``).

This script is the thin orchestrator: the actual work is split across
ksrates_batch_common.py (shared types/helpers), dataset_inputs.py (reading the two input
TSVs), ksrates_config_writer.py (writing configs), ortholog_pair_collection.py (ortholog pair dedup), and
paralog_species_dedup.py (paralog species dedup).
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from dataset_inputs import ensure_species_known, read_colorings, read_datasets, read_species_metadata
from ksrates_batch_common import (
    ConfigRecord,
    PairOccurrence,
    canonical_pair,
    fail,
    map_checks_concurrently,
    safe_name,
    write_tsv,
)
from ksrates_config_writer import write_ksrates_config
from ortholog_pair_collection import (
    collect_pairs_for_config,
    dataset_pair_rows,
    global_pair_rows,
    init_output_exists,
    pair_still_needs_ortholog_ks,
)
from paralog_species_dedup import species_still_needs_paralog_ks


YES_NO = ("yes", "no")


def default_db_check_workers() -> int:
    """
    Number of CPUs this process is allowed to run on (os.sched_getaffinity honours the CPU limits set by
    SLURM, other schedulers, cgroups, taskset and container CPU sets), capped at 16 so a large machine
    does not start dozens of simultaneous container + Python processes.
    """
    try:
        usable_cpus = len(os.sched_getaffinity(0))
    except AttributeError:  # not available on every platform
        usable_cpus = os.cpu_count() or 1
    return max(1, min(usable_cpus, 16))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate one ksrates config per selected focal species in each "
            "independent dataset, run/plan ksrates init, and collect the "
            "ortholog Ks species pairs reported by ksrates."
        )
    )
    parser.add_argument(
        "--datasets",
        required=True,
        type=Path,
        help="TSV with dataset_id and newick_tree columns.",
    )
    parser.add_argument(
        "--colorings",
        required=True,
        type=Path,
        help=(
            "TSV from make_focal_colorings.py with columns dataset_id, focal_species, divergence_colors, branches, run_tag: "
            "one row per run (a focal species of a dataset with one list of divergence colours)."
        ),
    )
    parser.add_argument(
        "--last-datasets",
        type=int,
        default=None,
        help=(
            "Use only the last N datasets of the --datasets table (the order of the table follows the tree "
            "traversal), for a quick test on a part of the tree. Default: all datasets."
        ),
    )
    parser.add_argument(
        "--skip-last-datasets",
        type=int,
        default=None,
        help=(
            "With --last-datasets N: leave out the last S datasets of the table first, and then use the N before them "
            "(N=2, S=2 gives the third and fourth to last). Default: leave out none."
        ),
    )
    parser.add_argument(
        "--species-metadata",
        required=True,
        type=Path,
        help="TSV with species and fasta_filename columns.",
    )
    parser.add_argument(
        "--out-dir",
        required=True,
        type=Path,
        help="Directory for generated configs, init outputs, and pair manifests.",
    )
    parser.add_argument(
        "--expert-config",
        type=Path,
        default=None,
        help="Optional ksrates expert config passed to init/orthologs-ks/paralogs-ks.",
    )
    parser.add_argument(
        "--ks-database-server-address-path",
        type=Path,
        default=None,
        help=(
            "Path to the Ks database (sqld) server's address file, serving paralog and ortholog Ks data. When given, every generated "
            "config gets a ks_database_server_address_path line pointed at it, and "
            "paralog_runs/paralog_species.tsv lists one deduplicated species per row across all "
            "datasets, marked in its column 'queued' when 'paralogs-ks' still has to run for it "
            "(mirrors the ortholog-pair dedup). The "
            "paired expert config (--expert-config) must set use_ks_database_server = yes."
        ),
    )
    parser.add_argument(
        "--paralog-threads",
        type=int,
        default=4,
        help="Thread count to place in generated paralogs-ks command file.",
    )
    parser.add_argument(
        "--db-check-workers",
        type=int,
        default=None,
        help=(
            "Number of concurrent 'ksrates check-paralog-db' / 'check-ortholog-db' calls to run while "
            "marking the species and pairs that are already populated as not queued in "
            "paralog_species.tsv and ortholog_pairs.tsv. Each call starts a container and a Python process, so it "
            "needs a CPU of its own. Default: the number of CPUs this process may use "
            "(up to 16)."
        ),
    )
    parser.add_argument(
        "--ksrates-command",
        default="ksrates",
        help=(
            "Command used to launch ksrates. May contain spaces, e.g. "
            "'apptainer exec image.sif ksrates'."
        ),
    )
    parser.add_argument(
        "--pair-scope",
        choices=("init-pairs", "target-trios"),
        default="init-pairs",
        help=(
            "init-pairs trusts ortholog_pairs_<focal> as written by ksrates. "
            "target-trios derives only focal-target-outgroup pairs from "
            "ortholog_trios_<focal> rows whose sister/comparison species is one of the "
            "species this dataset's target_species column says to actually compute "
            "ortholog pairs against."
        ),
    )
    parser.add_argument(
        "--max-outgroups",
        type=int,
        default=4,
        help="Value for ksrates max_number_outgroups.",
    )
    parser.add_argument(
        "--consensus-mode",
        default="mean among outgroups",
        help="Value for ksrates consensus_mode_for_multiple_outgroups.",
    )
    parser.add_argument(
        "--paranome",
        choices=YES_NO,
        default="no",
        help="Value for ksrates paranome setting in generated configs.",
    )
    parser.add_argument(
        "--reciprocal-retention",
        choices=YES_NO,
        default="no",
        help="Value for ksrates reciprocal_retention setting in generated configs.",
    )
    parser.add_argument(
        "--gff-feature",
        default="mrna",
        help="Value for ksrates gff_feature.",
    )
    parser.add_argument(
        "--gff-attribute",
        default="id",
        help="Value for ksrates gff_attribute.",
    )
    parser.add_argument(
        "--num-bootstrap-iterations",
        type=int,
        default=200,
        help="Value for ksrates num_bootstrap_iterations.",
    )
    parser.add_argument(
        "--max-ks-paralogs",
        default="5",
        help="Value for ksrates max_ks_paralogs.",
    )
    parser.add_argument(
        "--max-ks-orthologs",
        default="10",
        help="Value for ksrates max_ks_orthologs.",
    )
    parser.add_argument(
        "--ortholog-threads",
        type=int,
        default=4,
        help="Thread count to place in generated orthologs-ks command file.",
    )
    parser.add_argument(
        "--keep-relative-paths",
        action="store_true",
        help=(
            "Keep FASTA/GFF paths exactly as provided. By default, relative "
            "metadata paths are resolved relative to the metadata file."
        ),
    )
    return parser.parse_args()


def require_database_enabled_in_expert_config(expert_config: Optional[Path]) -> None:
    """
    The Ks database is only used if the expert config sets use_ks_database_server = yes. Without it
    ksrates ignores the database address written into the generated configs, and everything would
    silently run without the database, so stop here instead.
    """
    if expert_config is None:
        fail("--ks-database-server-address-path requires --expert-config, whose [EXPERT PARAMETERS] must set use_ks_database_server = yes")
    enabled = re.search(r"^\s*use_ks_database_server\s*=\s*yes\s*$", expert_config.read_text(), re.IGNORECASE | re.MULTILINE)
    if not enabled:
        fail(f"{expert_config} does not set use_ks_database_server = yes, so ksrates would ignore the Ks database")


def main() -> None:
    args = parse_args()
    if args.db_check_workers is None:
        args.db_check_workers = default_db_check_workers()
    args.datasets = args.datasets.resolve()
    args.colorings = args.colorings.resolve()
    args.species_metadata = args.species_metadata.resolve()
    args.out_dir = args.out_dir.resolve()
    if args.expert_config is not None:
        args.expert_config = args.expert_config.resolve()
    if args.ks_database_server_address_path is not None:
        args.ks_database_server_address_path = args.ks_database_server_address_path.resolve()
        require_database_enabled_in_expert_config(args.expert_config)

    metadata = read_species_metadata(args.species_metadata, args.keep_relative_paths)
    datasets = read_datasets(args.datasets)
    colorings = read_colorings(args.colorings)
    if args.skip_last_datasets is not None and args.last_datasets is None:
        fail("--skip-last-datasets needs --last-datasets")
    if args.last_datasets is not None:
        if args.last_datasets < 1:
            fail("--last-datasets must be at least 1")
        skip = args.skip_last_datasets or 0
        if skip < 0 or skip + args.last_datasets > len(datasets):
            fail(f"--skip-last-datasets {skip} and --last-datasets {args.last_datasets} do not fit the {len(datasets)} datasets of the table")
        datasets = datasets[len(datasets) - skip - args.last_datasets:len(datasets) - skip]
        print(f"Using only {len(datasets)} datasets of the table (skipping the last {skip}): " + ", ".join(d.dataset_id for d in datasets))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    # Each dataset's configs/, per-dataset ortholog_pairs.tsv, and per-focal init/pipeline
    # working directory all live together under datasets/<dataset_id>/ - one self-contained
    # home per dataset, instead of parallel top-level dirs sharded by dataset.
    datasets_root = args.out_dir / "datasets"
    database_root = args.out_dir / "databases"
    ortholog_work_dir = args.out_dir / "ortholog_runs"
    paralog_work_dir = args.out_dir / "paralog_runs"
    ortholog_work_dir.mkdir(parents=True, exist_ok=True)
    if args.ks_database_server_address_path is not None:
        paralog_work_dir.mkdir(parents=True, exist_ok=True)

    # The ortholog TSV databases are only used without the Ks database server (which stores that data itself),
    # so databases/ is only created in that case
    if args.ks_database_server_address_path is None:
        database_root.mkdir(parents=True, exist_ok=True)
        peak_database_path = database_root / "ortholog_peak_db.tsv"
        ks_list_database_path = database_root / "ortholog_ks_list_db.tsv"
    else:
        peak_database_path = ks_list_database_path = None

    configs: List[ConfigRecord] = []
    for dataset in datasets:
        ensure_species_known(dataset.leaves, metadata, f"dataset {dataset.dataset_id!r} Newick")
        ensure_species_known(dataset.focal_species, metadata, f"dataset {dataset.dataset_id!r} focal list")
        unknown_focals = sorted(set(dataset.focal_species) - set(dataset.leaves))
        if unknown_focals:
            fail(
                f"dataset {dataset.dataset_id!r} focal species are not in the dataset: "
                f"{', '.join(unknown_focals)}"
            )
        if dataset.target_species:
            ensure_species_known(
                dataset.target_species,
                metadata,
                f"dataset {dataset.dataset_id!r} target list",
            )
            unknown_targets = sorted(set(dataset.target_species) - set(dataset.leaves))
            if unknown_targets:
                fail(
                    f"dataset {dataset.dataset_id!r} target species are not in the dataset: "
                    f"{', '.join(unknown_targets)}"
                )

        dataset_dir_name = safe_name(dataset.dataset_id)
        dataset_dir = datasets_root / dataset_dir_name
        runs = colorings.get(dataset.dataset_id)
        if not runs:
            fail(f"dataset {dataset.dataset_id!r} has no rows in {args.colorings}")
        if {run.focal_species for run in runs} != set(dataset.focal_species):
            fail(f"dataset {dataset.dataset_id!r} has other focal species in {args.colorings} than in {args.datasets}")
        for run in runs:
            focal_species = run.focal_species
            # One run per focal species, or per focal species and colour list if a dataset needs several lists for it
            # (run_tag is then the branch the list is for)
            run_name = safe_name(focal_species) + (f".{run.run_tag}" if run.run_tag else "")
            config_path = dataset_dir / "configs" / f"config_{dataset_dir_name}_{run_name}.txt"
            # Also the real Stage-4 main.nf pipeline run's own working directory for this
            # run, not just a throwaway init-probe location - ksrates' own hardcoded
            # rate_adjustment/<focal>/ subdirectory lands inside here either way.
            init_run_dir = dataset_dir / run_name
            write_ksrates_config(
                config_path,
                dataset,
                focal_species,
                metadata,
                args,
                run.divergence_colors,
                peak_database_path,
                ks_list_database_path,
                ks_database_server_address_path=args.ks_database_server_address_path,
            )
            configs.append(
                ConfigRecord(
                    dataset_id=dataset.dataset_id,
                    focal_species=focal_species,
                    config_path=config_path,
                    init_run_dir=init_run_dir,
                    target_species=dataset.target_species,
                    branches=run.branches,
                )
            )

    all_occurrences: List[PairOccurrence] = []
    missing_pair_outputs: List[ConfigRecord] = []
    for config in configs:
        occurrences = collect_pairs_for_config(args, config)
        if occurrences:
            all_occurrences.extend(occurrences)
        else:
            missing_pair_outputs.append(config)

    write_tsv(
        args.out_dir / "config_manifest.tsv",
        (
            "dataset_id",
            "focal_species",
            "config_path",
            "init_run_dir",
            "target_species",
            "init_done",
            "branches",
        ),
        (
            (
                config.dataset_id,
                config.focal_species,
                config.config_path,
                config.init_run_dir,
                ",".join(config.target_species),
                "yes" if init_output_exists(args, config) else "no",
                config.branches,
            )
            for config in configs
        ),
    )

    pair_to_occurrences: Dict[Tuple[str, str], List[PairOccurrence]] = defaultdict(list)
    dataset_to_occurrences: Dict[str, List[PairOccurrence]] = defaultdict(list)
    for occurrence in all_occurrences:
        pair = canonical_pair(occurrence.species_1, occurrence.species_2)
        pair_to_occurrences[pair].append(occurrence)
        dataset_to_occurrences[occurrence.dataset_id].append(occurrence)

    # Global cross-dataset manifests live under ortholog_runs/, next to the pair working files
    # and wgd output they inform - not scattered at the out-dir root separate from the work
    # they drive.
    write_tsv(
        ortholog_work_dir / "ortholog_pairs_by_source.tsv",
        (
            "species_1",
            "species_2",
            "dataset_id",
            "focal_species",
            "config_path",
            "init_run_dir",
            "source_kind",
            "source_file",
        ),
        (
            (
                occurrence.species_1,
                occurrence.species_2,
                occurrence.dataset_id,
                occurrence.focal_species,
                occurrence.config_path,
                occurrence.init_run_dir,
                occurrence.source_kind,
                occurrence.source_file,
            )
            for occurrence in sorted(
                all_occurrences,
                key=lambda item: (
                    item.dataset_id,
                    item.focal_species.lower(),
                    item.species_1.lower(),
                    item.species_2.lower(),
                ),
            )
        ),
    )

    # Pairs whose peak and Ks list are already in the Ks database need no computation: a rerun after
    # adding datasets only queues the genuinely new pairs. Without a database, every pair is queued.
    ordered_pairs = sorted(pair_to_occurrences, key=lambda pair: (pair[0].lower(), pair[1].lower()))
    chosen_by_pair = {
        pair: sorted(
            pair_to_occurrences[pair],
            key=lambda item: (item.dataset_id, item.focal_species.lower(), str(item.config_path)),
        )[0]
        for pair in ordered_pairs
    }
    if args.ks_database_server_address_path is not None:
        pair_check_results = map_checks_concurrently(
            lambda pair: pair_still_needs_ortholog_ks(args, chosen_by_pair[pair].config_path, pair[0], pair[1]),
            ordered_pairs,
            args.db_check_workers,
        )
    else:
        pair_check_results = [True] * len(ordered_pairs)
    queued_pairs: Dict[Tuple[str, str], bool] = dict(zip(ordered_pairs, pair_check_results))

    write_tsv(
        ortholog_work_dir / "ortholog_pairs.tsv",
        (
            "species_1",
            "species_2",
            "datasets",
            "focal_species",
            "chosen_config",
            "chosen_init_run_dir",
            "queued",
        ),
        global_pair_rows(pair_to_occurrences, queued_pairs),
    )

    for dataset_id, occurrences in dataset_to_occurrences.items():
        dataset_pair_map: Dict[Tuple[str, str], List[PairOccurrence]] = defaultdict(list)
        for occurrence in occurrences:
            dataset_pair_map[canonical_pair(occurrence.species_1, occurrence.species_2)].append(occurrence)
        write_tsv(
            datasets_root / safe_name(dataset_id) / "ortholog_pairs.tsv",
            (
                "species_1",
                "species_2",
                "dataset_id",
                "focal_species",
                "chosen_config",
            ),
            dataset_pair_rows(dataset_pair_map),
        )

    n_queued_pairs = sum(queued_pairs.values())

    # Species-level dedup for paralog population, mirroring the pair-level dedup above: the same
    # real species can appear as focal_species in many different datasets (since species is
    # drawn from one global species_metadata.tsv, the string itself is already a stable
    # cross-dataset identity - no latin-name translation needed, unlike per-dataset informal
    # names elsewhere). Without this, feeding every (dataset, focal) config to paralogs-ks-multi
    # would launch one paralogs-ks call per dataset a species appears in, not once per species -
    # exactly the duplicate-computation race this preparation step exists to avoid.
    if args.ks_database_server_address_path is not None:
        species_to_occurrences: Dict[str, List[ConfigRecord]] = defaultdict(list)
        for config in configs:
            species_to_occurrences[config.focal_species].append(config)

        chosen_config_by_species: Dict[str, Path] = {
            species: sorted(
                occurrences,
                key=lambda item: (item.dataset_id, str(item.config_path)),
            )[0].config_path
            for species, occurrences in species_to_occurrences.items()
        }

        # Each check is a small network round trip to the sqld server, not CPU-bound, so these
        # run concurrently - run serially this would dominate wall-clock time at ~2000-species
        # scale even though every individual check is cheap.
        ordered_species = sorted(species_to_occurrences, key=str.lower)
        check_results = map_checks_concurrently(
            lambda species: species_still_needs_paralog_ks(
                args, chosen_config_by_species[species], metadata[species].collinearity
            ),
            ordered_species,
            args.db_check_workers,
        )
        queued_species: Dict[str, bool] = dict(zip(ordered_species, check_results))

        n_queued_species = sum(queued_species.values())

        write_tsv(
            paralog_work_dir / "paralog_species.tsv",
            ("species", "datasets", "chosen_config", "queued"),
            (
                (
                    species,
                    ",".join(sorted({occ.dataset_id for occ in occurrences}, key=str.lower)),
                    sorted(occurrences, key=lambda item: (item.dataset_id, str(item.config_path)))[0].config_path,
                    "yes" if queued_species[species] else "no",
                )
                for species, occurrences in sorted(species_to_occurrences.items(), key=lambda item: item[0].lower())
            ),
        )

        already_populated = len(species_to_occurrences) - n_queued_species
        print(f"Collected {len(species_to_occurrences)} unique paralog species "
              f"({n_queued_species} queued, {already_populated} already fully populated); "
              f"the queued ones are marked 'yes' in {paralog_work_dir / 'paralog_species.tsv'}")

    print(f"Wrote {len(configs)} ksrates configs to {datasets_root}")
    if pair_to_occurrences:
        print(f"Collected {len(pair_to_occurrences)} unique ortholog pairs ({n_queued_pairs} queued); "
              f"the queued ones are marked 'yes' in {ortholog_work_dir / 'ortholog_pairs.tsv'}")
    else:
        # ksrates rewrites its pair file with only the pairs still missing from the Ks database, so once all of them
        # are stored the file is empty although init has run
        n_without_init = sum(1 for config in configs if not init_output_exists(args, config))
        if n_without_init:
            print(
                f"No ortholog pairs were collected yet: ksrates init has not been run for {n_without_init} of the "
                f"{len(configs)} configs. Run the wrapper with --run_init (it lists the configs with init_done = no in "
                f"{args.out_dir / 'config_manifest.tsv'}) and the pairs are collected afterwards."
            )
        else:
            print("No ortholog pairs to compute: the ksrates init output of every config lists none missing from the "
                  "Ks database.")
    missing_init_outputs = [config for config in missing_pair_outputs if not init_output_exists(args, config)]
    if missing_init_outputs:
        print(
            f"WARNING: {len(missing_init_outputs)} configs had no ksrates pair/trio output (init not run).",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
