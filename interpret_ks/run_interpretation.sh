#!/bin/bash
# Runs the round 1 interpretation of one shard (docs/interpreting_branch_ks_plots.md): collect_runs.py, call_branches.py
# and compare_1kp.py, one after the other. The outputs go to ks_analysis/1kp/interpretation/<lineage>/, with all that is
# printed in run_interpretation.log.
#   bash run_interpretation.sh bryophyte
#   bash run_interpretation.sh bryophyte 2.5    # lines without saturated outgroups (collect_runs.py --max-outgroup-ks)
#
# The lineage is the name of the shard folder in shards_recomputed_weights/. The python is the one of the venv, whose
# activate also sets the LD_PRELOAD that ete3 needs; another one can be given as PYTHON=... (it then needs LD_PRELOAD too).

set -euo pipefail

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
    echo "usage: bash $0 <lineage> [max outgroup Ks]   e.g. bash $0 bryophyte 2.5" >&2
    exit 1
fi
LINEAGE=$1
SATURATION=()
if [ $# -eq 2 ]; then SATURATION=(--max-outgroup-ks "$2"); fi

K=/group/esb/cesen/1kp/ks_analysis/1kp
BRANCHES=$K/shards_recomputed_weights/$LINEAGE/focal_branch_to_dataset.tsv
TABLES=$K/interpretation/$LINEAGE
VENV=/group/esb/cesen/1kp/.venv

if [ ! -f "$BRANCHES" ]; then
    echo "no branch table for '$LINEAGE': $BRANCHES" >&2
    exit 1
fi

# Everything printed also goes to a log next to the tables (call_branches and compare_1kp save their summaries too)
mkdir -p "$TABLES"
exec > >(tee "$TABLES/run_interpretation.log") 2>&1

source "$VENV/bin/activate"
PYTHON=${PYTHON:-python3}

# The scripts import common.py from their own folder
cd "$(dirname "$(readlink -f "$0")")"

echo "=== collect_runs ($LINEAGE) ==="
"$PYTHON" collect_runs.py --branches "$BRANCHES" --out "$TABLES" "${SATURATION[@]}"
echo
echo "=== call_branches ($LINEAGE) ==="
"$PYTHON" call_branches.py --branches "$BRANCHES" --tables "$TABLES"
echo
echo "=== compare_1kp ($LINEAGE) ==="
"$PYTHON" compare_1kp.py --tables "$TABLES"
