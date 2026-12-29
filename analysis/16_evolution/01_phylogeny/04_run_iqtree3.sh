#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
exec >"$PROJECT/log/04_run_iqtree3_$$.log" 2>&1
python3 "$SCRIPT_DIR/workflow.py" verify
mkdir -p "$PROJECT/04_iqtree_all13"
iqtree3 -s "$PROJECT/03_alignment_all13/tree_input.faa" \
 -p "$PROJECT/03_alignment_all13/tree_partitions.nex" \
 -m "${IQ_MODEL:-MFP+MERGE}" -T 60 -B 1000 --alrt 1000 -seed 20261024 \
 --prefix "$PROJECT/04_iqtree_all13/partitioned"
