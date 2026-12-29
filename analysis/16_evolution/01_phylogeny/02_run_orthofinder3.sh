#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
exec >"$PROJECT/log/02_run_orthofinder3_$$.log" 2>&1
python3 "$SCRIPT_DIR/workflow.py" verify
RUN="$PROJECT/02_orthofinder_all13"
[[ ! -e "$RUN" ]] || { echo "OrthoFinder output already exists: $RUN"; exit 1; }
orthofinder -f "$PROJECT/01_inputs_all13/proteins" -S diamond -M msa -A mafft -T iqtree3 -I 1.2 -t 60 -a 6 -X -o "$RUN"
python3 "$SCRIPT_DIR/workflow.py" locate
