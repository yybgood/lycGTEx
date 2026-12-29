#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
for p in python3 perl orthofinder diamond mafft iqtree3 mcmctree codeml; do command -v "$p"; done
python3 -c 'import numpy; print("numpy",numpy.__version__)'
[[ -s "$PAL2NAL" && -x "$GBLOCKS" && -s "$MATRIX" ]] || { echo 'Check PAL2NAL, GBLOCKS, MATRIX in 00_config.sh'; exit 1; }
python3 "$SCRIPT_DIR/workflow.py" collect
