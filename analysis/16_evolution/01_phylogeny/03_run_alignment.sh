#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
python3 "$SCRIPT_DIR/workflow.py" verify
RESULT=$(cat "$PROJECT/02_orthofinder_all13/result.path")
EXTRA=()
[[ ! -e "$PROJECT/03_alignment_all13/settings.json" ]] || EXTRA+=(--resume)
python3 "$SCRIPT_DIR/03_prepare_alignments.py" --result "$RESULT" --out "$PROJECT/03_alignment_all13" \
 --cds-dir "$PROJECT/01_inputs_all13/cds" --gblocks "$GBLOCKS" --pal2nal "$PAL2NAL" \
 --jobs "${ALIGN_JOBS:-12}" --min-sites 30 --min-length-ratio 0 "${EXTRA[@]}"
python3 "$SCRIPT_DIR/workflow.py" tree-input
