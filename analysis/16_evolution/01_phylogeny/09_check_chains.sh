#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
python3 "$SCRIPT_DIR/09_chain_diagnostics.py" --project "$PROJECT" --stage "${1:?prior or posterior}" --profile "${2:-main}"
