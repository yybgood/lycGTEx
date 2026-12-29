#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
PROFILE="${1:-main}"
python3 "$SCRIPT_DIR/workflow.py" export --profile "$PROFILE"
