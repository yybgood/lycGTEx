#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
PROFILE="${1:-main}"
[[ ! -e "$PROJECT/06_dating_all13/mcmc/$PROFILE" ]] || { echo "Use a fresh profile directory"; exit 1; }
exec 9>"$PROJECT/log/08_${PROFILE}.lock"
flock -n -x 9 || { echo "MCMCTree chains are using profile $PROFILE"; exit 1; }
python3 "$SCRIPT_DIR/workflow.py" chains --profile "$PROFILE" --samples "${SAMPLES:-200000}" --burnin "${BURNIN:-100000}"
