#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
exec >"$PROJECT/log/08_run_mcmctree_$$.log" 2>&1
PROFILE="${PROFILE:-main}"
STAGE="${STAGE:-prior}"
CHAIN="${CHAIN:-1}"
case "$STAGE" in prior|posterior) ;; *) exit 1;; esac
case "$CHAIN" in 1|2) ;; *) exit 1;; esac
# Shared locks on NFS require a readable file descriptor.
exec 9<>"$PROJECT/log/08_${PROFILE}.lock"
flock -n -s 9 || { echo "Could not acquire the shared lock for profile $PROFILE"; exit 1; }
RUN="$PROJECT/06_dating_all13/mcmc/$PROFILE/${STAGE}_$CHAIN"
[[ -s "$RUN/mcmctree.ctl" ]] || { echo 'Run 07 for this profile'; exit 1; }
if [[ "$STAGE" == posterior ]]; then
 python3 - "$PROJECT/06_dating_all13/diagnostics/$PROFILE/prior/diagnostics.json" <<'PY'
import json,sys
from pathlib import Path
p=Path(sys.argv[1])
if not p.exists() or not json.loads(p.read_text()).get('numerical_screen_passed'):raise SystemExit('Check both prior chains with 09 first')
PY
 [[ -s "$RUN/in.BV" ]] && grep -q 'Hessian' "$RUN/in.BV" || { echo 'Invalid in.BV'; exit 1; }
fi
cd "$RUN"
if [[ -e mcmc.txt ]] || ! (set -o noclobber; : > started) 2>/dev/null; then
  echo 'This chain already started. Rerun step 07 for this profile after the old jobs finish.'
  exit 1
fi
mcmctree mcmctree.ctl
[[ -s mcmc.txt ]] || { echo 'No MCMC samples'; exit 1; }
touch completed
echo "Chain finished: $RUN"
