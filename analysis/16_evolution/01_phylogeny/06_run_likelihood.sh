#!/usr/bin/env bash
set -eo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
source "$SCRIPT_DIR/00_config.sh"
cd "$PROJECT"
exec >"$PROJECT/log/06_run_likelihood_$$.log" 2>&1
RUN="$PROJECT/06_dating_all13/likelihood"
[[ -s "$PROJECT/06_dating_all13/dating_alignment.phy" ]] || { echo 'Run 05 first'; exit 1; }
mkdir -p "$RUN"
[[ ! -s "$RUN/in.BV" ]] || { echo 'in.BV exists; reuse it.'; exit 0; }
cd "$RUN"
ln -sf ../dating_alignment.phy dating_alignment.phy
ln -sf ../rooted_reference.trees rooted_reference.trees
cp "$MATRIX" jones.dat
cat > likelihood.ctl <<EOF
seed = 9823
seqfile = dating_alignment.phy
treefile = rooted_reference.trees
outfile = $PROJECT/log/06_all13_likelihood.out
ndata = 1
seqtype = 2
usedata = 3
cleandata = 0
model = 3
aaRatefile = jones.dat
alpha = 0.5
ncatG = 5
clock = 2
BDparas = 1 1 0.1 m
EOF
mcmctree likelihood.ctl
[[ -s out.BV ]] && grep -q 'Hessian' out.BV || { echo 'Missing/invalid out.BV'; exit 1; }
cp out.BV in.BV
echo 'Review tmp0001.out for likelihood convergence before step 07.'
