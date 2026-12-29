#!/usr/bin/env bash
# pfile prefix, residual BED, lead dosage matrix (one locus), feature, lead ID, fresh prefix
set -euo pipefail
[[ ! -e "$6.bed.gz" && ! -e "$6.cov.tsv" ]] || exit 1
python3 "$(dirname "$0")/01_condition.py" "$2" "$3" "$4" "$5" "$6"
cov=()
if [[ -s "$6.cov.tsv" ]]; then cov=(--covariates "$6.cov.tsv"); fi
python3 -m tensorqtl "$1" "$6.bed.gz" "$6" --dosages --mode cis_nominal \
  --window 1000000 "${cov[@]}"
plink2 --pfile "$1" --chr-set 24 no-xy --r2-unphased --ld-snp "$5" \
  --ld-window-kb 2000 --ld-window 999999 --ld-window-r2 0 --out "$6"
