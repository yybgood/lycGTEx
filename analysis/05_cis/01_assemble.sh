#!/usr/bin/env bash
# output prefix, ordered chromosome BEDs from 04_covariates
set -euo pipefail
p=$1
shift
awk 'FNR==1 && NR!=1 {if ($0!=header) exit 1; next} NR==1 {header=$0} 1' "$@" |
  bgzip -c > "$p.bed.gz"
tabix -p bed "$p.bed.gz"
for bed in "$@"; do cat "$bed.groups"; done > "$p.groups"
