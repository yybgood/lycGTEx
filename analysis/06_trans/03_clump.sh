#!/usr/bin/env bash
# tissue PLINK prefix, filtered table for one feature, output prefix
set -euo pipefail
plink2 --bfile "$1" --chr-set 24 no-xy --clump "$2" --clump-id-field SNP \
  --clump-p1 1e-5 --clump-p2 1e-5 --clump-r2 0.2 --clump-kb 5000 --out "$3"
