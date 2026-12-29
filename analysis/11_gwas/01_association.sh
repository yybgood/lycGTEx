#!/usr/bin/env bash
# PLINK prefix (one phenotype), covariate file including intercept and sex, new output directory
set -euo pipefail
mkdir "$3"
plink --bfile "$1" --chr-set 24 no-xy --maf 0.01 --make-bed --out "$3/trait"
gemma -bfile "$3/trait" -gk 1 -outdir "$3" -o grm
gemma -bfile "$3/trait" -k "$3/grm.cXX.txt" -c "$2" -lmm 1 -outdir "$3" -o trait
