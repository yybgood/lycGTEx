#!/usr/bin/env bash
# pfile prefix, phenotype BED, output prefix, PEER covariates, sex interaction file
set -euo pipefail
python3 -m tensorqtl "$1" "$2" "$3" --mode cis_nominal --dosages --best_only \
  --interaction "$5" --covariates "$4" --maf_threshold_interaction 0.05 --window 1000000
