#!/usr/bin/env bash
# tissue BED prefix, sparse GRM prefix, FID/IID/INT trait, qcovar, output prefix
set -euo pipefail
gcta64 --bfile "$1" --autosome-num 24 --grm-sparse "$2" --fastGWA-mlm \
  --maf 0.05 --pheno "$3" --qcovar "$4" --threads "${THREADS:-8}" --out "$5"
