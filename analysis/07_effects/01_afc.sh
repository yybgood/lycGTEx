#!/usr/bin/env bash
# VCF, untransformed phenotype BED, QTL table, chromosome, covariates, output
set -euo pipefail
python3 "$AFC" --vcf "$1" --pheno "$2" --qtl "$3" --log_xform 1 \
  --chr "$4" --cov "$5" --boot 100 --o "$6"
