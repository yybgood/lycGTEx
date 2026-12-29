#!/usr/bin/env bash
# output directory, feature BED, cohort VCF, eligible pairs, sample map, extra phASER options
set -euo pipefail
out=$1 bed=$2 vcf=$3 pairs=$4 map=$5
shift 5
python3 "$PHASER/phaser_pop/phaser_expr_matrix.py" --gene_ae_dir "$out/ae" \
  --features "$bed" --o "$out/matrix" --t "${THREADS:-4}"
python3 "$PHASER/phaser_pop/phaser_cis_var.py" --bed "${AE_MATRIX:-$out/matrix.gw_phased.bed.gz}" \
  --vcf "$vcf" --pairs "$pairs" --min_cov 8 --bs 10000 --map "$map" \
  --t "${THREADS:-4}" --o "$out/ase.tsv" "$@"
