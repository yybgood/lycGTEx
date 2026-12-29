#!/usr/bin/env bash
# pfile prefix, residual.bed.gz, output prefix, optional groups file (PSI or PDUI)
set -euo pipefail
args=("$1" "$2" "$3" --dosages --window 1000000 --maf_threshold 0.05)
if [[ $# == 4 ]]; then args+=(--phenotype_groups "$4"); fi
python3 -m tensorqtl "${args[@]}" --mode cis
python3 -m tensorqtl "${args[@]}" --mode cis_nominal
Rscript "$(dirname "$0")/03_thresholds.R" "$3.cis_qtl.txt.gz" "$3.marked.txt.gz"
if gzip -cd "$3.marked.txt.gz" | grep -w TRUE >/dev/null; then
  python3 -m tensorqtl "${args[@]}" --mode cis_independent --cis_output "$3.marked.txt.gz"
fi
