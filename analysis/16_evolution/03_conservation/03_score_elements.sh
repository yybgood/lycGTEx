#!/usr/bin/env bash
set -euo pipefail
# One sorted, nonoverlapping, reference-forward MAF per chromosome.
maf=${1:?MAF}
model=${2:?fitted model}
chr=${3:?chromosome}
out=${4:?new output directory}
ref=${5:?reference name}
target=${6:?target name}
mkdir "$out"
python3 "$(dirname "$0")/maf_callable.py" --maf "$maf" --ref "$ref" \
    --others "$target" --min-other 1 --out "$out/callable.bed"
phastCons --msa-format MAF --refidx 1 --seqname "$chr" \
    --target-coverage 0.3 --expected-length 45 --rho 0.3 \
    --most-conserved "$out/elements.bed" "$maf" "$model" > "$out/posterior.wig"
