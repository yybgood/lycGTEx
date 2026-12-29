#!/usr/bin/env bash
set -euo pipefail
# WIG converted to one BED4 row per scored base, with the probability in column 4.
out=${1:?score directory}
scores=${2:?single-base posterior BED}
repeats=${3:?repeats BED}
awk 'NF<4 || $3!=$2+1 || $4<0 || $4>1 {exit 1}' "$scores"
bedtools sort -i "$scores" > "$out/scores.bed"
bedtools intersect -a "$out/elements.bed" -b "$out/callable.bed" -u |
    awk 'BEGIN{OFS="\t"} $3-$2>=20 {print $1,$2,$3}' |
    bedtools sort -i - > "$out/candidates.bed"
bedtools coverage -a "$out/candidates.bed" -b "$out/callable.bed" |
    awk '$NF>=0.95' | cut -f1-3 > "$out/aligned.bed"
bedtools coverage -a "$out/aligned.bed" -b "$repeats" |
    awk '$NF<=0.2' | cut -f1-3 > "$out/masked.bed"
bedtools map -a "$out/masked.bed" -b "$out/scores.bed" -c 4,4 -o mean,count |
    awk 'BEGIN{OFS="\t"} $5==$3-$2 && $4>=0.8 {print $1,$2,$3,$4}' > "$out/conserved.bed"
