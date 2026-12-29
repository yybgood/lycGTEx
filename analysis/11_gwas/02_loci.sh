#!/usr/bin/env bash
# GWAS output directory, BED4 genes with gene IDs
set -euo pipefail
p=$1/trait
plink --bfile "$p" --chr-set 24 no-xy --clump "$p.assoc.txt" --clump-snp-field rs \
  --clump-field p_wald --clump-r2 0.1 --clump-kb 1000 --clump-p1 1e-5 --out "$p"
awk 'BEGIN{OFS="\t"} NR>1 && NF>=5 && $5<1e-6 {print $1,$4-1,$4,$3,$5}' \
  "$p.clumped" > "$p.leads.bed"
bedtools window -w 1000000 -a "$p.leads.bed" -b "$2" > "$p.genes.tsv"
