#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 genotype_prefix leads.tsv out" >&2; exit 2; }
out=$3
mkdir -p "$out"
awk -F '\t' 'NR==1 { if ($1!="phenotype_id" || $2!="variant_id" || $3!="qval") exit 2; next }
    $3 ~ /^[0-9.eE+-]+$/ && $3+0 >= 0 && $3+0 < .05 {print $2}' "$2" | sort -u > "$out/sites.txt"
[[ -s "$out/sites.txt" ]] || { echo "No significant sites" >&2; exit 1; }
plink --bfile "$1" --autosome-num 24 --extract "$out/sites.txt" \
      --indep-pairwise 500kb 1 0.1 --out "$out/ld"
awk -F '\t' 'BEGIN {print "pair_id"} NR==FNR {keep[$1]=1; next}
    ($2 in keep) && $3 ~ /^[0-9.eE+-]+$/ && $3+0 >= 0 && $3+0 < .05 {
        id=$1 "_" $2; if (!seen[id]++) print id
    }' "$out/ld.prune.in" "$2" > "$out/strongid.all.uniq.txt"
