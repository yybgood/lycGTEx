#!/usr/bin/env bash
# tissue PLINK bed prefix, GRM prefix, sparse relatedness threshold
set -euo pipefail
gcta64 --bfile "$1" --autosome-num 24 --make-grm --out "$2"
gcta64 --grm "$2" --make-bK-sparse "$3" --out "$2.sparse"
for chr in {1..24}; do
  awk -v c="$chr" '$1!=c {print $2}' "$1.bim" > "$2.$chr.ids"
  gcta64 --bfile "$1" --autosome-num 24 --extract "$2.$chr.ids" --make-grm --out "$2.$chr"
done
