#!/usr/bin/env bash
set -euo pipefail
# Run once per target from a fresh alignment directory.
target=${1:?albiflora, polyactis, mykiss or salar}
case "$target" in
    albiflora|polyactis|mykiss|salar) ;;
    *) exit 2 ;;
esac
scripts=$(cd "$(dirname "$0")" && pwd)
threads=${THREADS:-12}
work="alignment/$target"
out="reciprocal/$target"
mkdir -p alignment reciprocal
mkdir "$work" "$out"
chromosomes=(crocea_chr/chr{1..24}.fa)
cat "${chromosomes[@]}" > "$work/reference.fa"
lastdb -P "$threads" -cR11 "$work/db" "targets/$target.fa"
last-train -P "$threads" --revsym --matsym --gapsym -E0.05 -C2 \
    "$work/db" "$work/reference.fa" > "$work/scores"
for chr in "${chromosomes[@]}"; do
    lastal -m50 -E0.05 -C2 -P "$threads" -p "$work/scores" "$work/db" "$chr" |
        last-split -m1 | gzip -c > "$work/$(basename "$chr" .fa).maf.gz"
done
python3 "$scripts/merge_maf.py" "$work" |
    maf-swap | last-split | maf-swap | last-split | maf-swap | maf-sort |
    python3 "$scripts/split_reference_maf.py" --species "${target^}" --out "$out"
