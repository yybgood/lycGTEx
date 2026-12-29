#!/usr/bin/env bash
set -euo pipefail
[[ $# == 5 ]] || { echo "Usage: $0 genome.fa refined.gff3 variants.vcf.gz snpEff.config out" >&2; exit 2; }
out=$5
mkdir -p "$out"
db="$out/data/lyc"
mkdir -p "$db"
cp "$1" "$db/sequences.fa"
cp "$2" "$db/genes.gff"
cp "$4" "$out/snpEff.config"
printf '\nlyc.genome : Larimichthys crocea\n' >> "$out/snpEff.config"
run=(java -jar "${SNPEFF_JAR:?Set SNPEFF_JAR to snpEff.jar}")
cfg=(-c "$out/snpEff.config" -dataDir "$out/data")
"${run[@]}" build "${cfg[@]}" -gff3 -noCheckCds -noCheckProtein lyc
"${run[@]}" ann "${cfg[@]}" -noStats lyc "$3" | gzip -c > "$out/annotated.vcf.gz"
python3 "$(dirname "$0")/02_effects.py" "$out/annotated.vcf.gz" "$out"
