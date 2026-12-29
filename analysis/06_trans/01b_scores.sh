#!/usr/bin/env bash
# BED4 variants, BED4 exons, BED4 UTRs, sorted 75-mer and 36-mer bedGraphs, prefix
# Use non-overlapping intervals per feature, including zero-score spans in each track.
set -euo pipefail
bedtools map -a "$1" -b "$4" -c 4 -o mean -null 0 > "$6.variants.bed"
score() {
  bedtools intersect -a "$1" -b "$2" -wo |
    awk 'BEGIN{OFS="\t"} {s[$4]+=$8*$9; n[$4]+=$9} END{for(g in n) print g,s[g],n[g]}'
}
{ score "$2" "$4"; score "$3" "$5"; } |
  awk 'BEGIN{OFS="\t"; print "gene","gene_map"} {s[$1]+=$2; n[$1]+=$3}
       END{for(g in n) print g,s[g]/n[g]}' > "$6.genes.tsv"
