#!/usr/bin/env bash
# reference.fa, regions.bed, JASPAR and HOCOMOCO MEME files, new output directory
set -euo pipefail
mkdir "$5"
bedtools getfasta -fi "$1" -bed "$2" -fo "$5/regions.fa"
fimo --o "$5/jaspar" --thresh 1e-5 "$3" "$5/regions.fa"
fimo --o "$5/hocomoco" --thresh 1e-5 "$4" "$5/regions.fa"
