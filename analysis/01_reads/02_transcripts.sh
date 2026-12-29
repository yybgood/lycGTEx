#!/usr/bin/env bash
# reference.fa, reference.gtf, one BAM path per line, new output directory
set -euo pipefail
ref=$1 gtf=$2 list=$3 out=$4
mkdir "$out"
i=0
while IFS= read -r bam; do
  i=$((i+1))
  stringtie "$bam" -G "$gtf" -o "$out/$i.gtf"
  echo "$out/$i.gtf" >> "$out/gtfs"
done < "$list"
stringtie --merge -G "$gtf" -o "$out/merged.gtf" "$out/gtfs"
gffread "$out/merged.gtf" -g "$ref" -w "$out/transcripts.fa"
cd "$out"
TransDecoder.LongOrfs -t transcripts.fa
TransDecoder.Predict -t transcripts.fa
blastp -query transcripts.fa.transdecoder.pep -db "${NR_BLAST:?}" -outfmt 6 -out nr.tsv
