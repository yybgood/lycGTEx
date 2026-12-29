#!/usr/bin/env bash
# Bowtie2 index, R1, R2, allowed regions BED, new output directory
set -euo pipefail
mkdir "$5"
p=$5/atac
fastp -i "$2" -I "$3" -o "$p.1.fq.gz" -O "$p.2.fq.gz" -j "$p.json" -h "$p.html"
bowtie2 -p "${THREADS:-8}" --very-sensitive-local --no-unal --no-mixed --no-discordant \
  --phred33 -I 10 -X 700 -x "$1" -1 "$p.1.fq.gz" -2 "$p.2.fq.gz" |
  samtools sort -o "$p.raw.bam" -
picard MarkDuplicates I="$p.raw.bam" O="$p.dedup.bam" M="$p.metrics" REMOVE_DUPLICATES=true
samtools view -b -f 2 -q 30 -L "$4" "$p.dedup.bam" > "$p.bam"
macs2 callpeak -t "$p.bam" --keep-dup all -g 7.3e8 -f BAMPE -n liver --outdir "$5"
