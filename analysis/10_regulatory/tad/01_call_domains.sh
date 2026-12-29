#!/usr/bin/env bash
set -euo pipefail
[[ $# == 5 ]] || { echo "Usage: $0 indexed.fa R1.fq.gz R2.fq.gz correction out" >&2; exit 2; }
ref=$1
d=$5
mkdir -p "$d"
for mate in 1 2; do
    input=$((mate + 1))
    bwa mem "$ref" "${!input}" | samtools view -b -F 2304 -o "$d/R$mate.bam" -
done
hicFindRestSite --fasta "$ref" --searchPattern GATC --outFileName "$d/sites.bed"
hicBuildMatrix --samFiles "$d/R1.bam" "$d/R2.bam" --binSize 10000 \
    --restrictionCutFile "$d/sites.bed" --restrictionSequence GATC --danglingSequence GATC \
    --inputBufferSize 100000 --outFileName "$d/raw.h5" --QCfolder "$d/qc"
hicCorrectMatrix correct --matrix "$d/raw.h5" --correctionMethod ICE \
    --filterThreshold -2.2 2.4 --outFileName "$d/corrected.h5"
hicFindTADs --matrix "$d/corrected.h5" --outPrefix "$d/muscle" --correctForMultipleTesting "$4"
