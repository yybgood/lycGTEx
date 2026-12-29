#!/usr/bin/env bash
# dna|rna, reference.fa, sample.bam, output prefix
set -euo pipefail
bam=$3
case $1 in
  rna)
    gatk SplitNCigarReads -R "$2" -I "$3" -O "$4.split.bam"
    bam=$4.split.bam ;;
  dna) ;;
  *) exit 2 ;;
esac
gatk HaplotypeCaller -R "$2" -I "$bam" -ERC GVCF -O "$4.g.vcf.gz"
