#!/usr/bin/env bash
# phased sample VCF, BAM, sample ID, blacklist BED, feature BED, output directory
set -euo pipefail
mkdir -p "$6/counts" "$6/ae"
python3 "$PHASER/phaser/phaser.py" --vcf "$1" --bam "$2" --sample "$3" \
  --haplo_count_blacklist "$4" --paired_end 1 --mapq 60 --baseq 10 \
  --threads "${THREADS:-4}" --gw_phase_vcf 1 --o "$6/counts/$3"
python3 "$PHASER/phaser_gene_ae/phaser_gene_ae.py" --features "$5" \
  --haplotypic_counts "$6/counts/$3.haplotypic_counts.txt" --o "$6/ae/$3.txt"
