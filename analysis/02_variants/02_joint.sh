#!/usr/bin/env bash
# dna|rna, reference.fa, sample map (ID, absolute gVCF path), interval, output prefix
set -euo pipefail
p=$5
gatk GenomicsDBImport --sample-name-map "$3" -L "$4" --genomicsdb-workspace-path "$p.db"
gatk GenotypeGVCFs -R "$2" -V "gendb://$p.db" -L "$4" -O "$p.raw.vcf.gz"
case $1 in
  dna) filter='QD<2 || MQ<40 || FS>60 || SOR>3 || MQRankSum< -12.5 || ReadPosRankSum< -8'
       extra=(-i 'F_MISSING<0.2') ;;
  rna) filter='FS>30 || QD<2 || DP<4'
       extra=(-v snps) ;;
  *) exit 2 ;;
esac
gatk VariantFiltration -R "$2" -V "$p.raw.vcf.gz" --filter-name LowQual \
  --filter-expression "$filter" -O "$p.tagged.vcf.gz"
bcftools view -m2 -M2 -f PASS "${extra[@]}" -Oz -o "$p.pass.vcf.gz" "$p.tagged.vcf.gz"
tabix -p vcf "$p.pass.vcf.gz"
