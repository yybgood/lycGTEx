#!/usr/bin/env bash
# merged QC VCF, tissue sample IDs, output prefix
set -euo pipefail
bcftools view -S "$2" -Ou "$1" | bcftools view -q 0.05:minor -c 6:minor -Oz -o "$3.vcf.gz"
tabix -p vcf "$3.vcf.gz"
plink2 --vcf "$3.vcf.gz" dosage=DS --chr-set 24 no-xy --double-id --make-pgen --out "$3"
plink2 --pfile "$3" --chr-set 24 no-xy --make-bed --out "$3"
