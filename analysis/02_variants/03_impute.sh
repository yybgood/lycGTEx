#!/usr/bin/env bash
# chromosome.pass.vcf.gz, output prefix, optional phased WGS panel for RNA
set -euo pipefail
opts=()
if [[ $# == 3 ]]; then
  if comm -12 <(bcftools query -l "$1" | sort) <(bcftools query -l "$3" | sort) | grep . >/dev/null; then
    echo "Panel overlaps study or validation samples" >&2
    exit 1
  fi
  opts=("ref=$3")
fi
java -jar "${BEAGLE_JAR:?}" gt="$1" "${opts[@]}" out="$2"
bcftools view -q 0.05:minor -i 'INFO/DR2>=0.85' -Oz -o "$2.qc.vcf.gz" "$2.vcf.gz"
tabix -p vcf "$2.qc.vcf.gz"
