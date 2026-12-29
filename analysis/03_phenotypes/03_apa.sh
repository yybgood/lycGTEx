#!/usr/bin/env bash
# new output directory, UTR BED, chromosome list and BAMs (absolute paths)
set -euo pipefail
mkdir "$1"
cd "$1"
utr=$2 chrom=$3
shift 3
for bam in "$@"; do
  wig=$(basename "$bam" .bam).wig
  bedtools genomecov -ibam "$bam" -bg > "$wig"
  printf '%s\t%s\n' "$wig" "$(samtools view -c -F 4 "$bam")" >> depth.tsv
done
cat > dapars.conf <<EOF
Annotated_3UTR=$utr
Aligned_Wig_files=$(cut -f1 depth.tsv | paste -sd, -)
Output_directory=$PWD/results/
Output_result_file=tissue
sequencing_depth_file=$PWD/depth.tsv
Coverage_threshold=10
Num_threads=${THREADS:-8}
EOF
python3 "$DAPARS/DaPars2_Multi_Sample_Multi_Chr.py" dapars.conf "$chrom"
