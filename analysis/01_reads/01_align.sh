#!/usr/bin/env bash
# mode (dna|rna), sample, read1, read2, reference prefix, output directory
set -euo pipefail
mode=$1 id=$2 r1=$3 r2=$4 ref=$5 out=$6
mkdir -p "$out"
p=$out/$id
n=${THREADS:-8}
rg="@RG\tID:$id\tSM:$id\tPL:ILLUMINA"
case $mode in
  dna)
    fastqc -o "$out" "$r1" "$r2"
    trimmomatic PE -threads "$n" "$r1" "$r2" "$p.1.fq.gz" "$p.u1.fq.gz" \
      "$p.2.fq.gz" "$p.u2.fq.gz" ILLUMINACLIP:"${ADAPTERS:?TruSeq3-PE.fa}":2:30:10 \
      LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
    bwa mem -t "$n" -R "$rg" "$ref" "$p.1.fq.gz" "$p.2.fq.gz" |
      samtools sort -o "$p.sorted.bam" -
    sambamba markdup -r -t "$n" "$p.sorted.bam" "$p.bam" ;;
  rna)
    fastp -i "$r1" -I "$r2" -o "$p.1.fq.gz" -O "$p.2.fq.gz" -j "$p.json" -h "$p.html"
    hisat2 -p "$n" --rg-id "$id" --rg "SM:$id" --rg PL:ILLUMINA -x "$ref" \
      -1 "$p.1.fq.gz" -2 "$p.2.fq.gz" | samtools sort -o "$p.sorted.bam" -
    sambamba markdup -t "$n" "$p.sorted.bam" "$p.bam" ;;
  *) exit 2 ;;
esac
samtools index "$p.bam"
