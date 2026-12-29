#!/usr/bin/env bash
# refined.gtf, output.counts, one or more tissue BAMs named by sample
set -euo pipefail
gtf=$1 out=$2
shift 2
featureCounts -T "${THREADS:-8}" -p -t exon -g gene_id -a "$gtf" -Q 20 \
  --fracOverlap 0.6 -o "$out" "$@"
