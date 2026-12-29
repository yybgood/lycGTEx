#!/usr/bin/env bash
set -euo pipefail
seqfile=${1:?Cactus sequence file for one chromosome}
ref=${2:?reference name}
out=${3:?new output directory}
threads=${THREADS:-8}
mkdir "$out"
cactus "$out/jobs" "$seqfile" "$out/pair.hal" --maxCores "$threads"
halValidate "$out/pair.hal"
cactus-hal2maf "$out/export" "$out/pair.hal" "$out/pair.maf.gz" \
    --refGenome "$ref" --onlyOrthologs --noAncestors \
    --chunkSize 500000 --batchCores "$threads" --maxCores "$threads"
