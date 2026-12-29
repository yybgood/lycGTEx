#!/usr/bin/env bash
# new output directory, one or more BAMs (absolute paths)
set -euo pipefail
mkdir "$1"
cd "$1"
shift
for bam in "$@"; do
  junc=$(basename "$bam" .bam).junc
  bash "$LEAFCUTTER/scripts/bam2junc.sh" "$bam" "$junc"
  echo "$junc" >> junctions.list
done
"${LEAF_PYTHON:-python2}" "$LEAFCUTTER/clustering/leafcutter_cluster_regtools.py" \
  -j junctions.list -m 30 -p 0.001 -l 500000 -o tissue
