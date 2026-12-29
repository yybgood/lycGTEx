#!/usr/bin/env bash
# Indexed reference for GEM, output prefix. Retain both tracks for gene-level filtering.
set -euo pipefail
for k in 36 75; do
  gem-mappability -I "$1" -l "$k" -m 2 -T "${THREADS:-8}" -o "$2.$k"
done
