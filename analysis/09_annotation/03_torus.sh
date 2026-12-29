#!/usr/bin/env bash
# MatrixEQTL associations, variant map, gene map, annotation matrix, estimates
set -euo pipefail
torus -d "$1" -smap "$2" -gmap "$3" -annot "$4" -est > "$5"
