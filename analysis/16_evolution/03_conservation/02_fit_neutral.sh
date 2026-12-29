#!/usr/bin/env bash
set -euo pipefail
# Fit once to pooled fourfold-degenerate sites from the 24 chromosomes.
tree=${1:?two-species Newick file}
fasta=${2:?pooled fourfold alignment FASTA}
prefix=${3:?new output prefix}
[[ -s "$tree" && -s "$fasta" && ! -e "$prefix.mod" ]]
phyloFit --tree "$(cat "$tree")" --subst-mod REV --EM --precision HIGH --out-root "$prefix" "$fasta"
