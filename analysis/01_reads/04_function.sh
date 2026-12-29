#!/usr/bin/env bash
# longest.pep, NR database prefix, Swiss-Prot database prefix, output directory
set -euo pipefail
mkdir -p "$4"
for db in "$2" "$3"; do
  diamond blastp -q "$1" -d "$db" -k 1 -f 6 -o "$4/$(basename "$db").tsv"
done
