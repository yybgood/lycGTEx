#!/usr/bin/env bash
# GWAS summary, tissue directory, QTL type, concatenated table directory, GTF, label, output directory
set -euo pipefail
python3 "$QTLENRICH/QTLEnrichV2.py" --gwas_file "$1" --qtl_directory "$2" \
  --file_name .marked.txt.gz --qtl_type "$3" --confounders_table "$4/confounders.tsv.gz" \
  --null_table "$4/null.tsv.gz" --gencode_file "$5" --gwas_p_value 0.05 \
  --exp_label "$6" --output_directory "$7" --GeneEnrich_input
