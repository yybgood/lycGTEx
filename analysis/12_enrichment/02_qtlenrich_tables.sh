#!/usr/bin/env bash
# PLINK prefix, chromosome, all pairs directory, significant pairs directory, GTF, output directory
set -euo pipefail
q=${QTLENRICH:?path to src}
o=$6
mkdir -p "$o/ld"
plink --bfile "$1" --chr-set 24 no-xy --chr "$2" --r2 --ld-window 99999 \
  --ld-window-kb 1000 --ld-window-r2 0.5 --out "$o/ld/chr$2"
python3 "$q/create_ld_table.py" --plink_output_directory "$o/ld/" --output_file "$o/proxy.txt"
for arg in all sig; do
  d=$3
  if [[ $arg == sig ]]; then d=$4; fi
  python3 "$q/extract_unique_variants.py" --directory "$d" --file_name ".chr$2.txt.gz" \
    --output_file "$o/$arg.txt"
done
python3 "$q/create_null_variants.py" --all_variants_file "$o/all.txt" \
  --significant_variants_file "$o/sig.txt" --output_file "$o/null.txt"
python3 "$q/Generate_Null_Table.py" --QTL_Directory "$3" --File_Extension ".chr$2.txt.gz" \
  --Null_Variants_List "$o/null.txt" --Output_File "$o/null.tsv.gz"
python3 "$q/Generate_Confounders_Table.py" --QTL_Directory "$3" --File_Extension ".chr$2.txt.gz" \
  --Variants_List "$o/all.txt" --LD_Proxy "$o/proxy.txt" --GENCODE_File "$5" \
  --Output_File "$o/confounders.tsv.gz"
