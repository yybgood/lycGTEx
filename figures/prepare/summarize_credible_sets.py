"""Count unique variants in already-filtered 95% credible-set files; no refitting.

Usage: python3 summarize_credible_sets.py --root path/to/sets --output credible_set_sizes.tsv
The out_0.0 directory denotes LD threshold 0, not posterior coverage.
"""
import argparse
import csv
import re
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, default=Path('credible_set_sizes.tsv'))
    args = parser.parse_args()
    types = {'out_PCGsAndLncRNAalleqtl_re': 'Cis-eQTL',
             'out_leafcutterSqtl_re': 'Cis-sQTL', 'out_3utr_re': "Cis-3'aQTL"}
    tissues = ['splenic', 'muscle', 'liver', 'brain', 'intestine', 'kidney', 'gill', 'skin']
    # Parse from the right: phenotype IDs themselves may contain underscores.
    pattern = re.compile(r'^(.*)_(\d+)_([^_]+)_(\d+)_0\.txt$')
    rows, seen, errors = [], set(), []
    for folder, qtl in types.items():
        for tissue in tissues:
            directory = args.root / folder / tissue / 'out_0.0'
            files = sorted(directory.glob('*.txt'))
            if not files:
                errors.append(f'No credible-set files: {directory}')
            for file in files:
                match = pattern.fullmatch(file.name)
                if not match:
                    errors.append(f'Unrecognized filename: {file}')
                    continue
                phenotype, signal, pp_sum, declared = match.groups()
                key = (qtl, tissue, phenotype, signal)
                if key in seen:
                    errors.append(f'Duplicate phenotype/signal: {file}')
                seen.add(key)
                variants, n_records = set(), 0
                with file.open() as handle:
                    for line_no, line in enumerate(handle, 1):
                        fields = line.split()
                        if not fields:
                            continue
                        if len(fields) != 5 or not re.fullmatch(r'chr[^_]+_\d+', fields[0]):
                            errors.append(f'Unexpected record: {file}:{line_no}')
                            continue
                        variants.add(fields[0])
                        n_records += 1
                if not variants or n_records != int(declared) or len(variants) != n_records:
                    errors.append(f'Count/duplicate mismatch: {file} (rows={n_records}, unique={len(variants)})')
                rows.append([qtl, tissue, phenotype, signal, len(variants), pp_sum, str(file.relative_to(args.root))])
    if errors:
        raise SystemExit('Summary not written; resolve these inputs first:\n' + '\n'.join(errors[:30]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['QTL_Type', 'Tissue', 'Phenotype_ID', 'Signal_ID', 'Set_size', 'PP_sum_filename', 'Source_file'])
        writer.writerows(rows)
    print(f'Wrote {len(rows)} credible sets to {args.output}')

if __name__ == '__main__':
    main()
