#!/usr/bin/env python3
"""Export divergence times between Larimichthys crocea and the other 12 taxa."""
import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_input = Path.cwd() / 'final_results/main/node_ages_Mya.tsv'
    parser.add_argument('node_ages', type=Path, nargs='?', default=default_input)
    args = parser.parse_args()

    focal = 'Larimichthys_crocea'
    with args.node_ages.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        nodes = [(set(row['descendant_species'].split(',')), row) for row in reader]

    mrca_by_species = {}
    for descendants, row in sorted(nodes, key=lambda node: len(node[0])):
        if focal in descendants:
            for species in descendants - {focal}:
                mrca_by_species.setdefault(species, row)
    if len(mrca_by_species) != 12:
        raise SystemExit(f'Expected 12 other taxa in the 13-species results; found {len(mrca_by_species)}.')

    output = args.node_ages.with_name('crocea_pairwise_divergence_Mya.tsv')
    fields = ('parameter', 'median_Mya', 'q025_Mya', 'q975_Mya', 'mean_Mya')
    pairs = sorted(mrca_by_species.items(), key=lambda item: (float(item[1]['median_Mya']), item[0]))
    with output.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(('species', 'MRCA_node', *fields[1:]))
        for species, row in pairs:
            writer.writerow((species, *(row[field] for field in fields)))
    print(f'Exported {len(pairs)} comparisons: {output}')


if __name__ == '__main__':
    main()
