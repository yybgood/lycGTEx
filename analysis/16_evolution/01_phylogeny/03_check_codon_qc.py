#!/usr/bin/env python3
"""Identify which taxa and gene IDs failed the codon-alignment input checks."""
import csv
from collections import Counter, defaultdict

from workflow import CODE, PROJECT, SPECIES, add_salmonid_cds_aliases, fasta


def cds_status(dna, protein):
    if dna is None:
        return 'missing_CDS_ID'
    if not dna or len(dna) % 3:
        return 'CDS_length_not_multiple_of_3'
    if set(dna) - set('ACGT'):
        return 'ambiguous_CDS_base'
    translated = ''.join(CODE[dna[i:i + 3]] for i in range(0, len(dna), 3))
    translated = translated.removesuffix('*')
    if '*' in translated:
        return 'internal_stop'
    if translated != protein:
        return 'translation_mismatch'
    return 'pass'


def main():
    qc_path = PROJECT / '03_alignment_all13/alignment_qc.tsv'
    with qc_path.open(newline='') as handle:
        groups = list(csv.DictReader(handle, delimiter='\t'))
    print('Group codon_status counts:')
    for status, count in Counter(row['codon_status'] for row in groups).most_common():
        print(f'{status}\t{count}')

    result_path = PROJECT / '02_orthofinder_all13/result.path'
    sequences = PROJECT / result_path.read_text().strip() / 'Single_Copy_Orthologue_Sequences'
    checked_groups = [row['orthogroup'] for row in groups if row['protein_status'] == 'retained']
    records = defaultdict(list)
    for group in checked_groups:
        for gene, protein in fasta(sequences / f'{group}.fa').items():
            species = gene.partition('|')[0]
            if species not in SPECIES:
                raise SystemExit(f'Unexpected OrthoFinder FASTA ID in {group}: {gene}')
            records[species].append((group, gene, protein))

    failed_groups = set()
    print('\nSpecies\tInput_check\tGenes\tExample_orthogroup:gene_ID')
    for species in SPECIES:
        cds = fasta(PROJECT / '01_inputs_all13/cds' / f'{species}.cds.fa')
        add_salmonid_cds_aliases(species, cds)
        counts = Counter()
        examples = defaultdict(list)
        for group, gene, protein in records[species]:
            status = cds_status(cds.get(gene), protein)
            counts[status] += 1
            if status != 'pass':
                failed_groups.add(group)
                if len(examples[status]) < 3:
                    examples[status].append(f'{group}:{gene}')
        for status, count in counts.most_common():
            print(f'{species}\t{status}\t{count}\t{", ".join(examples[status])}')
        del cds
    print(f'\nGroups passing the raw CDS checks in every species: '
          f'{len(checked_groups) - len(failed_groups)}/{len(checked_groups)}')


if __name__ == '__main__':
    main()
