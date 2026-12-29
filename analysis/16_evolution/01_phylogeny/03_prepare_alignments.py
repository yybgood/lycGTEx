#!/usr/bin/env python3
"""Single-copy protein/CDS alignment, Gblocks trimming and concatenation."""
import argparse
import csv
import json
import itertools
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from workflow import add_salmonid_cds_aliases

SPECIES = ['Larimichthys_crocea', 'Larimichthys_polyactis', 'Collichthys_lucidus', 'Nibea_albiflora', 'Nibea_coibor', 'Bahaba_taipingensis', 'Argyrosomus_regius', 'Argyrosomus_japonicus', 'Miichthys_miiuy', 'Pennahia_pawak', 'Sciaenops_ocellatus', 'Oncorhynchus_mykiss', 'Salmo_salar']
AA = set('ACDEFGHIKLMNPQRSTVWY')
CODE = dict(zip((''.join(c) for c in itertools.product('TCAG', repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))

def read_fasta(path):
    records = {}
    key = None
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key = line[1:].split()[0]
            if key in records:
                raise ValueError('Duplicate FASTA ID: ' + key)
            records[key] = ''
        elif line.strip():
            if key is None:
                raise ValueError('Sequence before FASTA header')
            records[key] += ''.join(line.split()).upper()
    return records

def write_fasta(path, records):
    with path.open('w') as out:
        for key, seq in records.items():
            out.write('>' + key + '\n')
            for start in range(0, len(seq), 80):
                out.write(seq[start:start + 80] + '\n')

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--result', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--jobs', type=int, default=12)
    ap.add_argument('--gblocks', required=True)
    ap.add_argument('--pal2nal', required=True)
    ap.add_argument('--cds-dir', required=True)
    ap.add_argument('--min-sites', type=int, default=30)
    ap.add_argument('--min-length-ratio', type=float, default=0.0)
    ap.add_argument('--resume', action='store_true', help='Reuse verified existing MAFFT alignments with unchanged settings')
    args = ap.parse_args()
    if args.jobs < 1 or args.min_sites < 1 or not 0 <= args.min_length_ratio <= 1:
        ap.error('Invalid filtering parameters')
    source = Path(args.result) / 'Single_Copy_Orthologue_Sequences'
    ids = Path(args.result) / 'Orthogroups/Orthogroups_SingleCopyOrthologues.txt'
    groups = sorted(x.strip() for x in ids.read_text().splitlines() if x.strip())
    if not groups or len(set(groups)) != len(groups):
        raise ValueError('Empty or duplicate single-copy group list')
    out = Path(args.out).resolve()
    settings = {k: v for k, v in vars(args).items() if k != 'resume'}
    if out.exists():
        if not args.resume:
            raise ValueError('Output exists; use --resume only for the same inputs and parameters')
        previous = json.loads((out / 'settings.json').read_text())
        previous.pop('resume', None)
        if previous != settings:
            raise ValueError('Resume settings differ from previous run; use a different output directory')
    else:
        out.mkdir(parents=True)
    for name in ['input', 'aligned', 'filtered', 'codon', 'logs']:
        (out / name).mkdir(exist_ok=True)
    (out / 'settings.json').write_text(json.dumps(settings, indent=2) + '\n')
    # One representative CDS per original species|gene ID; raw files remain untouched.
    cds = {}
    for species in SPECIES:
        records = read_fasta(Path(args.cds_dir) / (species + '.cds.fa'))
        aliases = add_salmonid_cds_aliases(species, records)
        if aliases:
            print(f'{species}: added {aliases} CDS IDs matching the OrthoFinder format', flush=True)
        for key, seq in records.items():
            if key in cds:
                raise ValueError('Duplicate CDS ID: ' + key)
            cds[key] = seq

    def trim(path, kind, og):
        target = Path(str(path) + '-gb')
        # Never accept stale output from a previous failed invocation.
        if target.exists():
            target.unlink()
        logfile = out / 'logs' / (og + '.' + kind + '.gblocks.log')
        with logfile.open('w') as log:
            result = subprocess.run([args.gblocks, path.name, '-t=' + kind, '-b5=h'],
                                    cwd=str(path.parent), stdout=log,
                                    stderr=subprocess.STDOUT, check=False)
        detail = logfile.read_text(errors='replace')
        # Some old binaries use status 1; validate fresh output rather than
        # treating this as successful unconditionally.
        if result.returncode not in (0, 1) or 'error' in detail.lower():
            raise ValueError('{}: Gblocks exit {}; log: {}\n{}'.format(og, result.returncode, logfile, detail[-2500:]))
        if not target.exists():
            raise ValueError('{}: Gblocks exit {} without output; log: {}\n{}'.format(og, result.returncode, logfile, detail[-2500:]))
        records = read_fasta(target)
        if set(records) != set(SPECIES) or len({len(x) for x in records.values()}) != 1:
            raise ValueError(og + ': malformed Gblocks output')
        return records

    def codon_alignment(og, records, aln):
        normalized = {}
        for key, pep in records.items():
            if key not in cds:
                return 'excluded_missing_CDS', None
            dna = cds[key]
            if len(dna) % 3 or set(dna) - set('ACGT'):
                return 'excluded_CDS_frame_or_ambiguous', None
            codons = [dna[i:i + 3] for i in range(0, len(dna), 3)]
            if codons and CODE[codons[-1]] == '*':
                codons = codons[:-1]  # Remove only a real terminal stop from this working copy.
            translated = ''.join(CODE[c] for c in codons)
            if '*' in translated:
                return 'excluded_internal_stop', None
            if translated != pep:
                return 'excluded_translation_mismatch', None
            normalized[key.split('|', 1)[0]] = ''.join(codons)
        dnafile = out / 'input' / (og + '.cds.fa')
        write_fasta(dnafile, normalized)
        target = out / 'codon' / (og + '.raw.fa')
        logfile = out / 'logs' / (og + '.pal2nal.log')
        with target.open('w') as stdout, logfile.open('w') as stderr:
            subprocess.run(['perl', args.pal2nal, str(aln), str(dnafile),
                            '-codontable', '1', '-output', 'fasta'],
                           stdout=stdout, stderr=stderr, check=True)
        if 'ERROR' in logfile.read_text().upper():
            raise ValueError(og + ': PAL2NAL error despite possible zero exit code')
        raw = read_fasta(target)
        if set(raw) != set(SPECIES):
            raise ValueError(og + ': invalid PAL2NAL IDs')
        protein_alignment = read_fasta(aln)
        for species in SPECIES:
            pos = 0
            pieces = []
            for c in protein_alignment[species]:
                if c == '-':
                    pieces.append('---')
                else:
                    pieces.append(normalized[species][pos:pos + 3])
                    pos += 3
            if pos != len(normalized[species]) or raw[species] != ''.join(pieces):
                raise ValueError(og + ': PAL2NAL output failed exact codon mapping check')
        filtered = trim(target, 'c', og)
        if any(len(seq) % 3 for seq in filtered.values()):
            raise ValueError(og + ': trimmed codon frame error')
        if min(sum(c in 'ACGT' for c in seq) // 3 for seq in filtered.values()) < args.min_sites:
            return 'excluded_short_after_codon_trim', None
        write_fasta(out / 'codon' / (og + '.filtered.fa'), filtered)
        with (out / 'codon' / (og + '.filtered.paml')).open('w') as handle:
            handle.write('{} {}\n'.format(len(SPECIES), len(filtered[SPECIES[0]])))
            for species in SPECIES:
                handle.write(species + '\n' + filtered[species] + '\n')
        return 'retained', filtered

    def process(og):
        records = read_fasta(source / (og + '.fa'))
        by_species = {}
        for key, seq in records.items():
            species, sep, gene = key.partition('|')
            if not sep or not gene or species not in SPECIES or species in by_species:
                raise ValueError(og + ': invalid species/gene header ' + key)
            if not seq or set(seq) - (AA | set('XBZJUO')):
                raise ValueError(og + ': invalid raw protein ' + key)
            by_species[species] = seq
        if set(by_species) != set(SPECIES):
            raise ValueError(og + ': expected exactly thirteen species')
        lengths = [len(by_species[s]) for s in SPECIES]
        ratio = min(lengths) / max(lengths)
        row = [og, min(lengths), max(lengths), ratio, 0, 0, 0, '', 'not_processed']
        if ratio < args.min_length_ratio:
            row[7] = 'excluded_length_ratio'
            return row, None, None
        inp = out / 'input' / (og + '.fa')
        aln = out / 'aligned' / (og + '.fa')
        write_fasta(inp, {s: by_species[s] for s in SPECIES})
        reusable = False
        if args.resume and aln.exists():
            try:
                old = read_fasta(aln)
                reusable = (set(old) == set(SPECIES) and len({len(seq) for seq in old.values()}) == 1
                            and all(old[s].replace('-', '') == by_species[s] for s in SPECIES))
            except (ValueError, OSError):
                pass
        if not reusable:
            with aln.open('w') as stdout, (out / 'logs' / (og + '.mafft.log')).open('w') as stderr:
                subprocess.run(['mafft', '--thread', '1', '--localpair', '--maxiterate', '1000', str(inp)],
                               stdout=stdout, stderr=stderr, check=True)
        aligned = read_fasta(aln)
        if set(aligned) != set(SPECIES) or len({len(s) for s in aligned.values()}) != 1:
            raise ValueError(og + ': invalid alignment')
        n = len(aligned[SPECIES[0]])
        filtered = trim(aln, 'p', og)
        filtered = {s: ''.join(c if c in AA else '-' for c in seq) for s, seq in filtered.items()}
        row[4:7] = [n, len(filtered[SPECIES[0]]), min(sum(c in AA for c in seq) for seq in filtered.values())]
        if row[6] < args.min_sites:
            row[7] = 'excluded_short_after_filter'
            return row, None, None
        row[7] = 'retained'
        write_fasta(out / 'filtered' / (og + '.fa'), filtered)
        row[8], codon = codon_alignment(og, records, aln)
        return row, filtered, codon

    parts = {s: [] for s in SPECIES}
    offset = 1
    retained = 0
    dna_parts = {s: [] for s in SPECIES}
    dna_offset = 1
    dna_retained = 0
    with (out / 'alignment_qc.tsv').open('w', newline='') as qcf, (out / 'partitions.nex').open('w') as partition, (out / 'codon_partitions.nex').open('w') as dna_partition:
        writer = csv.writer(qcf, delimiter='\t')
        writer.writerow(['orthogroup', 'min_raw_length', 'max_raw_length', 'length_ratio', 'aligned_sites', 'retained_sites', 'min_valid_residues', 'protein_status', 'codon_status'])
        partition.write('#nexus\nbegin sets;\n')
        dna_partition.write('#nexus\nbegin sets;\n')
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for index, (row, seqs, codon) in enumerate(pool.map(process, groups), 1):
                writer.writerow(row)
                if seqs:
                    size = len(seqs[SPECIES[0]])
                    partition.write('  charset {} = {}-{};\n'.format(row[0], offset, offset + size - 1))
                    offset += size
                    retained += 1
                    for s in SPECIES:
                        parts[s].append(seqs[s])
                if codon:
                    dna_retained += 1
                    dna_partition.write('  charset {} = {}-{};\n'.format(row[0], dna_offset, dna_offset + len(codon[SPECIES[0]]) - 1))
                    dna_offset += len(codon[SPECIES[0]])
                    for s in SPECIES:
                        dna_parts[s].append(codon[s])
                if index % 250 == 0:
                    print('Processed {}/{}; retained {}'.format(index, len(groups), retained), flush=True)
        partition.write('end;\n')
        dna_partition.write('end;\n')
    if not retained:
        raise ValueError('No alignments passed filters; inspect alignment_qc.tsv')
    write_fasta(out / 'supermatrix.faa', {s: ''.join(parts[s]) for s in SPECIES})
    if dna_retained:
        write_fasta(out / 'supermatrix.codon.fa', {s: ''.join(dna_parts[s]) for s in SPECIES})
    summary = 'Input groups: {}\nRetained protein groups: {}\nConcatenated amino-acid sites: {}\nRetained codon groups: {}\nConcatenated nucleotide sites: {}\n'.format(len(groups), retained, offset - 1, dna_retained, dna_offset - 1)
    (out / 'summary.txt').write_text(summary)
    print(summary, flush=True)

if __name__ == '__main__':
    main()
