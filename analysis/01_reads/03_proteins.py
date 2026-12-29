"""Select the longest predicted ORF of the longest coding isoform per gene."""
import sys
from Bio import SeqIO

mapping, transcripts, proteins = sys.argv[1:]
genes = dict(line.split() for line in open(mapping))
length = {r.id: len(r) for r in SeqIO.parse(transcripts, "fasta")}
best = {}
for r in SeqIO.parse(proteins, "fasta"):
    tx = r.id.rsplit(".p", 1)[0]
    gene = genes[tx]
    rank = (length[tx], len(r), r.id)
    if gene not in best or rank > best[gene][0]:
        best[gene] = rank, r
SeqIO.write((r for _, r in best.values()), sys.stdout, "fasta")
