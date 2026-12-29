"""Retain unambiguous one-to-one gene pairs from one OrthoFinder pairwise TSV."""
import csv
from collections import defaultdict
import sys

source, focal, other, output = sys.argv[1:]
forward, reverse = defaultdict(set), defaultdict(set)
with open(source, encoding="utf-8-sig") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        a = [g.strip() for g in row[focal].split(",") if g.strip()]
        b = [g.strip() for g in row[other].split(",") if g.strip()]
        for x in a:
            forward[x].update(b)
        for y in b:
            reverse[y].update(a)

with open(output, "x", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["LYC_gene", "target_gene"])
    for x, partners in sorted(forward.items()):
        if len(partners) == 1:
            y = next(iter(partners))
            if reverse[y] == {x}:
                writer.writerow([x, y])
