"""Summarize one tissue and two species, with each gene pair grouped in the input."""
import csv
import gzip
from itertools import groupby
from math import isfinite
from statistics import mean
import sys


def number(value):
    return float("nan") if value in ("NA", ".", "") else float(value)


def summarize(rows):
    positions = {"LYC": set(), "YD": set()}
    effects = {"LYC": {}, "YD": {}}
    for row in rows:
        species = row["species"]
        effect = number(row["afc_log2"])
        if row["in_element"] == "1" and isfinite(effect):
            old = effects[species].setdefault(row["variant"], abs(effect))
            if old != abs(effect):
                raise ValueError("Inconsistent effects for one gene and variant")
        if row["both_elements"] != "1" or not isfinite(number(row["slope"])):
            continue
        if species == "YD" and any(x not in set("ACGT") for x in (row["ref"], row["alt"])):
            continue
        pos = int(row["YD_pos"])
        if pos < 1:
            raise ValueError("Expected 1-based target coordinates")
        positions[species].add((row["YD_chr"], pos))
    n = len(positions["LYC"] & positions["YD"])
    sizes = [len(s) for s in positions.values()]
    return [*(mean(d.values()) if d else "NA" for d in effects.values()),
            *sizes, n, *(100 * n / size if size else "NA" for size in sizes)]


pairs, sites, output = sys.argv[1:]
with open(pairs) as handle:
    by_pair = {}
    for row in csv.DictReader(handle, delimiter="\t"):
        key = row["LYC_gene"], row["YD_gene"]
        if key in by_pair:
            raise ValueError(f"Repeated orthologue pair {key}")
        by_pair[key] = row

for side in range(2):
    if len({k[side] for k in by_pair}) != len(by_pair):
        raise ValueError("Ambiguous orthologues")

opener = gzip.open if sites.endswith(".gz") else open
with opener(sites, "rt") as handle, open(output, "x", newline="") as out:
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["LYC_gene", "YD_gene", "body_group", "eGene_group", "LYC_mean", "YD_mean",
                     "n_LYC", "n_YD", "shared", "pct_LYC", "pct_YD"])
    rows = csv.DictReader(handle, delimiter="\t")
    for key, group in groupby(rows, lambda r: (r["LYC_gene"], r["YD_gene"])):
        if key not in by_pair:
            raise ValueError(f"Unknown or discontiguous pair {key}")
        row = by_pair.pop(key)
        writer.writerow([*key, row["body_group"], row["eGene_group"], *summarize(group)])
    for key, row in by_pair.items():
        writer.writerow([*key, row["body_group"], row["eGene_group"], *summarize([])])
