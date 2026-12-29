"""Clump significant cis-eVariants per tissue and count unique target genes."""
import argparse
import csv
import re
import subprocess
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path


def clump(tissue, prefix, table, root, window):
    genes = defaultdict(set)
    pvals = {}
    with open(table) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            snp, gene, p = row["variant_id"], row["phenotype_id"], float(row["pval_nominal"])
            if not 0 <= p <= 1 or not snp or not gene:
                raise ValueError(f"Invalid input in {table}")
            genes[snp].add(gene)
            pvals[snp] = min(pvals.get(snp, 1), p)

    assoc = root / f"{tissue}.assoc"
    with assoc.open("w") as f:
        print("SNP P", file=f)
        for snp, p in pvals.items():
            print(snp, p, file=f)
    subprocess.run(["plink", "--bfile", prefix, "--autosome-num", "24",
                    "--clump", str(assoc), "--clump-p1", "1", "--clump-p2", "1",
                    "--clump-kb", str(window), "--clump-r2", "0.5",
                    "--out", str(root / tissue)], check=True)
    return summarize(root / f"{tissue}.clumped", genes)


def summarize(path, genes):
    counts, seen = [], set()
    with path.open() as handle:
        header = next(handle).split()
        for line in handle:
            if not line.strip():
                continue
            row = dict(zip(header, line.split()))
            ids = {row["SNP"]}
            if row["SP2"] != "NONE":
                ids.update(re.sub(r"\(\d+\)$", "", s) for s in row["SP2"].split(","))
            if seen.intersection(ids) or not ids.issubset(genes):
                raise ValueError("Overlapping clumps or unknown variant")
            seen.update(ids)
            counts.append(len(set.union(*(genes[s] for s in ids))))
    if seen != set(genes):
        raise ValueError("Some variants were absent from clumps. Check the reference genotypes.")
    return sorted(counts)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest")
    p.add_argument("out", type=Path)
    p.add_argument("--kb", required=True, type=int)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    results = {}
    with open(args.manifest) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            t = row["tissue"]
            if t in results or not re.fullmatch("[a-z]+", t) or args.kb < 1:
                raise ValueError(f"Invalid or duplicate tissue or clumping window for {t}")
            results[t] = clump(t, row["bfile"], row["pairs"], args.out, args.kb)
    with (args.out / "coregulated.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(results)
        writer.writerows(zip_longest(*results.values(), fillvalue="NA"))


if __name__ == "__main__":
    main()
