"""Export SnpEff ANN terms for TORUS and Fig. 1h from a sorted VCF."""
import argparse
import gzip
from collections import Counter
from pathlib import Path


def effects(lines, table):
    counts = Counter()
    prev = None
    terms = set()
    for line in lines:
        if line.startswith("#"):
            continue
        chrom, pos, _, ref, alt, _, _, info = line.rstrip().split("\t")[:8]
        key = chrom, int(pos)
        if prev == key:
            raise ValueError(f"Repeated position {key}. Use unique sites for TORUS.")
        if prev and prev[0] == chrom and prev[1] > key[1]:
            raise ValueError("Sort variants by chromosome and position first.")
        prev = key
        terms.clear()
        ann = next((s[4:] for s in info.split(";") if s.startswith("ANN=")), "")
        if not ann or ann == ".":
            raise ValueError(f"Missing ANN at {key}")
        for record in ann.split(","):
            fields = record.split("|")
            if len(fields) < 2 or not fields[1]:
                raise ValueError(f"Invalid ANN at {key}")
            for term in fields[1].split("&"):
                counts[term] += 1
                terms.add(term)
        print(chrom, pos, ref, alt, "&".join(sorted(terms)), sep="\t", file=table)
    if not counts:
        raise ValueError("No annotated variants")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    read = gzip.open if args.vcf.endswith(".gz") else open
    with read(args.vcf, "rt") as vcf, (args.out / "lyc.snpeff.INFO.txt").open("w") as table:
        counts = effects(vcf, table)
    total = sum(counts.values())
    with (args.out / "sneff_count.txt").open("w") as out:
        print("Type", "Count", "Percent", sep="\t", file=out)
        for term, n in sorted(counts.items()):
            print(term, n, f"{n / total:.2%}", sep="\t", file=out)


if __name__ == "__main__":
    main()
