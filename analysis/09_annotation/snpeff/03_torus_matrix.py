"""Generate one TORUS binary annotation matrix per SnpEff consequence."""
import argparse
import gzip
from contextlib import ExitStack
from pathlib import Path


def records(path):
    with path.open() as f:
        for line in f:
            chrom, pos, _, _, ann = line.rstrip().split("\t")
            yield f"{chrom}_{pos}", set(ann.split("&"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("info", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    terms = set()
    for _, effects in records(args.info):
        terms.update(effects)
    if not terms:
        raise ValueError("Empty annotation table")
    args.out.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        mapping = stack.enter_context((args.out / "mapping.txt").open("w"))
        files = {}
        for i, term in enumerate(sorted(terms), 1):
            print(i, term, sep="\t", file=mapping)
            f = stack.enter_context(gzip.open(args.out / f"{i}.txt.gz", "wt"))
            f.write("SNP\tbinding_d\n")
            files[term] = f
        for snp, effects in records(args.info):
            for term, f in files.items():
                f.write(f"{snp}\t{int(term in effects)}\n")


if __name__ == "__main__":
    main()
