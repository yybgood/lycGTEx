"""Project BED3 intervals across ungapped runs of pairwise MAF alignments."""
import argparse
import re
from bisect import bisect_right
from collections import defaultdict


def read_bed(path):
    raw = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, a, b, *_ = line.split()
            if not 0 <= int(a) < int(b):
                raise ValueError("Invalid BED interval")
            raw[chrom].append((int(a), int(b)))
    merged = {}
    for chrom, pairs in raw.items():
        starts, ends = [], []
        for a, b in sorted(pairs):
            if ends and a <= ends[-1]:
                ends[-1] = max(ends[-1], b)
            else:
                starts.append(a)
                ends.append(b)
        merged[chrom] = starts, ends
    return merged


def blocks(path):
    pair = {}
    with open(path) as f:
        for line in f:
            if line.startswith("a "):
                pair = {}
            if not line.startswith("s "):
                continue
            _, name, start, size, strand, total, seq = line.split()
            species, chrom = name.split(".", 1)
            if len(seq.replace("-", "")) != int(size):
                raise ValueError(f"Unexpected MAF sequence size for {name}")
            pair[species] = (chrom, int(start), strand, int(total), seq)
            if "lyc" in pair and "src" in pair:
                yield pair["lyc"], pair["src"]
                pair = {}


def project(target, source, peaks):
    tc, t, ts, _, tx = target
    sc, s, ss, n, sx = source
    if ts != "+" or ss not in "+-" or len(tx) != len(sx):
        raise ValueError("Expected forward croaker target and equal alignment lengths")
    if sc not in peaks:
        return
    starts, ends = peaks[sc]
    gaps = (m for m in re.finditer(r"-+", tx))
    # Split both sequences at every gap. Project each remaining run independently.
    boundaries = {0, len(tx)}
    for match in list(gaps) + list(re.finditer(r"-+", sx)):
        boundaries.update(match.span())
    coords = sorted(boundaries)
    for left, right in zip(coords, coords[1:]):
        width = right - left
        if tx[left] != "-" and sx[left] != "-":
            a = s if ss == "+" else n - s - width
            b = a + width
            i = bisect_right(ends, a)
            while i < len(starts) and starts[i] < b:
                lo, hi = max(a, starts[i]), min(b, ends[i])
                offset = lo - a if ss == "+" else b - hi
                yield tc, t + offset, t + offset + hi - lo
                i += 1
        if tx[left] != "-":
            t += width
        if sx[left] != "-":
            s += width


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("maf")
    p.add_argument("bed")
    args = p.parse_args()
    peaks = read_bed(args.bed)
    for target, source in blocks(args.maf):
        for span in project(target, source, peaks):
            print(*span, sep="\t")


if __name__ == "__main__":
    main()
