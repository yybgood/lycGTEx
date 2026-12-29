"""Compare significant and other tested sites in real and length-matched regions."""
import argparse
import csv
import random
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path


def rows(path):
    with path.open() as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                yield line.split()


def merge(intervals):
    result = []
    for a, b in sorted(intervals):
        if result and a <= result[-1][1]:
            result[-1] = result[-1][0], max(b, result[-1][1])
        else:
            result.append((a, b))
    return result


def count(sites, regions):
    return sum(bisect_left(sites[c], b) - bisect_left(sites[c], a)
               for c, intervals in regions.items() for a, b in merge(intervals))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("sizes", "regions", "sites", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("annotation")
    p.add_argument("tissue")
    p.add_argument("--seed", type=int, default=123)
    args = p.parse_args()
    rng = random.Random(args.seed)
    sizes = {c: int(n) for c, n, *_ in rows(args.sizes)}
    sites = [defaultdict(list), defaultdict(list)]
    for c, pos, label in rows(args.sites):
        if label not in ("0", "1") or not 1 <= int(pos) <= sizes[c]:
            raise ValueError(f"Invalid tested site {c}:{pos} {label}")
        sites[int(label)][c].append(int(pos) - 1)
    for c in sizes:
        for group in sites:
            group[c].sort()
            if len(group[c]) != len(set(group[c])):
                raise ValueError(f"Duplicate sites on {c}")
        if set(sites[0][c]).intersection(sites[1][c]):
            raise ValueError(f"Conflicting site labels on {c}")

    real = defaultdict(list)
    lengths = []
    for c, a, b, *_ in rows(args.regions):
        a, b = int(a), int(b)
        if not 0 <= a < b <= sizes[c]:
            raise ValueError(f"Out-of-bounds region {c}:{a}-{b}")
        real[c].append((a, b))
        lengths.append(b - a)
    starts, ends = {}, {}
    for c in sizes:
        spans = merge(real[c])
        starts[c] = [a for a, _ in spans]
        ends[c] = [b for _, b in spans]

    def background():
        regions = defaultdict(list)
        for width in lengths:
            eligible = [c for c in sizes if sizes[c] >= width]
            for _ in range(100):
                c = rng.choice(eligible)
                a = rng.randint(0, sizes[c] - width)
                i = bisect_right(ends[c], a)
                if i == len(ends[c]) or starts[c][i] >= a + width:
                    regions[c].append((a, a + width))
                    break
            else:
                raise RuntimeError(f"No background for length {width} after 100 draws")
        return regions

    result = []
    for i in range(101):
        regions = real if i == 0 else background()
        other, significant = (count(s, regions) for s in sites)
        if not (significant and other):
            raise ValueError(f"Undefined odds at draw {i}. Check inputs and interval coverage.")
        ratio = significant / other
        if i == 0:
            observed = ratio
        result.append((args.tissue, args.annotation, i, significant, other, ratio, observed / ratio))
    args.out.mkdir(parents=True, exist_ok=True)
    file = args.out / f"{args.annotation}.{args.tissue}.txt"
    with file.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("V1 V2 V3 V4 V5 ra od".split())
        writer.writerows(result)


if __name__ == "__main__":
    main()
