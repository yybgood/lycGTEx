import csv
import math
from pathlib import Path
import statistics
import sys

import numpy as np

source_dir, out_dir = map(Path, sys.argv[1:])
out_dir.mkdir(parents=True, exist_ok=True)
stem = "LYC.lead_neglog10p.correlation_bars.liver_muscle"
tissues = ("liver", "muscle")
species = {
    "polyactis": ("Larimichthys polyactis", "Sciaenidae"),
    "YD": ("Nibea albiflora", "Sciaenidae"),
    "OM": ("Oncorhynchus mykiss", "Salmonidae"),
    "SAAL": ("Salmo salar", "Salmonidae"),
}
replicates = 10_000
base_seed = 20261209

def bootstrap_sd(x, y, seed):
    rng = np.random.default_rng(seed)
    resampled_r = np.empty(replicates)
    batch_size = 100
    for start in range(0, replicates, batch_size):
        stop = min(start + batch_size, replicates)
        selected = rng.integers(0, len(x), size=(stop - start, len(x)), dtype=np.int32)
        x_batch, y_batch = x[selected], y[selected]
        x_batch -= x_batch.mean(axis=1, keepdims=True)
        y_batch -= y_batch.mean(axis=1, keepdims=True)
        covariance = np.einsum("ij,ij->i", x_batch, y_batch)
        x_squares = np.einsum("ij,ij->i", x_batch, x_batch)
        y_squares = np.einsum("ij,ij->i", y_batch, y_batch)
        resampled_r[start:stop] = covariance / np.sqrt(x_squares * y_squares)
        if start == 0:
            check = [statistics.correlation(x[i], y[i]) for i in selected[:4]]
            np.testing.assert_allclose(resampled_r[:4], check, rtol=1e-12, atol=1e-12)
    assert np.isfinite(resampled_r).all()
    return float(resampled_r.std(ddof=1))

results = []
for species_idx, (code, (name, family)) in enumerate(species.items()):
    data = source_dir / f"LYC_{code}.all_one_to_one.lead_neglog10p.tsv"
    with data.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for tissue_idx, tissue in enumerate(tissues):
        lyc_key = f"LYC_{tissue}_logp"
        target_key = f"{code}_{tissue}_logp"
        pairs = np.array([(float(row[lyc_key]), float(row[target_key])) for row in rows
                          if row[lyc_key] != "NA" and row[target_key] != "NA"], dtype=float)
        assert np.isfinite(pairs).all()
        x, y = pairs.T
        r = float(np.corrcoef(x, y)[0, 1])
        assert math.isclose(r, statistics.correlation(x, y), rel_tol=1e-12, abs_tol=1e-12)
        seed = base_seed + tissue_idx * len(species) + species_idx
        sd = bootstrap_sd(x, y, seed)
        assert math.isfinite(sd) and sd > 0
        results.append({
            "tissue": tissue, "species_code": code, "species": name, "family": family,
            "n_pairs": len(pairs), "pearson_r": r, "bootstrap_sd": sd,
            "r_minus_sd": r - sd, "r_plus_sd": r + sd,
            "bootstrap_replicates": replicates, "bootstrap_seed": seed,
        })
        print(f"{tissue:6s} {code:10s} n={len(pairs):5d} r={r:.8f} SD={sd:.8f}", flush=True)

results.sort(key=lambda row: (tissues.index(row["tissue"]), list(species).index(row["species_code"])))
with (out_dir / f"{stem}.summary.tsv").open("w", newline="", encoding="utf-8") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(results[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
