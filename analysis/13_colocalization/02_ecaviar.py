"""Aligned locus, signed GWAS LD, signed cis LD, lead position, maximum causes, prefix."""
import subprocess
import sys
import numpy as np
import pandas as pd

table, ld1, ld2, pos, causes, prefix = sys.argv[1:]
d = pd.read_table(table, dtype={"snp": str}).set_index("snp")
d = d.loc[((d.pos - int(pos)).abs() <= 1_000_000) & (d.r2 > 0.5)]
assert d.index.is_unique and len(d) >= int(causes) >= 1
cmd = ["eCAVIAR", "-o", prefix, "-c", causes]
for i, path in enumerate((ld1, ld2), 1):
    r = pd.read_table(path, index_col=0)
    r.index = r.index.astype(str)
    r = r.loc[d.index, d.index].to_numpy()
    z = d[f"beta{i}"] / d[f"se{i}"]
    assert np.isfinite(z).all() and np.isfinite(r).all()
    assert np.allclose(r, r.T) and np.allclose(r.diagonal(), 1)
    name = f"{prefix}.{i}"
    np.savetxt(name + ".ld", r, fmt="%.10g")
    z.to_csv(name + ".z", sep="\t", header=False)
    cmd.extend(["-l", name + ".ld", "-z", name + ".z"])
subprocess.run(cmd, check=True)
