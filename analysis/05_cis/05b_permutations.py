"""Generate shuffled interaction tests and collect the best P for each gene."""
import subprocess
import sys
from pathlib import Path
import pandas as pd
import numpy as np

pfile, bed, cov, sex, groups, n, folder = sys.argv[1:]
out = Path(folder)
out.mkdir()
x = pd.read_table(bed, dtype=str)
mapping = pd.read_table(groups, header=None, dtype=str, index_col=0)[1]
assert mapping.index.is_unique and x.iloc[:, 3].isin(mapping.index).all()
rng = np.random.default_rng(1)
script = Path(__file__).with_name("05_interaction.sh")
for i in range(int(n) + 1):
    cols = np.arange(x.shape[1])
    if i:
        rng.shuffle(cols[4:])
    # The same sample permutation applies to every feature.
    p = out / f"rep{i}"
    temp = out / "phenotypes.bed.gz"
    x.iloc[:, cols].to_csv(temp, sep="\t", index=False, header=x.columns.tolist())
    subprocess.run(["bash", script, pfile, temp, p, cov, sex], check=True)
    z = pd.read_table(f"{p}.cis_qtl_top_assoc.txt.gz", dtype={"phenotype_id": str})
    z["gene"] = z.phenotype_id.map(mapping)
    if z.gene.isna().any():
        raise ValueError("Unmapped interaction phenotype")
    best = z.groupby("gene").pval_gi.min().rename("p").reset_index()
    best["replicate"] = i
    best.to_csv(out / "best.tsv", mode="a", sep="\t", index=False, header=i == 0)
