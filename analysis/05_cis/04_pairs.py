"""Filter one chromosome of nominal pairs using tissue-wide permutation thresholds."""
import sys
import pandas as pd
import pyarrow.parquet as pq

marked, pairs, output, *groups = sys.argv[1:]
x = pd.read_table(marked)
x = x.loc[x.significant]
if groups:
    mapping = pd.read_table(groups[0], header=None, names=["phenotype_id", "group_id"])
    x = mapping.merge(x[["group_id", "pval_nominal_threshold"]], validate="m:1")
threshold = x.set_index("phenotype_id").pval_nominal_threshold
with open(output, "w") as f:
    for batch in pq.ParquetFile(pairs).iter_batches():
        d = batch.to_pandas()
        d.loc[d.pval_nominal <= d.phenotype_id.map(threshold)].to_csv(
            f, sep="\t", index=False, header=f.tell() == 0)
