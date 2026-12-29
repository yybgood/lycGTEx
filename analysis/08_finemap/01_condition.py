"""One target feature and lead. Condition on dosages of all other independent leads."""
import sys
import pandas as pd

bed, dosage, target, lead, prefix = sys.argv[1:]
x = pd.read_table(bed, dtype=str)
x = x.loc[x.iloc[:, 3] == target]
assert len(x) == 1
x.to_csv(prefix + ".bed.gz", sep="\t", index=False)
d = pd.read_table(dosage, index_col=0)
d.index = d.index.astype(str)
assert lead in d.index and d.index.is_unique
cov = d.drop(lead).loc[:, x.columns[4:]]
assert cov.notna().all().all()
if len(cov):
    cov.to_csv(prefix + ".cov.tsv", sep="\t")
