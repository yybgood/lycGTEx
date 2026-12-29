"""TensorQTL nominal parquet, PLINK2 vcor, lead ID. Write aligned Z and LD to stdout."""
import sys
import pandas as pd

pairs, ld, lead = sys.argv[1:]
x = pd.read_parquet(pairs)
r = pd.read_csv(ld, sep=r"\s+", dtype={"ID_A": str, "ID_B": str})
assert ((r.ID_A == lead) | (r.ID_B == lead)).all()
r["variant_id"] = r.ID_B.where(r.ID_A == lead, r.ID_A)
r2 = r.set_index("variant_id").UNPHASED_R2
r2.loc[lead] = 1
assert lead in set(x.variant_id) and x.variant_id.is_unique
x["z"] = x.slope / x.slope_se
x["r2"] = x.variant_id.map(r2)
x[["variant_id", "z", "r2"]].dropna().to_csv(sys.stdout, sep="\t", index=False)
