"""Stream aligned association statistics to TORUS input. TSV columns as below."""
import csv
import math
import sys

rows = csv.DictReader(sys.stdin, delimiter="\t")
print("SNP", "gene", "beta", "t-stat", "p-value", sep="\t")
for row in rows:
    beta, se, p = map(float, (row["slope"], row["slope_se"], row["pval_nominal"]))
    if se > 0 and math.isfinite(beta) and 0 <= p <= 1:
        print(row["variant_id"], row["gene"], beta, beta / se, p, sep="\t")
