"""Merge DaPars2 chromosome outputs with unique feature IDs and aligned samples."""
import sys
import pandas as pd

tables = []
for path in sys.argv[1:]:
    d = pd.read_table(path, index_col=0).filter(regex="_PDUI$")
    d.columns = d.columns.str.replace(r"(?:\.wig)?_PDUI$", "", regex=True)
    if d.shape[1] == 0 or not d.columns.is_unique:
        raise ValueError(path)
    if tables and set(d.columns) != set(tables[0].columns):
        raise ValueError("Different samples across chromosomes")
    tables.append(d)
pd.concat(tables, verify_integrity=True).to_csv(sys.stdout, sep="\t", na_rep="NA")
