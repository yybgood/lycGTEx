#!/usr/bin/env python3
"""Merge 24 query-chromosome MAFs for genome-wide reciprocal filtering."""
import gzip,sys
from pathlib import Path
p=Path(sys.argv[1])
files=[p/f'chr{i}.maf.gz' for i in range(1,25)]
for f in files:
 if not f.is_file():sys.exit('Missing input: '+str(f))
for i,path in enumerate(files):
 with gzip.open(path,'rt') as f:
  for line in f:
   # Retain scoring/header information once, not 24 repeated headers.
   if i and line.startswith('#'):continue
   sys.stdout.write(line)
 sys.stdout.write('\n')
