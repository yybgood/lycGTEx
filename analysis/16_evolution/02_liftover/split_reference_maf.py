#!/usr/bin/env python3
"""Normalize Crocea-first pairwise MAF to reference + strand and split by chromosome."""
import argparse,json,re,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--species',required=True);a=p.parse_args()
dest=Path(a.out);dest.mkdir(parents=True,exist_ok=True)
out={};blocks={i:0 for i in range(1,25)}
for i in range(1,25):
 out[i]=(dest/f'chr{i}.one.maf.partial').open('w')
 out[i].write('##maf version=1 scoring=last\n\n')
comp=str.maketrans('ACGTRYMKBDHVNacgtrymkbdhvn','TGCAYRKMVHDBNtgcayrkmvhdbn')
def flush(lines):
 if not lines:return
 header=next((x for x in lines if x.startswith('a ')),None)
 rows=[x.split() for x in lines if x.startswith('s ')]
 if not header:return
 if len(rows)!=2:raise ValueError('Expected exactly two sequences per block')
 ref,other=rows
 m=re.fullmatch(r'Corrected_scaffold_([1-9]|1[0-9]|2[0-4])',ref[1])
 if not m:raise ValueError('Crocea must be first after final maf-swap; observed '+ref[1])
 if len(ref[6])!=len(other[6]):raise ValueError('Alignment length mismatch')
 for row in rows:
  if sum(c!='-' for c in row[6])!=int(row[3]):raise ValueError('MAF ungapped-size mismatch')
 if ref[4]=='-':
  for row in rows:
   row[2]=str(int(row[5])-int(row[2])-int(row[3]))
   row[4]='+' if row[4]=='-' else '-'
   row[6]=row[6].translate(comp)[::-1]
 if ref[4]!='+':raise ValueError('Invalid reference strand')
 i=int(m[1]);ref[1]='Crocea.'+ref[1];other[1]=a.species+'.'+other[1]
 out[i].write(header+'\n'+'\n'.join(' '.join(r) for r in rows)+'\n\n');blocks[i]+=1
try:
 block=[]
 for line in sys.stdin:
  line=line.rstrip('\n')
  if line.startswith('a '):flush(block);block=[line]
  elif not line:flush(block);block=[]
  elif not line.startswith('#'):block.append(line)
 flush(block)
 for f in out.values():f.close()
 for i in range(1,25):(dest/f'chr{i}.one.maf.partial').replace(dest/f'chr{i}.one.maf')
 (dest/'alignment_blocks.json').write_text(json.dumps(blocks,indent=2)+'\n')
finally:
 for f in out.values():
  if not f.closed:f.close()
