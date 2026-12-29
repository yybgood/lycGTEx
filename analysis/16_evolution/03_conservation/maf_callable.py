#!/usr/bin/env python3
"""Stream sorted, positive-reference single-copy MAF into callable BED.
Coverage mask is not proof of orthology. Input must already pass alignment review.
"""
import argparse,gzip
def blocks(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt') as f:
        block=[]
        for line in f:
            if line.startswith('a ') or line.strip()=='a':
                if block:yield block
                block=[]
            elif line.startswith('s '):block.append(line.split())
        if block:yield block
def callable_runs(path,reference,others,minimum):
    last_chrom=None;last_end=-1;closed=set();run=None
    for block in blocks(path):
        data={}
        for f in block:
            sp=f[1].split('.',1)[0]
            if sp not in others and sp!=reference:continue
            if sp in data:raise ValueError('Multiple rows for species; export/review single-copy MAF')
            data[sp]=f
        if reference not in data:raise ValueError('Reference missing')
        r=data[reference];chrom=r[1].split('.',1)[1];start=int(r[2]);end=start+int(r[3])
        if r[4]!='+':raise ValueError('Reference must be positive strand')
        if chrom!=last_chrom:
            if chrom in closed:raise ValueError('MAF is not chromosome grouped')
            if last_chrom is not None:closed.add(last_chrom)
            last_end=-1
        if start<last_end:raise ValueError('Overlapping/unsorted reference blocks')
        if sum(c!='-' for c in r[6])!=int(r[3]):raise ValueError('Invalid MAF reference size')
        if any(len(x[6])!=len(r[6]) for x in data.values()):raise ValueError('Unequal alignment rows')
        pos=start
        for i,c in enumerate(r[6]):
            if c=='-':continue
            good=c.upper() in 'ACGT' and sum(data[s][6][i].upper() in 'ACGT' for s in others if s in data)>=minimum
            if good:
                if run and run[0]==chrom and run[2]==pos:run[2]=pos+1
                else:
                    if run:yield tuple(run)
                    run=[chrom,pos,pos+1]
            elif run:
                yield tuple(run);run=None
            pos+=1
        last_chrom=chrom;last_end=end
    if run:yield tuple(run)
def main():
    p=argparse.ArgumentParser();p.add_argument('--maf',required=True);p.add_argument('--ref',default='Lcrocea');p.add_argument('--others',required=True,help='comma-separated species IDs');p.add_argument('--min-other',type=int,required=True);p.add_argument('--out',required=True);a=p.parse_args()
    others=set(a.others.split(','))
    if a.ref in others or not 1<=a.min_other<=len(others):raise ValueError('Invalid species/minimum')
    with open(a.out,'w') as f:
        for c,s,e in callable_runs(a.maf,a.ref,others,a.min_other):f.write(f'{c}\t{s}\t{e}\n')
if __name__=='__main__':main()
