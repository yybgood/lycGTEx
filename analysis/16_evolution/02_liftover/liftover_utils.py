#!/usr/bin/env python3
"""VCF SNV coordinates -> Albiflora via existing reciprocal MAF; no ancestral calls."""
import argparse, bisect, collections, csv, gzip, json, re
from pathlib import Path

FIELDS = ['crocea_CHROM','crocea_POS','crocea_ID','crocea_REF','crocea_ALT',
          'record_type','mapping_status','albiflora_CHROM','albiflora_POS',
          'relative_strand','albiflora_base_forward']
COMP = str.maketrans('ACGT','TGCA')

def op(path):
    return gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)

def snp_type(ref, alts):
    if len(ref)==1 and ref in 'ACGT' and alts and all(len(x)==1 and x in 'ACGT' and x!=ref for x in alts):
        return 'biallelic_snp' if len(alts)==1 else 'multiallelic_snp'
    return 'other'

def reference(path, chrom):
    labels=[];parts=[]
    with op(path) as f:
        for line in f:
            if line.startswith('>'): labels.append(line[1:].split()[0])
            else: parts.append(line.strip())
    if labels != ['Corrected_scaffold_'+str(chrom)]:
        raise ValueError('Wrong focal chromosome FASTA: '+str(labels))
    return ''.join(parts).upper()

def maf_hits(path, chrom, positions, target_prefix='Albiflora.'):
    hits=collections.Counter(); details={}
    expected='Crocea.Corrected_scaffold_'+str(chrom)
    def block(lines):
        ss=[x.split() for x in lines if x.startswith('s ')]
        if not ss:return
        if len(ss)!=2:raise ValueError('Expected pairwise MAF')
        focal=[r for r in ss if r[1]==expected]
        if len(focal)!=1:raise ValueError('Wrong Crocea sequence in MAF')
        r=focal[0];o=next(x for x in ss if x is not r)
        if r[4]!='+' or not o[1].startswith(target_prefix) or o[4] not in '+-':
            raise ValueError('Unexpected MAF species prefix or strand')
        if len(r[6])!=len(o[6]):raise ValueError('Unequal aligned row lengths')
        if sum(x!='-' for x in r[6])!=int(r[3]) or sum(x!='-' for x in o[6])!=int(o[3]):
            raise ValueError('MAF size field inconsistent with alignment')
        lo=int(r[2])+1; hi=int(r[2])+int(r[3])
        left=bisect.bisect_left(positions,lo);right=bisect.bisect_right(positions,hi)
        if left==right:return
        wanted=set(positions[left:right]);rp=int(r[2]);qp=int(o[2])
        for rb,ob in zip(r[6].upper(),o[6].upper()):
            if rb!='-':rp+=1
            if ob!='-':qp+=1
            if rb=='-' or rp not in wanted:continue
            hits[rp]+=1
            target_pos=qp if o[4]=='+' else int(o[5])-qp+1
            target_base=ob.translate(COMP) if o[4]=='-' else ob
            details[rp]=(rb,ob,o[1][len(target_prefix):],target_pos,o[4],target_base)
    with op(path) as f:
        lines=[]
        for line in f:
            if line.startswith('a '):block(lines);lines=[line]
            elif not line.strip():block(lines);lines=[]
            elif not line.startswith('#'):lines.append(line)
        block(lines)
    return hits,details

def mapping_status(pos, ref, refseq, hits, details):
    if pos<1 or pos>len(refseq) or refseq[pos-1]!=ref:return 'vcf_ref_mismatch'
    if not hits[pos]:return 'no_alignment'
    if hits[pos]>1:return 'multiple_alignment'
    rb,ob,*_=details[pos]
    if rb!=ref:return 'maf_ref_mismatch'
    if ob=='-':return 'target_gap'
    if ob not in 'ACGT':return 'target_unknown_base'
    return 'converted'
