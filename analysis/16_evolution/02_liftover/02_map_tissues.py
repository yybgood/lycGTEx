#!/usr/bin/env python3
"""Map all eight tissue genotype-variant sets; align once per chromosome."""
import argparse, collections, csv, gzip, json, sqlite3, re
from pathlib import Path
import liftover_utils as u
TISSUES=['spleen','muscle','liver','brain','intestine','kidney','gill','skin']
ALIASES={'spleen':['splenic','spleen'],'intestine':['intestine','intestinal']}
ROOT='.'
PLINK='genotypes'
FIELDS=['tissue']+u.FIELDS
TARGETS={'albiflora':'Albiflora','polyactis':'Polyactis','salar':'Salar','mykiss':'Mykiss'}

def result_dir(a):
    target=getattr(a,'target','albiflora')
    return Path(a.out)/'targets'/target

def activate(a):
    global FIELDS
    target=getattr(a,'target','albiflora')
    FIELDS=['tissue']+[x.replace('albiflora_',target+'_') for x in u.FIELDS]
    return target

METRICS=['input_records_chr1_24','unique_input_positions_chr1_24','eligible_snp_records',
         'eligible_unique_snp_positions','converted_snp_records','converted_unique_snp_positions']

def write(path,fields,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(rows)

def input_rows(path):
    with u.op(path) as f:
        header=None
        for line in f:
            if line.startswith('##') or not line.strip():continue
            if line.startswith('#CHROM'):
                header=line.lstrip('#').split();continue
            if line.startswith('#'):continue
            if header is None:raise ValueError('Expected #CHROM header in PVAR/VCF: '+str(path))
            cols=line.rstrip('\n').split(None,9)
            indices=[header.index(k) for k in ['CHROM','POS','ID','REF','ALT']]
            if len(cols)<=max(indices):raise ValueError('Malformed variant row: '+str(path))
            chrom,pos,vid,ref,alt=[cols[i] for i in indices]
            yield chrom,int(pos),vid,ref.upper(),alt.upper()

def prepare(a):
    out=Path(a.out)
    if out.exists():raise ValueError('Output exists; choose another output directory: '+str(out))
    manifest=Path(a.manifest) if a.manifest else Path(a.project)/'tissues.tsv'
    sources={}
    if manifest.exists():
        with manifest.open(encoding='utf-8-sig') as f:
            rr=csv.DictReader(f,delimiter='\t')
            if not {'tissue','pvar'}<=set(rr.fieldnames or []):raise ValueError('Manifest must contain tissue and pvar columns')
            for r in rr:
                t={'splenic':'spleen','intestinal':'intestine'}.get(r['tissue'],r['tissue'])
                if t not in TISSUES:raise ValueError('Unknown tissue: '+t)
                path=str(Path(r['pvar']).resolve())
                if t in sources and sources[t]!=path:raise ValueError('Different genotype inputs for '+t+'; specify a single input per tissue')
                sources[t]=path
    elif a.manifest:raise FileNotFoundError(manifest)
    else:
        for t in TISSUES:
            candidates=[Path(a.plink_root)/x/(x+'.sampleid.filtered.p2.pvar'+ext)
                        for x in ALIASES.get(t,[t]) for ext in ('','.gz')]
            found=[x.resolve() for x in candidates if x.is_file()]
            if len(found)!=1:raise ValueError('Expected exactly one PVAR for '+t+': '+str(found))
            sources[t]=str(found[0])
    if set(sources)!=set(TISSUES):raise ValueError('Need all eight tissues, got '+str(sorted(sources)))
    for x in sources.values():
        if not Path(x).is_file():raise FileNotFoundError(x)
    out.mkdir(parents=True)
    db=sqlite3.connect(out/'union_positions.sqlite')
    db.execute('CREATE TABLE positions(chrom INTEGER,pos INTEGER,PRIMARY KEY(chrom,pos)) WITHOUT ROWID')
    reports=[]
    for t in TISSUES:
        folder=out/'input'/t;folder.mkdir(parents=True)
        handles={c:gzip.open(folder/f'chr{c}.tsv.gz','wt',newline='') for c in range(1,25)}
        writers={c:csv.writer(h,delimiter='\t',lineterminator='\n') for c,h in handles.items()}
        for w in writers.values():w.writerow(['CHROM','POS','ID','REF','ALT','record_type'])
        count=collections.Counter();pending=[]
        try:
            for chrom,pos,vid,ref,alt in input_rows(sources[t]):
                count['all_source_records']+=1
                m=re.fullmatch(r'(?:chr|Chr|Corrected_scaffold_)?([1-9]|1[0-9]|2[0-4])',chrom)
                if not m:count['outside_chr1_24']+=1;continue
                c=int(m[1])
                if pos<1:raise ValueError('Nonpositive variant position')
                typ=u.snp_type(ref,alt.split(','))
                writers[c].writerow(['chr'+str(c),pos,vid,ref,alt,typ]);count['chr1_24_records']+=1
                if typ!='other':pending.append((c,pos));count['eligible_snp_records']+=1
                if len(pending)>=20000:
                    db.executemany('INSERT OR IGNORE INTO positions VALUES(?,?)',pending);db.commit();pending=[]
            if pending:db.executemany('INSERT OR IGNORE INTO positions VALUES(?,?)',pending);db.commit()
        finally:
            for h in handles.values():h.close()
        reports.append({'tissue':t,'input_file':sources[t],**count})
        print('Prepared',t,dict(count),flush=True)
    total=db.execute('SELECT COUNT(*) FROM positions').fetchone()[0];db.close()
    write(out/'inputs.used.tsv',['tissue','pvar'],[{'tissue':t,'pvar':sources[t]} for t in TISSUES])
    (out/'preparation_qc.json').write_text(json.dumps({'tissues':reports,'union_snp_coordinates':total},indent=2)+'\n')
    (out/'prepare.complete').touch()
    print('Prepared eight tissue sets; union SNP coordinates:',total)

def map_chrom(a):
    target=activate(a); cache=Path(a.out);out=result_dir(a);c=a.chrom
    out.mkdir(parents=True,exist_ok=True)
    if not (cache/'prepare.complete').exists():raise ValueError('Run prepare first')
    marker=out/f'chr{c}.complete'
    if marker.exists():raise ValueError('Chromosome already completed: '+str(c))
    # Only concurrent reads from the union index. Each array task has separate outputs.
    db=sqlite3.connect((cache/'union_positions.sqlite').resolve().as_uri()+'?mode=ro',uri=True)
    positions=[r[0] for r in db.execute('SELECT pos FROM positions WHERE chrom=? ORDER BY pos',(c,))];db.close()
    ref=u.reference(Path(a.project)/'crocea_chr'/f'chr{c}.fa',c)
    maf_dir=Path(a.maf_dir) if getattr(a,'maf_dir',None) else Path(a.project)/'reciprocal'/target
    maf=maf_dir/f'chr{c}.one.maf'
    hits,details=u.maf_hits(maf,c,positions,target_prefix=TARGETS[target]+'.')
    for t in TISSUES:
        dest=out/'by_chromosome'/t/f'chr{c}.all.tsv.gz';dest.parent.mkdir(parents=True,exist_ok=True)
        status=collections.Counter();allpos=set();snp=set();converted=set();eligible=0
        with gzip.open(cache/'input'/t/f'chr{c}.tsv.gz','rt') as f,gzip.open(str(dest)+'.partial','wt',newline='') as g:
            rr=csv.DictReader(f,delimiter='\t');w=csv.writer(g,delimiter='\t',lineterminator='\n');w.writerow(FIELDS)
            for r in rr:
                p=int(r['POS']);allpos.add(p)
                if r['record_type']=='other':s='not_snp'
                else:
                    snp.add(p);eligible+=1;s=u.mapping_status(p,r['REF'],ref,hits,details)
                status[s]+=1;tail=['','','','']
                if s=='converted':
                    rb,ob,tc,tp,strand,base=details[p];tail=[tc,tp,strand,base];converted.add(p)
                w.writerow([t,r['CHROM'],p,r['ID'],r['REF'],r['ALT'],r['record_type'],s,*tail])
        Path(str(dest)+'.partial').replace(dest)
        report={'target_species':target,'maf_file':str(maf.resolve()),'tissue':t,'chromosome':'chr'+str(c),'input_records_chr1_24':sum(status.values()),
                'unique_input_positions_chr1_24':len(allpos),'eligible_snp_records':eligible,
                'eligible_unique_snp_positions':len(snp),'converted_snp_records':status['converted'],
                'converted_unique_snp_positions':len(converted),'status_counts':dict(status)}
        dest.with_suffix('').with_suffix('.qc.json').write_text(json.dumps(report,indent=2)+'\n')
    marker.touch();print('Mapped chromosome',c,'to',target,'for all eight tissues',flush=True)

def rates(r):
    r=dict(r)
    pct=lambda n,d:100*n/d if d else None
    r['unique_snp_conversion_percent']=pct(r['converted_unique_snp_positions'],r['eligible_unique_snp_positions'])
    r['snp_record_conversion_percent']=pct(r['converted_snp_records'],r['eligible_snp_records'])
    r['all_record_conversion_percent']=pct(r['converted_snp_records'],r['input_records_chr1_24'])
    return r

def summarize(a):
    target=activate(a);out=result_dir(a)
    if (out/'summary.complete').exists():raise ValueError('Summary already completed')
    for c in range(1,25):
        if not (out/f'chr{c}.complete').exists():raise ValueError('Chromosome not completed: '+str(c))
    totals=[];chroms=[]
    for t in TISSUES:
        folder=out/'tables'/t;folder.mkdir(parents=True,exist_ok=True)
        allfile=folder/f'crocea_to_{target}.all.tsv.gz';goodfile=folder/f'crocea_to_{target}.converted.tsv.gz'
        local=[];counts=collections.Counter()
        with gzip.open(str(allfile)+'.partial','wt',newline='') as f,gzip.open(str(goodfile)+'.partial','wt',newline='') as g:
            w=csv.DictWriter(f,FIELDS,delimiter='\t',lineterminator='\n');w.writeheader()
            gw=csv.DictWriter(g,FIELDS,delimiter='\t',lineterminator='\n');gw.writeheader()
            for c in range(1,25):
                source=out/'by_chromosome'/t/f'chr{c}.all.tsv.gz'
                report=json.loads(source.with_suffix('').with_suffix('.qc.json').read_text())
                if report.get('target_species','albiflora')!=target or report['tissue']!=t or report['chromosome']!='chr'+str(c):raise ValueError('QC identity mismatch')
                actual=collections.Counter()
                with gzip.open(source,'rt') as h:
                    rr=csv.DictReader(h,delimiter='\t')
                    if rr.fieldnames!=FIELDS:raise ValueError('Wrong table header')
                    for row in rr:
                        if row['tissue']!=t or row['crocea_CHROM']!='chr'+str(c):raise ValueError('Row identity mismatch')
                        w.writerow(row);actual[row['mapping_status']]+=1
                        if row['mapping_status']=='converted':gw.writerow(row)
                if dict(actual)!=report['status_counts']:raise ValueError('QC count mismatch')
                local.append(report);chroms.append(rates(report));counts.update(actual)
        total=rates({'tissue':t,'chromosome':'chr1_24',**{k:sum(r[k] for r in local) for k in METRICS}})
        totals.append(total)
        (folder/'conversion_summary.json').write_text(json.dumps({**total,'target_species':target,'status_counts':dict(counts)},indent=2)+'\n')
        for file in (allfile,goodfile):Path(str(file)+'.partial').replace(file)
    columns=['tissue','chromosome',*METRICS,'unique_snp_conversion_percent','snp_record_conversion_percent','all_record_conversion_percent']
    write(out/'all_tissues_conversion_rates.tsv',columns,totals)
    write(out/'by_chromosome_conversion_rates.tsv',columns,chroms)
    (out/'summary.complete').touch();print(json.dumps(totals,indent=2))

def combine(a):
    rows=[]
    for target in a.targets:
        folder=result_dir(argparse.Namespace(out=a.out,target=target))
        if not (folder/'summary.complete').is_file():raise ValueError('Summary incomplete: '+target)
        with (folder/'all_tissues_conversion_rates.tsv').open(encoding='utf-8-sig') as f:
            rr=list(csv.DictReader(f,delimiter='\t'))
        if len(rr)!=len(TISSUES) or {r['tissue'] for r in rr}!=set(TISSUES):raise ValueError('Expected eight tissue rows for '+target)
        rows.extend({'target_species':target,**r} for r in rr)
    dest=Path(a.out)/'all_targets_tissue_conversion_rates.tsv'
    if dest.exists():raise ValueError('Output exists: '+str(dest))
    write(dest,list(rows[0]),rows)
    print('Saved',len(rows),'target/tissue rows:',dest)

def main():
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest='mode',required=True)
    for mode in ('prepare','map','summarize','combine'):
        x=s.add_parser(mode);x.add_argument('--out',default=ROOT+'/mapped')
        x.add_argument('--project',default=ROOT)
        if mode=='prepare':x.add_argument('--plink-root',default=PLINK);x.add_argument('--manifest')
        if mode in ('map','summarize'):x.add_argument('--target',choices=TARGETS,default='albiflora')
        if mode=='combine':x.add_argument('--targets',nargs='+',choices=TARGETS,default=list(TARGETS))
        if mode=='map':
            x.add_argument('--chrom',type=int,required=True,choices=range(1,25))
            x.add_argument('--maf-dir',help='Optional existing filtered MAF directory, normalized species prefix required')
    a=p.parse_args();{'prepare':prepare,'map':map_chrom,'summarize':summarize,'combine':combine}[a.mode](a)
if __name__=='__main__':main()
