#!/usr/bin/env python3
"""Thirteen-fish input snapshots, shared alignment, rooted dating and export."""
import os
import argparse,csv,hashlib,json,re,shutil
from pathlib import Path
import tree_utils as u

PROJECT=Path.cwd()
SPECIES=u.SPECIES
DATING_PROFILES = ('main', 'root_wide', 'root_only', 'nibea_check', 'sciaenidae_check', 'rate_half', 'rate_double')
DATING_REPORTS = ('dated_tree_Mya.nwk', 'node_ages_Mya.tsv', 'chain_diagnostics.tsv', 'diagnostics.json', 'node_mapping.json')
CODE=dict(zip((a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
SALMONID_GENE_PREFIXES = {'Oncorhynchus_mykiss': 'ENSOMYG', 'Salmo_salar': 'ENSSSAG'}

def add_salmonid_cds_aliases(species, records):
    prefix = SALMONID_GENE_PREFIXES.get(species)
    if prefix is None:
        return 0
    aliases = {}
    pattern = re.compile(rf'{re.escape(species)}\|gene:({prefix}\d+(?:\.\d+)?)')
    for original, dna in records.items():
        match = pattern.fullmatch(original)
        if match is None:
            continue
        alias = f'{species}|gene_{match[1]}'
        if alias in records or alias in aliases:
            raise ValueError(f'Ambiguous CDS ID alias: {original} -> {alias}')
        aliases[alias] = dna
    records.update(aliases)
    return len(aliases)

def fasta(p):
 d={};name=None;parts=[]
 def add():
  if name is not None:
   if name in d:raise ValueError('Duplicate FASTA ID: '+name)
   d[name]=''.join(parts).upper()
 with open(p) as f:
  for l in f:
   if l.startswith('>'):add();name=l[1:].split()[0];parts=[]
   elif l.strip():
    if name is None:raise ValueError('Sequence before FASTA header')
    parts.append(''.join(l.split()))
  add()
 return d

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def table(path,fields,rows):
 with path.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)

def collect(a):
 with (PROJECT/'inputs.all13.tsv').open(encoding='utf-8-sig') as f:rows=list(csv.DictReader(f,delimiter='\t'))
 if sorted(r['species'] for r in rows)!=sorted(SPECIES):raise ValueError('Expected the thirteen species listed in tree_utils.py')
 root=PROJECT/'01_inputs_all13';root.mkdir(exist_ok=True)
 ledger=[];summary=[]
 # Validate every species before changing the snapshot inputs.
 for r in rows:
  sp=r['species'];pep=Path(r['protein']);cds=Path(r['cds'])
  for p in (pep,cds):
   if not p.is_file():raise ValueError('Missing input; fix inputs.all13.tsv: '+str(p))
  pp=fasta(pep);dd=fasta(cds)
  if not pp or set(pp)!=set(dd):raise ValueError('Protein/CDS IDs differ: '+sp)
  if any(not k.startswith(sp+'|') for k in pp):raise ValueError('Expected species|original_gene_ID: '+sp)
  valid=0;issues=0
  for key,protein in pp.items():
   if not protein or set(protein)-set('ACDEFGHIKLMNPQRSTVWYXBZJUO'):raise ValueError('Invalid protein characters: '+key)
   dna=dd[key]
   if not dna or len(dna)%3 or set(dna)-set('ACGT'):issues+=1;continue
   aa=''.join(CODE[dna[i:i+3]] for i in range(0,len(dna),3))
   if aa.endswith('*'):aa=aa[:-1]
   if '*' in aa or aa!=protein:issues+=1
   else:valid+=1
  summary.append({'species':sp,'representatives':len(pp),'translation_exact_pairs':valid,'codon_QC_issues':issues})
  for typ,src,suffix in [('proteins',pep,'.faa'),('cds',cds,'.cds.fa')]:
   dst=root/typ/(sp+suffix)
   ledger.append({'species':sp,'source_file':str(src),'snapshot_file':str(dst),'sha256':sha(src)})
 for r in ledger:
  src=Path(r['source_file']);dst=Path(r['snapshot_file']);dst.parent.mkdir(exist_ok=True)
  if not dst.exists() or sha(dst)!=r['sha256']:shutil.copyfile(src,dst)
  if sha(src)!=r['sha256'] or sha(dst)!=r['sha256']:raise ValueError('Input changed during copy: '+str(src))
 expected={sp+'.faa' for sp in SPECIES}
 if {p.name for p in (root/'proteins').iterdir() if p.is_file()}!=expected:raise ValueError('Unexpected protein files in 01_inputs_all13/proteins')
 table(root/'source_sha256.tsv',list(ledger[0]),ledger)
 table(root/'input_qc.tsv',list(summary[0]),summary)
 print(json.dumps(summary,indent=2));print('Input snapshot ready. Translation issues are retained for OrthoFinder, then excluded from codon-based tree input.')

def verify(a):
 with (PROJECT/'01_inputs_all13/source_sha256.tsv').open(encoding='utf-8') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if sha(r['snapshot_file'])!=r['sha256']:raise ValueError('Snapshot changed: '+r['snapshot_file'])
 print('Thirteen-species input hashes verified.')

def locate(a):
 root=PROJECT/'02_orthofinder_all13'
 found=[p for p in root.glob('Results_*') if (p/'Single_Copy_Orthologue_Sequences').is_dir()]
 if len(found)!=1:raise ValueError('Expected exactly one completed Results_* directory')
 (root/'result.path').write_text(str(found[0].resolve())+'\n')
 print('OrthoFinder result:',found[0])

def tree_input(a):
    root = PROJECT / '03_alignment_all13'
    summary = root / 'summary.txt'
    codon_count = (re.search(r'^Retained codon groups: (\d+)$', summary.read_text(), re.M)
                   if summary.is_file() else None)
    use_codon = codon_count is None or int(codon_count.group(1)) > 0
    matrix = root / ('supermatrix.codon.fa' if use_codon else 'supermatrix.faa')
    if not matrix.is_file() or not matrix.stat().st_size:
        raise ValueError(f'Missing or empty {matrix}. Check summary.txt and alignment_qc.tsv, then resume step 03 if needed.')
    sequences = fasta(matrix)
    lengths = {len(seq) for seq in sequences.values()}
    if set(sequences) != set(SPECIES) or len(lengths) != 1:
        raise ValueError(f'Thirteen-species supermatrix mismatch: {matrix}')
    sites = lengths.pop()
    units_per_site = 3 if use_codon else 1
    if not sites or sites % units_per_site:
        raise ValueError(f'Invalid supermatrix size: {matrix}')
    partition_file = root / ('codon_partitions.nex' if use_codon else 'partitions.nex')
    partitions = []
    previous_end = 0
    for group, start, end in re.findall(
            r'charset\s+(\S+)\s*=\s*(\d+)-(\d+)\s*;', partition_file.read_text()):
        start, end = int(start), int(end)
        if start != previous_end + 1 or end < start or end % units_per_site:
            raise ValueError(f'Invalid partition {group} in {partition_file}')
        partitions.append((group, (start - 1) // units_per_site + 1, end // units_per_site))
        previous_end = end
    if not partitions or previous_end != sites:
        raise ValueError(f'Partition coverage mismatch: {partition_file}')

    if use_codon:
        translations = {codon: aa for codon, aa in CODE.items() if aa != '*'}
        translations['---'] = '-'
        for species, dna in sequences.items():
            try:
                sequences[species] = ''.join(translations[dna[i:i + 3]] for i in range(0, sites, 3))
            except KeyError as error:
                raise ValueError(f'Invalid aligned codon for {species}: {error.args[0]}') from error
        source = 'codon-validated families'
    else:
        alphabet = set('ACDEFGHIKLMNPQRSTVWY-')
        for species, protein in sequences.items():
            if set(protein) - alphabet:
                raise ValueError(f'Invalid aligned amino acid for {species}: {matrix}')
        print('Retained codon groups: 0. Using the Gblocks-filtered protein alignments.')
        source = 'protein-filtered families'

    with (root / 'tree_input.faa').open('w') as handle:
        for species in SPECIES:
            handle.write(f'>{species}\n{sequences[species]}\n')
    with (root / 'tree_partitions.nex').open('w') as handle:
        handle.write('#nexus\nbegin sets;\n')
        for group, start, end in partitions:
            handle.write(f' charset {group} = {start}-{end};\n')
        handle.write('end;\n')
    print(f'IQ-TREE and dating share {len(partitions)} {source}; {sites // units_per_site} AA sites.')

def dating_input(a):
 base=PROJECT/'06_dating_all13';base.mkdir(exist_ok=True)
 tree=u.parse_tree((PROJECT/'04_iqtree_all13/partitioned.treefile').read_text())
 if sorted(tree.leaves())!=sorted(SPECIES):raise ValueError('IQ-TREE species mismatch')
 rooted=u.rooted_from_iqtree((PROJECT/'04_iqtree_all13/partitioned.treefile').read_text())
 audit={
  'root_source':'IQ-TREE split separating the two salmonids from eleven sciaenids',
  'root_side_1':sorted(u.SALMONIDS),
  'root_side_2':sorted(set(SPECIES)-u.SALMONIDS)
 }
 (base/'rooting_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
 pair=frozenset(['Larimichthys_crocea','Larimichthys_polyactis'])
 if pair not in u.clades(rooted):raise ValueError('Larimichthys calibration pair is not a clade in the rooted IQ-TREE; inspect topology/calibrations')
 topology=u.topology(rooted)+';\n'
 (base/'rooted_reference.nwk').write_text(topology)
 (base/'rooted_reference.trees').write_text(str(len(SPECIES))+' 1\n'+topology)
 seq=fasta(PROJECT/'03_alignment_all13/tree_input.faa')
 with (base/'dating_alignment.phy').open('w') as f:
  f.write(str(len(SPECIES))+' '+str(len(seq[SPECIES[0]]))+'\n')
  for sp in SPECIES:f.write(sp+'\n'+seq[sp]+'\n')
 print(json.dumps(audit,indent=2));print('Dating alignment/rooted topology prepared; no absolute times estimated yet.')

def chains(a):
 base=PROJECT/'06_dating_all13';target=base/'mcmc'/a.profile
 if a.samples<1000 or a.burnin<0:raise ValueError('Invalid sampling settings')
 paths={'dating_alignment.phy':base/'dating_alignment.phy','in.BV':base/'likelihood/in.BV','jones.dat':Path(os.environ.get("MATRIX", "jones.dat"))}
 for p in paths.values():
  if not p.is_file() or not p.stat().st_size:raise ValueError('Missing input '+str(p))
 if 'Hessian' not in paths['in.BV'].read_text(errors='replace'):raise ValueError('in.BV lacks Hessian')
 ref=u.parse_tree((base/'rooted_reference.nwk').read_text())
 scale={'rate_half':.5,'rate_double':2.}.get(a.profile,1.)
 # TimeTree secondary calibration bounds in Myr, with study extrema for the sciaenid crown.
 records = {
  "crocea_salar": (180.42429383964523, 220.30960318919276),
  "crocea_polyactis": (9.696379986194648, 17.225451466192048),
  "salar_mykiss": (20.731911933588545, 36.386119964867916),
  "albiflora_coibor": (6.965165435490137, 27.71684123117653),
  "ocellatus_regius": (12.65, 25.2),
 }
 def interval(pair):
  row=records[pair]
  return row
 root_interval=(150.,250.) if a.profile=='root_wide' else interval('crocea_salar')
 bounds={frozenset(SPECIES):root_interval}
 if a.profile!='root_only':
  bounds[frozenset(['Larimichthys_crocea','Larimichthys_polyactis'])]=interval('crocea_polyactis')
  bounds[frozenset(u.SALMONIDS)]=interval('salar_mykiss')
 if a.profile=='nibea_check':
  bounds[frozenset(['Nibea_albiflora','Nibea_coibor'])]=interval('albiflora_coibor')
 clades = u.clades(ref)
 sciaenidae_calibration = None
 if a.profile != 'root_only':
  sciaenids = frozenset(SPECIES) - u.SALMONIDS
  queried_pair = {'Sciaenops_ocellatus', 'Argyrosomus_regius'}
  pair_mrca = min((clade for clade in clades if queried_pair <= clade), key=len, default=None)
  if pair_mrca != sciaenids:
   observed = ', '.join(sorted(pair_mrca or ()))
   raise ValueError('The Sciaenops_ocellatus–Argyrosomus_regius MRCA does not match all eleven '
                    f'sampled sciaenids in rooted_reference.nwk. Observed descendants: {observed}')
  sciaenidae_calibration = records['ocellatus_regius']
  bounds[sciaenids] = sciaenidae_calibration
 if not set(bounds).issubset(clades):raise ValueError('Calibration clade not present; do not force topology')
 def calibrated(n):
  result='('+','.join(calibrated(c) for c in n.children)+')' if n.children else n.name
  b=bounds.get(frozenset(n.leaves()))
  if b is not None:result+=("'<%.12g'"%(b[1]/100) if b[0] is None else "'B(%.12g,%.12g,0.025,0.025)'"%(b[0]/100,b[1]/100))
  return result
 tree=calibrated(ref)+';'
 target.mkdir(parents=True, exist_ok=True)
 settings={'status':'EXPLORATORY TimeTree secondary calibrations with salmonid outgroup rooting','profile':a.profile,'samples':a.samples,'burnin':a.burnin,
 'time_unit_Mya':100,'bounds_Mya':[{'species':sorted(k),'lower':v[0],'upper':v[1]} for k,v in bounds.items()],
 'rate_mean':.1*scale,'rate_mean_units':'AA substitutions/site/100 Myr','rate_basis':'analyst-selected broad rate prior; test half/double',
 'secondary_calibration':'TimeTree database version 20260820; archived seven-species queries; summary intervals used as analytical soft bounds, not fossil bounds',
 'rooting':json.loads((base/'rooting_audit.json').read_text()),'tree':tree}
 if sciaenidae_calibration is not None:
  settings['sciaenidae_calibration'] = {
   'bounds_Mya': sciaenidae_calibration,
   'bound_basis': 'minimum and maximum of reported individual molecular study ages, used as soft bounds',
  }
 diagnostics = base / 'diagnostics' / a.profile
 for stage in ('prior', 'posterior'):
  for report in DATING_REPORTS:
   (diagnostics / stage / report).unlink(missing_ok=True)
 for stage,usedata,seeds in [('prior','0',[19081,29083]),('posterior','2 in.BV',[39089,49093])]:
  for i,seed in enumerate(seeds,1):
   folder=target/(stage+'_'+str(i));folder.mkdir(exist_ok=True)
   for old_output in ('completed', 'started', 'mcmc.txt'):
    (folder / old_output).unlink(missing_ok=True)
   for name, path in paths.items():
    link = folder / name
    source = path.resolve()
    if link.is_symlink() and link.resolve() == source:
     continue
    link.unlink(missing_ok=True)
    link.symlink_to(source)
   (folder/'calibrated.trees').write_text(str(len(SPECIES))+' 1\n'+tree+'\n')
   ctl=f'''seed = {seed}
seqfile = dating_alignment.phy
treefile = calibrated.trees
outfile = {PROJECT}/log/08_all13_{a.profile}_{stage}_{i}.out
mcmcfile = mcmc.txt
ndata = 1
seqtype = 2
usedata = {usedata}
cleandata = 0
model = 3
aaRatefile = jones.dat
alpha = 0.5
ncatG = 5
clock = 2
BDparas = 1 1 0.1 m
rgene_gamma = 2 {2/(.1*scale):.10g} 1 0
sigma2_gamma = 1 10 1
print = 1
burnin = {a.burnin}
sampfreq = 100
nsample = {a.samples}
'''
   (folder/'mcmctree.ctl').write_text(ctl)
 (target/'settings.json').write_text(json.dumps(settings,indent=2))
 print('Prepared two prior and two posterior chains:',target)

def export(a):
 source=PROJECT/'06_dating_all13/diagnostics'/a.profile/'posterior'
 q=json.loads((source/'diagnostics.json').read_text())
 if not q['numerical_screen_passed']:raise ValueError('Posterior diagnostics did not pass')
 target=PROJECT/'final_results'/a.profile;target.mkdir(parents=True,exist_ok=True)
 for name in DATING_REPORTS:shutil.copyfile(source/name,target/name)
 shutil.copyfile(PROJECT/'06_dating_all13/mcmc'/a.profile/'settings.json',target/'dating_settings.json')
 shutil.copyfile(PROJECT/'06_dating_all13/rooting_audit.json',target/'rooting_audit.json')
 print('Exported:',target)

def main():
 p=argparse.ArgumentParser();s=p.add_subparsers(dest='stage',required=True)
 for n in ('collect','verify','locate','tree-input','dating-input'):s.add_parser(n)
 a=s.add_parser('chains');a.add_argument('--profile',choices=DATING_PROFILES,default='main');a.add_argument('--samples',type=int,default=200000);a.add_argument('--burnin',type=int,default=100000)
 a=s.add_parser('export');a.add_argument('--profile',default='main')
 a=p.parse_args();{'collect':collect,'verify':verify,'locate':locate,'tree-input':tree_input,'dating-input':dating_input,'chains':chains,'export':export}[a.stage](a)
if __name__=='__main__':main()
