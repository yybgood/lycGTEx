#!/usr/bin/env python3
"""Numerical chain diagnostics; time output in Mya. Not calibration validation."""
import argparse, json
from pathlib import Path
import numpy as np
from workflow import DATING_PROFILES

def ess(v):
    n = len(v)
    v = v - v.mean()
    if np.var(v) == 0:
        return 0.0
    size = 1 << (2*n-1).bit_length()
    f = np.fft.rfft(v, size)
    ac = np.fft.irfft(f*f.conjugate(), size)[:n]/np.arange(n, 0, -1)
    rho = ac/ac[0]
    pairs = []
    for k in range(0, n-1, 2):
        value = rho[k]+rho[k+1]
        if value < 0:
            break
        pairs.append(min(value, pairs[-1]) if pairs else value)
    return n/max(1., -1+2*sum(pairs))

def main():
    a = argparse.ArgumentParser()
    a.add_argument('--project', default='.')
    a.add_argument('--profile', default='main', choices=DATING_PROFILES)
    a.add_argument('--stage', choices=['prior','posterior'], required=True)
    args = a.parse_args()
    project = Path(args.project)
    base = project/'06_dating_all13/mcmc'/args.profile
    settings = json.loads((base/'settings.json').read_text())
    headers, data = [], []
    for i in (1,2):
        folder = base/f'{args.stage}_{i}'
        if not (folder/'completed').exists():
            raise SystemExit('Chain not marked completed: '+str(folder))
        file = folder/'mcmc.txt'
        with file.open() as h:
            headers.append(h.readline().split())
        data.append(np.loadtxt(file, skiprows=1, ndmin=2))
    if headers[0] != headers[1] or len(data[0]) != len(data[1]):
        raise SystemExit('Different headers/sample counts')
    if len(data[0]) < 1000 or not all(np.isfinite(x).all() for x in data):
        raise SystemExit('Insufficient samples or nonfinite values')
    rows, passed = [], True
    means = {}
    for j, name in enumerate(headers[0][1:], 1):
        n = len(data[0]); half = n//2
        split = np.array([v for x in data for v in (x[:half,j],x[n-half:,j])])
        W = split.var(axis=1,ddof=1).mean()
        B = half*split.mean(axis=1).var(ddof=1)
        rhat = np.sqrt(((half-1)/half*W+B/half)/W) if W>0 else float('inf')
        e = [ess(x[:,j]) for x in data]
        scale = 100 if name.startswith('t_') else 1
        v = np.concatenate([x[:,j] for x in data])*scale
        q = np.quantile(v,[.025,.5,.975]); means[name] = float(v.mean())
        passed = passed and rhat<=1.01 and min(e)>=200
        rows.append([name,rhat,*e,float(v.mean()),*q])
    out = project/'06_dating_all13/diagnostics'/args.profile/args.stage
    out.mkdir(parents=True,exist_ok=True)
    lines=['parameter\tclassic_split_Rhat\tESS1_estimate\tESS2_estimate\tmean\tq025\tmedian\tq975']
    lines.extend('\t'.join(map(str,r)) for r in rows)
    (out/'chain_diagnostics.tsv').write_text('\n'.join(lines)+'\n')
    report={'numerical_screen_passed':bool(passed),'samples_each':len(data[0]),'time_unit':'Mya','method':'classic split Rhat; single-chain initial-positive monotone autocorrelation ESS estimate; not rank-normalized bulk/tail diagnostics','calibration_status':settings['status'],'warning':'Numerical screening does not prove convergence or calibration adequacy; inspect traces and prior sensitivity before interpreting divergence times.'}
    (out/'diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
    if args.stage=='posterior' and passed:
        from importlib import import_module
        u = import_module('tree_utils')
        reference = u.parse_tree((project/'06_dating_all13/rooted_reference.nwk').read_text())
        numbered = []
        for i in (1,2):
            ctl = (base/f'{args.stage}_{i}'/'mcmctree.ctl').read_text()
            outfile = next(line.split('=',1)[1].strip() for line in ctl.splitlines() if line.strip().startswith('outfile'))
            path = Path(outfile)
            if not path.is_absolute(): path = base/f'{args.stage}_{i}'/path
            numbered.append(u.numbered_output_tree(path, reference))
        mapping = lambda n: {frozenset(x.leaves()): x.name for x in u.walk(n) if x.children}
        if mapping(numbered[0]) != mapping(numbered[1]):
            raise SystemExit('PAML node labels differ between chains; do not merge')
        node_rows = [{'parameter':'t_n'+x.name, 'descendant_species':','.join(sorted(x.leaves())), 'mean_Mya': means['t_n'+x.name]}
                     for x in u.walk(numbered[0]) if x.children]
        (out/'node_mapping.json').write_text(json.dumps(node_rows,indent=2)+'\n')
        tree = u.dated(numbered[0], means)+';'
        (out/'dated_tree_Mya.nwk').write_text(tree+'\n')
        with (out/'node_ages_Mya.tsv').open('w') as f:
            f.write('parameter\tdescendant_species\tmean_Mya\tq025_Mya\tmedian_Mya\tq975_Mya\n')
            lookup={r[0]:r for r in rows}
            for r in node_rows:
                v=lookup[r['parameter']]
                f.write('\t'.join(map(str,[r['parameter'],r['descendant_species'],*v[4:8]]))+'\n')
    print(json.dumps(report,indent=2));print('Diagnostics: '+str(out))
    if not passed:
        raise SystemExit('Chain screen failed; review the chains before exporting.')

if __name__=='__main__':
    main()
