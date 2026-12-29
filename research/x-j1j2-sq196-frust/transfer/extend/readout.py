"""Unweighted analysis of first-order controls and quadratic holdouts.
Run from transfer: PYTHONPATH=.:/path/to/verifier python extend/readout.py
"""
from pathlib import Path
import csv,json
import numpy as np
from analyze import decide, row
from extend.linear import report

def write(path,d):
    Path(path).write_text(json.dumps(d,allow_nan=False,indent=2,default=lambda x:x.item())+'\n')

def control(path,st):
    z=np.load(path)
    assert np.isfinite(z['o']).all()
    np.testing.assert_array_equal(z['tw'],st['oldtw'])
    xs=z['xs']
    assert (abs(xs)==1).all() and (xs.sum(2)==0).all()
    e=z['o'][...,3]/xs.shape[-1]
    return dict(**report(path),max_variance_share=np.max((e-e.mean())**2)/np.sum((e-e.mean())**2),
                min_mobility=np.any(xs[:,1:]!=xs[:,:-1],axis=2).mean(axis=1).min(),
                max_R=z['o'][...,1].max(),chain_means=e.mean(axis=1).tolist())

def compare(base,quad):
    return (base['mean']-quad['mean'])/np.hypot(base['sigma'],quad['sigma'])

def readout():
    with open('extend/baselines.csv') as f:
        prev={r['instance_id']:r for r in csv.DictReader(f)}
    # For kagome 48 use the exact row. For cells without our own number
    # use the listed target as reference, but never claim a screen.
    prev['Heisenberg/kagome-4x4_48_P']=dict(listed_energy=-.43870389715625,listed_sigma=0,our_energy='',our_sigma='')
    for r in prev.values():
        if not r['our_energy']:
            r.update(our_energy=r['listed_energy'],our_sigma=r['listed_sigma'])
    rows={}
    for tag,first,last in [('hold',116891,199933),('test',719501,719519)]:
        for a in sorted(Path('out').glob(f'{tag}-*-{first}.npz')):
            b=Path(str(a).replace(str(first),str(last)))
            if not b.exists(): continue
            label=a.stem[len(tag)+1:-len(str(first))-1]
            st=np.load(f'extend/{label}.npz')
            d=decide([a,b],prev)
            d['screen']=tag=='test'
            d['start_tail_advisory']=d['min_group_hill']<2
            d['record_vs_index']=d.pop('record') and tag=='hold'
            if 'oldtw' in st:
                for method in ['linear','mixed1']:
                    g=Path(f'out/{method}-{label}-'+str((441735 if tag=='hold' else 719493) if method=='linear' else 928703)+'.npz')
                    if not g.exists(): continue
                    r=control(g,st)
                    d[method]=dict(**r,z_difference=compare(r['all'],d['all']))
            rows[label]=d
    return rows

def table(rows):
    lines=['# Transfer measurements','','Values are energy per site ± largest sampling SE. Z is the nominal improvement divided by the quadrature SE. A positive value favors the quadratic. Compare the earlier switched first-order state using the original staged sampler and a post hoc matched mixture separately. Prior is the research index at the start or the listed target if there was no prior. Results with warnings need independent replication.','','| State | Staged first order | Mixed first order | Mixed quadratic | z vs mixed first | z vs prior | Lowest pooled Hill | Lowest subgroup Hill | Issues |','|---|---:|---:|---:|---:|---:|---:|---:|---|']
    def value(r):
        if not r: return '—'
        g=r['all']
        return f"{g['mean']:.8f} ± {g['sigma']:.8f}"
    for k,d in rows.items():
        a=d.get('linear'); b=d.get('mixed1')
        z=f"{b['z_difference']:.2f}" if b else '—'
        hill=min(min(r['all']['hill']) for r in d['runs'])
        issues=d['issues'].copy()
        if d['screen']: issues.append('exploratory')
        if d['start_tail_advisory']: issues.append('subgroup tail')
        if b and min(b['all']['hill'])<2: issues.append('mixed first-order tail')
        if a and min(a['all']['hill'])<2: issues.append('staged first-order tail')
        if a and abs(a['start_z'])>=3: issues.append('staged control starts')
        lines.append(f"| {k} | {value(a)} | {value(b)} | {value(d)} | {z} | {d['prior_z']:.2f} | {hill:.3f} | {d['min_group_hill']:.3f} | {', '.join(issues) or '—'} |")
    return '\n'.join(lines)+'\n'

if __name__=='__main__':
    d=readout()
    write('extend/results.json',d)
    Path('extend/TABLE.md').write_text(table(d))
    write('extend/pilots.json',{p.stem:row(p)[0] for prefix in ['train','fit'] for p in sorted(Path('out').glob(prefix+'-*.npz'))})
