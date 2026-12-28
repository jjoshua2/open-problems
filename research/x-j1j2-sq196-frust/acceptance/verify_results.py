"""Run from the experiment root with archived draws in out/ and verifier on PYTHONPATH."""
from pathlib import Path
import json
import numpy as np

from report import row, compare

MIXED=['hold-57013','hold-81233']


def inspect(name):
    p=Path('out')/(name+'.npz')
    z=np.load(p)
    r=row(p)
    meta=r['run']
    assert meta['seed']==int(name.split('-')[-1])
    assert meta['mix']==(.05 if name in MIXED else 1.)
    assert meta['scale']==.8 and meta['quadratic']==.64
    assert meta['chains']==64 and meta['burn']==80 and meta['steps']==384 and meta['thin']==2
    assert meta['sha256']=='bbd4348f96d2108b06b42c7f7692820d3bde21db2c5fb0ccd0696ee186b2d81c'
    assert np.all(np.abs(z['xs'])==1)
    e=z['o'][...,4]/196.
    assert e.shape==(64,384)
    g=r['all']
    gap=-.476780-g['energy']
    tail=min(g['hill_sqrt'],g['hill_pct1'])
    passed=(gap>3*g['chain_se'] and tail>=2 and g['variance_per_site']<.01 and
            not r['alert'] and abs(r['start_z'])<3 and r['min_moves']>0 and r['max_identical']==1)
    delta=e-e.mean()
    diagnostic=dict(passed=bool(passed),gap_in_chain_se=gap/g['chain_se'],gap_in_max_se=gap/r['sigma'],
                    min_subgroup_hill=min(r[k][h] for k in ('random','stored') for h in ('hill_pct1','hill_sqrt')),
                    largest_variance_share=(delta**2).max()/(delta**2).sum(),
                    max_single_draw_contribution_per_site=abs(delta).max()/e.size,
                    max_chain_contribution_per_site=abs(delta.mean(axis=1)).max()/len(e))
    return e,g,diagnostic


def main():
    data={n:inspect(n) for n in MIXED+['direct-94567']}
    mix=compare(*(data[n][0] for n in MIXED))
    a=mix['all']
    b=data['direct-94567'][1]
    z=(a['energy']-b['energy'])/np.hypot(a['chain_se'],b['chain_se'])
    out=dict(diagnostics={n:v[2] for n,v in data.items()},mixed=mix,mixed_minus_direct_chain_z=z,
             vs_index_approx_z=mix['gap_vs_prior']/np.hypot(mix['sigma'],.000053))
    print(json.dumps(out,allow_nan=False,indent=2))
    assert all(data[n][2]['passed'] for n in MIXED) and abs(mix['between_seed_z'])<2.5
    assert abs(z)<2.5 and data['direct-94567'][2]['passed']


if __name__=='__main__':
    main()
