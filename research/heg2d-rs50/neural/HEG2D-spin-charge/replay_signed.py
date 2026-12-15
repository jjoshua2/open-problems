# SPDX-License-Identifier: Apache-2.0
"""Recompute paired contrasts and split-chain diagnostics from the deposited series."""
import sys,json
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'HEG2D-wave-backflow'))
from replay_triads import stats,combine,sem
from summarize_direct import split
out=root/'signed'
earlier=[643151,643152,643021,643022,642831,642832,642891,642892]
test=[643271,643272]
hold=[643391,643392]
def bridge(s):
    if s in test+hold:return out
    name,sub=(('HEG2D-geometry','geometry') if s in earlier[:2] else
              ('HEG2D-joint-wave','combined') if s in earlier[2:4] else
              ('HEG2D-wave-backflow','flow'))
    prior=root.parent/name/sub
    return prior if prior.exists() else root/sub
def contrast(arr,coeff):
    terms=[(arr[k],v) for k,v in coeff.items()]
    m,z,loo=[sum(v*r for (_,v),r in zip(terms,col)) for col in zip(*(stats(d)[:3] for d,v in terms))]
    err=max(sem(z.mean(1)),23*sem(loo),*(sem(z.reshape(-1,k).mean(1)) for k in (20,50,100,200)))
    halves=[sum(v*stats(d[:,i:i+200])[0] for d,v in terms) for i in (0,200)]
    return dict(value=[m,err],loo=[loo.min(),loo.max()],halves=halves)
def analyze(s):
    d=dict(np.load(out/f'power{s}.npz'))
    rule=dict(np.load(out/f'rule{s}.npz'))
    np.testing.assert_array_equal(d['base'],rule['base'])
    d.update(rule)
    if s not in hold:
        old=dict(np.load(out/f'series{s}.npz'))
        np.testing.assert_array_equal(d['base'],old['base'])
        d.update(old)
        d.update(dict(np.load(out/f'parts{s}.npz')))
    if s in earlier:
        prior=bridge(earlier[0])
        tag='depth' if s in earlier[:4] else 'repeat'
        ref=np.load(prior/f'{tag}{s}.npz')['scaled18']
        np.testing.assert_allclose(d['base'],ref,atol=1e-7,rtol=0)
    d['spin8']=np.load(bridge(s)/f'bridge{s}.npz')['joint']
    assert all(a.shape==(24,400,2) and np.isfinite(a).all() for a in d.values())
    pairs=[k+'-base' for k in d if k not in ['base','spin8']]
    pairs+=['both-power','both-poweramp','both-bare','both-k3both','both-spin8','base-spin8']
    pairs+=['gauss-both','div-both','excess-both','replace-both','corrected-both','excess-gauss','excess-div','excess-power','excess-spin8']
    if s not in hold:pairs+=['shared-pairs','shared-charge','joint-shift','both-joint']
    contrasts={}
    for k in pairs:
        a,b=k.split('-')
        contrasts[k]=contrast(d,{a:1,b:-1})
    for k in ('both','base','excess','gauss'):
        contrasts[k]=contrast(d,{k:1})
    contrasts['interaction']=contrast(d,dict(both=1,bare=-1,fixed=-1,base=1))
    info=dict(contrasts=contrasts,overlap={k:stats(a)[3] for k,a in d.items()},
              rhat=dict(logweight=split(d['both'][:,:,0]),energy=split(d['both'][:,:,1]),
                        influence=split(stats(d['both'])[1]-stats(d['base'])[1])))
    if s in test+hold:
        raw=np.load(out/f'{s}.npz')
        assert int(raw['base'])==(310052 if s%2 else 685120)
        z=np.exp(2j*np.pi*raw['a'][:,:,2:54].reshape(24,400,26,2))
        info['rates']=raw['rates'].mean(0).tolist()
        info['rhat']['spin1']=split((abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26)
        info['rhat']['charge1']=split((abs(z.sum(2))**2).sum(-1)/26)
        info['rhat']['charge3']=split((abs((z**3).sum(2))**2).sum(-1)/26)
    return info
def run(partial=False):
    rows={s:analyze(s) for s in earlier+test+([] if partial else hold)}
    totals={}
    for key in rows[test[0]]['contrasts']:
        def mean(ss):return combine([rows[s]['contrasts'][key]['value'] for s in ss])
        def pool(ss):return combine([mean(ss[::2]),mean(ss[1::2])])
        ss=[s for s in rows if key in rows[s]['contrasts']]
        r=dict(archived=pool(earlier),first=mean(test))
        if hold[0] in ss:r['confirmation']=mean(hold)
        r.update(all=pool(ss),base310052=mean(ss[::2]),base685120=mean(ss[1::2]))
        totals[key]=r
        print(f'{key:20s}',np.round(list(r.values()),4).ravel())
    if partial:return
    doc=json.dumps(dict(rows=rows,estimates=totals),indent=2,allow_nan=False)
    dest=out/'summary.json'
    if dest.exists():
        def check(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:check(a[k],b[k])
            else:np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-9)
        check(json.loads(doc),json.loads(dest.read_text()))
        print('All paired comparisons reproduced.')
    else:dest.write_text(doc)
if __name__=='__main__':run('--partial' in sys.argv)
