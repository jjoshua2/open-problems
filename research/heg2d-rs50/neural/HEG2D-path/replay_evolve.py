# SPDX-License-Identifier: Apache-2.0
"""Recompute paired contrasts by sampling distribution, including overlap and chain diagnostics."""
import sys,json
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HEG2D-spin-charge'))
sys.path.insert(0,str(here.parent/'HEG2D-multiscale'))
from replay_signed import contrast,split,stats,combine
from tune_replay import vary
out=here/'evolve'
previous=here.parent/'HEG2D-multiscale'/'response2'
if not previous.exists():previous=here/'response2'
archive=[643511,643512,643631,643632,643751,643752]
target=[644011,644012]
mixture=[644131,644132,644251,644252]
def load(s):
    if s in archive:
        z=np.load(previous/f'scores{s}.npz')
        a=json.loads((previous/'tune.json').read_text())['scale']
        d=dict(tuned=vary(np.load(previous/f'gauss{s}.npz'),a),base=z['base'],previous=z['previous'])
    else:d=dict(np.load(out/f'prior{s}.npz'))
    for tag in ['path','deep','split']+([] if s in mixture else ['soft','force','static']):
        d.update(dict(np.load(out/f'{tag}_{s}.npz')))
    assert all(z.shape==(24,400,2) and np.isfinite(z).all() for z in d.values())
    return d
def analyze(s):
    d=load(s)
    pairs=[(k,'tuned') for k in d if k!='tuned']
    pairs.extend([(k,'path') for k in d if k not in ('path','tuned')])
    pairs.extend([('tuned','previous'),('tuned','base'),('path','previous'),('pathRound','previous'),
                  ('path','base'),('pathRound','base'),('path','pathInitial'),('deep','deepInitial'),('deepRound','deep')])
    pairs.extend([('split','base'),('split','previous'),('split','pathRound')])
    if 'leading' in d:pairs.extend([('static','base'),('leading','pathInitial')])
    results={k:contrast(d,{k:1}) for k in d}
    for a,b in pairs:results[a+'-'+b]=contrast(d,{a:1,b:-1})
    diag=dict(overlap={k:float(stats(z)[3]) for k,z in d.items()})
    if s not in archive:
        raw=np.load(out/f'{s}.npz')
        assert int(raw['base'])==(310052 if s%2 else 685120)
        z=np.exp(2j*np.pi*raw['a'][:,:,2:54].reshape(24,400,26,2))
        rhat=dict(spin=split((abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26),
                  charge=split((abs(z.sum(2))**2).sum(-1)/26),correction=split(raw['extra']))
        for key in ['tuned','path','pathRound','deep','split']:
            rhat[key]=split(d[key][:,:,1])
            if key!='tuned':rhat[key+'Diff']=split(stats(d[key])[1]-stats(d['tuned'])[1])
        log=d['tuned'][:,:,0]
        if s in mixture:
            shifts=json.loads((out/'offset.json').read_text())
            log=np.logaddexp(log,np.logaddexp(d['path'][:,:,0]-shifts[2],d['deep'][:,:,0]-shifts[5]))
            assert int(raw['mode'])==0
        err=float(abs(log).max())
        assert err<1.e-9,err
        diag.update(dict(rhat=rhat,maxLogResidual=err,acceptance=raw['rates'].mean(0).tolist()))
    return dict(results=results,**diag)
def pool(rows,seeds):
    result={}
    for k in rows[seeds[0]]['results']:
        vals=[rows[s]['results'][k]['value'] for s in seeds]
        a,b=vals[::2],vals[1::2]
        means=[combine(a),combine(b)] if len(a)>1 else [a[0],b[0]]
        result[k]=dict(byBase=means,total=combine(means))
    return result
def replay():
    report={}
    for name,seeds in [('archive',archive),('target',target),('mixture',mixture)]:
        rows={s:analyze(s) for s in seeds}
        agg=pool(rows,seeds)
        report[name]=dict(seeds=rows,summary=agg)
        print(name)
        for k in ['path-tuned','deep-tuned','pathRound-tuned','pathRound-path','deep-path',
                  'path-pathInitial','tuned-previous','path-previous','path-base','path','tuned',
                  'split-path','split-tuned','split','soft-tuned','force-path','leading-path','static-base']:
            if k in agg:print(k,np.round(agg[k]['total'],4),flush=True)
    seeds=target+archive[-2:]
    rows={}
    for s in seeds:
        d={'tuned':load(s)['tuned']}
        for n in [2,3,6,12]:d.update(dict(np.load(out/f'd{n}_{s}.npz')))
        rows[s]=dict(results={k:contrast(d,{k:1,'tuned':-1}) for k in d if k!='tuned'})
    report['depth']=dict(seeds=rows,summary=pool(rows,seeds))
    print('Depth',report['depth']['summary'])
    return report
if __name__=='__main__':
    report=replay()
    file=out/'summary.json'
    def check(a,b):
        if isinstance(a,dict):
            assert set(a)==set(map(str,b))
            for k,v in b.items():check(a[str(k)],v)
        else:np.testing.assert_allclose(a,b,rtol=0,atol=1.e-8)
    if file.exists():check(json.loads(file.read_text()),report)
    else:file.write_text(json.dumps(report,indent=2,allow_nan=False))
