# SPDX-License-Identifier: Apache-2.0
"""Fixed confirmation comparisons and checks for the common-coordinate mixture."""
from diagnostic_coupled import *
confirm=[644611,644612]
def analyze_run(s):
    d=read('compressed',s)
    d['base']=read('base',s)['base']
    m=read('moderate',s)
    d.update(moderate=m['all'],diagonal=m['diagonal'],pair=m['pairs'])
    assert all(z.shape[:2]==(24,400) and np.isfinite(z).all() for z in d.values())
    results={k:contrast(d,{k:1}) for k in d}
    for k in d:
        if k!='base':results[k+'-base']=contrast(d,{k:1,'base':-1})
        if k!='motion':results[k+'-motion']=contrast(d,{k:1,'motion':-1})
    raw=np.load(root/f'{s}.npz')
    assert int(raw['base'])==(310052 if s%2 else 685120)
    phase=np.exp(2j*np.pi*raw['a'][:,:,2:54].reshape(24,400,26,2))
    rhat=dict(spin=split((abs(phase[:,:,:13].sum(2)-phase[:,:,13:].sum(2))**2).sum(-1)/26),
              charge=split((abs(phase.sum(2))**2).sum(-1)/26),density=split(raw['extra']))
    for k in ['base','motion','weak']:
        rhat[k]=split(d[k][:,:,1])
        if k!='base':rhat[k+'Diff']=split(stats(d[k])[1]-stats(d['base'])[1])
    log=d['base'][:,:,0]
    if s in confirm:
        scale=np.mean(json.loads((root/'shift.json').read_text()))
        log=np.logaddexp(log,d['motion'][:,:,0]-scale)
    err=float(abs(log).max())
    assert err<1.e-9,err
    return dict(results=results,rhat=rhat,overlap={k:float(stats(z)[3]) for k,z in d.items()},
                acceptance=raw['rates'].mean(0).tolist(),residual=err)
def report(seeds):
    rows={s:analyze_run(s) for s in seeds}
    agg={}
    for k in rows[seeds[0]]['results']:
        vals=[row['results'][k]['value'] for row in rows.values()]
        agg[k]=group(vals) if len(vals)>2 else dict(byBase=vals,pooled=combine(vals))
    return dict(rows=rows,summary=agg)
def replay():
    out={}
    for name,seeds in [('development',fresh),('confirmation',confirm)]:
        d=report(seeds)
        print(name)
        for k in ['base','motion','motion-base','weak-base','weak-motion','diagonal-motion','pair-motion','moderate-motion','single-motion']:
            print(k,np.round(d['summary'][k]['pooled'],4),flush=True)
        out[name]=d
    return out
if __name__=='__main__':
    doc=replay()
    file=root/'final.json'
    if file.exists():
        def check(x,y):
            if isinstance(x,dict):
                assert set(x)==set(y)
                for k in x:check(x[k],y[k])
            else:np.testing.assert_allclose(x,y,atol=1.e-8,rtol=0)
        check(json.loads(file.read_text()),json.loads(json.dumps(doc)))
    else:file.write_text(json.dumps(doc,indent=2,allow_nan=False))
