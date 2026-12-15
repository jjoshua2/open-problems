# SPDX-License-Identifier: Apache-2.0
"""Estimate held-out gains and test periodic divergence controls on the primary state."""
import sys,json
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HEG2D-spin-charge'))
from replay_signed import contrast,stats,split,combine
root=here/'coupled'
train=[644131,644132,644251,644252]
fresh=[644371,644372,644491,644492]
def read(tag,s):
    return dict(np.load(root/f'{tag}_{s}.npz'))
def cvfit(name):
    key='base' if name=='base' else 'all'
    H=0;g=0
    for s in train:
        z=read(name,s)[key].reshape(9600,-1)
        w=np.exp(z[:,0]-z[:,0].max());w/=w.sum()
        e=z[:,1]-w@z[:,1]
        f=z[:,2:]-w@z[:,2:]
        H+=f.T@(w[:,None]*f)
        g+=f.T@(w*e)
    return np.linalg.solve(H+.001*np.diag(H.diagonal()),g)
def corrected(z,a):
    x=z[:,:,:2].copy()
    x[:,:,1]-=z[:,:,2:]@a
    return x
def group(vals):
    start=[combine(vals[::2]),combine(vals[1::2])]
    return dict(byBase=start,pooled=combine(start))
def analyze():
    names=['base','moderate','strong','pure']
    beta={k:cvfit(k) for k in names}
    rows={}
    for s in fresh:
        d={}
        for k in names:
            z=read(k,s)
            ref=z['base' if k=='base' else 'all']
            d[k]=ref[:,:,:2]
            d[k+'CV']=corrected(ref,beta[k])
            if k!='base':
                d[k+'Pair']=z['pairs']
                d[k+'Diag']=z['diagonal']
        d.update({k:v[:,:,:2] for k,v in read('compressed',s).items()})
        d.update({'spin'+k:v[:,:,:2] for k,v in read('magnetic',s).items()})
        raw=np.load(root/f'{s}.npz')
        z=np.exp(2j*np.pi*raw['a'][:,:,2:54].reshape(24,400,26,2))
        rhat=dict(spin=split((abs(z[:,:,:13].sum(2)-z[:,:,13:].sum(2))**2).sum(-1)/26),
                  charge=split((abs(z.sum(2))**2).sum(-1)/26),density=split(raw['extra']))
        local=np.load(root/f'local{s}.npy')
        idx=local[:,0].astype(int)
        np.testing.assert_allclose(d['base'][:,:,1].ravel()[idx],local[:,2],atol=1e-8,rtol=0)
        assert abs(d['base'][:,:,0]).max()<1.e-9
        results={k:contrast(d,{k:1}) for k in d}
        for k in d:
            if k=='base':continue
            ref='baseCV' if k.endswith('CV') and k!='baseCV' else 'base'
            results[k+'-'+ref]=contrast(d,{k:1,ref:-1})
            if k not in ['baseCV','moderate']:
                results[k+'-moderate']=contrast(d,{k:1,'moderate':-1})
        for k in ['moderate','strong','pure','motion','rank','weak','single']:
            rhat[k]=split(d[k][:,:,1])
            rhat[k+'Diff']=split(stats(d[k])[1]-stats(d['base'])[1])
        for k in ['moderate','strong','pure']:
            for ref in ['Pair','Diag']:
                results[k+'-'+ref]=contrast(d,{k:1,k+ref:-1})
        rows[s]=dict(results=results,overlap={k:float(stats(t)[3]) for k,t in d.items()},
                     rhat=rhat,acceptance=raw['rates'].mean(0).tolist(),residual=float(abs(d['base'][:,:,0]).max()),
                     local=local.mean(0).tolist(),localMaxGradientError=float(local[:,-1].max()))
    agg={k:group([r['results'][k]['value'] for r in rows.values()]) for k in rows[s]['results']}
    for k,v in agg.items():
        if '-' in k or k in names: print(k,np.round(v['pooled'],4),flush=True)
    return dict(beta={k:v.tolist() for k,v in beta.items()},runs=rows,summary=agg)
if __name__=='__main__':
    data=analyze()
    file=root/'report.json'
    if file.exists():
        def check(x,y):
            if isinstance(x,dict):
                assert set(x)==set(y)
                for k in x:check(x[k],y[k])
            else:np.testing.assert_allclose(x,y,rtol=0,atol=1.e-7)
        check(json.loads(file.read_text()),json.loads(json.dumps(data)))
    else:file.write_text(json.dumps(data,indent=2,allow_nan=False))
