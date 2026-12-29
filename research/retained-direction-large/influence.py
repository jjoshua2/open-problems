"""Sensitivity to whole chains, halves and the largest draw. Do not change any estimate."""
import json
from pathlib import Path
import numpy as np
from assess import estimate,jk
def screens(n):
    fit=json.load(open(f'fit-{n}.json'))['fits']
    c=.5*np.array(fit['history'][-1]['coef'])
    c[0]+=.5
    obs=[]
    for f in sorted(Path('sp').glob(f'half{n}-*.npz')):
        z=np.load(f)
        x,y=z['X'],z['Y']/n
        h=x@c;g=y@c
        a=x[...,0];b=y[...,0]
        def effect(s):
            va,ua,ra=estimate(h[:,s],g[:,s])
            vb,ub,rb=estimate(a[:,s],b[:,s])
            d=va-vb
            deltas=np.array(ra['chain_means'])-np.array(rb['chain_means'])
            return dict(all=jk(d),leave_chain_range=[d[1:].min(),d[1:].max()],
                        lower_chains=int((deltas<0).sum()),per_chain=deltas.tolist(),median_chain=np.median(deltas),
                        max_linearized_draw=np.max(abs(ua-ub))/ua.size)
        obs.append(dict(source=f.name,complete=effect(slice(None)),first_half=effect(slice(0,h.shape[1]//2)),
                        second_half=effect(slice(h.shape[1]//2,None))))
    return obs
if __name__=='__main__':
    results={}
    for n in (64,96):
        results[n]=screens(n)
        for a in results[n]:
            d=a['complete']
            print(a['source'],d['lower_chains'],'of 32 lower',np.round(1.e6*np.array([*d['leave_chain_range'],a['first_half']['all'][0],a['second_half']['all'][0],d['median_chain'],d['max_linearized_draw']]),2))
    Path('influence.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
