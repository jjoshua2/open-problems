"""Recompute signed hopping on unmodified host amplitudes in down/up order."""
import json,sys
import numpy as np
from work import host_state
from gradient import features
lp=host_state.build('input/state.npz')
nn=np.load('input/state.npz')['nn']
def replay(seed):
    data=np.load(f'diag8-{seed}.npz')
    info=json.loads(str(data['info']))
    rows=np.unique([0,len(data['x'])//2,len(data['x'])-1,np.argmax(abs(data['el']-data['el'].mean()))])
    out=[]
    for idx in rows:
        x=data['x'][idx]
        xs=[x]
        phase=[8.*np.count_nonzero(x==3)]
        for b in (1,2):
            for i in np.flatnonzero(x&b):
                for j in nn[i]:
                    if x[j]&b:continue
                    z=x.copy()
                    z[i]^=b
                    z[j]^=b
                    xs.append(z)
                    lo,hi=sorted([i,j])
                    phase.append(-1.*(-1)**int(np.count_nonzero(x[lo+1:hi]&b)))
        xs=np.array(xs)
        v=lp(np.c_[xs>>1,xs&1])
        r=np.exp(v-v[0])
        assert abs(r.imag).max()<1.e-6
        w=r.real*np.array(phase)
        f=features(xs,np.ones(len(xs)))
        h=w@np.stack([f[k] for k in info['names']],axis=1)
        out.append(dict(row=int(idx),hops=len(w)-1,dE=abs(w.sum()-data['el'][idx]),dH=abs(h-data['h'][idx]).max()))
    print(seed,out)
    assert max(a['dE'] for a in out)<1.e-5 and max(a['dH'] for a in out)<1.e-3
    return out
if __name__=='__main__':
    for seed in sys.argv[1:]:
        json.dump(replay(int(seed)),open('hops-'+seed+'.json','w'),indent=1)
