# SPDX-License-Identifier: Apache-2.0
"""Restrict the physical charge-power response to specific subspaces."""
import numpy as np
from pathlib import Path
out=Path('signed')
def fit(ids):
    rows=[np.load(out/f'powerfit{i}.npz') for i in ids]
    f,h,c=[np.mean([a[k] for a in rows],0) for k in ('forces','h','cov')]
    f=f.mean(0)
    r=h+.15*np.diag(h.diagonal())+20*c
    assert np.linalg.eigvalsh(r).min()>0
    def restrict(M):
        return -M@np.linalg.solve(M.T@r@M,M.T@f)
    A,B=np.split(np.eye(34),2,axis=1)
    models=dict(k3=restrict(B[:,[11]]),power=restrict(B),both=restrict(np.eye(34)),
                poweramp=restrict(A),k3both=restrict(np.column_stack([A[:,11],B[:,11]])))
    return models,f,h,c
def main():
    ids=list(range(642817,642821))
    models,f,h,c=fit(ids)
    for name,v in models.items():
        q=[]
        for i in ids:
            u=fit([s for s in ids if i!=s])[0][name]
            _,a,b,_=fit([i])
            q.append(u@(a+.5*b@u))
        print(name,'norm',abs(v[17:]).sum(),'std logw',np.sqrt(v@c@v),'expected',v@(f+.5*h@v),'loo',np.round(q,5))
    print('both',models['both'],'power',models['power'][17:],'k3',models['k3'][28])
    if (out/'power.npz').exists():
        ref=dict(np.load(out/'power.npz'))
        for tag,v in models.items():np.testing.assert_allclose(ref[tag],v,atol=1e-9,rtol=0)
    else:np.savez(out/'power.npz',**models)
if __name__=='__main__':main()
