# SPDX-License-Identifier: Apache-2.0
"""Fit solely on the four training ensembles, with controls in nested subspaces."""
import numpy as np
from pathlib import Path
out=Path('signed')
def fit(ids):
    rows=[np.load(out/f'fit{i}.npz') for i in ids]
    f,h,c=[np.mean([a[k] for a in rows],0) for k in ('forces','h','cov')]
    f=f.mean(0)
    r=h+.15*np.diag(h.diagonal())+20*c
    assert np.linalg.eigvalsh(r).min()>0
    def restrict(M):
        return -M@np.linalg.solve(M.T@r@M,M.T@f)
    A,B=np.split(np.eye(24),2,axis=1)
    models=dict(joint=restrict(np.eye(24)),amplitude=restrict(A),shift=restrict(B),
                tied=restrict(B-A/np.sqrt(26)))
    # Of the twelve selected orbits, these three have a common axial
    # charge wave (3,0). Chosen on the full training set only.
    axial=B[:,[7,10,11]]
    models['axial']=restrict(axial)
    models['shared']=restrict(axial.sum(1,keepdims=True))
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
        print(name,'norm',abs(v[12:]).sum(),'std logw',np.sqrt(v@c@v),'expected',v@(f+.5*h@v),'loo',np.round(q,5))
    print('joint',models['joint'])
    if (out/'models.npz').exists():
        ref=dict(np.load(out/'models.npz'))
        for tag,v in models.items():np.testing.assert_allclose(ref[tag],v,atol=1e-9,rtol=0)
    else:np.savez(out/'models.npz',**models)
if __name__=='__main__':main()
