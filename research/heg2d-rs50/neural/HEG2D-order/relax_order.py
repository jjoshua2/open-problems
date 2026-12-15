# SPDX-License-Identifier: Apache-2.0
"""Unconstrained classical relaxation and small-oscillation frequencies."""
from lattice_order import *
import math
from numba import njit
from nodebase import CONST,W,R,RG
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
@njit(cache=True)
def value(y):
    x=y.reshape(26,2)
    grad=np.zeros((26,2));v=CONST
    for i in range(1,26):
        for j in range(i):
            a=x[i,0]-x[j,0];b=x[i,1]-x[j,1]
            a-=np.rint(a);b-=np.rint(b)
            for u in range(len(R)):
                r=a+R[u,0];s=b+R[u,1]
                t=r*r+s*s
                if t>3.2:continue
                z=np.sqrt(t)
                E=math.erfc(3.5*z)/z
                v+=E
                d=-(E+7/np.sqrt(np.pi)*np.exp(-12.25*t))/t
                grad[i,0]+=d*r;grad[j,0]-=d*r
                grad[i,1]+=d*s;grad[j,1]-=d*s
    for k in range(len(W)):
        phase=x[:,0]*RG[k,0]+x[:,1]*RG[k,1]
        c=np.cos(phase);s=np.sin(phase)
        re=c.sum();im=s.sum()
        v+=W[k]*(re*re+im*im)
        for i in range(26):
            d=2*W[k]*(im*c[i]-re*s[i])
            grad[i,0]+=d*RG[k,0];grad[i,1]+=d*RG[k,1]
    return v,grad.ravel()
def spectrum(x):
    y=x.ravel()
    E,g=value(y)
    np.testing.assert_allclose(E,potential(x),atol=1e-9,rtol=0)
    eps=1.e-6
    H=np.stack([(value(y+h)[1]-value(y-h)[1])/(2*eps) for h in np.eye(52)*eps])
    l=np.linalg.eigvalsh((H+H.T)/2)/L**3
    return dict(energy=1e6*E/(26*L),maxgrad=max(abs(g)),negative=int((l< -1e-11).sum()),modes=l.tolist(),
        zero_point=1e6*np.sqrt(np.maximum(0,l[l>1e-11])).sum()/(2*26) if min(l)>-1.e-11 else None)
def relax(i):
    rng=np.random.default_rng(765300+i)
    if i<64:x=rng.random((26,2))
    else:
        name='oblique' if i<80 else 'square'
        from crystal_order import sites
        x=sites(name)[0]+rng.normal(size=(26,2))*.012
    sol=minimize(value,x.ravel(),method='L-BFGS-B',jac=True,options=dict(ftol=1e-15,gtol=1e-7,maxiter=800))
    return sol.x.reshape(26,2)%1.,sol.fun*1e6/(26*L),max(abs(sol.jac))
if __name__=='__main__':
    from crystal_order import sites
    records={tag:spectrum(sites(tag)[0]) for tag in ('oblique','square')}
    with ProcessPoolExecutor(5) as pool:
        x,e,g=map(np.array,zip(*pool.map(relax,range(96))))
    records['best']=spectrum(np.ascontiguousarray(x[np.argmin(e)]))
    for k,v in records.items():print(k,v['energy'],v['negative'],v['zero_point'],v['modes'][:4],flush=True)
    print(np.unique(e.round(3),return_counts=True),max(g))
    np.savez(root/'relax.npz',x=x,e=e,g=g)
    (root/'phonons.json').write_text(json.dumps(records,indent=2))
