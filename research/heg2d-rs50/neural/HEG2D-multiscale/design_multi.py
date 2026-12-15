# SPDX-License-Identifier: Apache-2.0
"""Compare subspaces and damping levels on training ensembles only."""
from pathlib import Path
import numpy as np
root=Path('response2')
trainids=list(range(642817,642821))
def moments(stage='full',seeds=trainids):
    z=[dict(np.load(root/f'{stage}{s}.npz')) for s in seeds]
    f,h,c,S=[np.mean([r[k] for r in z],axis=0) for k in ('forces','h','cov','S')]
    gram=[dict(np.load(root/f'gram_{stage}{s}.npz')) for s in seeds]
    K=np.mean([r['K'] for r in gram],0)
    np.testing.assert_allclose(S,np.mean([r['S'] for r in gram],0),atol=1e-12)
    return f.mean(0),h,c,S,K,gram[0]['scale']
def solve(z,n,lam,kind='free',spin=0):
    f,h,c,S,K,scales=z
    m=len(S)
    ix=np.r_[0:n,m//2:m//2+spin]
    P=np.eye(m)[:,ix]
    R=h+lam*(np.diag(np.diag(h))+20/.15*c)
    A,B=np.split(np.eye(2*m),2,axis=1)
    if kind=='free':
        V=np.column_stack([A@P,B@P])
    elif kind=='moment':
        # Preserve expected powers to first order. E[dF] from the
        # transported configurations plus the derivative of their weight.
        C=c[:m,:m]/4

        # K=E[G_i.G_j] from separate training averages.

        X=np.linalg.solve(2*C[np.ix_(ix,ix)],K[np.ix_(ix,ix)]/scales[ix])
        V=B@P+A@P@(np.eye(len(ix))-X)
    elif kind=='static':V=(B+A*(1-1/S))@P
    elif kind=='shift':V=B@P
    elif kind=='amplitude':V=A@P
    elif kind=='diagonal':
        V=(B-A*(np.diag(R[:m,m:])/np.diag(R[:m,:m])))@P
    else:raise ValueError
    T=V.T@R@V
    np.linalg.cholesky(T)
    return -V@np.linalg.solve(T,V.T@f)
def loss(z,x):
    f,h,c=z[:3]
    return x@(f+.5*h@x),np.sqrt(x@c@x),abs(x[len(x)//2:]).sum()
def screen(stage):
    z=moments(stage)
    splits=[(moments(stage,[i for i in trainids if i!=s]),moments(stage,[s])) for s in trainids]
    for n,sp in [(17,0),(38,0),(17,17),(38,38),(0,38)]:
        for kind in ['free','static','diagonal','moment']:
            out=[]
            for l in [.005,.01,.02,.04,.08,.15,.3]:
                try:
                    t=solve(z,n,l,kind,sp)
                    cv=[loss(b,solve(a,n,l,kind,sp))[0] for a,b in splits]
                    out.append([np.mean(cv),l,*loss(z,t),*cv])
                except np.linalg.LinAlgError:continue
            if out:
                best=min(out)
                print(stage,n,sp,kind,np.round(best,3),flush=True)
if __name__=='__main__':
    import sys
    for k in sys.argv[1:]:screen(k)
