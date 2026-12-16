# SPDX-License-Identifier: Apache-2.0
"""Convex optimization of overlap in an existing, capped sampling family."""
from arc_angular import corr
from arc_score import *
from scipy.optimize import minimize
from scipy.special import softmax
def features_for(name):
    t,p=sources(name)
    x=positions(t['rows'].reshape(-1,106),26)[0]
    f=prev.charges(x)
    from state_capped import _g_shells
    gs=_g_shells(1.,8)
    phase=x@np.vstack(gs).T
    m=np.r_[np.ones(13),-np.ones(13)]
    S=abs((np.exp(1j*phase)*m[None,:,None]).sum(1))**2
    mag=.5*np.add.reduceat(S,np.cumsum([0]+list(map(len,gs[:-1]))),axis=1)
    return np.column_stack([f,corr(x)[0],mag]),f@p
def solve(F,x,y,d):
    # D2(target || alternative) estimated using current draws
    A=F[:,:d]-F[:,:d].mean(0)
    scale=A.std(0)
    A=A/scale
    def obj(b):
        a=A@b
        l=2*(a-x)
        r=2*(2*y-a-x)
        return logsumexp(l)+logsumexp(r)-2*logsumexp(2*(y-x)),2*((softmax(l)-softmax(r))@A)
    limits=[(None,None)]*d
    if d>=9:limits[8]=(-scale[8],0.)
    if d>=10:limits[9]=(-scale[9],scale[9])
    s=minimize(obj,np.zeros(d),jac=True,method='L-BFGS-B',bounds=limits,options=dict(ftol=1e-13,maxiter=1000))
    assert s.success
    return s.x/scale,np.exp(-s.fun)
def run():
    F,x=features_for('far')
    out={}
    z=np.load(root/'far_arms.npz')
    for j in [16,24,28,32,36,40]:
        y=x+.5*z[str(j)+'_fit'][:,:,0].ravel()
        out[j]={}
        for d in [8,9,10,18]:
            b,ess=solve(F,x,y,d)
            print(j,d,round(ess,3),b.round(4),flush=True)
            out[j][d]=dict(b=b,ess=ess)
    return out
if __name__=='__main__':save(root/'overlap.json',run())
