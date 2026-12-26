"""Compare serialized trials with explicit product-rule Fourier derivatives."""
import hashlib
from itertools import combinations
import numpy as np
from report31 import archived,Gas,Plane
from stats31 import write


def explicit(b,x,v):
    # Direct complex exponentials and per-electron product rule. No mode recurrence
    # or reduction to density products for the derivative cross terms.
    q=b.g@b.B
    phase=np.exp(1j*(q@x.T))
    rho=phase.sum(1)
    J,lap=0.,0.
    grad=np.zeros_like(x)
    for i in range(0,len(b.term),128):
        sl=slice(i,i+128)
        c=b.coef[sl]*v[b.term[sl,0]]
        f=[]
        for k in b.term[sl,1:].T:
            z=phase[k]
            h=q[k].copy()
            h[k<0]=0
            u=rho[k].copy()
            u[k<0]=1.
            d=1j*z[:,:,None]*h[:,None,:]
            f.append((u,d,-np.square(h).sum(1)*u))
        prod=c*np.prod([u for u,_,_ in f],axis=0)
        J+=prod.real.sum()
        for j,(_,d,t) in enumerate(f):
            a=c*f[(j+1)%3][0]*f[(j+2)%3][0]
            grad+=(d*a[:,None,None]).real.sum(0)
            lap+=(a*t).real.sum()
        for j,k in combinations(range(3),2):
            a=c*f[3-j-k][0]
            lap+=2*(a*np.sum(f[j][1]*f[k][1],axis=(1,2))).real.sum()
    return np.r_[J,lap,grad.ravel()]


def one(p,t):
    def state(key):
        if p=='G':
            return Gas(128,t,'gasP',key,31)
        return Plane(128,t,'polar',key,True,31)
    src=next(a for a in archived('fixtures') if a['t']==t and a['case']=='fresh')
    x=np.array(src['x'],np.float64)
    assert hashlib.sha256(x.tobytes()).hexdigest()==src['sha256']
    old=state('grid'+p+'128r31D')
    a=old.ev(x[None],2)
    assert a[0,1]!=0
    tests={}
    for suffix in ('Pool','Away','Cross'):
        key='guide31'+p+suffix
        new=state(key)
        np.testing.assert_array_equal(old.p,new.p)
        assert old.basis.names==new.basis.names
        u=explicit(old.basis,x,new.w-old.w)
        b=new.ev(x[None],2)
        assert b[0,1]==a[0,1]
        predicted=-old.K*(u[1]+u[2:]@(2*a[0,5:]+u[2:]))
        diff=np.r_[b[0,0]-a[0,0],b[0,2]-a[0,2],b[0,5:]-a[0,5:]]
        err=abs(diff-u)
        values=[err[0],err[1],err[2:].max(),abs((new.kinetic(b)-old.kinetic(a))[0]-predicted)]
        tests[suffix]=values
        print(key,t,values,flush=True)
        assert max(values)<1.e-6
    return tests


if __name__=='__main__':
    write('models',dict(fields=['log','lap','score','kinetic'],tests={
        p+'1'+str(t):one(p,t) for p in 'GC' for t in (0,1)}))
