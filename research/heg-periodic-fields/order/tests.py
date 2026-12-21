"""Independent checks on low-order contractions and conditional ring counting."""
from spatial import calc,root
import numpy as np,json
from four import feat
from shell import moments
from itertools import permutations
from cage import compute_stats
rng=np.random.default_rng(47017)
n=12;L=np.sqrt(n*np.pi);X=rng.uniform(0,L,size=(n,2))
def check():
    dx=X[:,None]-X[None,:];dx-=L*np.rint(dx/L)
    r=np.linalg.norm(dx,axis=-1)
    z=(dx[:,:,0]+1j*dx[:,:,1])/np.where(r>0,r,1.)
    t=np.clip(3.3-r,0,1);u=r*r*np.sqrt(3)/(2*np.pi)
    w=u**3*np.exp(3-3*u)*t**3*(10-15*t+6*t**2)
    i,j,k,l=np.array(list(permutations(range(n),4))).T
    b=feat(X.reshape(1,-1))[0,:,0]
    a=calc(X.reshape(1,-1))
    err=0.
    for spin in range(2):
        s=np.where(np.arange(n)<n//2,1.,-1.) if spin else np.ones(n)
        v=w*s[:,None]*s[None,:]
        for m in (0,1,2):
            val=np.sum(v[i,j]*v[i,k]*v[i,l]*((z[i,j]*np.conj(z[i,k]))**m).real)
            err=max(err,abs(val-b[spin*5+m]))
        for m in ([2] if spin else [2,6]):
            q=v*z**m
            d=(q[i,j]*np.conj(q[k,l])).real/(36*n)
            key='s' if spin else ('h' if m==6 else 'c')
            err=max(err,abs(d.sum()-a[key+'_distinct'][0]),abs(d[r[i,k]<3.3].sum()-a[key+'_lt33'][0]))
    assert err<1e-8,err
    # For a proper larger 2D cell, check the separate image-aware implementation.
    test=rng.uniform(0,11.,size=(42,2))
    err2=max(abs(moments(np,test,np.sqrt(42*np.pi))-feat(test.reshape(1,-1))[0,:2,0]))
    # Explicit angular ring count under a model with arbitrary dependence on p.
    tabs=[]
    for a0,b0 in [(.7,1.3),(1.,1.),(.12,.9)]:
        row=[]
        for m in range(64):
            z=[(m>>i)&1 for i in range(6)]
            val=np.exp(.3*sum(z)**2)*a0**sum(z[i]*z[(i+1)%6] for i in range(6))*b0**sum(z[i]*z[i+3] for i in range(3))
            row.append(val)
        tabs.append(row)
    e=max(abs(y).max() for k,y in compute_stats(np.array(tabs)).items() if k.endswith('_delta'))
    assert e<1e-10 and err2<1e-8,(e,err2)
    return dict(explicit=err,portable=err2,ring=e)
if __name__=='__main__':
    a=check();print(a)
    (root/'tests.json').write_text(json.dumps(a,indent=1))
