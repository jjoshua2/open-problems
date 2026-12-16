# SPDX-License-Identifier: Apache-2.0
"""Exact Jacobi construction, general-dimensional moment check and size controls."""
from extend import cells,model
from kernel35 import *
import carrier
from functools import lru_cache
from itertools import accumulate
from math import factorial

@lru_cache(None)
def jacobi(m,d=2):
    c=[Fraction(1)]
    for j in range(m):
        c.append(-c[-1]*(m-j)*(m+d+3+j)/((d+j+1)*(j+1)))
    # Exact convolution and integration in the monomial basis.
    coeff=[Fraction(0)]*(2*m+3)
    for i,a in enumerate(c):
        for j,b in enumerate(c):
            for k,z in enumerate([1,-2,1]):
                coeff[i+j+k]+=a*b*z
    def B(s,t):return Fraction(factorial(s-1)*factorial(t-1),factorial(s+t-1))
    for j in range(1,m+1):
        assert sum(a*B(d+j+i,3) for i,a in enumerate(c))==0
    moment=sum(a/(i+d) for i,a in enumerate(coeff))
    assert moment==B(d,m+3)/comb(m+d,m)
    h=[Fraction(0)]+[a/(i+1) for i,a in enumerate(coeff)]
    h[0]=-sum(h)
    for step in range(3):
        assert sum(h)==0
        h=list(reversed(list(accumulate(reversed(h[1:])))))
    return Poly(np.array(c,float)),Poly(np.array(h,float)),float(moment)

def control(x,k,m,radius=1.):
    n,r,up,L=box(anchor(k))
    i,j=np.triu_indices(n,1)
    gamma=np.where((i<up)==(j<up),1/3,1.)
    v=x[:,i]-x[:,j]
    v-=np.rint(v)
    R=np.linalg.norm(v,axis=-1)
    a=np.minimum(2*R/radius,1)
    p,h,_=jacobi(m)
    grad=gamma*L*((1-a)*p(a))**2/np.maximum(R,1e-30)
    return (gamma*L*radius/2*h(a)*(a-1)**3).sum(1),aggregate(n,i,j,grad[:,:,None]*v)

labels=['m4','m2','m3','m5','m6','fixed_radius']
def diffs(x,k,ref=None):
    n,r,up,L=box(k)
    t=r/15
    a=[control(x,k,m) for m in [4,2,3,5,6]]+[control(x,k,4,np.sqrt(min(1,21/n)))]
    return [(t-np.sqrt(t))*(v-v[...,:1]) for v in [np.stack(s,axis=-1) for s in zip(*a)]]

def report(k,z):
    saved=np.load('repeat/'+k+'_arms.npz')['z']
    np.testing.assert_allclose(z[:,:,:,0],saved[[0,5,7]].transpose(1,2,0,3),atol=1e-7,rtol=0)
    d={}
    for m,name in enumerate(['base','rec','rec_fix']):
        d[name]={j:change(z[:,:,m,i],z[:,:,m,0],True) for i,j in enumerate(labels) if i and not(j=='fixed_radius' and k==cells[0])}
        print(k,name,np.round([s['gain'] for s in d[name].values()],2).ravel(),flush=True)
    return d

def run(k):
    raw=raw_data(k,'repeat')['rows']
    f=raw.reshape(-1,raw.shape[-1])
    prev=carrier.deltas
    try:
        carrier.deltas=diffs
        z=np.vstack([carrier.batch2(k,f[i:i+32]) for i in range(0,len(f),32)])
    finally:
        carrier.deltas=prev
    z=z.reshape(*raw.shape[:2],3,len(labels),2)
    np.savez_compressed('cache/'+k+'_degree.npz',z=z)
    return report(k,z)

def check():
    for d in (1,2,3):
        for m in range(11):jacobi(m,d)
    np.testing.assert_allclose(poly.coef,jacobi(4)[1].coef,atol=1e-9)
    assert jacobi(4)[2]==1/840
    for k in cells:
        n,r,up,L=box(k)
        x=np.random.default_rng(n).random((4,n,2))
        v=np.random.default_rng(n+1).normal(size=x.shape)/n
        h=1.e-5
        fd=(diffs(x+h*v,k)[0]-diffs(x-h*v,k)[0])/(2*h)
        np.testing.assert_allclose(fd,np.einsum('ni,nij->nj',v.reshape(len(x),-1),diffs(x,k)[1]),atol=2e-5)

if __name__=='__main__':
    check()
    save('degree.json',{k:run(k) for k in cells})
