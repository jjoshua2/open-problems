# SPDX-License-Identifier: Apache-2.0
"""Integer closure, multiplicity, distinct-triple trace and signed weighted contractions."""
import numpy as np
from pathlib import Path
from crossfit import Values
from mesh33 import mesh,merge,Basis,geometry
from paths import eq,compact


def oracle(n):
    b=mesh(n)
    rng=np.random.default_rng(96540000+n)
    L=geometry(n)[0]
    x=rng.uniform(-.5,.5,(3,n,2))@L
    old=Basis(n,cut=1.3,mesh=n)
    v=Values(b)
    e=b.ev(x)
    eq(e[:,:,0],v(x),1.e-9)
    eq(e[:,:,2:].reshape(3,len(b.names),n,2).sum(2),0.,1.e-9)
    scale=rng.normal(size=len(b.names))
    u=b.ev(x,scale)
    err=np.max(abs(np.einsum('ijk,j->ik',e,scale)-u))
    assert err<1.e-8
    z=merge(old,b)
    a=rng.normal(size=len(old.names))
    eq(u+old.ev(x,a),z.ev(x,np.r_[a,scale]),1.e-8)
    new=x.copy()
    new[:,0]+=L[1]
    eq(u,b.ev(new,scale),1.e-8)
    eq(u,b.ev(x+[.32,.87],scale),1.e-8)
    r=b.ev(-x,scale)
    r[:,2:]*=-1
    eq(u,r,1.e-8)
    perm=rng.permutation(n)
    r=b.ev(x[:,perm],scale)
    eq(r[:,2:].reshape(3,n,2),u[:,2:].reshape(3,n,2)[:,perm],1.e-8)
    # Enumerate every ordered choice with a separate modular lookup, including equal legs.
    star=np.array([[12,-2],[-8,12],[4,10]] if n==128 else [[8,0],[0,8],[8,8]])
    skip=(b.g[:,None]==np.vstack([star,-star])).all(2).any(1)
    assert np.array_equal(skip,b.omit)
    pick=np.where(~skip)[0]
    index=np.full((129,129),-1,dtype=int)
    index[tuple((b.g[pick]+64).T)]=pick
    A,B=np.meshgrid(pick,pick)
    C=index[tuple((64-b.g[A]-b.g[B]).transpose(2,0,1))]
    T=np.stack([v[C>=0] for v in [A,B,C]],axis=1)
    neg=np.array([index[tuple(64-k)] for k in b.g])
    s=np.sort(T,axis=1)
    r=np.sort(neg[T],axis=1)
    def codes(q):
        return q@np.array([len(b.g)**2,len(b.g),1])
    labels,counts=np.unique(np.minimum(codes(s),codes(r)),return_counts=True)
    indices=codes(b.term[:,1:]).argsort()
    np.testing.assert_array_equal(labels,codes(b.term[indices,1:]))
    np.testing.assert_array_equal(counts,b.coef[indices]*12*n*n)
    assert counts.sum()==b.total
    # Independent complex exponential sum, trace after removing equal-particle terms.
    g=np.linalg.norm(geometry(n)[1]['Bragg'][0])
    q2=(b.q*b.q).sum(1)
    bins=np.minimum(12,np.searchsorted(np.arange(1,14)/10,np.sqrt(q2)/g+1.e-12,side='right'))
    assert np.array_equal(bins,b.bins)
    for i,h,l,k in b.term:
        assert b.names[i]=='shape_'+'_'.join(map(str,sorted(bins[[h,l,k]])))
    i,h,l,k=b.term.T
    legs=np.c_[h,l,k]
    lap=[]
    for x0,row in zip(x,e):
        rho=np.exp(1j*x0@b.q.T).sum(0)
        R=np.real(rho[legs].prod(1))
        pair=abs(rho[legs])**2
        q=q2[legs]
        distinct=R-pair.sum(1)+2*n
        tr=-q.sum(1)*distinct-2*(q*(pair-n)).sum(1)
        val=np.bincount(i,b.coef*R)
        ref=np.bincount(i,b.coef*tr)
        eq(val,row[:,0],1.e-9)
        eq(ref,row[:,1],1.e-8)
        lap.append(max(abs(row[:,1]-ref)))
    # Signed scalar combination using the values-only implementation.
    d=np.eye(2*n).reshape(-1,n,2)*.00075
    y=x[0]+np.vstack([j*d for j in (-2,-1,1,2)])
    A,B,C,D=(v(y)@scale).reshape(4,-1)
    gradient=(A-8*B+8*C-D)/(12*.00075)
    eq(gradient,u[0,2:],1.e-6)
    return dict(tag=b.tag,groups=len(b.names),terms=len(i),ordered=b.total,
        repeated=int((counts==6).sum()),weighted=err,trace=max(lap),
        gradient=max(abs(gradient-u[0,2:])),seed=96540000+n)


if __name__=='__main__':
    result={str(n):oracle(n) for n in [64,128]}
    print(result)
    compact(Path('shape33/geometry.json'),result)
