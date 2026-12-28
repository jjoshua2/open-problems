# SPDX-License-Identifier: Apache-2.0
"""Contractions of two concentric angular environments, including mixed products."""
from pathlib import Path
from functools import lru_cache
from itertools import combinations_with_replacement
import ctypes as ct
import numpy as np

from angular import A2,CAP,geometry,background
from wide import schema4,Wide
from innerdirect import Short
from train import sha,compact

DIR=Path('range12/data')
TMP=Path('work/range12')
S=.72
BASIS=('same','short','joint','mixed')


def encode(row):
    return [(1 if m>=0 else -1)*(1+21*s+3*abs(m)+p) for m,p,s in row]+[0]*(4-len(row))


@lru_cache(maxsize=1)
def schema():
    _,labels,_,_=schema4()
    rows=[]
    for s in (0,1):
        for label in labels:
            rows.append(tuple((*map(int,j.split('/')),s) for j in label.split()))
    axes=len(rows)//2
    ends=[len(rows)]
    for degree in [2,3,4]:
        fields=[(m,p,s) for m in range(-6,7) for p in range(5-degree) for s in (0,1)]
        for z in combinations_with_replacement(fields,degree):
            if sum(a for a,_,_ in z) or len(set(c for _,_,c in z))<2:
                continue
            if degree>2 and sum(b for _,b,_ in z)>4-degree:
                continue
            conj=tuple(sorted((-m,p,s) for m,p,s in z))
            if z<=conj:
                rows.append(z)
        ends.append(len(rows))
    def canon(z):
        return min(tuple(sorted(z)),tuple(sorted((-m,p,s) for m,p,s in z)))
    assert axes==597 and len(set(map(canon,rows)))==len(rows)
    codes=np.array([encode(z) for z in rows],dtype=np.int32)
    assert codes.shape==(len(rows),4) and abs(codes).max()<=42
    labels=[' '.join(f'{m}/{p}/{s}' for m,p,s in z) for z in rows]
    return codes,labels,axes,ends


class Coupled:
    def __init__(self,n):
        self.n=n
        self.cell,self.inv=geometry(n)
        self.bg=background(n)
        self.codes,self.labels,self.axes,self.ends=schema()
        self.fn=ct.CDLL(str((TMP/'two.so').resolve())).two
        i,v,d=ct.c_int,ct.c_void_p,ct.c_double
        self.fn.argtypes=[i,i,i,v,i,v,v,v,v,d,d,v,v,i]
        self.fn.restype=None

    def __call__(self,x,order=0,w=None):
        x=np.ascontiguousarray(x,dtype=np.float64)
        assert x.ndim==3 and x.shape[1:]==(self.n,2) and np.isfinite(x).all() and order in (0,1,2)
        k=len(self.codes)
        count=k
        if w is not None:
            w=np.ascontiguousarray(w,dtype=np.float64)
            assert order and w.ndim==2 and w.shape[1]==k and np.isfinite(w).all()
            count=len(w)
        shape=(len(x),count,2*self.n+2) if order else (len(x),count)
        if np.prod(shape)*8>750.e6:
            raise MemoryError('Reduce the point batch')
        z=np.empty(shape,dtype=np.float64)
        ptr=lambda v:v.ctypes.data
        self.fn(len(x),self.n,k,ptr(self.codes),count,None if w is None else ptr(w),
                ptr(x),ptr(self.cell),ptr(self.inv),A2,S,ptr(self.bg),ptr(z),order)
        assert np.isfinite(z).all()
        return z


def reference(a,x):
    # Independent complex field evaluation on the complete coordinate matrix.
    delta=(x[None]-x[:,None])@a.inv
    y=(delta-np.rint(delta))@a.cell
    z=(y[:,:,0]+1j*y[:,:,1])/np.sqrt(A2)
    fields=[np.ones(len(x))]
    for scale in (1,S):
        u=np.abs(z/scale)**2
        r=u**2*(np.maximum(0,4-u)/3)**3*np.exp(1-u)
        for m in range(7):
            for p in range(3):
                fields.append((r*(u-1)**p*np.exp(1j*m*np.angle(z))).sum(1)
                              -(scale**2*a.bg[p] if m==0 else 0.))
    index=np.array(fields)
    return np.where(a.codes[:,:,None]<0,index[abs(a.codes)].conj(),
                    index[abs(a.codes)]).prod(1).sum(1).real


def err(x,y,eps=3.e-8):
    v=np.max(abs(x-y)/(1+abs(y)))
    assert v<eps,(v,eps)
    return v


def test(n):
    from innerdirect import State
    a=Coupled(n)
    print('cumulative terms',a.ends,flush=True)
    rng=np.random.default_rng(72000000+n)
    x=State(n,'G',0).parent.guarded(rng,4)
    x[1]=x[0,rng.permutation(n)]+rng.integers(-2,3,size=(n,2))@a.cell+1.25
    x[2,2]=x[2,1]
    x[3,1]=x[3,2]+[2*S*np.sqrt(A2),0.]
    z=a(x,2)
    w=rng.normal(0.,.00025,(3,len(a.labels)))
    d=a(x,2,w)
    r=dict(count=a.ends,values=err(a(x),z[:,:,0]),first=err(a(x,1)[:,:,2:],z[:,:,2:]),
           reference=err(z[:,:,0],np.array([reference(a,u) for u in x])),
           original=err(z[:,:597],Wide(n)(x,2)),short=err(z[:,597:1194],Short(n)(x,2)),
           weighted=err(d,w@z),weightedFirst=err(a(x,1,w)[:,:,2:],d[:,:,2:]),
           translation=err(d[:,:,2:].reshape(4,-1,n,2).sum(2),0.),
           symmetry=err(z[0,:,:2],z[1,:,:2]),contact=err(z[2,:,4:6],z[2,:,6:8]))
    stencils=[]
    e=np.eye(2*n).reshape(-1,n,2)
    for h in (.001,.0005):
        l,m,p,q=[a(x[0]+j*h*e)@w.T for j in (-2,-1,1,2)]
        g=(l-8*m+8*p-q).T/(12*h)
        tr=(-l+16*m-30*d[0,:,0]+16*p-q).sum(0)/(12*h*h)
        stencils.append(dict(h=h,g=err(g,d[0,:,2:],3.e-6),lap=err(tr,d[0,:,1],3.e-5)))
    r.update(stencils=stencils)
    print(n,r,flush=True)
    return r


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    compact(DIR/'controls.json',{n:test(n) for n in [64,128]})
