# SPDX-License-Identifier: Apache-2.0
"""Integrated coordinate response for normalized charge and spin pairs."""
import numpy as np
from ctypes import CDLL,c_int,c_void_p
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from flow_fit import DEN,coulomb,gram,potential
from cache_signed import trainids,earlier,test,hold
from cache_multi import test as first,hold as last
root=Path('response2')
old=Path('signed')
archive=earlier+test+hold
confirm=[643751,643752]
new=first+last+confirm
def src(s):return (root if s in new else old)/f'base{s}.npz'
def frequencies():
    low=sorted([(i,j) for i in range(1,6) for j in range(i+1) if i*i+j*j<=32],reverse=True)
    high=sorted([(i,j) for i in range(1,10) for j in range(i+1) if 32<i*i+j*j<=80],key=lambda v:v[0]**2+v[1]**2)
    return np.array([(spin,i,j) for spin in (0,1) for i,j in low+high])
modes=frequencies()
M=len(modes)
Q=M//2
scale=(2*np.pi)**2*(modes[:,1:]**2).sum(1)
def table():
    waves=[];ids=[]
    for i,(sp,a,b) in enumerate(modes):
        points=sorted({(u*x,t*y) for x,y in [(a,b),(b,a)] for u in (-1,1) for t in (-1,1) if u*x>0 or (u*x==0 and t*y>0)})
        for x,y in points:
            waves.append([x*2*np.pi,y*2*np.pi,1-2*sp,1/len(points)])
            ids.append(i)
    return np.array(waves),np.array(ids,np.int32)
waves,ids=table()
fn=CDLL(str((root/'kernel.so').resolve())).power_kernel
fn.argtypes=[c_int]*4+[c_void_p]*9
fn.restype=None
def fields(x,v,p=None):
    x=np.ascontiguousarray(x,dtype=float)
    v=np.ascontiguousarray(v,dtype=float)
    n=len(x)
    assert x.shape==(n,26,2) and v.shape==(n,52)
    nc=M if p is None else 1
    coef=np.ascontiguousarray((np.ones(M) if p is None else p)/scale,dtype=float)
    assert coef.shape==(M,)
    f=np.zeros((n,M));g=np.zeros((n,M,52))
    h=np.zeros((n,nc,52,52));d=np.zeros_like(h)
    fn(n,len(waves),M,nc,*(a.ctypes.data for a in (waves,ids,coef,x,v,f,g,h,d)))
    return f,g,h,d
def data(s):
    with np.load(src(s)) as z:return tuple(z[k] for k in ['x','u','v','e','w','log'])
def pad(t):
    a,p=np.split(t,2)
    assert len(p)<=M
    return np.r_[np.pad(a,(0,M-len(a))),np.pad(p,(0,M-len(p)))]
base=pad(np.load(old/'power.npz')['both'])
def advance(row,t):
    x,u,v,e,w,log=row
    a,p=np.split(t,2)
    assert abs(p).sum()<.48
    f,G,h,d=fields(x,v,p)
    b=a@G
    y=x+((p/scale)@G).reshape(x.shape)
    A=np.eye(52)+h[:,0]
    det,l=np.linalg.slogdet(A)
    assert np.all(det==1)
    inv=np.linalg.inv(A)
    r=(inv@(u+b)[...,None])[...,0]
    delta=(inv*d[:,0]).sum((1,2))
    vy=potential(y)
    E=e+1e6*(((r*r-u*u-2*v*b).sum(1)-delta)/DEN+vy-w)
    return y,r,(A@v[...,None])[...,0],E,vy,log+l+2*(f@a)
def deriv(row):
    x,u,v,e,w,log=row
    F,G,h,d=fields(x,v)
    lin,quad=coulomb(x,(G/scale[:,None]).transpose(0,2,1))
    tr=np.trace(h,axis1=2,axis2=3)
    dg=np.trace(d,axis1=2,axis2=3)
    hu=(h@u[:,None,:,None])[...,0]
    a,b=h.reshape(len(x),M,-1),d.reshape(len(x),M,-1)
    hd=gram(a,b)
    l=np.concatenate([2*F,tr],axis=1)
    ll=np.zeros((len(x),2*M,2*M))
    ll[:,M:,M:]=-gram(a,a)
    c=np.zeros_like(l)
    c[:,:M]=2*(G*(u-v)[:,None]).sum(2)/DEN
    c[:,M:]=lin-(2*(hu*u[:,None]).sum(2)+dg)/DEN
    cc=np.zeros_like(ll)
    cc[:,:M,:M]=2*gram(G,G)/DEN
    cc[:,:M,M:]=-4*gram(G,hu)/DEN
    cc[:,M:,:M]=cc[:,:M,M:].transpose(0,2,1)
    cc[:,M:,M:]=quad+(6*gram(hu,hu)+hd+hd.transpose(0,2,1))/DEN
    return l,ll,1e6*c,1e6*cc
def block(row,sl):return tuple(a[sl] for a in row)
def parts(row,fn,size):
    return tuple(map(np.concatenate,zip(*(fn(block(row,slice(i,i+size))) for i in range(0,len(row[0]),size)))))
def check():
    import fit_power as ref
    row=block(data(trainids[0]),slice(0,5))
    x,u,v=row[:3]
    f,g,h,d=fields(x,v)
    gr,hr,dr=ref.orbits(x,v)
    for t,r in [(g[:,:17]/scale[:17,None],gr),(h[:,:17],hr),(d[:,:17],dr)]:
        np.testing.assert_allclose(t,r,atol=1.e-10,rtol=0)
    l,ll,c,cc=deriv(row)
    rng=np.random.default_rng(19)
    for _ in range(3):
        t=rng.normal(size=2*M)*.05
        def val(h):
            z=advance(row,t*h)
            return np.stack([z[5]-row[5],z[3]-row[3]],1)
        eps=.008
        a,b,r,s=[val(eps*j) for j in (1,-1,.5,-.5)]
        first=(8*(r-s)-(a-b))/(6*eps)
        second=(16*(r+s)-(a+b))/(3*eps**2)
        for y,pred in [(first,np.c_[l@t,c@t]),(second,np.c_[t@ll@t,t@cc@t])]:
            print(np.max(abs(y-pred),0),flush=True)
            np.testing.assert_allclose(y,pred,atol=1e-5,rtol=2.e-5)
if __name__=='__main__':
    print(M,Q)
    check()
