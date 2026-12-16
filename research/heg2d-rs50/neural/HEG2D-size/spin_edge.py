# SPDX-License-Identifier: Apache-2.0
"""Explore the discontinuity just beyond the original eight reciprocal shells."""
import numpy as np
from scipy.special import j0
from functools import lru_cache
import sys
from base import *
import wave_score as ws, mode_bank as mb, wave_bank as wb, wave_forecast as wf
import plasma, fix_spin, size_rule as sr
from replay import read

test=['test45p','29','37','test29','test37','test12','29s','37s','test10p']
root=Path('edge')
def transform(q,r,p,key,slope):
    H=float(p['cutoff'])
    x,y=np.polynomial.legendre.leggauss(96)
    d=(x+1)*H/2
    v=p[key]
    c=np.insert(v,1,(3*H**2*v[0]-slope)/H**3)
    return H/r**2*(j0(np.outer(q,d/r))@(y*d*(d-H)**3*np.polynomial.polynomial.polyval(d,c)))

def ideal(q,kf):
    z=np.minimum(q/(2*kf),1.)
    return (2/np.pi)*(np.arcsin(z)+z*np.sqrt(1-z*z))

@lru_cache(None)
def grid(k):
    n,r,u,L=box(k)
    assert n==u
    vec=np.array([(a,b) for a in range(12) for b in range(-11,12) if (a or b>0) and a*a+b*b>13])
    q=2*np.pi*r/L*np.linalg.norm(vec,axis=1)
    vec,q=vec[q<=4],q[q<=4]
    p=wf.trial(k)[1]
    x=fix_spin.construct(k)
    charge=(transform(q,r,x,'u_par',1/3)+transform(q,r,x,'u_anti',1))/2
    pol=transform(q,r,p,'u_par',1/3)
    def R(kf):
        s=1/ideal(q,kf)
        return -.5*(np.sqrt(s*s+8*r/q**3)-s)
    d=charge-pol
    D=charge*R(2)/R(np.sqrt(2))-pol
    # 2kF of the original balanced and of the target fully polarized liquid.
    Y=q<=2*np.sqrt(2)
    return 2*np.pi*vec,np.column_stack([d*Y,D*Y,d,D])/n

def delta(x,k):
    v,p=grid(k)
    a=x@v.T
    c,s=np.cos(a),np.sin(a)
    C,S=c.sum(1),s.sum(1)
    f=(C*C+S*S-x.shape[1])@p
    g=(2*(c*S[:,None]-s*C[:,None]))@(v[:,:,None]*p[:,None,:]).reshape(len(v),-1)
    return f,g.reshape(len(x),-1,4)

def features(name,x,k):
    f,g,_=mb.changes(x,k,mb.norm_change(name))
    a,b=delta(x,k)
    h=np.array([1,0,mb.basepoint(name)[2],.25,0])
    return np.column_stack([f@h,a]),np.concatenate([(g@h)[:,:,None],b],axis=2)

def make(name):
    # Five independent changes, reusing the validated quadratic estimator.
    folder,k=mb.cases[name]
    raw=np.load(Path(folder,k+'.npz'))['rows']
    ref=np.load(Path(folder,k+'_arms.npz'))['z'][7]
    n,r,up,L=box(k)
    x,u=positions(raw.reshape(-1,raw.shape[-1]),n)
    old=mb.changes
    h=np.array([1,0,mb.basepoint(name)[2],.25,0])
    def ext(y,k,b):
        f,g,v=old(y,k,b)
        a,c=delta(y,k)
        return np.column_stack([f@h,a]),np.concatenate([(g@h)[:,:,None],c],axis=2),v
    try:
        mb.changes=ext
        b=mb.norm_change(name)
        a=np.vstack([mb.moments(x[i:i+32],u[i:i+32],k,b) for i in range(0,len(x),32)])
    finally:mb.changes=old
    a=np.concatenate([ref,a.reshape(24,80,-1)],axis=2)
    np.testing.assert_allclose(mb.evaluate(a,np.eye(5)[0]),mb.evaluate(mb.read(name),h),rtol=0,atol=1e-7)
    dx=np.random.default_rng(109).normal(size=x[:4].shape)/n
    fd=(delta(x[:4]+1e-5*dx,k)[0]-delta(x[:4]-1e-5*dx,k)[0])/2e-5
    np.testing.assert_allclose(fd,np.einsum('ij,ijk->ik',dx.reshape(4,-1),delta(x[:4],k)[1]),atol=2.e-7)
    root.mkdir(exist_ok=True)
    np.savez_compressed(root/(name+'.npz'),a=a)

def params():
    out={'origin':np.eye(5)[0]}
    for j,tag in enumerate(['charge2','ratio2','charge4','ratio4']):
        for h in [-.5,.5,1.]:
            out[tag+'_'+str(h)]=np.eye(5)[0]+h*np.eye(5)[j+1]
    return out

def assess(name):
    a=np.load(root/(name+'.npz'))['a']
    z={j:mb.evaluate(a,b) for j,b in params().items()}
    d={j:plasma.record(y,z['origin']) for j,y in list(z.items())[1:]}
    print(name,np.round([m['value'][0] for m in d.values()],2),[j for j,m in d.items() if not m['pass_stats']],flush=True)
    return d
if __name__=='__main__':
    with wb.convention():
        for name in sys.argv[1:] or test:
            make(name)
            save(str(root/(name+'.json')),assess(name))
