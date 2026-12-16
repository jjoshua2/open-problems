# SPDX-License-Identifier: Apache-2.0
"""Balanced size extrapolation with a constrained polynomial projection for smaller cells."""
import sys
import numpy as np
from numpy.polynomial import Polynomial as Poly
from numpy.polynomial.legendre import leggauss
from scipy.special import j0
import size_rule as sr
from base import box,save,Path
from common import par
from draw_size import sample
from size_eval import measure,run
keys=['18_P_9_9_30','58_P_29_29_30']
folder='breadth'
def file(k):return Path(folder,k+'_model.npz')

def bound(n):
    # d(r exp(-b r^2))/dr has spectrum within [-2 exp(-3/2),1].
    pos=par[par>0].sum()
    neg=-par[par<0].sum()
    a=4*np.pi**2*.65*n/26
    tail=0.
    for i in range(-2,3):
        for j in range(-2,3):
            if i==j==0:continue
            s=a*(max(abs(i)-.5,0)**2+max(abs(j)-.5,0)**2)
            assert s>1.5
            tail+=(2*s-1)*np.exp(-s)
    return n*np.pi/(156*8)*(max(pos,neg)+2*np.exp(-1.5)*min(pos,neg)+(pos+neg)*tail)

def project(k):
    n,r,up,L=box(k)
    assert r==30 and up*2==n
    src=sr.source(k)
    m=box(src)[0]
    H0=box(src)[3]/2
    H=min(L/2,H0)
    p=sr.load_source(k)
    a,w=leggauss(96)
    x=(a+1)/2
    z=Poly([0,1])
    cut=(z-1)**3
    charge=0
    for channel,g in [('par',1/3),('anti',1.)]:
        for tag in ['u','eta']:
            key=tag+'_'+channel
            radial=tag=='u'
            v=p[key]
            if radial:v=np.insert(v,1,(3*H0**2*v[0]-g)/H0**3)
            y=Poly([0,H/H0])
            source=((y-1)**3)*Poly(v*H0**np.arange(3,3+len(v)))(y)
            if H<H0:
                # Minimize integral x (delta u')^2 or x^3 (delta eta)^2 with C2 support.
                fixed=-g*H*z*cut if radial else Poly([0.])
                basis=[cut*(1+3*z)]+[cut*z**j for j in range(2,9)] if radial else [cut*z**j for j in range(8)]
                def metric(f):
                    return np.sqrt(w*x)*(f.deriv()(x) if radial else x*f(x))
                A=np.column_stack([metric(f) for f in basis])
                b=metric(source-fixed)
                c,_,rank,_=np.linalg.lstsq(A,b,rcond=None)
                assert rank==8 and np.linalg.norm(A.T@(A@c-b))<1.e-8
                f=fixed+sum(u*h for u,h in zip(c,basis))
                j=np.r_[0,2:9] if radial else np.arange(8)
                p[key]=c/H**(3+j)
            else:f=source
            assert max(abs(f.deriv(j)(1)) for j in range(3))<2.e-7
            if radial:
                assert abs(f.deriv()(0)/H-g)<1.e-9
                charge+=f(x)/2
    q=sr.wave(n)
    B=(H/r)**2*j0(np.outer(q,x*H/r))@(x*w*charge)
    B0=sr.hankel(k,sr.wave(m))
    orig=m*np.pad(p['p'],(0,4))
    # Beyond the source mesh keep the projected radial spectrum alone.
    def D(v):
        return sr.rpa_charge(k)*np.interp(q,sr.wave(m),v/sr.rpa_charge(src))
    def coeff(f):
        return np.where(q<=sr.wave(m)[-1],(D(orig+f*B0)-f*B)/n,0.)
    choices=dict(normalized=coeff(1),doubled=coeff(2),modes=coeff(0))
    p.update(p=choices['normalized'],cutoff=np.array(H))
    return p,choices

def setup():
    Path(folder).mkdir(exist_ok=True)
    for k in keys:
        n,r,up,L=box(k)
        assert bound(n)<1
        p,opts=project(k)
        print(k,bound(n),opts)
        inst=dict(instance_id='HEG2D/square_'+k,model='HEG2D',lattice='square',boundary='P',
                  n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma'))
        save('instances/'+k+'.json',inst)
        np.savez(file(k),**p)

def draw(k):
    import holdout
    holdout.rare40=k
    holdout.long_run()
    sample(k,1767100+keys.index(k)*100,folder,file(k))

def report(k):
    z=np.load(Path(folder,k+'_arms.npz'))['z']
    d=measure(k,z,folder,file(k))
    d['bound']=bound(box(k)[0])
    d['I_error']=d['interaction'][0]-150/3**(4/3)
    print(k,[np.round(d[j],2) for j in ['map','amplitude','interaction','both']],d['arms']['rec_fix']['vs_base'],flush=True)
    return d

def check(k):
    import state,size_checks
    import types
    # Apply exactly the inherited field to the new smaller cell after bounding contraction.
    assert bound(box(k)[0])<1
    mod=types.ModuleType('local_field')
    src=Path('../HEG2D-transfer/state_transfer.py').read_text()
    assert src.count('21<=N<=74')==1
    exec(src.replace('21<=N<=74','N in (18,58)'),mod.__dict__)
    orig=state.adapter
    try:
        state.adapter=lambda:mod
        return size_checks.checks(k,file(k),folder,project(k)[1])
    finally:state.adapter=orig

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg in keys:draw(arg)
    elif arg=='report':
        for k in keys:run(k,folder,file(k))
        save('breadth.json',{k:report(k) for k in keys})
    elif arg=='check':save('breadth_checks.json',{k:check(k) for k in keys})
