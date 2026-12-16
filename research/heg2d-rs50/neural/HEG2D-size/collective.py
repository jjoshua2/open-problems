# SPDX-License-Identifier: Apache-2.0
"""Mode-by-mode pricing of the old spectral corners, without target draws."""
from base import *
from scipy.special import erfc
from scipy.integrate import simpson
import projected as pj
from density_path import mat
import corner_change as cc

def geometry(q):
    a=4*np.pi*np.array([.65,1.,1.6,2.5,4.,6.5])/26
    w=np.array([0.5575843751195566,1.1811846438141482,1.6684659968201365,1.5747183074902131,0.15245053304233658,-2.512054280256325])
    return q**2*((w*np.pi/(312*a*a))@np.exp(-q[None]**2/(4*a[:,None])))

def fields_q(q,r,S0):
    h=geometry(q)
    t=tau50*(r/50)**1.5
    S=1/np.sqrt(S0**-2+8*r/q**3)
    P=-2*t/(r*q)*erfc(2*np.sqrt(t)*q/r)*5/3
    M=h*(1/S-1)
    Q=-r**2/t*(h/q)**2
    return S,h,M,P,Q

def amps(h,P,Q):
    return {'bare':P,'constant':P+.25*Q,'spectral':P+Q*(1+(-.75+4*h)/(1+16*h*h)),
            'reversed':P+Q*(1+(-.75-4*h)/(1+16*h*h))}

def harmonic(S,h,A,b):
    U=(1-1/S)/2
    values=[]
    for depth,amp in [(4,.5),(8,.5),(4,1),(8,1)]:
        W=(U+b+amp*A)/(1+h/8)**(2*depth)
        assert np.min(1-2*W)>0
        values.append((W-U)**2/(1-2*W))
    return mat@np.array(values)

def cell(name):
    k,_,_,delta=pj.vectors(name)
    n,r,_,L=box(k)
    q=pj.sr.wave(n)
    S,h,M,P,Q=fields_q(q,r,pj.sr.ideal(k))
    wt=np.array([len(v)/2 for v in _g_shells(1.,8)])
    b=n*delta
    W=1e6*wt*(q/r)**2/n
    out={}
    for key,A in amps(h,P,Q).items():
        out[key]=dict(linear=[-(W*S*b)@M,-(W*S*b)@A],
                      ideal=-(W*b)@h,
                      harmonic=(harmonic(S,h,A,0)-harmonic(S,h,A,-b))@W,
                      centered=(harmonic(S,h,A,b/2)-harmonic(S,h,A,-b/2))@W)
    return out

def continuum(r,dx=.002,limit=18):
    q=np.arange(dx,limit+dx/2,dx)
    S,h,M,P,Q=fields_q(q,r,1.)
    def integral(x):return simpson(x*1e6*q**3/(4*r*r),x=q)
    out={}
    for key,A in amps(h,P,Q).items():
        out[key]=dict(linear=integral(-.5*S*M*A),
                      ideal=integral(-.5*h*A),
                      harmonic=integral(harmonic(S,h,A,0)))
    return out

from state_capped import _g_shells
if __name__=='__main__':
    for name in cc.names:
        d=cell(name)
        print(name,*[np.round(d[j]['harmonic'][:3],2) for j in ('bare','constant','spectral')])
    for r in [5,10,15,20,25,30,35,40,50,75,150,500]:
        d=continuum(r)
        print(r,*[np.round([d[j]['linear'],*d[j]['harmonic'][:3]],2) for j in ('bare','constant','spectral')],round(150*(10/r)**(4/3),2))
