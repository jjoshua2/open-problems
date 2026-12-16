# SPDX-License-Identifier: Apache-2.0
"""Frozen coefficients at N=26. Spin and charge projections require only the occupied disks."""
from spin_split import *
import size_rule as sr
from gradient_rule import modes,cm
from scipy.special import j0
from base import _g_shells
labels=['equal','middle','high']
cells={a:f'26_P_{u}_{26-u}_22' for a,u in zip(labels,(13,21,25))}
def params():
    return wf.trial(cells['equal'])[1]
def model(name):
    k=cells[name]
    n,r,up,L=box(k)
    pol=2*up/n-1
    p=params()
    H=float(p['cutoff'])
    x,y=np.polynomial.legendre.leggauss(96)
    z=(1+x)*H/(2*r)
    def radial(key,sl):
        val=p['u_'+key]
        co=np.insert(val,1,(3*H**2*val[0]-sl)/H**3)
        return (z*r-H)**3*np.polynomial.polynomial.polyval(z*r,co)
    def spin(q):
        return (H/r)*(j0(q[:,None]*z)@(z*(radial('par',1/3)-radial('anti',1))*y))/2
    q,O=modes(k,24)
    q0,O0=modes(cells['equal'],24)
    S,h,M,P,Q=cm.fields_q(q,r,O)
    T=cm.fields_q(q,r,O0)[0]
    f=1+(-.75+4*h)/(1+16*h*h)
    A=P+Q*f
    w=1e6/n*(q/r)**2
    dr=.5*(1/O-1/S-1/O0+1/T)
    s=pol**2*spin(q)
    sh=sr.wave(n)
    Y=pol**2*spin(sh)
    change=sr.rpa_charge(k)-sr.rpa_charge(cells['equal'])
    def restrict(b):
        a=np.zeros_like(q)
        for t,c in zip(sh,b):a[np.isclose(q,t)]=c
        return a
    out=dict(charge=change,spin=Y)
    def price(b):return cm.harmonic(S,h,A,b)@w
    for j,b in dict(osc=0,pauli=-dr,spinonly=s,all=s-dr,first8=restrict(Y-change),tail=s-dr-restrict(Y-change)).items():
        out[j]=price(b)
    return out
if __name__=='__main__':
    for name in labels:
        print(name)
        for j,d in model(name).items():print(j,np.round(d,3))
