# SPDX-License-Identifier: Apache-2.0
"""Spin-transfer tests with no unknown energy coefficient at the target."""
import numpy as np
import spin_plan as sp,spin_hole as sh,spin_matrix as sm
import wave_width as ww
from spin_lock import box,save,read,dp,wf
def calculate(k,bal,p,m=128):
    n,r,up,L=box(k)
    pol=2*up/n-1
    q,O=sp.modes(k,24)
    q0,O0=sp.modes(bal,24)
    S,h,M,P,Q=sp.cm.fields_q(q,r,O)
    A=P+Q*(1+(-.75+4*h)/(1+16*h*h))
    w=1e6/n*(q/r)**2
    shs=sp.sr.wave(n)
    spin,hole,two,root=pol**2*sh.transforms(bal,p,shs,m)
    change=sp.sr.rpa_charge(k)-sp.sr.rpa_charge(bal)
    B=spin-change
    def price(x):
        b=np.zeros_like(q)
        for t,c in zip(shs,x):b[np.isclose(q,t)]=c
        return sp.cm.harmonic(S,h,A,b)@w
    c=price(B*0)
    b=price(B)
    mid=price(B*.5)
    e=price(hole-change)
    s=sp.cm.fields_q(q,r,O0)[0]
    f=sp.cm.harmonic(s,h,A,0)@w
    I=ww.price(k,r,'quadrature')
    # Calculate an impedance-weighted response of the shell modes.
    weight=1e6/n*(shs/r)**2*sp.cm.fields_q(shs,r,sp.sr.ideal(k))[0]*np.array([len(g)/2 for g in sp._g_shells(1,8)])
    return dict(I=I,spin=spin,pauli=change,B=B,curvature=weight@(B*B),plain=b-f,hole=e-f,
                bare=c-f,half=mid-f,root=price(root-change)-f,imposed=c-b,
                imposed_mid=price(-B/2)-mid)
if __name__=='__main__':
    for n,r,u in [(26,22,21),(26,22,25),(50,22,45),(50,22,37),(50,22,49),(42,20,37),(42,20,29),(34,22,25)]:
        k=f'{n}_P_{u}_{n-u}_{r}'
        bal=f'{n}_P_{n//2}_{n//2}_{r}'
        try:d=calculate(k,bal,wf.trial(bal)[1])
        except Exception as e:print(k,e);continue
        print(k,*[np.round(d[j],2) for j in ['I','curvature','plain','hole','half','imposed_mid']])
