# SPDX-License-Identifier: Apache-2.0
"""No-draw low-mode diagnostics of starting trials versus ideal-shell RPA."""
import crossed, check_action, plasma, size_rule as sr
from base import *
from scipy.special import j0,erfc
def audit(name):
    k=plasma.cases[name][1]
    n,r,up,L=box(k)
    inst,p,_=(crossed.load if name in crossed.cases else check_action.load)(name)
    H=p['cutoff']
    t,w=sr.leggauss(128)
    R=H*(1+t)/2
    def channel(a,g):
        return (R-H)**3*np.polynomial.polynomial.polyval(R,np.insert(a,1,(3*H*H*a[0]-g)/H**3))
    u=channel(p['u_par'],1/3)
    if up<n:u=(u+channel(p['u_anti'],1.))/2
    q=sr.wave(n)
    B=H/r**2*(j0(np.outer(q,R/r))@(w*R*u))
    A=B+n*np.pad(p['p'],(0,8-len(p['p'])))
    RPA=sr.rpa_charge(k)
    tau=tau50*(r/50)**1.5
    mult=1+r/20
    a=2*np.sqrt(tau)*q/r
    P=-mult*tau*2/(r*q)*erfc(a)
    delta=-mult*tau*2/(r*q)*(erfc(a*np.sqrt(mult))-erfc(a)+erfc(a)*np.exp(-q*q/4)/3)
    return dict(q=q,A=A,B=B,RPA=RPA,ratio=A/RPA,unfilled=A+P-RPA,shift=delta)
if __name__=='__main__':
    for name in ['18','26','42','58','21','29pol','37pol','29','37','42local','29s','37s','29x','37x','42x']:
        d=audit(name)
        print(name,'ratio',np.round(d['ratio'][:4],3),'unfilled',np.round(d['unfilled'][:4],2),'shift',np.round(d['shift'][:4],2))
