# SPDX-License-Identifier: Apache-2.0
from star13 import *
from collective import fields_q,harmonic
from base import tau50
from scipy.special import erfc
def theory(n,tri,r):
    _,_,q,O=modes(n,tri,18)
    S,h,M,P,Q=fields_q(q,r,O)
    t=tau50*(r/50)**1.5
    c=lambda y:2*np.sqrt(tau50*(y/50)**1.5)/y
    V=-10*t/(3*r*q)*erfc(q*np.sqrt((c(r)**2+c(20)**2)/2))
    f=.25+S*(.75+(-.75+4*h)/(1+16*h*h))
    W=1e6*(q/r)**2/n
    return dict(power=150*(10/r)**(4/3),osc=harmonic(S,h,V+Q*f,0)@W)
def plan(n,tri,r,seed):
    return dict(n=n,tri=tri,r=r,seed=seed,forecast=theory(n,tri,r))
if __name__=='__main__':
    d={k:plan(13,t,30,1791000+100*t) for t,k in enumerate(['s30','t30'])}
    print(d)
    save(root/'first.json',d)
