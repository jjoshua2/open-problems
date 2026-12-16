# SPDX-License-Identifier: Apache-2.0
"""Exploratory raw Fourier substitution. Retained as a failed control."""
from spin_split import *
from gradient_rule import modes,cm
from scipy.special import j0
from base import _g_shells

def basis(name):
    k,p=liquid.model(name)
    n,r,up,L=box(k)
    q,O=modes(k,12)
    S,h,M,P,Q=cm.fields_q(q,r,O)
    f=1+(-.75+4*h)/(1+16*h*h)
    A=P+Q*(.25+(f-.25)*S)
    x,y=np.polynomial.legendre.leggauss(96)
    H=float(p['cutoff'])
    z=(1+x)*H/(2*r)
    def radial(key,sl):
        val=p['u_'+key]
        co=np.insert(val,1,(3*H**2*val[0]-sl)/H**3)
        u=(z*r-H)**3*np.polynomial.polynomial.polyval(z*r,co)
        return (H/r)*(j0(q[:,None]*z)@(z*u*y))
    J=radial('par',1/3)
    if up!=n:J=.5*(J+radial('anti',1))
    for g,c in zip(_g_shells(1.,len(p['p'])),p['p']):
        J[np.isclose(q,np.linalg.norm(g[0])*r/L)]+=n*c
    w=1e6/n*(q/r)**2
    b=J+.5*(1/S-1/O)
    return k,q,S,h,M,A,b,w
def probe(name):
    k,q,S,h,M,A,b,w=basis(name)
    U=(1-1/S)/2
    obs=np.array(read('spin_split')[name]['values'][0])
    vals=cm.harmonic(S,h,A,0)@w
    diff=obs-vals
    def one(b):return cm.harmonic(S,h,A,b)@w-vals
    try:v=one(b)
    except: v=[np.nan]*4
    print(name,*np.round([obs[:2],vals[:2],diff[:2],v[:2],[-(S*M*b)@w,-(S*A*b)@w]],1),np.round([b[np.argmin(abs(q-t))] for t in [.5,1,1.5,2,3]],2))
if __name__=='__main__':
    for name in names:probe(name)

def failed():
    out={}
    for name in names:
        k,q,S,h,M,A,b,w=basis(name)
        observed=np.array(read('spin_split')[name]['values'][0])
        base=cm.harmonic(S,h,A,0)@w
        raw=cm.harmonic(S,h,A,b)@w
        out[name]=dict(reference=base,raw=raw,observation=observed)
    return out
