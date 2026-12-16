# SPDX-License-Identifier: Apache-2.0
"""Charge guide from the trial, no measurement of the target."""
from arc_path import *
from collective import geometry
from size_rule import wave
from scipy.special import erfc
from scipy.special import logsumexp
def field(q,r,c):
    t=tau50*(r/50)**1.5
    h=geometry(q)
    p,q0,R,T=c
    return -2*p*t/(r*q)*erfc(2*np.sqrt(t)*q/r)-r**2/t*(h/q)**2*(q0+(R+T*h)/(1+16*h*h))
def versions(n,r,c):
    q=wave(n)
    # Boundary midway between last retained and first omitted reciprocal shell.
    end=np.sqrt(4*np.pi/n*14.5)
    a=field(q,r,c)
    off=field(np.array([end]),r,c)[0]
    h=geometry(q)
    return {key:v/n for key,v in dict(potential=field(q,r,[c[0],0,0,0]),raw=a,trace=a-h,
                        edge=a-off,center=a-h-off,plus=a+h-off).items()}
def frac(x,a,t):
    # x is the extra log amplitude of the actual proposal used for this bank.
    # E[w] and E[w²] for a hypothetical draw at t, reweighted via x.
    def L(v):return logsumexp(2*(v-x))
    return np.exp(2*L(a)-L(t)-L(2*a-t))
def study(name,j):
    z,a,l,h=bank(name,j)
    F=a[:,-8:]*26
    p=sources(name)[1]
    x=F@p
    y=z[:,:,0].ravel()/2+x
    w=weights(-2*x)
    coef=long if j>=16 else spectral
    U=a[:,:4]@coef
    A=y+j/8*U
    w0=versions(26,50,coef)
    out={}
    for key,v in dict(w0,reg=prev.coef()*8/16,zero=np.zeros(8)).items():
        t=F@(v*j/8)
        out[key]=[frac(x,A,t),1-np.var(A-t)/np.var(A)]
    print(name,j,[(a,*np.round(b,3)) for a,b in out.items()],flush=True)
    return out
if __name__=='__main__':
    out={name:{j:study(name,j) for j in ([8,16,20,24,28,32] if name=='tilt' else [8,16])} for name in sys.argv[1:]}
    save(root/'guides.json',out)
