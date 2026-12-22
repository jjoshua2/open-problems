"""Portable outer correction and O(N) single-particle update, generalizing competition/candidate.py."""
from pathlib import Path
import json,numpy as np
import portable as pt, candidate
def record(tag):
    is3=tag=='slopeB90'
    if not is3 and tag not in ['mixS74','slopeS114']:raise ValueError(tag)
    z=candidate.record(tag) if is3 else pt.weights(tag)
    key='scalardirect'+tag if is3 else 'scalar'+tag
    s=json.loads((Path(__file__).parent/'data'/(key+'.json')).read_text())['models']['P2' if is3 else 'G15']
    t=np.array(s['step']);z['offset']+=s['offset'];z['coeff']=(t[:30]+z['coeff']).tolist()
    a,b,c,d,e,f=t[30:36]
    z['W']=(np.array(z['W'])+[[a,d/2,e/2],[d/2,b,f/2],[e/2,f/2,c]]).tolist()
    z['charge']=(t[36:-18]+z['charge']).tolist()
    z['crowd']=(t[-12:-9] if is3 else t[-3:]).tolist()
    return z
def gauss(xp,v,k):
    a=1-xp.cos(k*v)
    return xp.exp(-2*(a+a*a/6+2*a**3/45).sum(-1)/(k*k*2.25))
def factor(z,xp=np):
    n,d=z['n'],z['dimension']
    if d==3:return candidate.factor(z,xp)
    k=2*np.pi/np.sqrt(np.pi*n);p=xp.asarray(z['coeff']+[z['offset']]);W=xp.asarray(z['W'])
    G,w=map(xp.asarray,pt.waves(z));a,b,c=z['crowd']
    def outer(x):
        dx=x[:,None]-x[None,:];h=pt.fields(xp,dx,k)
        u=h.sum(2);q=x@G.T
        t=(xp.cos(q).sum(0)**2+xp.sin(q).sum(0)**2)/n-1
        v=gauss(xp,dx,k)*(1-xp.eye(n))
        extra=.5*a*v.sum()+(.5*b-c)*(v*v).sum()+c*(v.sum(1)**2).sum()
        Z=xp.einsum('aid,bid->ab',u,u)-xp.einsum('aijd,bijd->ab',h,h)
        return xp.arcsinh(pt.evaluator.log_patch(xp,x,p,raw_output=True)+(W*Z).sum()+w[0]@t+extra)
    return outer
def make_square(n,xp=np):
    if n not in (74,114):raise ValueError('Use 74 or 114 at rs=30')
    base=pt.evaluator.make_square('g'+str(n)+'_30',xp)
    outer=factor(record('mixS74' if n==74 else 'slopeS114'),xp)
    def logpsi(X):
        sign,v=base(X)
        return sign,v+outer(X.reshape(n,2)/30.)
    return logpsi
class Cache(candidate.Cache):
    def weight(self,i,x):
        if x.shape[-1]==3:return super().weight(i,x)
        w=gauss(np,self.x-x,self.k);w[i]=0.
        return w
