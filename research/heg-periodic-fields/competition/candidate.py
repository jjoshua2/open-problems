"""Frozen replacement outer layers and 2D evaluators in bohr. Use adcheck.cube for 3D.
Only NumPy required for square evaluations. Cache applies to the outer layer only."""
from pathlib import Path
import json,numpy as np
import portable as pt
def record(tag):
    z=pt.weights(tag)
    u=json.loads((Path(__file__).parent/'data'/('project'+tag+'.json')).read_text())['assess']
    s=u['joint' if z['dimension']==3 else 'cage']
    t=np.array(s['step']);z['offset']+=s['offset'];z['coeff']=(t[:30]+z['coeff']).tolist()
    a,b,c,d,e,f=t[30:36]
    z['W']=(np.array(z['W'])+[[a,d/2,e/2],[d/2,b,f/2],[e/2,f/2,c]]).tolist()
    z['charge']=(t[36:-4]+z['charge']).tolist()
    z['crowd']=t[-4:-1].tolist();z['node']=s['node']
    return z
def factor(z,xp=np):
    n,d=z['n'],z['dimension'];k=2*np.pi/(np.pi*n if d==2 else 4*np.pi*n/3)**(1/d)
    p=xp.asarray(z['coeff']+[z['offset']]);W=xp.asarray(z['W'])
    G,w=map(xp.asarray,pt.waves(z));a,b,c=z['crowd']
    def outer(x):
        h=pt.fields(xp,x[:,None]-x[None,:],k)
        u=h.sum(2);q=x@G.T
        t=(xp.cos(q).sum(0)**2+xp.sin(q).sum(0)**2)/n-1
        v=(h[2]**2).sum(-1)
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
class Cache(pt.Cache):
    def __init__(self,x,z):
        super().__init__(x,z)
        self.a,self.b,self.c=z['crowd']
        w=np.array([self.weight(i,y) for i,y in enumerate(x)])
        self.u=w.sum(1)
        self.raw+=.5*self.a*w.sum()+(.5*self.b-self.c)*(w*w).sum()+self.c*(self.u@self.u)
    def weight(self,i,x):
        return (self.h(i,x)[2]**2).sum(1)
    def move(self,i,x,accept=False):
        a=self.weight(i,self.x[i]);b=self.weight(i,x)
        ds=b-a
        r=self.a*ds.sum()+(self.b-2*self.c)*(ds@(a+b))
        ds[i]=ds.sum()
        r+=self.c*(ds@(ds+2*self.u))
        old=np.arcsinh(self.raw);z=super().move(i,x,accept)
        if accept:
            self.u+=ds;self.raw+=r
            return np.arcsinh(self.raw)-old
        return np.arcsinh(np.sinh(z+old)+r)-old
