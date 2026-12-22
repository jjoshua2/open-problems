"""Mixed radial outer factor. Use PYTHONPATH=lowq:spinfit:spectra:joint:response:exchange."""
from pathlib import Path
import json,numpy as np
from trial import waves,evaluator
from moves import ResidualMoves
def weights(tag):
    return json.loads(Path(__file__).with_name('weights.json').read_text())[tag]
def fields(xp,dx,k):
    a=k*dx;v=1-xp.cos(a)
    t=2*(v+v*v/6+2*v**3/45).sum(-1)/(k*k)
    s=xp.sin(a)*(1+v/3+2*v*v/15)/k
    r=xp.sqrt(t+.09);g=xp.exp(-t)
    return xp.stack([g,g*t,(3.5/(1+2.5*r))**2/r],0)[...,None]*s
def factor(rec,xp=np):
    n,d=rec['n'],rec['dimension'];k=2*np.pi/(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    G,w=map(xp.asarray,waves(rec));p=xp.asarray(rec['coeff']+[rec['offset']]);W=xp.asarray(rec['W'])
    def raw(x):
        if x.shape!=(n,d):raise ValueError('Expected scaled Cartesian coordinates')
        h=fields(xp,x[:,None]-x[None,:],k);u=h.sum(2)
        Z=xp.einsum('aid,bid->ab',u,u)-xp.einsum('aijd,bijd->ab',h,h)
        q=x@G.T
        f=(xp.cos(q).sum(0)**2+xp.sin(q).sum(0)**2)/n-1.
        return xp.arcsinh(evaluator.log_patch(xp,x,p,raw_output=True)+(W*Z).sum()+w[0]@f)
    return raw
def make_square(n=74,xp=np,stepped=False):
    """Coordinates in bohr, rs=30. The outer factor replaces the prior P30 layer."""
    if n not in (74,114):raise ValueError('Only 74 and 114')
    base=evaluator.make_square('g'+str(n)+'_30',xp);f=factor(weights(('slopeS' if stepped else 'mixS')+str(n)),xp)
    def logpsi(X):
        sign,logabs=base(X)
        return sign,logabs+f(X.reshape(n,2)/30.)
    return logpsi
class Cache(ResidualMoves):
    """Increment the outer layer alone, including its reciprocal part."""
    def __init__(self,x,rec):
        n,d=x.shape;self.W=np.array(rec['W'])
        super().__init__(x,rec['coeff']+[rec['offset']])
        self.k=2*np.pi/self.H[0,0];self.G=np.empty((3,n,d))
        for i in range(n):
            h=self.h(i,x[i]);g=h.sum(1);self.G[:,i]=g
            self.raw+=np.sum(self.W*(g@g.T-np.einsum('aid,bid->ab',h,h)))
        self.q,w=waves(rec);self.w=w[0]
        self.rho=np.exp(1j*(x@self.q.T)).sum(0)
        self.raw+=self.w@(abs(self.rho)**2/n-1.)
    def h(self,i,x):
        h=fields(np,x-self.x,self.k);h[:,i]=0.
        return h
    def gate(self,v):return v
    def move(self,i,x,accept=False):
        old=self.raw;v=self.h(i,self.x[i]);w=self.h(i,x)
        ds=v-w;ds[:,i]=-ds.sum(1)
        def dot(a,b):return np.einsum('ab,aid,bid->',self.W,a,b)
        t=dot(ds,2*self.G+ds)-2*dot(w-v,w+v)
        dr=np.exp(1j*(x@self.q.T))-np.exp(1j*(self.x[i]@self.q.T))
        t+=self.w@(np.conj(dr)*(2*self.rho+dr)).real/len(self.x)
        z=super().move(i,x,accept)
        if accept:self.raw+=t;self.G+=ds;self.rho+=dr
        return np.arcsinh(old+z+t)-np.arcsinh(old)
