"""O(N) update of the added residual. Requires response/moves.py on PYTHONPATH."""
from moves import ResidualMoves
import numpy as np
class ResidualCache(ResidualMoves):
    def __init__(self,x,record):
        p=record['coeff'];self.scale=p[30]
        super().__init__(x,p[:30]+[len(x)*record['offsetPerParticle']])
        self.k=2*np.pi/self.H[0,0];self.G=np.zeros_like(x,dtype=float)
        for i,xi in enumerate(x):
            v=self.h(i,xi);self.G[i]=v.sum(0)
            self.raw+=self.scale*(self.G[i]@self.G[i]-(v*v).sum())
    def h(self,i,x):
        t=(x-self.x)*self.k;v=1-np.cos(t)
        arg=(v+v**2/6+2*v**3/45).sum(1)/self.k**2
        h=np.exp(-2*arg[:,None])*np.sin(t)*(1+v/3+2*v*v/15)/self.k
        h[i]=0.
        return h
    def gate(self,v):return v
    def move(self,i,x,accept=False):
        old=self.raw;v=self.h(i,self.x[i]);w=self.h(i,x)
        ds=v-w;ds[i]=-(ds.sum(0))
        t=self.scale*((ds*(2*self.G+ds)).sum()-2*((w*w).sum()-(v*v).sum()))
        z=super().move(i,x,accept)
        if accept:self.raw+=t;self.G+=ds
        return np.arcsinh(old+z+t)-np.arcsinh(old)
