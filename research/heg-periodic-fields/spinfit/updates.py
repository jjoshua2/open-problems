"""O(N + number of reciprocal vectors) change of the last multiplier alone."""
from moves import ResidualMoves
from trial import fields,waves,np
class Cache(ResidualMoves):
    def __init__(self,x,rec):
        self.shape=rec['shape'];n,d=x.shape;c=rec['coeff'];self.co=np.array(c[30:])
        super().__init__(x,c[:30]+[n*rec['offsetPerParticle']])
        self.k=2*np.pi/self.H[0,0];self.G=np.empty((2,n,d))
        for i in range(n):
            h=self.h(i,x[i]);self.G[:,i]=h.sum(1)
            self.raw+=self.co@((self.G[:,i]**2).sum(1)-(h*h).sum((1,2)))
        self.q,self.w=waves(rec)
        self.rho=np.stack([np.ones(n),self.spin])@np.exp(1j*(x@self.q.T))
        self.raw+=(self.w*(abs(self.rho)**2/n-1.)).sum()
    def h(self,i,x):
        h=fields(np,x-self.x,self.k,*self.shape)
        h[:,i]=0.
        return h
    def gate(self,v):return v
    def move(self,i,x,accept=False):
        old=self.raw;v=self.h(i,self.x[i]);w=self.h(i,x)
        ds=v-w;ds[:,i]=-ds.sum(1)
        t=self.co@((ds*(2*self.G+ds)).sum((1,2))-2*((w*w).sum((1,2))-(v*v).sum((1,2))))
        dr=np.exp(1j*(x@self.q.T))-np.exp(1j*(self.x[i]@self.q.T))
        dr=np.array([1.,self.spin[i]])[:,None]*dr
        t+=(self.w*(np.conj(dr)*(2*self.rho+dr)).real).sum()/len(self.x)
        z=super().move(i,x,accept)
        if accept:self.raw+=t;self.G+=ds;self.rho+=dr
        return np.arcsinh(old+z+t)-np.arcsinh(old)
