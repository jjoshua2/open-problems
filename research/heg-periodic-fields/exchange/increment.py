"""Single-electron moves of the frozen rank-one correction, O(N) time and storage.
Only the added amplitude is evaluated. Use x in units of rs, balanced spin blocks.
"""
import numpy as np
from patch import frozen

class FrozenMoves:
    def __init__(self,x,rs,triangular=False):
        x=np.array(x,dtype=float,copy=True)
        n,d=x.shape
        if n%2 or d not in (2,3) or (triangular and d!=2):raise ValueError('Unsupported geometry')
        self.x=x
        self.spin=np.where(np.arange(n)<n//2,1.,-1.)
        L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
        if triangular:L=(n*2*np.pi/np.sqrt(3))**.5
        self.H=L*(np.array([[1.,0.],[.5,np.sqrt(.75)]]) if triangular else np.eye(d))
        self.inv=np.linalg.inv(self.H)
        if L*(np.sqrt(.75) if triangular else 1)<6:raise ValueError('Cell too small')
        self.p=frozen(d,n,rs)
        self.a=2/(d+1)
        self.scale=rs/(d+1)
        self.field=np.empty_like(x)
        self.raw=self.p[20]
        for i in range(n):
            h,t=self.row(i,x[i])
            self.field[i]=h.sum(0)
            self.raw+=.5*t+self.scale*(self.field[i]@self.field[i]-(h*h).sum())
    def row(self,i,x):
        v=x-self.x
        u=(v-np.rint(v@self.inv)@self.H)/3
        t=(u*u).sum(1);y=t-.42
        w=np.maximum(1.-t,0.)**3
        w[i]=0
        sig=self.spin[i]*self.spin
        p=self.p
        s=p[4]+sig*p[9]
        for j in range(3,-1,-1):s=s*y+p[j]+sig*p[j+5]
        return u*(w*(t-self.a))[:,None],w@s
    def gate(self,v):
        z=v/self.p[21];u=z/np.hypot(1,z)
        return self.p[21]*(np.arcsinh(z)+u**3/6+.175*u**5)
    def log(self):return self.gate(self.raw)
    def move(self,i,x,accept=False):
        """Return log ratio. Pass accept=True to apply the same move."""
        h,q=self.row(i,self.x[i]);k,p=self.row(i,x)
        diff=k-h
        change=-diff
        change[i]=diff.sum(0)
        delta=p-q+self.scale*(((2*self.field+change)*change).sum()-2*((h+k)*diff).sum())
        result=self.gate(self.raw+delta)-self.gate(self.raw)
        if accept:
            self.x[i]=x
            self.field+=change
            self.raw+=delta
        return result
