"""Linear-cost single-particle updates of a 31-parameter residual block.
Use positions in units of rs, with spin-up labels first. The remaining determinant
and parent amplitude are separate. Rebuild the cache periodically to control roundoff.
"""
import numpy as np
class ResidualMoves:
    def __init__(self,x,p,triangular=False):
        self.x=np.array(x,float,copy=True)
        n,d=self.x.shape
        self.p=p=np.asarray(p,dtype=float)
        if n%2 or d not in (2,3) or len(p)!=31 or (triangular and d!=2):
            raise ValueError("Check shape and balanced spin count")
        self.spin=np.where(np.arange(n)<n//2,1.,-1.)
        L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
        if triangular:L=(n*2*np.pi/np.sqrt(3))**.5
        self.H=L*(np.array([[1.,0.],[.5,np.sqrt(.75)]]) if triangular else np.eye(d))
        self.inv=np.linalg.inv(self.H)
        if L*(np.sqrt(.75) if triangular else 1)<6:raise ValueError('Cell too small')
        self.fields=[np.empty((n,4,k)) for k in (d,d*d)]
        self.raw=p[30]
        for i in range(n):
            pair,arrays=self.row(i,self.x[i])
            self.raw+=.5*pair
            for a,F in enumerate(arrays):
                s=self.fields[a][i]=F.sum(0)
                self.raw+=self.contract(s[None],s[None],a)-self.contract(F,F,a)
    def contract(self,U,V,a):
        z=np.einsum('nik,njk->ij',U,V)
        return z[np.tril_indices(4)]@self.p[10+10*a:20+10*a]
    def row(self,i,x):
        v=x-self.x
        u=(v-np.rint(v@self.inv)@self.H)/3
        n,d=u.shape
        t=(u*u).sum(1);y=t-.42
        w=np.maximum(1.-t,0.)**3;w[i]=0.
        sig=self.spin[i]*self.spin;p=self.p
        poly=p[4]+sig*p[9]
        for k in range(3,-1,-1):poly=poly*y+p[k]+sig*p[k+5]
        W=np.stack([w,w*y,w*sig,w*y*sig],axis=1)
        q=(u[:,:,None]*u[:,None,:]-t[:,None,None]*np.eye(d)/d).reshape(n,-1)
        return w@poly,[W[:,:,None]*v[:,None] for v in (u,q)]
    def gate(self,v):
        u=v/np.hypot(2.,v)
        return 2*(np.arcsinh(v/2)+u**3/6+.175*u**5)
    def move(self,i,x,accept=False):
        old,A=self.row(i,self.x[i]);new,B=self.row(i,x)
        delta=new-old
        for k,(U,V,S) in enumerate(zip(A,B,self.fields)):
            ds=(V-U)*(-1 if k==0 else 1)
            ds[i]=(V-U).sum(0)
            delta+=self.contract(S+ds,S+ds,k)-self.contract(S,S,k)
            delta-=2*(self.contract(V,V,k)-self.contract(U,U,k))
            if accept:S+=ds
        ratio=self.gate(self.raw+delta)-self.gate(self.raw)
        if accept:
            self.x[i]=x;self.raw+=delta
        return ratio
