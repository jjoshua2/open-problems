"""Generate integer data for the first crossing. All proof tests are independent of eigsh."""
from ferro import parts
from types import SimpleNamespace
from itertools import combinations
from independent import independent_hopping
from scipy.sparse.linalg import eigsh
from fractions import Fraction as F
import numpy as np
import time,sys
from pathlib import Path

N=64
Q=10**15
def reduced():
    m=SimpleNamespace(occ=np.array(list(combinations(range(12),3))))
    R,d=independent_hopping(m)
    assert set(map(int,np.unique(R.data)))=={-10,-3,3,10}
    T=R.copy()
    T.data=np.sign(T.data)*np.where(abs(T.data)==10,20,7)
    for i,_,B,ids,X,W,k,q in parts(m,T,d,0*d):
        if i not in (0,6):continue
        Y=(2*(B.T@R@B)-X).tocsr()
        assert abs(X).sum(axis=1).max()<2**16 and abs(Y).sum(axis=1).max()<2**16
        yield i,ids,X,Y,W,k

class Trial:
    def __init__(self,block):
        self.i,_,X,Y,W,self.d=block
        self.r=1/np.sqrt(W)
        def sym(T):return T.astype(float).multiply(self.r[None,:]).multiply(self.r[:,None]).tocsr()/20
        self.X=sym(X);self.Y=sym(Y)
        self.prev=np.random.default_rng(743).normal(size=len(W))
        self.first=True
    def low(self,t,u):
        M=self.X+self.Y*t
        M.setdiag(M.diagonal()+u*self.d)
        e,v=eigsh(M,k=1,which='SA',tol=3e-14,ncv=32,v0=self.prev)
        a=v[:,0]
        if (a[np.argmax(abs(a))] if self.first else a@self.prev)<0:a=-a
        self.first=False;self.prev=a
        return e[0],a**2@self.d,a@(self.Y@a)
    def integer(self):return np.rint(self.r*self.prev*2**45).astype(np.int64)

def guide(n):
    start=time.perf_counter()
    a,b=[Trial(q) for q in reduced()]
    v0=[];v6=[];ur=[]
    u,slope=3.07,1.5
    for j in range(n+1):
        t=j/n
        for _ in range(7):
            x,r,p=a.low(t,u)
            y,s,q=b.low(t,u)
            if abs(x-y)<5.e-14:break
            u-=(x-y)/(r-s)
        assert abs(x-y)<1.e-12
        v0.append(a.integer());v6.append(b.integer());ur.append(int(round(u*Q)))
        L=2+2*t;H=4+3*t
        left=(x+12-.25*t)/(u-L)
        right=(-11.52+.22*t-x)/(H-u)
        floor=-12+(.25+.0375*(1-t))*(u-2-t)
        slope=(q-p)/(r-s)
        print(j,*(round(z,11) for z in [t,u,x,slope,r,s,left,right,right-left,floor-x]),'elapsed',round(time.perf_counter()-start,2),flush=True)
        u+=slope/n
    if n==N:
        for block,z in [('s',v0),('q',v6)]:
            for i,m in enumerate(np.array_split(np.array(z),4)):
                np.savez_compressed(f'first_{block}{i}.npz',v=m)
        Path('first_guide.txt').write_text(''.join(str(z)+'\n' for z in ur))

if __name__=='__main__':guide(N if len(sys.argv)==1 else int(sys.argv[1]))
