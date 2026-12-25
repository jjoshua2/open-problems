"""Infrared bound of Dyson, Lieb and Simon against the exact 4x4 correlations."""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
N=16; st=np.arange(1<<N)
def dot(v,a,b):
    d=((st>>a)^(st>>b))&1; return 2*v[np.where(d,st^(1<<a|1<<b),st)]-v
site=lambda x,y:(x%4)*4+y%4
for J2 in (0,.5):
    b1=[(site(x,y),site(x+1,y)) for x in range(4) for y in range(4)]+[(site(x,y),site(x,y+1)) for x in range(4) for y in range(4)]
    b2=[(site(x,y),site(x+1,y+s)) for x in range(4) for y in range(4) for s in (1,-1)]
    H=lambda v: sum(dot(v.ravel(),*b) for b in b1)/4+J2*sum(dot(v.ravel(),*b) for b in b2)/4
    w,v=eigsh(LinearOperator((1<<N,)*2,matvec=H,dtype=float),k=1,which='SA',tol=1e-11); g=v[:,0]; e=w[0]/N
    C=np.array([[g@dot(g,0,site(x,y))/12 if (x or y) else .25 for y in range(4)] for x in range(4)])   # <S^a S^a>
    e1=C[0,1]; e2=C[1,1]
    for q in ((1,0),(2,0),(1,1),(2,1),(2,2),(0,0)):
        k=np.array(q)*np.pi/2; S=sum(C[x,y]*np.cos(k@(x,y)) for x in range(4) for y in range(4))
        Eq=2-np.cos(k).sum(); EQ=2+np.cos(k).sum()
        if J2==0 and EQ>1e-9:
            om=-2*e1*2*Eq/2*1.0      # <S_-q (H-E) S_q> = -(sum over bonds per site) (1-cos) * (<SbSb>+<ScSc>)
            print(J2,q,'S(q) %.5f'%S,'bound %.5f'%np.sqrt(om/(4*EQ)),'f-sum',round(om,5))
        else: print(J2,q,'S(q) %.5f'%S)
