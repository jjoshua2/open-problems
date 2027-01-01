"""Optional weight proposal. Run single threaded. Only the integers in certify.py enter the proof."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
states=np.array([i for i in range(65536) if i.bit_count()==8])
n=len(states)
index=np.zeros(65536,dtype=int)
index[states]=np.arange(n)
def build(k):
    diag=np.zeros(n)
    target=[]; source=[]
    for r in range(4):
        for j in range(3):
            if 2*(r in (1,2))+(j==1)!=k:continue
            for i,h in [(4*r+j,1),(4*j+r,4)]:
                z=((states>>i)^(states>>(i+h)))&1
                diag+=1-2*z
                p=np.where(z==1)[0]
                source.extend(p)
                target.extend(index[states[p]^(1<<i)^(1<<(i+h))])
    m=coo_matrix(([-2]*len(source),(source,target)),shape=(n,n)).tocsr()
    m.setdiag(diag)
    return m
parts=[build(k) for k in range(4)]
v=np.ones(n)
def score(x):
    global v
    x=np.append(x,1.)
    m=sum(u*w for u,w in zip(parts,x))
    (E,),vec=eigsh(m,k=1,which='SA',v0=v,tol=1e-10)
    v=vec[:,0]
    w=x@[4,2,4,2]
    f=-E/(4*w)
    g=np.array([-v@(a@v)/4 for a in parts])
    print('proposal',x,-f,flush=True)
    return f,(g-f*np.array([4,2,4,2]))[:3]/w
score([1.,1.,1.])
best=minimize(score,x0=[.25,.5,.5],jac=True,method='L-BFGS-B',bounds=[(.001,2)]*3,options=dict(gtol=1e-9,ftol=1e-14,maxiter=35))
print(best.x,best.fun)
