"""Fixed Sz=0 ED, exchange on C4 square tori with primitive periods (a,b),(-b,a)."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh,LinearOperator,cg
import sys,time
clock=time.process_time
t0=clock()
a,b=map(int,sys.argv[1:3]); n=a*a+b*b
def pos(x,y):
    return ((a*x+b*y)%n,(-b*x+a*y)%n)
xy={}
for x in range(n):
    for y in range(n):xy.setdefault(pos(x,y),(x,y))
assert len(xy)==n and (a+b)%2==0
idmap={k:i for i,k in enumerate(xy)}
def shift(x,y):return np.array([idmap[pos(i+x,j+y)] for i,j in xy.values()])
par=(-1)**np.array([x+y for x,y in xy.values()])
assert par.sum()==0
u=np.arange(1<<n,dtype=np.uint32);u=u[np.bitwise_count(u)==n//2]
rev=np.full(1<<n,-1,dtype=np.int32);rev[u]=np.arange(len(u))
m=sum(((u>>i)&1).astype(float)*s for i,s in enumerate(par))/n
def build(shifts,weights):
    rr=[];cc=[];vv=[]
    diag=np.zeros(len(u))
    for (x,y),w in zip(shifts,weights):
        for i,k in enumerate(shift(x,y)):
            j=int(k)
            flip=(((u>>i)^(u>>j))&1)!=0
            diag+=w*(.25-.5*flip)
            rr.append(np.flatnonzero(flip).astype(np.int32));cc.append(rev[u[flip]^((1<<i)+(1<<j))]);vv.append(np.full(flip.sum(),w*.5))
    mat=sp.csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(u),)*2)+sp.diags(diag)
    assert (mat-mat.T).nnz==0
    return mat.tocsr()
nn=[(1,0),(0,1)]
H=build(nn,[1,1]);V=build([(1,1),(1,-1)],[1,1]);D=build(nn,[1,-1])/(2*n)
print('geometry',a,b,n,len(u),clock()-t0,flush=True)
for j in (.4,.5,.6):
    A=H+j*V
    w,U=eigsh(A,k=4,which='SA',tol=3e-12,v0=np.random.default_rng(127).normal(size=len(u)),ncv=32)
    v=U[:,0];res=np.linalg.norm(A@U-U*w,axis=0)
    print('j',j,'energies',w.tolist(),'residuals',res.tolist(),flush=True)
    G=LinearOperator(A.shape,matvec=lambda x:A@x-w[0]*x+v*(v@x),dtype=float)
    chi=[]
    for key,o in [('M',m*v),('D',D@v)]:
        mean=v@o;o=o-mean*v
        f=(U[:,1]@o)**2/(o@o)
        x,info=cg(G,o,rtol=2e-10,maxiter=750)
        r=np.linalg.norm(G@x-o)
        chi.append(2*n*(x@o))
        print(key,'mean',mean,'chi',chi[-1],'first fraction',f,'residual',r,'code',info,flush=True)
        assert info==0 and r<1e-8 and max(res)<1e-7
    if n==16 and j!=.5:assert np.allclose(chi,[3.0489268,1.0187893] if j==.4 else [.788634,18.65198],rtol=1e-5)
    print('ratio',chi[1]/chi[0],'cpu',clock()-t0,flush=True)
