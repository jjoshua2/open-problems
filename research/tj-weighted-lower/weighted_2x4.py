from itertools import product
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import numpy as np
from fractions import Fraction
import json,sys,time

def blocks(Lx=2,Ly=4):
 n=Lx*Ly
 edges=[(x*Ly+y,(x+1)*Ly+y,0 if y in (0,Ly-1) else 1) for x in range(Lx-1) for y in range(Ly)]
 edges += [(x*Ly+y,x*Ly+y+1,2 if y in (0,Ly-2) else 3) for x in range(Lx) for y in range(Ly-1)]
 groups={}
 for s in product(range(3),repeat=n):
  h=s.count(0); up=s.count(1); down=s.count(2)
  if up-down in (0,1):groups.setdefault(h,[]).append(s)
 out={}
 for holes,basis in groups.items():
  ix={s:k for k,s in enumerate(basis)}
  A=np.zeros((6,len(basis),len(basis)),dtype=np.int64)
  for k,s in enumerate(basis):
   na=sum(s[i]==0 for i in range(n) if i%Ly in (0,Ly-1))
   A[4,k,k]=-5*na;A[5,k,k]=-5*(holes-na)
   for i,j,t in edges:
    if s[i] and s[j] and s[i]!=s[j]:
     A[t,k,k]-=1
     p=list(s);p[i],p[j]=p[j],p[i];A[t,ix[tuple(p)],k]+=1
    elif bool(s[i])!=bool(s[j]):
     p=list(s);p[i],p[j]=p[j],p[i];sgn=(-1)**sum(x!=0 for x in s[i+1:j])
     A[t,ix[tuple(p)],k]-=5*sgn
  assert np.array_equal(A,A.transpose(0,2,1))
  out[holes]=A
 return out,edges
def opt(B):
 groups=sorted(B)
 mats={h:[csr_matrix(a,dtype=float)/5 for a in B[h]] for h in groups}
 rng=np.random.default_rng(2); starts={h:rng.standard_normal(len(B[h][0])) for h in groups}
 cache={}
 def evals(p):
  x=p[:6];key=tuple(x)
  if cache.get("key")==key:return cache["ans"]
  e=[];ds=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1: l=np.array([M[0,0]]);v=np.ones(1)
   else:
    l,v=eigsh(M,k=1,which='SA',tol=1e-10,v0=starts[h]);v=v[:,0]
   e.append(float(l[0]));ds.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(e),np.array(ds))
  cache.update(key=key,ans=ans);return ans
 def fun(p):return -(p[6]+(p[4]+p[5])/2)/5
 def jac(p):return -np.array([0,0,0,0,.1,.1,.2])
 cons=[{'type':'eq','fun':lambda p:np.dot(p[:4],[2,2,4,2])-10,'jac':lambda p:np.array([2,2,4,2,0,0,0])},
       {'type':'ineq','fun':lambda p:evals(p)[0]-p[6],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 def cb(p): print('step',p,fun(p),flush=True)
 res=minimize(fun,[1,1,1,1,-1.26297,-1.26297,-2.71725],jac=jac,method='SLSQP',bounds=[(0.05,5)]*4+[(-4,2)]*2+[(None,None)],constraints=cons,callback=cb,options={'maxiter':100,'ftol':1e-10})
 print(res, evals(res.x)[0],flush=True)
 return res
def certificate():
 B,edges=blocks()
 p=np.array([41741,161501,75457,145844,-54309,-188561],dtype=np.int64)
 c=-265708;q=100000
 assert p[:4]@[2,2,4,2]==10*q
 margins=[]
 for holes,A in sorted(B.items()):
  M=np.einsum('a,aij->ij',p,A)-5*c*np.eye(len(A[0]),dtype=np.int64)
  assert np.array_equal(M,M.T)
  R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M)))*10000000).astype(np.int64).astype(object)
  D=M.astype(object)*10000000**2-R@R.T
  assert np.array_equal(D,D.T)
  margin=min(D[i,i]-sum(abs(x) for j,x in enumerate(row) if j!=i) for i,row in enumerate(D))
  assert margin>0,(holes,margin)
  margins.append((holes,len(M),margin))
 print(margins)
 return Fraction(1,5)*(Fraction(c,q)+Fraction(int(p[4]+p[5]),2*q))
def coverage():
    q=100000; p=[41741,161501,75457,145844]
    sites=list(product(range(8),repeat=2)); cov=Counter(); mcov=Counter()
    _,bonds=blocks()
    all_edges={tuple(sorted((v,((v[0]+a)%8,(v[1]+b)%8)))) for v in sites for a,b in [(1,0),(0,1)]}
    for x,y in sites:
        for swap in [False,True]:
            def site(k):
                a,b=divmod(k,4)
                if swap:a,b=b,a
                return (x+a)%8,(y+b)%8
            for a,b,i in bonds:cov[tuple(sorted((site(a),site(b))))]+=p[i]
            for k in range(8):mcov[(site(k),0 if k%4 in (0,3) else 1)]+=1
    assert cov=={e:10*q for e in all_edges}
    assert mcov=={(i,k):8 for i in sites for k in range(2)}
if __name__=="__main__":
    coverage()
    print(certificate())

