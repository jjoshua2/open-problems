from itertools import product
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import numpy as np
from fractions import Fraction
import json,sys,time

def blocks():
 Lx=Ly=3;n=9
 edges=[(x*Ly+y,(x+1)*Ly+y,0 if y==1 else 1) for x in range(Lx-1) for y in range(Ly)]
 edges += [(x*Ly+y,x*Ly+y+1,0 if x==1 else 1) for x in range(Lx) for y in range(Ly-1)]
 groups={}
 for s in product(range(3),repeat=n):
  h=s.count(0); up=s.count(1); down=s.count(2)
  if up-down in (0,1):groups.setdefault(h,[]).append(s)
 out={}
 for holes,basis in groups.items():
  ix={s:k for k,s in enumerate(basis)}
  A=np.zeros((5,len(basis),len(basis)),dtype=np.int8)
  for k,s in enumerate(basis):
   for i in range(n):
    if s[i]==0:
     t=int(i//3==1)+int(i%3==1)
     A[2+t,k,k]=-5*(sum(s[z]==0 for z in range(n) if int(z//3==1)+int(z%3==1)==t))
   for i,j,t in edges:
    if s[i] and s[j] and s[i]!=s[j]:
     A[t,k,k]-=1
     p=list(s);p[i],p[j]=p[j],p[i];A[t,ix[tuple(p)],k]+=1
    elif bool(s[i])!=bool(s[j]):
     p=list(s);p[i],p[j]=p[j],p[i];sgn=(-1)**sum(x!=0 for x in s[i+1:j])
     A[t,ix[tuple(p)],k]-=5*sgn
  assert np.array_equal(A,A.transpose(0,2,1))
  out[holes]=[csr_matrix(a.astype(np.int64)) for a in A]
 return out,edges
def opt(B):
 groups=sorted(B)
 mats={h:[a.astype(float)/5 for a in B[h]] for h in groups}
 rng=np.random.default_rng(3); starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups}
 cache={}
 def evals(p):
  x=p[:5];key=tuple(x)
  if cache.get("key")==key:return cache["ans"]
  e=[];ds=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1:l=np.array([M[0,0]]);v=np.ones(1)
   else:l,v=eigsh(M,k=1,which='SA',tol=1e-10,v0=starts[h]);v=v[:,0]
   e.append(float(l[0]));ds.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(e),np.array(ds));cache.update(key=key,ans=ans);return ans
 def fun(p):return -(p[5]+(p[2]*4+p[3]*4+p[4])/8)/6
 def jac(p):return -np.array([0,0,.5/6,.5/6,.125/6,1/6])
 cons=[{'type':'eq','fun':lambda p:np.dot(p[:2],[4,8])-12,'jac':lambda p:np.array([4,8,0,0,0,0])},
       {'type':'ineq','fun':lambda p:evals(p)[0]-p[5],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 def cb(p):print('step',p,fun(p),flush=True)
 res=minimize(fun,[1,1,-1.2,-1.2,-1.2,-3.2],jac=jac,method='SLSQP',bounds=[(.05,5)]*2+[(-5,2)]*3+[(None,None)],constraints=cons,callback=cb,options={'maxiter':100,'ftol':1e-10})
 print(res,evals(res.x)[0],flush=True);return res
def cert():
 B,edges=blocks()
 p=np.array([180470,59765,-40378,-122384,-363982],dtype=np.int64)
 c=-329110;q=100000
 assert p[:2]@[4,8]==12*q
 margins=[]
 S=2**14
 for holes,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A)).toarray()-5*c*np.eye(A[0].shape[0],dtype=np.int64)
  assert np.array_equal(M,M.T)
  R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M))*60)*S).astype(np.int64)
  # Exact binary64 products: every integer summand and every partial sum
  # has magnitude <= max squared row norm, by Cauchy-Schwarz.
  assert int(np.max(abs(R)))**2*len(R)<2**63
  row_max=int(np.max(np.sum(R*R,axis=1)))
  assert row_max<2**53
  F=R.astype(np.float64)
  Q=F@F.T
  assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
  assert int(np.max(abs(M)))*S**2+row_max<2**63
  D=M*S**2-Q.astype(np.int64)
  assert np.array_equal(D,D.T)
  assert int(np.max(abs(D)))*len(D)*2<2**63
  margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
  assert margin>0,(holes,margin)
  margins.append((holes,len(M),row_max,margin))
 print(margins)
 return (Fraction(c,q)+Fraction(int(4*p[2]+4*p[3]+p[4]),8*q))/6
def coverage():
 q=100000;p=[180470,59765]
 sites=list(product(range(8),repeat=2));cov=Counter();mcov=Counter()
 # Same cluster as blocks(), but no need to build the matrices.
 bonds=[(x*3+y,(x+1)*3+y,0 if y==1 else 1) for x in range(2) for y in range(3)]
 bonds += [(x*3+y,x*3+y+1,0 if x==1 else 1) for x in range(3) for y in range(2)]
 all_edges={tuple(sorted((v,((v[0]+a)%8,(v[1]+b)%8)))) for v in sites for a,b in [(1,0),(0,1)]}
 for x,y in sites:
  def site(k):
   a,b=divmod(k,3);return (x+a)%8,(y+b)%8
  for a,b,i in bonds:cov[tuple(sorted((site(a),site(b))))]+=p[i]
  for k in range(9):mcov[(site(k),int(k//3==1)+int(k%3==1))]+=1
 assert cov=={e:6*q for e in all_edges}
 assert mcov=={(i,k):[4,4,1][k] for i in sites for k in range(3)}
if __name__=="__main__":
 coverage()
 print(cert())

