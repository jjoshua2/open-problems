"""Weighted finite-cluster lower bound for Hubbard U=8, filling 7/8."""
from itertools import product,combinations
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import numpy as np
from fractions import Fraction

def build(Lx=2,Ly=3):
 n=Lx*Ly
 edges=[(x*Ly+y,(x+1)*Ly+y,0 if y in (0,Ly-1) else 1) for x in range(Lx-1) for y in range(Ly)]
 edges += [(x*Ly+y,x*Ly+y+1,2) for x in range(Lx) for y in range(Ly-1)]
 edge_n=[sum(t==v for _,_,t in edges) for v in range(3)]
 def mask(a):return sum(1<<i for i in a)
 out={}
 for ne in range(2*n+1):
  u=(ne+1)//2;d=ne//2
  b=list(product((mask(a) for a in combinations(range(n),u)),(mask(a) for a in combinations(range(n),d))))
  idx={s:i for i,s in enumerate(b)}
  A=np.zeros((7,len(b),len(b)),dtype=np.int8)
  for j,(U,D) in enumerate(b):
   for i in range(n):
    t=0 if i%Ly in (0,Ly-1) else 1
    u_occ=(U>>i)&1;d_occ=(D>>i)&1
    A[3+t,j,j]+=u_occ*d_occ
    A[5+t,j,j]-=u_occ+d_occ
   for i,k,t in edges:
    m=(1<<i)|(1<<k);between=((1<<k)-1)^((1<<(i+1))-1)
    for spin in [0,1]:
     s=[U,D][spin]
     if ((s>>i)^(s>>k))&1:
      p=[U,D];p[spin]^=m;sgn=(-1)**((s&between).bit_count())
      A[t,idx[tuple(p)],j]-=sgn
  assert np.array_equal(A,A.transpose(0,2,1))
  out[ne]=[csr_matrix(a.astype(np.int64)) for a in A]
 return out,edges,edge_n

def optimize(B):
 groups=sorted(B)
 mats={h:[a.astype(float) for a in B[h]] for h in groups}
 rng=np.random.default_rng(4); starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups}
 cache={}
 def evals(p):
  x=p[:7];key=tuple(x)
  if cache.get("key")==key:return cache["ans"]
  e=[];ds=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1:l=np.array([M[0,0]]);v=np.ones(1)
   else:l,v=eigsh(M,k=1,which='SA',tol=1e-10,v0=starts[h]);v=v[:,0]
   e.append(float(l[0]));ds.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(e),np.array(ds));cache.update(key=key,ans=ans);return ans
 def fun(p):return -2/7*(p[7]+.875*(p[5]*4+p[6]*2))
 def jac(p):return -2/7*np.array([0,0,0,0,0,3.5,1.75,1])
 cons=[{'type':'eq','fun':lambda p:np.dot(p[:3],[2,1,4])-7,'jac':lambda p:np.array([2,1,4,0,0,0,0,0])},
       {'type':'eq','fun':lambda p:np.dot(p[3:5],[4,2])-28,'jac':lambda p:np.array([0,0,0,4,2,0,0,0])},
       {'type':'ineq','fun':lambda p:evals(p)[0]-p[7],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 def cb(p):print('step',p,fun(p),flush=True)
 res=minimize(fun,[1,1,1,14/3,14/3,.985,.985,-9.181],jac=jac,method='SLSQP',
   bounds=[(.05,5)]*3+[(0,14)]*2+[(-5,6)]*2+[(None,None)],constraints=cons,callback=cb,options={'maxiter':100,'ftol':1e-10})
 print(res,evals(res.x)[0],flush=True);return res
def verify():
 B,edges,counts=build()
 p=np.array([63682,168820,100954,308411,783178,49779,193059],dtype=np.int64)
 c=-892570;q=100000;S=2**14
 assert p[:3]@[2,1,4]==7*q and p[3:5]@[4,2]==28*q
 margins=[]
 for ne,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A)).toarray()-c*np.eye(A[0].shape[0],dtype=np.int64)
  assert np.array_equal(M,M.T)
  R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M))*12)*S).astype(np.int64)
  assert int(np.max(abs(R)))**2*len(R)<2**63
  rowmax=int(np.max(np.sum(R*R,axis=1)));assert rowmax<2**53
  Q=R.astype(float)@R.astype(float).T
  assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
  assert int(np.max(abs(M)))*S**2+rowmax<2**63
  D=M*S**2-Q.astype(np.int64)
  assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
  margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
  assert margin>0,(ne,margin)
  margins.append((ne,len(M),rowmax,margin))
 print(margins)
 return Fraction(2,7)*(Fraction(c,q)+Fraction(7,8)*Fraction(int(4*p[5]+2*p[6]),q))
def coverage():
 q=100000;p=[63682,168820,100954,308411,783178,49779,193059]
 sites=list(product(range(8),repeat=2));cov=Counter();ucov=Counter();mcov=Counter()
 edges=[(y,y+3,0 if y in (0,2) else 1) for y in range(3)]+[(x*3+y,x*3+y+1,2) for x in range(2) for y in range(2)]
 all_edges={tuple(sorted((v,((v[0]+a)%8,(v[1]+b)%8)))) for v in sites for a,b in [(1,0),(0,1)]}
 for x,y in sites:
  for swap in [False,True]:
   def site(k):
    a,b=divmod(k,3)
    if swap:a,b=b,a
    return (x+a)%8,(y+b)%8
   for a,b,i in edges:cov[tuple(sorted((site(a),site(b))))]+=p[i]
   for k in range(6):
    t=0 if k%3 in (0,2) else 1
    ucov[site(k)]+=p[3+t];mcov[site(k)]+=p[5+t]
 assert cov=={e:7*q for e in all_edges}
 assert ucov=={i:56*q for i in sites}
 assert mcov=={i:2*(4*p[5]+2*p[6]) for i in sites}
if __name__=="__main__":
 coverage()
 print(verify())

