import numpy as np,itertools,math
from scipy.sparse import coo_matrix,kron,eye,diags
from scipy.sparse.linalg import eigsh
from scipy.optimize import differential_evolution,minimize
from functools import lru_cache
M=50
def rel(r,nup,ndn):
 st=[(a,b)for a in range(4)for b in range(4)if a.bit_count()==nup and b.bit_count()==ndn];d=len(st);ix={x:i for i,x in enumerate(st)}
 H=np.zeros((d,d));D=[]
 for k,(a,b)in enumerate(st):
  D.append((a&1)+(b&1)-((a>>1)&1)-((b>>1)&1))
  if nup==1:H[k,ix[(a^3,b)]]=-r
  if ndn==1:H[k,ix[(a,b^3)]]=-r
 B=np.diag(np.sqrt(np.arange(1,M+1)),1);B+=B.T
 A=np.kron(np.eye(M+1),H)+np.kron(np.diag(np.arange(M+1)*.5),np.eye(d))+np.kron(B,np.diag(D)/2**1.5)
 return np.linalg.eigvalsh(A)[0]-(nup+ndn)**2/4
@lru_cache(maxsize=20000)
def loc(r):
 return np.array([min(rel(r,u,n-u)for u in range(3)if 0<=n-u<=2)for n in range(5)])
def chain(L,P):
 st=[sum(1<<i for i in q)for q in itertools.combinations(range(L),2)];idx={x:i for i,x in enumerate(st)};d=len(st);rr=[];cc=[]
 for k,x in enumerate(st):
  for a,b in [(i,i+1)for i in range(L-1)]+([(L-1,0)]if P else []):
   if ((x>>a)&1)!=((x>>b)&1):rr.append(k);cc.append(idx[x^(1<<a)^(1<<b)])
 A=coo_matrix((-np.ones(len(rr)),(rr,cc)),shape=(d,d)).tocsr();T=kron(A,eye(d))+kron(eye(d),A)
 D=diags([(x&y).bit_count() for x in st for y in st])
 return T,D
for L,P in [(12,False),(12,True),(16,False)]:
 T,D=chain(L,P)
 def f(x,report=False):
  a,b=x
  if b<1e-5:return 1e3
  # all full oscillator onsite weight b allocated to edges; rest complete square.
  E=b*loc(round(a/b,10));S=-b/2*np.arange(3)**2
  cand=[(E[j]-E[i])/(j-i)for j in range(1,5)for i in range(j)]+([(S[j]-S[i])/(j-i)for j in range(1,3)for i in range(j)]if not P else [])
  lo=max((L if P else L-1)*min(E-mu*np.arange(5))+(0 if P else 2*min(S-mu*np.arange(3)))+8*mu for mu in cand)
  e=(-4*(1-b) if a==1 else eigsh((1-a)*T-2*(1-b)*D,k=1,which='SA',tol=1e-8,v0=np.ones(T.shape[0]),return_eigenvectors=False)[0])-4*(1-b)
  return (e+lo,e,lo)if report else -(e+lo)
 for b in [1,.8,.6,.4,.2]:
  r=minimize(lambda x:f([float(x[0]),b]),[.2],bounds=[(0,1)],method='Nelder-Mead',options={'maxiter':30,'xatol':1e-4})
  print(L,P,'b',b,'a',r.x[0],f([r.x[0],b],True),flush=True)
 r=minimize(f,[.2,.6],bounds=[(0,.999),(0.05,1)],method='Nelder-Mead',options={'maxiter':100,'xatol':1e-5})
 print(L,P,'OPT',r.x,f(r.x,True),flush=True)
