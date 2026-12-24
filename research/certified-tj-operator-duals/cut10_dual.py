from itertools import product,combinations
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from fractions import Fraction as F
import json
pos=[(x,y) for x,y in product(range(3),range(4)) if (x,y) not in ((0,0),(2,3))]
inv=[pos.index((2-x,3-y)) for x,y in pos]
def class_geometry():
 raw=[(i,j) for i,j in combinations(range(len(pos)),2) if sum(abs(a-b) for a,b in zip(pos[i],pos[j]))==1]
 orbit=lambda i,j:min((i,j),tuple(sorted((inv[i],inv[j]))))
 labels=sorted(set(orbit(i,j) for i,j in raw))
 e=[(i,j,labels.index(orbit(i,j))) for i,j in raw]
 st=[min(i,inv[i]) for i in range(10)];keys=sorted(set(st));st=[keys.index(i) for i in st]
 return e,st,len(labels),len(keys)
def build():
 edges,st,nb,ns=class_geometry();n=10
 groups={}
 for s in product(range(3),repeat=n):
  if s.count(1)-s.count(2) in (0,1):groups.setdefault(s.count(0),[]).append(s)
 B={}
 for holes,basis in groups.items():
  idx={s:k for k,s in enumerate(basis)}
  r=[[] for i in range(3*nb+ns)];c=[[] for i in r];v=[[] for i in r]
  def add(t,i,j,w):
   if w:r[t].append(i);c[t].append(j);v[t].append(w)
  for k,s in enumerate(basis):
   for i in range(n):
    if s[i]==0:add(3*nb+st[i],k,k,-10)
   for i,j,t in edges:
    if bool(s[i])!=bool(s[j]):
     p=list(s);p[i],p[j]=p[j],p[i]
     sg=(-1)**sum(x!=0 for x in s[i+1:j])
     add(3*t,idx[tuple(p)],k,-10*sg)
    elif s[i] and s[j]:
     add(3*t+2,k,k,-1)
     if s[i]==s[j]:add(3*t+1,k,k,1)
     else:
      add(3*t+1,k,k,-1)
      p=list(s);p[i],p[j]=p[j],p[i];add(3*t+1,idx[tuple(p)],k,2)
  B[holes]=[coo_matrix((vv,(rr,cc)),shape=(len(basis),)*2,dtype=np.int64).tocsr() for rr,cc,vv in zip(r,c,v)]
  assert all((a-a.T).nnz==0 for a in B[holes])
 return B
def optimize(B,split=False,p0=None):
 edges,st,nb,ns=class_geometry()
 Eweights=np.array([sum(t==i for _,_,t in edges) for i in range(nb)])
 Sweights=np.array([st.count(i) for i in range(ns)])
 mats={h:([a.astype(float)/10 for a in B[h]] if split else [sum(B[h][3*i:3*i+3]).astype(float)/10 for i in range(nb)]+[a.astype(float)/10 for a in B[h][3*nb:]]) for h in B}
 groups=sorted(mats)
 rng=np.random.default_rng(27);starts={h:rng.standard_normal(mats[h][0].shape[0]) for h in groups}
 cache={}
 def evals(p):
  x=p[:-1];key=tuple(x)
  if cache.get('key')==key:return cache['ans']
  E=[];D=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1:l=[M[0,0]];v=np.ones(1)
   else:l,v=eigsh(M,k=1,which='SA',tol=1e-9,v0=starts[h],maxiter=12000);v=v[:,0]
   E.append(l[0]);D.append([float(v@(a@v)) for a in mats[h]])
  ans=(np.array(E),np.array(D));cache.update(key=key,ans=ans);return ans
 m=3*nb if split else nb
 def fun(p):return -2/len(edges)*(p[-1]+.125*Sweights@p[m:m+ns])
 def jac(p):return -2/len(edges)*np.r_[np.zeros(m),.125*Sweights,1]
 if split:
  W=np.zeros((3,m+ns+1))
  for i,w in enumerate(Eweights):
   for j in range(3):W[j,3*i+j]=w
 else:W=np.r_[Eweights,np.zeros(ns+1)][None,:]
 cons=[{'type':'eq','fun':lambda p:W@p-len(edges),'jac':lambda p:W},
 {'type':'ineq','fun':lambda p:evals(p)[0]-p[-1],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 if p0 is None:p0=np.r_[np.ones(m),np.full(ns,-1.2),-3.8]
 bounds=([(-2,5)]*m if split else [(.05,5)]*m)+[(-6,3)]*ns+[(None,None)]
 def cb(p):
  if cb.i%5==0:print('step',cb.i,fun(p),min(evals(p)[0]-p[-1]),list(p),flush=True)
  cb.i+=1
 cb.i=0
 res=minimize(fun,p0,jac=jac,method='SLSQP',bounds=bounds,constraints=cons,callback=cb,options={'maxiter':100,'ftol':2e-9})
 print(res,evals(res.x)[0],flush=True)
 print('weights',list(res.x),flush=True)
 return res
def coefficients():
 q=100000
 p=np.array([83641,40204,77537,114933,119353,119949,51952,31756,49377,149433,168440,158182,43681,21988,31571,100241,120434,98389,0,0,0,-86990,-137452,-47279,-58518,-269044],dtype=np.int64)
 p[18:21]=13*q-2*p[:18].reshape(6,3).sum(axis=0)
 assert np.all(2*p[:18].reshape(6,3).sum(axis=0)+p[18:21]==13*q)
 return p,-334950,q
def reduce(holes,M):
 b=[s for s in product(range(3),repeat=10) if s.count(0)==holes and s.count(1)-s.count(2) in (0,1)]
 ix={s:i for i,s in enumerate(b)};idx=np.arange(len(b));ne=10-holes
 assert len(b)==M.shape[0]
 def permute(s):
  return tuple(s[i] for i in inv)
 mapped=np.array([ix[permute(s)] for s in b])
 # Full Fock with one particle at most per site; reversal permutes the
 # occupied orbitals with sign (-1)^C(Ne,2), independent of spin assignment.
 sg=(-1)**(ne*(ne-1)//2)
 Rx=coo_matrix((np.full(len(b),sg,dtype=np.int64),(mapped,idx)),shape=M.shape).tocsr()
 assert np.array_equal(mapped[mapped],idx) and (Rx@M-M@Rx).nnz==0
 if ne%2==0:
  flips=np.array([ix[tuple(3-x if x else 0 for x in s)] for s in b])
  Ry=coo_matrix((np.ones(len(b),dtype=np.int64),(flips,idx)),shape=M.shape).tocsr()
  assert np.array_equal(flips[flips],idx) and (Ry@M-M@Ry).nnz==0 and (Rx@Ry-Ry@Rx).nnz==0
 else:flips=None
 visited=set();orbits=[]
 for k in idx:
  if k in visited:continue
  orb=[int(k),int(mapped[k])] if flips is None else [int(k),int(mapped[k]),int(flips[k]),int(mapped[flips[k]])]
  visited.update(orb);orbits.append(orb)
 assert len(visited)==len(b)
 total=0
 for ex in (-1,1):
  for ey in ((-1,1) if flips is not None else (1,)):
   rr=[];cc=[];dd=[];ncol=0
   signs=[1,ex*sg] if flips is None else [1,ex*sg,ey,ex*ey*sg]
   for orb in orbits:
    vec=Counter()
    for i,w in zip(orb,signs):vec[i]+=w
    vec={i:w for i,w in vec.items() if w}
    if not vec:continue
    z=abs(next(iter(vec.values())));assert {abs(w) for w in vec.values()}=={z}
    for i,w in vec.items():rr.append(i);cc.append(ncol);dd.append(w//z)
    ncol+=1
   if not ncol:continue
   V=coo_matrix((dd,(rr,cc)),shape=(len(b),ncol),dtype=np.int64).tocsr()
   assert (Rx@V-ex*V).nnz==0
   if flips is not None:assert (Ry@V-ey*V).nnz==0
   G=V.T@V
   assert np.all(G.diagonal()>0) and G.nnz==ncol
   total+=ncol
   yield (ex,ey),(V.T@M@V).toarray()
 assert total==len(b)
def cert():
 from scipy.sparse import eye
 B=build();p,c,q=coefficients();S=2**13;margins=[]
 for holes,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A))-10*c*eye(A[0].shape[0],dtype=np.int64,format='csr')
  for sec,M0 in reduce(holes,M):
   assert np.array_equal(M0,M0.T)
   R=np.rint(np.linalg.cholesky(M0.astype(float)-np.eye(len(M0))*250)*S).astype(np.int64)
   assert int(np.max(abs(R)))**2*len(R)<2**63
   rowmax=int(np.max(np.sum(R*R,axis=1)));assert rowmax<2**53
   rr=R.astype(float);Q=rr@rr.T
   assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
   assert int(np.max(abs(M0)))*S**2+rowmax<2**63
   D=M0*S**2-Q.astype(np.int64)
   assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
   margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
   assert margin>0,(holes,sec,margin)
   margins.append((holes,sec,len(M0),rowmax,margin))
 print(margins)
 return F(2,13)*(F(c,q)+F(int(2*sum(p[21:26])),8*q))
def coverage(periods=((8,0),(0,8))):
 (u,v),(w,z)=periods;mod=abs(u*z-v*w)
 def key(x,y):return ((z*x-w*y)%mod,(-v*x+u*y)%mod)
 coords={}
 for x,y in product(range(mod),repeat=2):coords.setdefault(key(x,y),(x,y))
 assert len(coords)==mod
 G={tuple(sorted((k,key(x+i,y+j)))) for k,(x,y) in coords.items() for i,j in [(1,0),(0,1)]}
 assert len(G)==2*mod and all(a!=b for a,b in G)
 p,c,q=coefficients();edges,st,nb,ns=class_geometry()
 cov=[Counter() for _ in range(3)];mu=Counter()
 for x,y in coords.values():
  for swap,sx,sy in product((False,True),(-1,1),(-1,1)):
   def site(k):
    a,b=pos[k]
    if swap:a,b=b,a
    return key(x+sx*a,y+sy*b)
   sites=[site(i) for i in range(10)]
   assert len(set(sites))==10
   for i,j,t in edges:
    ep=tuple(sorted((sites[i],sites[j])))
    for a in range(3):cov[a][ep]+=int(p[3*t+a])
   for i,k in enumerate(sites):mu[k]+=int(p[21+st[i]])
 for cc in cov:assert cc=={k:52*q for k in G}
 assert mu=={k:int(16*sum(p[21:26])) for k in coords}
if __name__=='__main__':
 for per in [((8,0),(0,8)),((3,3),(3,-3)),((5,1),(-1,5))]:coverage(per)
 print(cert())

