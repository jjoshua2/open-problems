from itertools import product,combinations
from collections import Counter,defaultdict
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from fractions import Fraction as F
import json
def motifs():
 pos=[divmod(i,3) for i in range(9)]
 # pair type 0/1 nearest, 2 diagonal balanced, 3 straight-two balanced
 pairs=[]
 for i,(x,y) in enumerate(pos):
  for j,(u,v) in enumerate(pos):
   if i>=j:continue
   dx,dy=abs(u-x),abs(v-y)
   if dx+dy==1:pairs.append((i,j,0 if 4 in (i,j) else 1,1))
   elif dx==dy==1:pairs.append((i,j,2,1 if 4 in (i,j) else -1))
   elif dx+dy==2:pairs.append((i,j,3,2 if (x==u==1 or y==v==1) else -1))
 # NN bond with adjacent spectator (one endpoint only). Group in exact
 # oriented translation classes by ordered endpoint vectors and spectator.
 # Each indicator is balanced independently in that oriented class.
 groups=defaultdict(list)
 for i,j,t,w in pairs:
  if t>1:continue
  x,y=pos[i];u,v=pos[j]
  for k,(a,b) in enumerate(pos):
   if k in (i,j):continue
   if min(abs(a-x)+abs(b-y),abs(a-u)+abs(b-v))!=1:continue
   key=(u-x,v-y,a-x,b-y)
   groups[key].append((i,j,k))
 triples=[]
 for key,items in groups.items():
  dx,dy,qx,qy=key
  # collinear or corner motif, keep C4/D4 covariant
  line=(dx*qy-dy*qx)==0
  indicators=[(0,lambda i,j,k:4 in (i,j))] if line else [(1,lambda i,j,k:k==4),(2,lambda i,j,k:4 in (i,j))]
  for a,fn in indicators:
   n=len(items);count=sum(fn(i,j,k) for i,j,k in items)
   for i,j,k in items:
    c=n*int(fn(i,j,k))-count
    if c:triples.append((i,j,k,a,c))
 return pairs,triples

def build():
 pairs,triples=motifs();pos=[divmod(i,3) for i in range(9)]
 # 0..11 pair T,S,D as before; 12..20 triple T,S,D; 21..23 hole chemical.
 groups={}
 for s in product(range(3),repeat=9):
  if s.count(1)-s.count(2) in (0,1):groups.setdefault(s.count(0),[]).append(s)
 B={}
 for holes,basis in groups.items():
  idx={s:k for k,s in enumerate(basis)}
  rr=[[] for j in range(24)];cc=[[] for j in range(24)];vv=[[] for j in range(24)]
  def add(t,i,j,v):
   if v:rr[t].append(i);cc[t].append(j);vv[t].append(v)
  def term(t,i,j,w,k,s):
   T,S,D=t,t+1,t+2
   if bool(s[i])!=bool(s[j]):
    p=list(s);p[i],p[j]=p[j],p[i];sgn=(-1)**sum(x!=0 for x in s[i+1:j])
    add(T,idx[tuple(p)],k,-10*sgn*w)
   elif s[i] and s[j]:
    add(D,k,k,-w)
    if s[i]==s[j]:add(S,k,k,w)
    else:
     add(S,k,k,-w);p=list(s);p[i],p[j]=p[j],p[i];add(S,idx[tuple(p)],k,2*w)
  for k,s in enumerate(basis):
   for i in range(9):
    if s[i]==0:
     x,y=pos[i];add(21+int(x==1)+int(y==1),k,k,-10)
   for i,j,t,w in pairs:term(3*t,i,j,w,k,s)
   for i,j,h,t,w in triples:
    if s[h]==0:term(12+3*t,i,j,w,k,s)
  A=[coo_matrix((v,(r,c)),shape=(len(basis),)*2,dtype=np.int64).tocsr() for r,c,v in zip(rr,cc,vv)]
  assert all((a-a.T).nnz==0 for a in A)
  B[holes]=A
 return B
def optimize(B):
 groups=sorted(B);mats={h:[a.astype(float)/10 for a in B[h]] for h in groups}
 rng=np.random.default_rng(17);starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups}
 cache={}
 # variables central 3, longer pairs 6, triples 9, mu3, c
 def coeff(p):return np.r_[p[:3],(3-p[:3])/2,p[3:21]]
 def evals(p):
  x=coeff(p);key=tuple(x)
  if cache.get('key')==key:return cache['ans']
  E=[];D=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1:l=[M[0,0]];v=np.ones(1)
   else:l,v=eigsh(M,k=1,which='SA',tol=2e-10,v0=starts[h],maxiter=10000);v=v[:,0]
   ds=np.array([float(v@(a@v)) for a in mats[h]])
   E.append(l[0]);D.append(np.r_[ds[:3]-ds[3:6]/2,ds[6:]])
  ans=(np.array(E),np.array(D));cache.update(key=key,ans=ans);return ans
 def fun(p):return -(p[21]+(4*p[18]+4*p[19]+p[20])/8)/6
 def jac(p):return -np.r_[np.zeros(18),.5/6,.5/6,.125/6,1/6]
 cons=[{'type':'ineq','fun':lambda p:evals(p)[0]-p[21],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 p0=np.r_[[1.70412,2.22058,4.0,-.01022,-.21266,-1.58928,.05240,.20827,1.57106], np.zeros(9),[-1.10039,-.74791,-2.96976,-3.22520]]
 bounds=[(-1,4)]*3+[(-2,2)]*6+[(-1,1)]*9+[(-6,3)]*3+[(None,None)]
 def cb(p):
  if cb.i%10==0:print(cb.i,fun(p),float(min(evals(p)[0]-p[21])),list(p),flush=True)
  cb.i+=1
 cb.i=0
 res=minimize(fun,p0,jac=jac,method='SLSQP',bounds=bounds,constraints=cons,callback=cb,options={'maxiter':150,'ftol':1e-9})
 print(res,evals(res.x)[0],flush=True)
 print('coeff',list(coeff(res.x)), 'c',res.x[-1],flush=True)
 return res
def coefficients():
 q=100000
 p=np.array([162880,284932,398434,68560,7534,-49217,4089,-15336,-165279,570,13269,141857,-2567,2987,-4898,3315,-6684,19340,11255,-32991,4366,-108393,-68908,-317379],dtype=np.int64)
 assert np.all(4*p[:3]+8*p[3:6]==12*q)
 return p,-322440,q
def cert():
 B=build();p,c,q=coefficients();S=2**14
 margins=[]
 for holes,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A)).toarray()-10*c*np.eye(A[0].shape[0],dtype=np.int64)
  assert np.array_equal(M,M.T)
  R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M))*130)*S).astype(np.int64)
  assert int(np.max(abs(R)))**2*len(R)<2**63
  rowmax=int(np.max(np.sum(R*R,axis=1)));assert rowmax<2**53
  rf=R.astype(float);Q=rf@rf.T
  assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
  assert int(np.max(abs(M)))*S**2+rowmax<2**63
  D=M*S**2-Q.astype(np.int64)
  assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
  margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
  assert margin>0,(holes,margin)
  margins.append((holes,len(M),rowmax,margin))
 print(margins)
 return (F(c,q)+F(int(4*p[21]+4*p[22]+p[23]),8*q))/6
def coverage(periods=((8,0),(0,8))):
 (u,v),(w,z)=periods;mod=abs(u*z-v*w)
 def key(x,y):return ((z*x-w*y)%mod,(-v*x+u*y)%mod)
 coords={}
 for x,y in product(range(mod),repeat=2):coords.setdefault(key(x,y),(x,y))
 assert len(coords)==mod
 G={tuple(sorted((k,key(x+i,y+j)))) for k,(x,y) in coords.items() for i,j in [(1,0),(0,1)]}
 assert len(G)==2*mod and all(a!=b for a,b in G)
 p,c,q=coefficients();pairs,triples=motifs()
 cover=[Counter() for _ in range(3)];tri=[Counter() for _ in range(3)];mu=Counter()
 for x,y in coords.values():
  sites=[key(x+i,y+j) for i,j in product(range(3),repeat=2)]
  assert len(set(sites))==9
  for i,j,t,coef in pairs:
   ep=tuple(sorted((sites[i],sites[j])))
   for a in range(3):cover[a][ep]+=int(p[3*t+a])*coef
  for i,j,k,t,coef in triples:
   ep=tuple(sorted((sites[i],sites[j])))+(sites[k],)
   for a in range(3):tri[a][ep]+=int(p[12+3*t+a])*coef
  for i,k in enumerate(sites):
   a,b=divmod(i,3);mu[k]+=int(p[21+int(a==1)+int(b==1)])
 for cov in cover:assert {k:v for k,v in cov.items() if v}=={k:6*q for k in G}
 for cov in tri:assert all(x==0 for x in cov.values())
 assert mu=={k:int(4*p[21]+4*p[22]+p[23]) for k in coords}
if __name__=='__main__':
 for per in [((8,0),(0,8)),((3,3),(3,-3)),((5,1),(-1,5))]:coverage(per)
 print(cert())

