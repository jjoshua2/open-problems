"""Independent local dual construction: split bond components and add cancelling pairs."""
import numpy as np
from itertools import product
from fractions import Fraction
from collections import Counter
from scipy.sparse import csr_matrix,coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
import time,json

def build():
 n=9;pos=[divmod(i,3) for i in range(n)]
 pairs=[]
 for i,(x,y) in enumerate(pos):
  for j,(u,v) in enumerate(pos):
   if i>=j:continue
   dx,dy=abs(u-x),abs(v-y)
   if dx+dy==1:
    t=0 if (x,y)==(1,1) or (u,v)==(1,1) else 1
    pairs.append((i,j,t,1))
   elif dx==dy==1:
    # center-corner +1, edge-edge -1. Four each.
    w=1 if (x,y)==(1,1) or (u,v)==(1,1) else -1
    pairs.append((i,j,2,w))
   elif dx+dy==2:
    # center line +2, two exterior lines -1. Two central and four outer.
    w=2 if (x==u==1 or y==v==1) else -1
    pairs.append((i,j,3,w))
 # Component 0..5 nearest hopping, spin, density for each class;
 # 6..8 diagonal balanced T,S,D; 9..11 straight-2 balanced T,S,D;
 # 12..14 chemical potentials by site type (corner,edge,center).
 groups={}
 for s in product(range(3),repeat=n): # empty, up, down
  if s.count(1)-s.count(2) in (0,1):groups.setdefault(s.count(0),[]).append(s)
 mat={}
 for holes,basis in groups.items():
  ix={s:k for k,s in enumerate(basis)}
  rows=[[] for i in range(15)];cols=[[] for i in range(15)];data=[[] for i in range(15)]
  def add(t,i,j,v):
   if v:rows[t].append(i);cols[t].append(j);data[t].append(v)
  for k,s in enumerate(basis):
   for i in range(n):
    if s[i]==0:
     x,y=pos[i];add(12+int(x==1)+int(y==1),k,k,-10)
   for i,j,t,w in pairs:
    T,S,D=3*t,3*t+1,3*t+2
    if bool(s[i])!=bool(s[j]):
     p=list(s);p[i],p[j]=p[j],p[i];sgn=(-1)**sum(x!=0 for x in s[i+1:j])
     add(T,ix[tuple(p)],k,-10*sgn*w)
    elif s[i] and s[j]:
     add(D,k,k,-w)
     if s[i]==s[j]:add(S,k,k,w)
     else:
      add(S,k,k,-w)
      p=list(s);p[i],p[j]=p[j],p[i];add(S,ix[tuple(p)],k,2*w)
  A=[coo_matrix((v,(r,c)),shape=(len(basis),)*2,dtype=np.int64).tocsr() for r,c,v in zip(rows,cols,data)]
  assert all((a-a.T).nnz==0 for a in A)
  mat[holes]=A
 return mat,pairs

def optimize(B,mode='all'):
 groups=sorted(B)
 mats={h:[a.astype(float)/10 for a in B[h]] for h in groups}
 # p=[central T,S,D, diag T,S,D, line T,S,D, mu_corner,mu_edge,mu_center,c]
 # perimeter weights (3-central)/2 are dependent, giving global W=6.
 rng=np.random.default_rng(17);starts={h:rng.standard_normal(B[h][0].shape[0]) for h in groups}
 cache={}
 def coeff(p):
  return np.r_[p[:3],(3-p[:3])/2,p[3:12]]
 def evals(p):
  x=coeff(p);key=tuple(x)
  if cache.get('key')==key:return cache['ans']
  E=[];D=[]
  for h in groups:
   M=sum(a*w for a,w in zip(mats[h],x))
   if M.shape[0]==1:l=[M[0,0]];v=np.ones(1)
   else:
    l,v=eigsh(M,k=1,which='SA',tol=1e-10,v0=starts[h],maxiter=10000);v=v[:,0]
   ds=np.array([float(v@(a@v)) for a in mats[h]])
   E.append(l[0]);D.append(np.r_[ds[:3]-ds[3:6]/2,ds[6:]])
  ans=(np.array(E),np.array(D));cache.update(key=key,ans=ans)
  return ans
 def fun(p):return -(p[12]+(4*p[9]+4*p[10]+p[11])/8)/6
 def jac(p):return -np.r_[np.zeros(9),.5/6,.5/6,.125/6,1/6]
 cons=[{'type':'ineq','fun':lambda p:evals(p)[0]-p[12],'jac':lambda p:np.c_[evals(p)[1],-np.ones(len(groups))]}]
 p0=np.r_[[1.8047]*3,np.zeros(6),[-.40378,-1.22384,-3.63982,-3.2911]]
 bounds=[(-1,4)]*3+[(-2,2)]*6+[(-6,3)]*3+[(None,None)]
 if mode=='split':bounds[3:9]=[(0,0)]*6
 def cb(p):
  print('candidate',fun(p),'min_slack',float(min(evals(p)[0]-p[12])),list(p),flush=True)
 res=minimize(fun,p0,jac=jac,method='SLSQP',bounds=bounds,constraints=cons,callback=cb,options={'maxiter':150,'ftol':1e-9})
 print(res,evals(res.x)[0],flush=True)
 print('coeff',list(coeff(res.x)), 'c',res.x[-1],flush=True)
 return res
def coefficients():
 q=100000
 p=np.array([170412,222058,400000,64794,38971,-50000,-1022,-21266,-158928,5240,20827,157106,-110039,-74791,-296976],dtype=np.int64)
 assert np.all(4*p[:3]+8*p[3:6]==12*q)
 return p,-322520,q
def cert():
 B,pairs=build();p,c,q=coefficients();S=2**14
 margins=[]
 for holes,A in sorted(B.items()):
  M=sum(int(k)*a for k,a in zip(p,A)).toarray()-10*c*np.eye(A[0].shape[0],dtype=np.int64)
  assert np.array_equal(M,M.T)
  R=np.rint(np.linalg.cholesky(M.astype(float)-np.eye(len(M))*120)*S).astype(np.int64)
  assert int(np.max(abs(R)))**2*len(R)<2**63
  rowmax=int(np.max(np.sum(R*R,axis=1)));assert rowmax<2**53
  F=R.astype(float);Q=F@F.T
  assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
  assert int(np.max(abs(M)))*S**2+rowmax<2**63
  D=M*S**2-Q.astype(np.int64)
  assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
  margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
  assert margin>0,(holes,margin)
  margins.append((holes,len(M),rowmax,margin))
 print(margins)
 return (Fraction(c,q)+Fraction(int(4*p[12]+4*p[13]+p[14]),8*q))/6
def coverage(periods=((8,0),(0,8))):
 (u,v),(w,z)=periods;mod=abs(u*z-v*w)
 def key(x,y):return ((z*x-w*y)%mod,(-v*x+u*y)%mod)
 coords={}
 for x,y in product(range(mod),repeat=2):
  coords.setdefault(key(x,y),(x,y))
 assert len(coords)==mod
 G={tuple(sorted((k,key(x+i,y+j)))) for k,(x,y) in coords.items() for i,j in [(1,0),(0,1)]}
 assert len(G)==2*mod and all(a!=b for a,b in G)
 p,c,q=coefficients()
 # Recompute local class geometry by distances, ensure same weights and classes.
 B,pairs=build()
 cover=[Counter() for _ in range(3)];mu=Counter()
 for x,y in coords.values():
  sites=[key(x+i,y+j) for i,j in product(range(3),repeat=2)]
  assert len(set(sites))==9
  for i,j,t,coef in pairs:
   ep=tuple(sorted((sites[i],sites[j])))
   for a in range(3):cover[a][ep]+=int(p[3*t+a])*coef
  for i,k in enumerate(sites):
   a,b=divmod(i,3);mu[k]+=int(p[12+int(a==1)+int(b==1)])
 for cov in cover:
  assert {k:v for k,v in cov.items() if v}=={k:6*q for k in G}
 assert mu=={k:int(4*p[12]+4*p[13]+p[14]) for k in coords}
if __name__=='__main__':
 for per in [((8,0),(0,8)),((3,3),(3,-3)),((5,1),(-1,5))]:coverage(per)
 print(cert())

