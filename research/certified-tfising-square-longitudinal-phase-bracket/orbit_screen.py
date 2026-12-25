import numpy as np,time,json
from scipy.sparse.linalg import LinearOperator,eigsh,cg
from fractions import Fraction as F
def model(S):
 S=sorted(s for s in S if s!=(0,0))+[(0,0)] # omit invariant center bit
 n=len(S);N=1<<(n-1);B=np.arange(N,dtype=np.int32)
 perms=[]
 for sw in [False,True]:
  for sx in [-1,1]:
   for sy in [-1,1]:
    p=[S.index((sx*(y if sw else x),sy*(x if sw else y))) for x,y in S]
    assert p[-1]==n-1 and len(set(p))==n
    perms.append(p)
 assert len(set(map(tuple,perms)))==8
 canon=B.copy()
 for p in perms:
  t=np.zeros(N,dtype=np.int32)
  for c in range(0,n-1,8):
   lut=np.array([sum((1<<p[c+i]) for i in range(min(8,n-1-c)) if b>>i&1) for b in range(256)],dtype=np.int32)
   t|=lut[(B>>c)&255]
  np.minimum(canon,t,out=canon)
 rep=B[canon==B];del t
 ids=np.empty(N,dtype=np.int32);ids[rep]=np.arange(len(rep),dtype=np.int32);idx=ids[canon];del ids,canon,B
 sizes=np.bincount(idx,minlength=len(rep)).astype(np.int64);assert sum(sizes)==N and np.all((sizes==1)|(sizes==2)|(sizes==4)|(sizes==8))
 sqrt=np.sqrt(sizes);count=np.zeros(len(rep),dtype=np.int8)
 for i in range(n-1):count+=(rep>>i&1).astype(np.int8)
 E=[(i,j) for i in range(n) for j in range(i) if abs(S[i][0]-S[j][0])+abs(S[i][1]-S[j][1])==1]
 d=np.array([4-sum(i in e for e in E) for i in range(n)],dtype=np.int64)
 flips=np.array([idx[rep^(((1<<i)^(1<<j))&(N-1))] for i,j in E],dtype=np.int32)
 Z=np.array([idx[rep^((1<<i)&(N-1))] for i,w in enumerate(d) if w],dtype=np.int32)
 ext=d[d>0];del idx
 return n,rep,sizes,sqrt,count,flips,Z,ext
def scan(M,h):
 n,rep,sizes,sqrt,count,flips,Z,ext=M;N=len(rep)
 diags=[-h*(n-2*(count+((count+p)&1)).astype(np.int64)) for p in [0,1]]
 def mv(x,p):
  a=x/sqrt;y=diags[p]*a
  for f in flips:y-=a[f]
  return sqrt*y
 A=[LinearOperator((N,N),matvec=lambda x,p=p:mv(x,p),dtype=np.float64) for p in [0,1]]
 v0=np.zeros(N);v0[0]=1
 e,v=eigsh(A[0],k=1,which='SA',tol=1e-10,v0=v0,ncv=12);v=v[:,0];v=np.abs(v)
 W=sum((w*(v/sqrt)[f] for f,w in zip(Z,ext)),np.zeros(N))*sqrt
 y,info=cg(LinearOperator((N,N),matvec=lambda x:mv(x,1)-e[0]*x,dtype=np.float64),v,rtol=1e-9,maxiter=500);assert info==0
 print(json.dumps(dict(n=n,h=h,q=2*float(W@y),E=float(e[0]),minp=float((v/sqrt).min()),orbits=N,edges=len(flips))),flush=True)
for n,S in [(21,[(i,j) for i in range(-2,3) for j in range(-2,3) if abs(i)+abs(j)<4]),(25,[(i,j) for i in range(-2,3) for j in range(-2,3)])]:
 t=time.perf_counter();M=model(S);print('orbit seconds',n,time.perf_counter()-t,len(M[1]),flush=True)
 for h in ([3.32] if n==21 else [3.29,3.3]):
  t=time.perf_counter();scan(M,h);print('solve seconds',time.perf_counter()-t,flush=True)
