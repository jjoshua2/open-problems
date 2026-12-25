# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter
from fractions import Fraction as F
from math import isqrt
import sympy as sp
from math import comb
def opengeom(L,M,cyl):
 cells=list(product(range(L),range(M)));N=len(cells);idx={p:i for i,p in enumerate(cells)}
 def key(x,y):return (x,y%M) if cyl else (x,y)
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for x,y in reversed(cells):
   z=key(x-dx,y-dy)
   if z in idx:E.append((idx[x,y],idx[z],c))
 assert len({(a,b)for a,b,c in E})==len(E)
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 seen={0};q=deque([0]);tree=set()
 while q:
  i=q.popleft()
  for j,k in adj[i]:
   if j not in seen:seen.add(j);q.append(j);tree.add(k)
 assert len(seen)==2*N and len(tree)==2*N-1
 ch=[i for i in range(len(E))if i not in tree];pos={k:i for i,k in enumerate(ch)}
 ei={(a,b):j for j,(a,b,c)in enumerate(E)};faces=[]
 for x,y in cells:
  AA=[key(x,y),key(x-1,y+1),key(x,y+1)]
  BB=[key(x-1,y),key(x-1,y+1),key(x,y)]
  if not all(z in idx for z in AA+BB):continue
  A=[idx[z]for z in AA];B=[idx[z]for z in BB]
  edges=[ei[A[i],B[i]]for i in range(3)]+[ei[A[(i+1)%3],B[i]]for i in range(3)]
  assert len(set(edges))==6
  faces.append(edges)
 fp=[sum(1<<pos[j]for j in face if j in pos)for face in faces]
 piv={}
 for x in fp:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==len(faces) and len(ch)==len(faces)+int(cyl)
 assert 3*2*N-2*len(E)>0 and (3*2*N-2*len(E))%2==0
 return N,E,ch,faces,fp,adj
# independent directed upper
# nuclear upper: ||U S V||_* <= ||U|| ||V|| Tr S
# <= (1+du+dv) Tr S, residual sqrt(n)||R||F; different vector and singular scales.
D=1<<20; T=1<<16; SCALE=D*D*T
def ceilroot(a):
 z=np.ceil(np.sqrt(a.astype(float))).astype(np.int64)
 while np.any((z>0)&((z-1)*(z-1)>=a)):z-=((z>0)&((z-1)*(z-1)>=a))
 while np.any(z*z<a):z+=(z*z<a)
 assert np.all(z*z>=a) and np.all((z==0)|((z-1)*(z-1)<a))
 return z
def upper(B):
 n=B.shape[1];U,s,V=np.linalg.svd(B.astype(float))
 u=np.rint(U*D).astype(np.int64);v=np.rint(V*D).astype(np.int64);t=np.rint(s*T).astype(np.int64)
 assert np.max(abs(u))<=D and np.max(abs(v))<=D and np.min(t)>=0 and np.max(t)<=3*T
 assert (n*3+1)*SCALE<2**63
 R=B*SCALE-(u*t[:,None,:])@v
 unit=SCALE//D;rr=(np.abs(R)+unit-1)//unit
 assert int(rr.max())**2*n**3<2**62
 res=ceilroot(n*np.sum(rr*rr,axis=(1,2)))
 du=np.max(np.sum(abs(u.transpose(0,2,1)@u-D**2*np.eye(n,dtype=np.int64)),axis=2),axis=1)
 dv=np.max(np.sum(abs(v@v.transpose(0,2,1)-D**2*np.eye(n,dtype=np.int64)),axis=2),axis=1)
 assert np.all(du+dv<D**2)
 ts=np.sum(t,axis=1);assert int(ts.max())*(D**2+int((du+dv).max()))+unit<2**63
 up=(ts*(D**2+du+dv)+unit-1)//unit+res
 return up

N,E,ch,P,pm,adj=opengeom(5,5,False);assert len(ch)==16 and len(P)==16
B0=np.zeros((N,N),dtype=np.int64)
for a,b,c in E:B0[a,b]=1
hist=Counter();vmax=0
for st in range(0,1<<len(ch),512):
 masks=np.arange(st,min(st+512,1<<len(ch)),dtype=np.int64)
 B=np.repeat(B0[None],len(masks),axis=0)
 for i,j in enumerate(ch):
  a,b,c=E[j];B[:,a,b]=1-2*((masks>>i)&1)
 vf=sum((np.prod(B[:,tuple(E[j][0]for j in p),tuple(E[j][1]for j in p)],axis=1)<0).astype(int)for p in P)
 hist.update(map(int,vf))
 if np.any(vf>0):vmax=max(vmax,int(upper(B[vf>0]).max()))
assert hist=={i:comb(16,i)for i in range(17)}
# all-positive fluxfree exact eig root interval; dangling permits unprojected minimum.
M=sp.Matrix(B0.tolist());roots=(M*M.T).charpoly().as_poly().intervals(eps=sp.Rational(1,10**22))
assert sum(m for z,m in roots)==N
Q=1<<47
def root(x,ceil):
 x=F(x);i=isqrt(x.numerator*Q*Q//x.denominator);return F(i+(ceil and F(i*i,Q*Q)<x),Q)
lo=sum(m*root(max(a,0),False)for (a,b),m in roots);hi=sum(m*root(max(b,0),True)for (a,b),m in roots)
v=F(vmax,D);assert lo>v
print('independent open5 all65536, 16 full-rank plaquettes, all vortex histogram choose(16,k), dangling',6*N-2*len(E),'gap',float(lo-v),'raw E',str(-hi),str(-lo),float(-hi),float(-lo),'vortex upper',str(v),float(v))
