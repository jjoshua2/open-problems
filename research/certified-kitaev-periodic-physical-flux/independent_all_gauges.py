# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter
from fractions import Fraction as F
from math import isqrt
import sympy as sp
def geom(L,M,kind):
 N=12 if kind=='hex' else L*M
 key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12) if kind=='hex' else (x%L,y%M)
 reps={}
 for x,y in product(range(N),repeat=2):reps.setdefault(key(x,y),(x,y))
 ks=sorted(reps);ids={k:i for i,k in enumerate(ks)};assert len(ks)==N
 # Bond list deliberately order color then reversed vertex; BFS spanning tree differs from author.
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for k in reversed(ks):
   x,y=reps[k];E.append((ids[k],ids[key(x-dx,y-dy)],c))
 assert len(set((a,b)for a,b,c in E))==3*N
 idx={(a,b):i for i,(a,b,c)in enumerate(E)}
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 assert all(len(z)==3 for z in adj)
 seen={0};q=deque([0]);tree=set()
 while q:
  v=q.popleft()
  for u,j in adj[v]:
   if u not in seen:seen.add(u);q.append(u);tree.add(j)
 assert len(seen)==2*N and len(tree)==2*N-1
 chords=[i for i in range(3*N)if i not in tree];assert len(chords)==N+1
 # literal oriented 6-cycle coordinate walk; independent vertex sequence and cyclic edge list
 P=[]
 for k in ks:
  x,y=reps[k]
  A=[ids[key(x,y)],ids[key(x-1,y+1)],ids[key(x,y+1)]]
  B=[ids[key(x-1,y)],ids[key(x-1,y+1)],ids[key(x,y)]]
  walk=[(A[i],B[i]) if j==0 else(A[(i+1)%3],B[i]) for i in range(3)for j in (0,1)]
  assert len(set(A))==len(set(B))==3 and len(set(walk))==6
  P.append([idx[e]for e in walk])
 assert len(P)==N and len(set(frozenset(p)for p in P))==N
 assert Counter(i for p in P for i in p)=={j:2 for j in range(3*N)}
 chord_pos={i:k for k,i in enumerate(chords)}
 masks=[sum(1<<chord_pos[i]for i in p if i in chord_pos)for p in P]
 piv={}
 for x in masks:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==N-1
 assert __import__('functools').reduce(lambda a,b:a^b,masks,0)==0
 # exact global Clifford reordering sign (A sites then B, local bxyz,c).
 order=[k for a,b,c in E for k in (4*a+c,4*(N+b)+c)]+[k for a in range(N)for k in (4*a+3,4*(N+a)+3)]
 assert sorted(order)==list(range(8*N))
 sign=(-1)**sum(a>b for i,a in enumerate(order)for b in order[i+1:])
 return N,E,chords,P,masks,sign
# Independent directed nuclear upper: ||U S V||_* <= ||U|| ||V|| Tr S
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
def parity_energy(B,E,sign):
 N=B.shape[0];M=sp.Matrix(B.tolist());det=int(M.det())
 # Exact eigenvalue isolation for BB^T in rational arithmetic, independent of numeric SVD.
 roots=(M*M.T).charpoly().as_poly().intervals(eps=sp.Rational(1,10**25))
 assert sum(k for _,k in roots)==N
 Q=1<<48
 def rt(x,ceil):
  x=F(x);z=isqrt(x.numerator*Q*Q//x.denominator)
  return F(z+(ceil and F(z*z,Q*Q)<x),Q)
 L=[];U=[]
 for (a,b),m in roots:
  assert b>=0
  L += [rt(max(a,0),False)]*m;U += [rt(max(b,0),True)]*m
 assert all(x>=0 for x in L) and L==sorted(L) and U==sorted(U)
 target=sign*int(np.prod([B[a,b]for a,b,c in E]));par=(-1)**N*((det>0)-(det<0))
 pen=det!=0 and target!=par
 return sum(L)-(2*U[0]if pen else 0),sum(U)-(2*L[0]if pen else 0),det,pen,str((M*M.T).charpoly().as_expr())
for l,m,k in ((3,4,'rect'),(4,4,'rect'),(2,2,'hex')):
 N,E,ch,P,pm,sign=geom(l,m,k);B0=np.zeros((N,N),dtype=np.int64)
 for a,b,c in E:B0[a,b]=1
 allm=1<<len(ch);zeros=[];vmax=0;vcount=0;hist=Counter()
 for z in range(0,allm,512):
  masks=np.arange(z,min(z+512,allm),dtype=np.int64)
  B=np.repeat(B0[None],len(masks),axis=0)
  for i,j in enumerate(ch):
   a,b,c=E[j];B[:,a,b]=1-2*((masks>>i)&1)
  vf=sum((np.prod(B[:,tuple(E[i][0]for i in p),tuple(E[i][1]for i in p)],axis=1)<0).astype(int)for p in P)
  assert not np.any(vf%2)
  hist.update(map(int,vf))
  idx=np.flatnonzero(vf==0);vcount+=int(np.sum(vf>0))
  if np.any(vf>0):vmax=max(vmax,int(upper(B[vf>0]).max()))
  for i in idx:
   lo,hi,det,pen,poly=parity_energy(B[i],E,sign)
   zeros.append((int(masks[i]),lo,hi,det,pen,poly))
 assert len(zeros)==4 and vcount==allm-4 and sum(hist.values())==allm
 # stronger known distribution each allowed even flux assignment has 4 Wilson sectors.
 from math import comb
 assert hist=={i:4*comb(N,i)for i in range(0,N+1,2)}
 low=max(z[1]for z in zeros);high=max(z[2]for z in zeros);v=F(vmax,D)
 assert low>v
 print(k,l,m,'N',2*N,'all gauges',allm,'vortex',v,float(v),'exact spin-physical total Pauli',[str(-high),str(-low)],'gap',float(low-v),'zero survivors',[z[0]for z in zeros if z[2]>=low],flush=True)
 for a,lo,hi,det,pen,poly in zeros:print('zero',a,'lo',str(lo),'hi',str(hi),'det',det,'parity penalty',pen,'poly',poly,flush=True)
