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

from collections import defaultdict
from decimal import Decimal as X, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from functools import lru_cache
import json
V=1<<19;Q=1<<18;S=V*V*Q;R0=1<<20
def det(B):
 p={0:1}
 for row in B:
  t=defaultdict(int)
  for m,a in p.items():
   for j in np.flatnonzero(row):
    j=int(j)
    if not m>>j&1:t[m|1<<j]+=a*int(row[j])*(-1)**((m>>(j+1)).bit_count())
  p=t
 return p.get((1<<len(B))-1,0)
def census(L,M,kind):
 n,E,ch,P,pm,sign=geom(L,M,kind)
 key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12) if kind=='hex' else (x%L,y%M)
 ks=sorted(set(key(x,y)for x,y in product(range(n),repeat=2)));ix={k:i for i,k in enumerate(ks)}
 idx={(a,b):i for i,(a,b,c)in enumerate(E)};chord={z:i for i,z in enumerate(ch)}
 loops=[]
 for steps in ([[(1,0)]*2+[(0,1)]*2,[(-1,0)]*2+[(0,1)]*4]if kind=='hex' else [[(1,0)]*L,[(0,1)]*M]):
  x=y=0;m=0
  for dx,dy in steps:
   b=ix[key(x+min(0,dx),y+min(0,dy))]
   for a in (ix[key(x,y)],ix[key(x+dx,y+dy)]):
    j=idx[a,b]
    if j in chord:m^=1<<chord[j]
   x+=dx;y+=dy
  assert key(x,y)==key(0,0);loops.append(m)
 B0=np.zeros((n,n),dtype=np.int64)
 for a,b,c in E:B0[a,b]=1
 G={};C=Counter()
 for start in range(0,1<<len(ch),256):
  masks=range(start,min(start+256,1<<len(ch)))
  B=np.repeat(B0[None],len(masks),axis=0)
  for k,e in enumerate(ch):
   a,b,c=E[e];B[:,a,b]=[1-2*((m>>k)&1)for m in masks]
  U,s,W=np.linalg.svd(B.astype(float));u=np.rint(U*V).astype(np.int64);q=np.rint(s*Q).astype(np.int64);v=np.rint(W*V).astype(np.int64)
  assert abs(u).max()<=V and abs(v).max()<=V and q.min()>=0 and q.max()<=3*Q and (3*n+1)*S<2**63
  R=B*S-(u*q[:,None,:])@v;unit=S//R0;r=(abs(R)+unit-1)//unit
  assert int(r.max())**2*n**3<2**62
  du=np.max(np.sum(abs(u.transpose(0,2,1)@u-V**2*np.eye(n,dtype=np.int64)),axis=2),axis=1)
  dv=np.max(np.sum(abs(v@v.transpose(0,2,1)-V**2*np.eye(n,dtype=np.int64)),axis=2),axis=1)
  for k,m in enumerate(masks):
   f=sum((m&p).bit_count()%2 for p in pm);w=tuple((-1)**((m&p).bit_count()%2)for p in loops)
   assert f%2==0
   d=det(B[k]);eta=1 if d==0 else sign*(-1)**m.bit_count()*(-1)**n*(1 if d>0 else -1)
   a,b=F(int(du[k]),V**2),F(int(dv[k]),V**2);assert a+b<1
   rr=n*int((r[k]*r[k]).sum());z=isqrt(rr);z+=z*z<rr
   eps=F(z,R0)+(a+b+a*b)*F(int(q[k].sum()),Q)
   key2=(f,w,eta,tuple(map(int,q[k])));old=G.get(key2,(0,F(0)));G[key2]=(old[0]+1,max(eps,old[1]));C[f,w]+=1
 assert len(C)==7*4 and sum(C.values())==8192 and all(C[0,w]==1 for w in product((-1,1),repeat=2))
 print(kind,"classes",sum(C.values()),"groups",len(G),"max error",float(max(e for c,e in G.values())),flush=True)
 return n,G
lo=Context(prec=60,rounding=ROUND_FLOOR);hi=Context(prec=60,rounding=ROUND_CEILING);near=Context(prec=60,rounding=ROUND_HALF_EVEN)
zero=(X(0),X(0));one=(X(1),X(1))
def rat(f,c):
 f=F(f);return c.divide(X(f.numerator),X(f.denominator))
def plus(a,b):return lo.add(a[0],b[0]),hi.add(a[1],b[1])
def times(a,b):
 assert a[0]>=0 and b[0]>=0
 return lo.multiply(a[0],b[0]),hi.multiply(a[1],b[1])
@lru_cache(None)
def exp(f):return near.next_minus(near.exp(rat(f,lo))),near.next_plus(near.exp(rat(f,hi)))
def ln(a):return near.next_minus(near.ln(a[0])),near.next_plus(near.ln(a[1]))
def prodpar(q,beta,eta):
 v=[(one,exp(-2*beta*F(x,Q)))for x in q]
 while len(v)>1:
  w=[]
  for a,b in zip(v[::2],v[1::2]):w.append((plus(times(a[0],b[0]),times(a[1],b[1])),plus(times(a[0],b[1]),times(a[1],b[0]))))
  if len(v)%2:w.append(v[-1])
  v=w
 return v[0][int(eta<0)]
def sumcat(C,p):
 a=zero
 for k,v in C.items():
  if p(k):a=plus(a,v)
 return a
def prob(a,b):return lo.divide(a[0],hi.add(a[0],b[1])),hi.divide(a[1],lo.add(a[1],b[0]))
def run(L,M,kind):
 n,G=census(L,M,kind);out=[]
 for T in map(F,('0.005','0.01','0.02','0.03','0.05','0.075','0.1','0.2','0.5','1')):
  beta=1/(4*T);C={};moment=zero
  for (f,w,eta,q),(c,e) in G.items():
   s=F(sum(q),Q)-21
   a=times(times(prodpar(q,beta,eta),(exp(beta*(s-e))[0],exp(beta*(s+e))[1])),(X(c),X(c)))
   C[f,w]=plus(C.get((f,w),zero),a);moment=plus(moment,times(a,(X(f),X(f))))
  total=sumcat(C,lambda k:True);LZ=ln(total)
  Fraw=(rat(-21-4*T*F(LZ[1]),lo),rat(-21-4*T*F(LZ[0]),hi))
  p=prob(sumcat(C,lambda k:k[0]>0),sumcat(C,lambda k:k[0]==0))
  ww={str(w):prob(sumcat(C,lambda k:k[1]==w),sumcat(C,lambda k:k[1]!=w)) for w in product((-1,1),repeat=2)}
  zz={str(w):prob(sumcat(C,lambda k:k[0]==0 and k[1]==w),sumcat(C,lambda k:k[0]==0 and k[1]!=w))for w in product((-1,1),repeat=2)}
  ev=(lo.divide(moment[0],hi.multiply(X(n),total[1])),hi.divide(moment[1],lo.multiply(X(n),total[0])))
  gap=F('.2694815')if kind=='rect'else F('.1335598');a=times(exp(-beta*gap),(X((8192-4)*2048),)*2);g=prob(a,one)
  out.append(dict(T_spin=str(T),raw_F=Fraw,vortex_probability=p,vortex_fraction_mean=ev,wilson_weights=ww,conditional_no_vortex_wilson=zz,gap_only_upper=g))
 print(kind,"thermal finished",flush=True);return out
print("ALTJSON",json.dumps([run(3,4,'rect'),run(2,2,'hex')],default=str,separators=(',',':')))
