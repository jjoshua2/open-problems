# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter,defaultdict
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
# Independent meet-in-the-middle exact moments in physical flux coordinates.
from math import comb
def coords(L,M,cyl):
 N,E,ch,faces,fp,adj=opengeom(L,M,cyl);pos={i:k for k,i in enumerate(ch)}
 # Exact author winding coordinate: first independent chord basis bit after physical faces.
 if cyl:
  ae=sorted(range(len(E)),key=lambda i:(E[i][0],(E[i][2]+1)%3))
  pa=list(range(2*N));at=[];ac=[]
  def root(i):
   while pa[i]!=i:i=pa[i]
   return i
  for j in ae:
   a,b,c=E[j];x,y=root(a),root(N+b)
   if x!=y:pa[x]=y;at.append(j)
   else:ac.append(j)
  apos={j:i for i,j in enumerate(ac)}
  ap=[sum(1<<apos[j]for j in f if j in apos)for f in faces]
  basis={}
  def add(x):
   while x:
    k=x.bit_length()-1
    if k in basis:x^=basis[k]
    else:basis[k]=x;return True
   return False
  for x in ap:assert add(x)
  j=next(j for j in range(len(ac))if add(1<<j))
  chord=ac[j];a,b,c=E[chord];dest=N+b
  T=[[]for _ in range(2*N)]
  for h in at:
   x,y,c=E[h];T[x].append((N+y,h));T[N+y].append((x,h))
  seen={a:[]};q=deque([a])
  while dest not in seen:
   v=q.popleft()
   for u,h in T[v]:
    if u not in seen:seen[u]=seen[v]+[h];q.append(u)
  cycle=seen[dest]+[chord]
  fp.append(sum(1<<pos[i]for i in cycle if i in pos))
 # GF2 elimination convert independent chord bits to physical face bits and author extra winding.
 basis={}
 for j,x in enumerate(fp):
  z=1<<j
  while x:
   k=x.bit_length()-1
   if k in basis:x^=basis[k][0];z^=basis[k][1]
   else:basis[k]=(x,z);break
  assert x
 assert len(basis)==len(ch)
 def convert(x):
  z=0
  while x:
   k=x.bit_length()-1;x^=basis[k][0];z^=basis[k][1]
  return z
 ew={i:convert(1<<pos[i])if i in pos else 0 for i in range(len(E))}
 byB=defaultdict(list)
 for i,(a,b,c)in enumerate(E):byB[b].append((a,ew[i]))
 M=[defaultdict(int)for _ in range(N)]
 for z in byB.values():
  for(a,x)in z:
   for(b,y)in z:M[a][b,x^y]+=1
 return N,E,M,len(faces),len(ch)
def moments(L,M,cyl,K):
 N,E,adj,nf,nc=coords(L,M,cyl);mom=[Counter()for _ in range(K+1)]
 # Tr M^k=Σ_{i,j} (M^floor(k/2))_ij (M^ceil(k/2))_ji.
 # M symmetric even as Walsh polynomial. Build paths only half length.
 for root in range(N):
  layer=[{root:{0:1}}]
  for t in range(1,(K+1)//2+1):
   z={}
   for a,m in layer[-1].items():
    for (b,f),v in adj[a].items():
     q=z.setdefault(b,defaultdict(int))
     for g,c in m.items():q[f^g]+=c*v
   layer.append(z)
  for k in range(K+1):
   a,b=layer[k//2],layer[(k+1)//2]
   for j,x in a.items():
    if j not in b:continue
    for f,v in x.items():
     for h,c in b[j].items():mom[k][f^h]+=v*c
 # Literal allplus moment check with independent direct matrix.
 B=np.zeros((N,N),dtype=object)
 for a,b,c in E:B[a,b]=1
 X=B@B.T;Y=np.eye(N,dtype=object)
 for m in mom:assert sum(m.values())==int(np.trace(Y));Y=Y@X
 return N,mom,nf,nc,B
# exact Hermite interpolation using independent Lagrange formula.
def add(a,b):
 n=max(len(a),len(b));return [(a[i]if i<len(a)else 0)+(b[i]if i<len(b)else 0)for i in range(n)]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def hermite(nodes):
 X=[s*s for s in nodes];p=[F(0)]
 for i,x in enumerate(X):
  L=[F(1)]
  for j,y in enumerate(X):
   if i!=j:L=mul(L,[-y/(x-y),1/(x-y)])
  d=sum(j*c*x**(j-1)for j,c in enumerate(L)if j)
  H=[nodes[i]+2*nodes[i]*d*x-x/(2*nodes[i]),-2*nodes[i]*d+1/(2*nodes[i])]
  p=add(p,mul(mul(L,L),H))
 for x,s in zip(X,nodes):
  assert sum(c*x**i for i,c in enumerate(p))==s and sum(i*c*x**(i-1)for i,c in enumerate(p)if i)==1/(2*s)
 return p
def trial(B):
 n=len(B);Q=1<<42
 u,s,v=np.linalg.svd(B.astype(float));U=np.vectorize(int,otypes=[object])(np.rint(u*Q));V=np.vectorize(int,otypes=[object])(np.rint(v*Q))
 I=np.eye(n,dtype=object);du=max(sum(abs(int(x))for x in r)for r in U.T@U-Q*Q*I)
 dv=max(sum(abs(int(x))for x in r)for r in V@V.T-Q*Q*I)
 num=sum(int(x)for x in (B*(U@V)).ravel());assert num>0
 return F(num,Q*Q+du+dv)

import json,gzip,hashlib
from pathlib import Path
D=json.load(gzip.open('allocation.json.gz','rt'))
P=json.load(open('prior_results.json'))
R=json.load(open('results.json'))
assert hashlib.sha1(b'blob '+str(len(Path('prior_results.json').read_bytes())).encode()+b'\0'+Path('prior_results.json').read_bytes()).hexdigest()=='a5444b4c134f7701716d584ac006bb59117dda3c'
cache={}
summary=[]
for r,rr in zip(D,R):
 L,M,cyl,k=r['L'],r['M'],r['cyl'],r['k'];key=(L,M,cyl,k)
 old=next(x for x in P if (x['L'],x['M'],x['cylinder'])==(L,M,cyl))
 ref=next(x for x in old['proofs']if x['degree']==2*k-1)
 nodes=list(map(F,r['nodes']));assert nodes==list(map(F,ref['nodes']))
 N,mom,Np,Nb,B=moments(L,M,cyl,2*k-1)
 assert (Np,Nb)==(old['plaquettes'],old['plaquettes']+int(cyl))
 assert all(n.bit_length()<=Nb for m in mom for n in m)
 coeff=hermite(nodes)
 poly=defaultdict(F)
 for m,c in zip(mom,coeff):
  for x,v in m.items():poly[x]+=c*v
 const=sum(poly.values())
 # Independently exact trial polar dual at 2^42; prior endpoint checked weaker.
 tau=trial(B)
 oldtau=-F(ref['physical_trial_upper'])
 assert tau>=oldtau,(L,float(tau),float(oldtau))
 # no double use: accumulate all demand and reserve consumption separately.
 pos={x:c for x,c in poly.items()if x and c>0}
 neg={x:-c for x,c in poly.items()if x and c<0}
 usedpos=defaultdict(F);usedneg=defaultdict(F)
 for x,a,b,q in r['alloc']:
  x,a,b=int(x),int(a),int(b);q=F(q)
  assert x==(a^b) and a!=b and a in pos and b in pos and x in neg and q>0
  usedpos[a]+=q;usedpos[b]+=q;usedneg[x]+=q
 assert all(q<=pos[a] for a,q in usedpos.items())
 assert all(q<=neg[x] for x,q in usedneg.items())
 S=Counter()
 # separate exact signed residual after all allocation.
 rem={a:v-usedpos[a] if a in pos else v+usedneg[a] for a,v in poly.items()if a}
 assert all(v>=0 for a,v in rem.items()if a in pos)
 # residual negative supports: charge individual bits, not sign-independent copies.
 def union_residual(rem):
  out=defaultdict(F)
  for a,v in rem.items():
   if v>=0:out[a]+=v
   else:
    for i in range(Nb):
     if a>>i&1:out[1<<i]+=v
  assert all(v>=0 for a,v in out.items()if a.bit_count()>1)
  return out
 def result(rem):
  out=union_residual(rem)
  C=const-2*min(F(0),out[1<<Np]) if cyl else const
  ds=sorted(2*out[1<<i]for i in range(Np))
  pref=[F(0)]
  for v in ds:pref.append(pref[-1]+v)
  cap=max(i for i,v in enumerate(pref)if C-v>=oldtau)
  floor=-C+min(pref)
  sep=min(oldtau-C+pref[i] for i in range(cap+1,Np+1)) if cap<Np else F(0)
  return floor,cap,sep,pref,out
 lo,cap,gap,pref,out=result(rem)
 assert all(out[1<<i]>=0 for i in range(Np))
 assert (lo,cap,gap)==(F(rr['raw_lower']),rr['cap'],F(rr['strict_excluded_gap']))
 assert pref==list(map(F,rr['prefix']))
 assert min(out[1<<i]for i in range(Np))==F(rr['min_local_residual'])
 oldlo,oldcap,oldgap,oldpref,base=result({a:v for a,v in poly.items()if a})
 assert (oldlo,oldcap,oldgap)==(F(ref['lower']),ref['cap'],F(ref['excluded_gap']))
 # check cylinder allowance sign explicitly and conservation of positive spending.
 extra=out[1<<Np] if cyl else F(0)
 print(L,M,cyl,k,'allocated',len(r['alloc']),'positive spending max ratio',float(max(usedpos[a]/pos[a]for a in usedpos)),'negative demand max ratio',float(max(usedneg[a]/neg[a]for a in usedneg)),'extra',float(extra),'lo',float(lo),'cap',cap,'gap',float(gap),'trial gain',float(tau-oldtau),flush=True)
 summary.append(dict(L=L,M=M,cyl=cyl,k=k,cap=cap,raw_lower=str(lo),gap=str(gap),trial_independent=str(tau),trial_gain=str(tau-oldtau),extra=str(extra),minLocal=str(min(out[1<<i]for i in range(Np))),all_allocations=len(r['alloc']),max_pos_spend_ratio=str(max(usedpos[a]/pos[a]for a in usedpos)),max_neg_spend_ratio=str(max(usedneg[a]/neg[a]for a in usedneg)),moment_counts=list(map(len,mom))))
print('SUMMARY',json.dumps(summary,separators=(',',':')))
print('ALL FIVE ALTERNATE EXACT WALSH/MOMENTS/ALLOCATION/PREFIX/TRIAL PASS')
