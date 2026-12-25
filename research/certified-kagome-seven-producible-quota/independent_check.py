import numpy as np
from itertools import combinations,permutations,product
from collections import defaultdict
from math import sqrt
from fractions import Fraction as F
from math import lcm
import hashlib,json
assert __debug__
J=F(1);c=F(1)
def graph(L):
 # Kagome is line graph of honeycomb. Edge labels (x,y,s) for edges from A(x,y) to B(x,y),B(x-1,y),B(x,y-1).
 d=defaultdict(list);adj=defaultdict(dict)
 for x,y,s in product(range(L),range(L),range(3)):
  v=(x,y,s);dx,dy=[(0,0),(-1,0),(0,-1)][s]
  d[x,y,0].append(v);d[(x+dx)%L,(y+dy)%L,1].append(v)
 for V in d.values():
  assert len(V)==3
  for a,b in combinations(V,2):adj[a][b]=adj[b][a]=1
 return adj
def pats(k,L=12):
 adj=graph(L);sets={frozenset([(0,0,s)])for s in range(3)}
 for _ in range(k-1):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(k),2))
 for S in sets:
  t=tuple(S);A=[[adj[u].get(v,0)for v in t]for u in t]
  colors=[(r.count(1),r.count(2))for r in A];bins=[[i for i in range(k)if colors[i]==b]for b in sorted(set(colors))]
  out.add(min(tuple(A[p[i]][p[j]]for i,j in edges)for pp in product(*(permutations(b)for b in bins))for p in [sum(pp,())]))
 return sorted(out),len(sets)
# PSD by exact residual DD. Cholesky only witness constructor. All products exact signed integer, bound before multiplication.
def certify(M):
 n=len(M);assert np.array_equal(M,M.T)
 # min eig proposal and shifted factorization, no logical dependence on eig/Cholesky correctness.
 ev=np.linalg.eigvalsh(M.astype(float))[0];assert ev>0
 shift=max(0.1,ev/2)
 L=np.linalg.cholesky(M.astype(float)-shift*np.eye(n))
 for bits in (10,12,14,16,18):
  scale=1<<bits;assert np.all(np.isfinite(L)) and np.max(np.abs(L))*scale<2**30;Q=np.rint(L*scale).astype(np.int64)
  # Cauchy bounds every absolute partial dot sum by max exact squared row norm.
  maxq=int(np.max(np.abs(Q)));assert n*maxq**2<2**61
  rmax=max(sum(int(x)**2 for x in row)for row in Q)
  mmax=max(abs(int(x))for x in M.ravel())*scale**2
  assert rmax+mmax<2**61 and n*(rmax+mmax)<2**63
  R=M*scale**2-Q@Q.T
  d=np.diag(R);off=np.abs(R).sum(axis=1)-np.abs(d);mar=int(np.min(d-off))
  if mar>0:
   return dict(n=n,scale=scale,margin=mar,maxq=maxq,q_sha=hashlib.sha256(Q.astype('<i8').tobytes()).hexdigest())
 raise ValueError(('no DD',ev,mar))
for L in (12,14):
 d=defaultdict(list)
 for x,y,s in product(range(L),range(L),range(3)):
  v=(x,y,s);dx,dy=((0,0),(-1,0),(0,-1))[s];d[x,y,0].append(v);d[(x+dx)%L,(y+dy)%L,1].append(v)
 adj=graph(L);tri=list(d.values());assert len(tri)==2*L*L and len(adj)==3*L*L
 from collections import Counter
 assert Counter(v for T in tri for v in T)==Counter({v:2 for v in adj})
 assert Counter(tuple(sorted((a,b)))for T in tri for a,b in combinations(T,2))==Counter({tuple(sorted((a,b))):1 for a in adj for b in adj[a]if a<b})
 print('TRIANGLES PASS',L,flush=True)
assert -c/4>=F(-41,100) and -F(3,8)>=F(-41,100)


from pathlib import Path
P=Path('qmbl_kagome_sevenprod_quota_clean')
source=json.loads((P/'n7_exact.json').read_text());witness={tuple(r['pat']):r for r in source};assert len(witness)==12
N=7;D=1<<N
p,n=pats(N,14);assert len(p)==12 and n==3261 and pats(N,16)==(p,n);assert set(p)==set(witness)
print('N7 alternate rooted periodic geometry PASS',n,len(p),flush=True)
# Generate signed orbit columns by using complete lists of copy-exchange orbit and global complement.
ss=np.array([i for i in range(D*D)if i.bit_count()==N],np.int64)
sw=lambda i:((i&(D-1))<<N)|(i>>N)
flip=lambda i:i^(D*D-1)
orb=[];seen=set()
for i in map(int,ss):
 if i in seen:continue
 a={i,sw(i)};b={flip(x)for x in a};seen|=a|b;orb.append((a,b))
assert len(seen)==len(ss)==3432
maps=[]
for par in (1,-1):
 cols=[];idx=np.full(D*D,-1,np.int64);sign=np.zeros(D*D,np.int64)
 for a,b in orb:
  if a==b:
   if par==1:cols.append([(x,1)for x in a])
  else:cols.append([(x,1)for x in a]+[(x,par)for x in b])
 for j,col in enumerate(cols):
  for x,v in col:idx[x]=j;sign[x]=v
 maps.append((idx,sign,len(cols)))
assert [x[2]for x in maps]==[890,826]
def compress(dst,src,coeff,k):
 idx,sign,n=maps[k];ok=(idx[dst]>=0)&(idx[src]>=0);dst=dst[ok];src=src[ok];co=coeff[ok]
 # every accumulation bound by sum absolute transition coefficients, lower than 2^62.
 assert sum(abs(int(x))for x in co)<2**62
 M=np.zeros((n,n),np.int64)
 np.add.at(M,(idx[dst],idx[src]),co*sign[dst]*sign[src]);return M
def bond(i,j,k):
 f=((ss>>i)^(ss>>j))&1
 return compress(ss,ss,1-2*f,k)+compress(ss^(f*((1<<i)|(1<<j))),ss,2*f,k)
# Independently use exact Gaussian integer products of local Pauli matrices rather than symbolic Pauli word expansion.
s0=np.arange(D);S=np.zeros((N,3,D,D),complex)
for i in range(N):
 S[i,0,s0^(1<<i),s0]=1;S[i,1,s0^(1<<i),s0]=1j*(2*(s0>>i&1)-1);S[i,2,s0,s0]=2*(s0>>i&1)-1
ec=list(combinations(range(N),2));curr={}
for i,j in ec:
 B=sum(S[i,a]@S[j,a]for a in range(3))
 V=np.array([1j*(B@S[i,a]-S[i,a]@B)/2 for a in range(3)])
 assert np.all(V.real==np.rint(V.real)) and np.all(V.imag==np.rint(V.imag))
 assert all(np.array_equal(v,v.conj().T)for v in V)
 curr[i,j]=V;curr[j,i]=-V
def cross(V,k):
 M=np.zeros((maps[k][2],)*2,np.int64)
 for C in V:
  re=C.real.astype(np.int64);im=C.imag.astype(np.int64);assert not(np.any(re)and np.any(im))
  X=re if np.any(re)else im;sg=1 if np.any(re)else -1
  dst,src=np.nonzero(X);coeff=X[dst,src]
  # exact sparse local-transition pair list.
  db=(dst[:,None]+D*dst[None,:]).ravel();sb=(src[:,None]+D*src[None,:]).ravel();co=(sg*coeff[:,None]*coeff[None,:]).ravel()
  M+=compress(db,sb,co,k)
 assert np.array_equal(M,M.T);return M
ids=[compress(ss,ss,np.ones(len(ss),np.int64),k)for k in range(2)]
alpha=F(-429,1000);beta=F(41,1000);assert alpha+2*beta<=-F(1,4) and 2*alpha+beta<=-F(3,4)
assert F(-4218,10000)-alpha-(F(48,1000)-beta)==F(2,10000)
old=json.loads((P/'parent-six'/'exact_rows.json').read_text());assert old==json.loads((P/'exact_rows.json').read_text())
for r in old:
 assert r['quota']>=-r['N'] and F(r['target'])>=alpha*r['N']+beta*r['quota']
rows=[]
for pat in p:
 r=witness[pat];nt=sum(all(pat[ec.index(e)]for e in combinations(t,2))for t in combinations(range(N),3));g=2*N-3*sum(pat)+6*nt;target=alpha*N+beta*g
 assert g==r['quota'] and target==F(r['target']);co=r['coeff'];assert len(co)==28 and all(type(x)==int and x>=0 for x in co)
 entries=[(-F(1,4),'b',(i,i+N))for i in range(N)]
 for m,((i,j),t)in enumerate(zip(ec,pat)):
  if t:entries.extend([(F(1,8),'b',(i,j)),(F(1,8),'b',(i+N,j+N)),(-F(1,8),'b',(i,j+N)),(-F(1,8),'b',(j,i+N))])
  if co[m]:entries.append((-F(co[m],16000),'c',(i,j)))
 for i in range(N):
  if co[len(ec)+i]:entries.append((-F(co[len(ec)+i],16000),'h',i))
 den=lcm(target.denominator,*(v.denominator for v,_,_ in entries));blocks=[]
 for k in range(2):
  M=-int(target*den)*ids[k];bound=abs(int(target*den))*int(np.max(abs(ids[k])))
  for v,kind,obj in entries:
   if kind=='b':X=bond(*obj,k)
   elif kind=='c':X=cross(curr[obj],k)
   else:
    V=sum(curr[obj,j]for j in range(N)if j!=obj and pat[ec.index(tuple(sorted((obj,j))))])
    X=cross(V,k)
   assert (v*den).denominator==1;bound+=abs(int(v*den))*int(np.max(abs(X)));assert bound<2**60;M+=int(v*den)*X
  sha=hashlib.sha256(M.astype('<i8').tobytes()).hexdigest();assert sha==r['blocks'][k]['mat_sha256']
  rec=certify(M);rec['sha']=sha;blocks.append(rec)
 rows.append(dict(pat=pat,quota=g,target=str(target),blocks=blocks));print('ALT PASS',pat,g,blocks,flush=True)
print('ALL ALT PASS',len(rows),sum(len(r['blocks'])for r in rows),'min margin',min(b['margin']for r in rows for b in r['blocks']),flush=True)
print('RECEIPT',json.dumps(rows,separators=(',',':')),flush=True)
