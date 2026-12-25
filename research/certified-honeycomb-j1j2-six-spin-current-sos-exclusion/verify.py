from itertools import combinations,permutations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import lcm
import numpy as np,hashlib,json
assert __debug__
# actual honeycomb NN/NNN weighted graph enumeration within distance-three primitive-cell radius.
def graph(L):
 adj=defaultdict(dict)
 for x,y in product(range(L),repeat=2):
  for dx,dy in[(0,0),(-1,0),(0,-1)]:
   a=(x,y,0);b=((x+dx)%L,(y+dy)%L,1);adj[a][b]=adj[b][a]=1
  for s in (0,1):
   for dx,dy in [(1,0),(0,1),(1,-1)]:
    a=(x,y,s);b=((x+dx)%L,(y+dy)%L,s);adj[a][b]=adj[b][a]=2
 return adj
def patterns(L):
 adj=graph(L);sets={frozenset([(0,0,0)]),frozenset([(0,0,1)])}
 for k in range(1,6):sets={S|{x}for S in sets for v in S for x in adj[v]if x not in S}
 out=set();edges=list(combinations(range(6),2))
 for S in sets:
  t=tuple(S);A=[[adj[u].get(v,0) for v in t]for u in t]
  # Exact color-preserving canonicalization; color is invariant of weighted graph.
  colors=[(r.count(1),r.count(2))for r in A]
  bins=[[i for i in range(6)if colors[i]==k]for k in sorted(set(colors))]
  out.add(min(tuple(A[p[i]][p[j]]for i,j in edges)for pp in product(*(permutations(b)for b in bins))for p in [sum(pp,())]))
 return sorted(out),len(sets)
p,n=patterns(15);assert len(p)==222 and n==81015;assert patterns(13)==(p,n);print('GEOMETRY PASS',len(p),n,flush=True)
# Symmetric exchange-of-copies and global pi rotation (X^⊗12) parity. All total spins integral, Mz0 suffices.
N=6;ss=np.array([i for i in range(4096)if i.bit_count()==6],np.int64);idx={int(a):j for j,a in enumerate(ss)}
swap=lambda i: ((i&63)<<6)|(i>>6)
flip=lambda i:i^4095
orb=[];seen=set()
for i in ss:
 i=int(i)
 if i in seen:continue
 S={i,swap(i)};T={flip(a)for a in S};seen|=S|T;orb.append((S,T))
assert len(seen)==924
# two parity sectors cover exactly symmetric Mz=0.
def columns(par):
 out=[]
 for S,T in orb:
  if S==T:
   if par==1:out.append(sorted((idx[a],1) for a in S))
  else:out.append(sorted([(idx[a],1)for a in S]+[(idx[a],par)for a in T]))
 return out
cols=[columns(par)for par in (1,-1)]
assert sum(map(len,cols))==472
def congruent(H,cs):
 ar=np.zeros((len(cs),4),np.int64);sg=np.zeros_like(ar)
 for i,c in enumerate(cs):
  for j,(a,w)in enumerate(c):ar[i,j]=a;sg[i,j]=w
 M=np.zeros((len(cs),len(cs)),np.int64)
 for k,l in product(range(4),repeat=2):M+=sg[:,k,None]*sg[None,:,l]*H[ar[:,k,None],ar[None,:,l]]
 assert np.array_equal(M,M.T)
 return M
ops=[{}for _ in cols]
for i,j in combinations(range(12),2):
 f=((ss>>i)^(ss>>j))&1;H=np.diag(1-2*f)
 tar=[idx[int(a)]for a in ss^(f*((1<<i)|(1<<j)))];H[tar,np.arange(len(ss))]+=2*f
 assert np.array_equal(H,H.T)
 for k,cs in enumerate(cols):ops[k][i,j]=congruent(H,cs)
# Local current O=i[S_i·S_j,S_i^alpha], scaled by 4, as exact Gaussian integer matrices.
s0=np.arange(64);S=np.zeros((6,3,64,64),complex)
for i in range(6):
 S[i,0,s0^(1<<i),s0]=1;S[i,1,s0^(1<<i),s0]=1j*(2*(s0>>i&1)-1);S[i,2,s0,s0]=2*(s0>>i&1)-1
curr={}
for i,j in combinations(range(6),2):
 B=sum(S[i,a]@S[j,a]for a in range(3))
 V=np.array([1j*(B@S[i,a]-S[i,a]@B)/2 for a in range(3)])
 assert np.all(V.real==np.rint(V.real)) and np.all(V.imag==np.rint(V.imag))
 for C in V:assert np.array_equal(C,C.conj().T)
 curr[i,j]=V;curr[j,i]=-V
# Current integer /16 for O⊗O; independent real/imag exact integer contraction in Mz0.
def cur_cross(V):
 H=np.zeros((len(ss),len(ss)),np.int64);low=ss&63;high=ss>>6
 for C in V:
  a=C.real.astype(np.int64);b=C.imag.astype(np.int64)
  H+=a[low[:,None],low]*a[high[:,None],high]-b[low[:,None],low]*b[high[:,None],high]
  assert not(np.any(a)and np.any(b))
 assert np.array_equal(H,H.T)
 return [congruent(H,cs)for cs in cols]
cur=[{}for _ in cols]
for i,j in combinations(range(6),2):
 for k,M in enumerate(cur_cross(curr[i,j])):cur[k][i,j]=M
Id=[congruent(np.eye(len(ss),dtype=np.int64),cs)for cs in cols]
hexpat=(0,1,1,2,2,2,2,1,1,2,0,1,1,0,2);assert hexpat in p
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
rows=[]
for J in (F(1,4),F(3,10)):
 tar=F(-633,250) if J==F(1,4) else F(-2487,1000) # six-site total, -.422 / -.4145
 c=(3*J+1/(4*J))/2
 for pat in p:
  special=pat==hexpat
  terms=[(F(-c,4),'o',(i,i+6))for i in range(6)]
  for(i,j),t in zip(combinations(range(6),2),pat):
   w=(F(0),F(1),J)[t]/8
   if w:terms.extend([(w,'o',(i,j)),(w,'o',(i+6,j+6)),(-w,'o',(i,j+6)),(-w,'o',(j,i+6))])
   if special:
    lam=(F(1,20),F(17,50),F(0))[t] if J==F(1,4) else (F(43,500),F(143,500),F(0))[t]
    if lam:terms.append((-lam/16,'c',(i,j)))
  hcurr=[]
  if special and J==F(3,10):
   for i in range(6):
    V=sum(int(10*(0,1,J)[t])*curr[i,j]for j in range(6)if j!=i for t in [pat[list(combinations(range(6),2)).index(tuple(sorted((i,j))))]])
    hcurr.append(cur_cross(V))
    terms.append((-F(3,250)/1600,'h',i))
  den=lcm(tar.denominator,*(v.denominator for v,_,_ in terms))
  rec=[]
  for k in range(2):
   assert (tar*den).denominator==1
   xx=[(v*den,ops[k][ij]if t=='o' else cur[k][ij]if t=='c' else hcurr[ij][k])for v,t,ij in terms]
   assert all(v.denominator==1 for v,X in xx)
   assert abs(int(tar*den))*int(np.max(np.abs(Id[k])))+sum(abs(int(v))*int(np.max(np.abs(X)))for v,X in xx)<2**60
   M=-int(tar*den)*Id[k]
   for v,X in xx:M+=int(v)*X
   assert np.array_equal(M,M.T)
   rr=certify(M);rr['den']=den;rr['parity']=(1,-1)[k];rec.append(rr)
  rows.append(dict(J=str(J),pat=pat,special=special,target=str(tar),blocks=rec))
  if special or len(rows)%20==0:print('PASS',len(rows),str(J),pat,'special',special,rec,flush=True)
print('ALL_PASS',len(rows),'blocks',len(rows)*2,'dimensions',list(map(len,cols)),flush=True)
print('RECEIPT',json.dumps([[r['J'],r['pat'],[b['margin']for b in r['blocks']],[b['q_sha']for b in r['blocks']]]for r in rows],separators=(',',':')),flush=True)
