import numpy as np
from itertools import combinations,permutations,product
from collections import defaultdict
from math import sqrt
from fractions import Fraction as F
from math import lcm
import hashlib,json
assert __debug__
J=F(4,5);c=F(1,2)+J*J
def graph(L):
 adj=defaultdict(dict)
 for x,y in product(range(L),repeat=2):
  a=(x,y)
  for dx,dy in [(1,0),(0,1)]:
   b=((x+dx)%L,(y+dy)%L);adj[a][b]=adj[b][a]=1
  if y%2==0:
   b=((x+1)%L,(y+(1 if x%2==0 else -1))%L);adj[a][b]=adj[b][a]=2
 return adj
def pats(k,L=12):
 adj=graph(L);sets={frozenset([(x,y)])for x,y in product(range(2),repeat=2)}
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

coeffs={(4,(0,1,1,1,1,0)):[15,133,133,133,133,15,239,239,239,239],(4,(0,0,2,2,1,1)):[3,3,258,329,0,0,258,106,106,206],(6,(0, 0, 0, 0, 2, 0, 0, 2, 0, 2, 1, 1, 1, 1, 0)):[11,3,3,3,318,3,3,318,3,153,49,49,49,49,55,318,318,92,92,127,127],(6,(0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1)):[26,26,0,325,27,83,158,53,231,158,53,231,13,103,175,208,238,238,256,41,96],(6,(0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 2, 1, 1)):[2,34,13,277,6,86,47,1,212,169,13,54,12,108,2,178,221,194,146,124,185],(6,(0, 0, 0, 1, 2, 0, 2, 0, 1, 1, 1, 0, 0, 1, 1)):[6,2,4,9,205,13,173,59,11,64,230,13,26,6,11,153,127,169,115,148,141],(6,(0, 0, 0, 2, 0, 0, 0, 1, 2, 2, 0, 1, 0, 1, 1)):[0,0,0,258,0,1,1,0,368,343,0,0,0,0,0,258,123,106,106,196,69],(6,(0, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 1, 0, 1, 1)):[19,84,0,316,120,84,316,0,120,0,0,280,37,104,104,316,316,179,84,84,106],(6,(0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 2, 1)):[13,20,220,18,22,144,8,45,146,6,120,55,34,8,83,146,207,193,95,169,187],(6,(0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 1, 1, 0, 1)):[38,0,280,115,90,280,0,90,115,0,0,96,96,0,313,280,280,144,144,119,119],(6,(0, 0, 2, 0, 1, 2, 0, 1, 0, 0, 1, 0, 0, 1, 2)):[39,35,342,0,38,346,39,47,0,36,31,0,0,40,624,104,89,114,100,81,83],(6,(2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 0)):[329,55,55,5,37,5,5,7,2,12,150,153,150,153,12,329,143,246,246,248,153]}
# Verify actual NN/DD edge triangle cover, counts and vertex roles independently on both tori.
from collections import Counter
for L in (12,14):
 adj=graph(L);pts=list(product(range(L),repeat=2));tri=[]
 for x,y in pts:
  if y%2==0:
   d=1 if x%2==0 else -1;a=(x,y);b=((x+1)%L,(y+d)%L)
   tri.extend([(a,b,((x+1)%L,y)),(a,b,(x,(y+d)%L))])
 nn=Counter(tuple(sorted((u,v)))for u in adj for v,t in adj[u].items()if t==1 and u<v)
 dd=Counter(tuple(sorted((u,v)))for u in adj for v,t in adj[u].items()if t==2 and u<v)
 assert len(nn)==2*L*L and len(dd)==L*L//2 and len(tri)==L*L
 assert Counter(tuple(sorted((a,b)))for a,b,z in tri)==Counter({e:2 for e in dd})
 assert Counter(tuple(sorted((u,z)))for a,b,z in tri for u in (a,b))==nn
 assert Counter(u for a,b,z in tri for u in (a,b))==Counter({u:2 for u in pts})
 assert Counter(z for a,b,z in tri)==Counter({z:1 for z in pts})
 print('TRIANGLES PASS',L,flush=True)
# singleton F >= -c/4; pair covariance lower from Schmidt singular values:
# cov >= -3w/4 + w*(|m1|²+|m2|²), hence F>=-3w/4-(c-w)/2.
for w in (J,F(1)):
 assert -3*w/8+min(F(0),w-c)/4>=F(-17,40)
assert -c/4>=F(-17,40)

rows=[]
for N in (3,4,5,6):
 # Symmetric exchange-of-copies and global pi rotation (X^⊗12) parity. All total spins integral, Mz0 suffices.
 D=1<<N;ss=np.array([i for i in range(D*D)if i.bit_count()==N],np.int64);idx={int(a):j for j,a in enumerate(ss)}
 swap=lambda i: ((i&(D-1))<<N)|(i>>N)
 flip=lambda i:i^(D*D-1)
 orb=[];seen=set()
 for i in ss:
  i=int(i)
  if i in seen:continue
  S={i,swap(i)};T={flip(a)for a in S};seen|=S|T;orb.append((S,T))
 assert len(seen)==len(ss)
 # two parity sectors cover exactly symmetric Mz=0.
 def columns(par):
  out=[]
  for S,T in orb:
   if S==T:
    if par==1:out.append(sorted((idx[a],1) for a in S))
   else:out.append(sorted([(idx[a],1)for a in S]+[(idx[a],par)for a in T]))
  return out
 cols=[columns(par)for par in (1,-1)]
 assert sum(map(len,cols))==(len(ss)+sum(int(swap(int(i))==i)for i in ss))//2
 def congruent(H,cs):
  ar=np.zeros((len(cs),4),np.int64);sg=np.zeros_like(ar)
  for i,c in enumerate(cs):
   for j,(a,w)in enumerate(c):ar[i,j]=a;sg[i,j]=w
  M=np.zeros((len(cs),len(cs)),np.int64)
  for k,l in product(range(4),repeat=2):M+=sg[:,k,None]*sg[None,:,l]*H[ar[:,k,None],ar[None,:,l]]
  assert np.array_equal(M,M.T)
  return M
 ops=[{}for _ in cols]
 for i,j in combinations(range(2*N),2):
  f=((ss>>i)^(ss>>j))&1;H=np.diag(1-2*f)
  tar=[idx[int(a)]for a in ss^(f*((1<<i)|(1<<j)))];H[tar,np.arange(len(ss))]+=2*f
  assert np.array_equal(H,H.T)
  for k,cs in enumerate(cols):ops[k][i,j]=congruent(H,cs)
 # Local current O=i[S_i·S_j,S_i^alpha], scaled by 4, as exact Gaussian integer matrices.
 s0=np.arange(D);S=np.zeros((N,3,D,D),complex)
 for i in range(N):
  S[i,0,s0^(1<<i),s0]=1;S[i,1,s0^(1<<i),s0]=1j*(2*(s0>>i&1)-1);S[i,2,s0,s0]=2*(s0>>i&1)-1
 curr={}
 for i,j in combinations(range(N),2):
  B=sum(S[i,a]@S[j,a]for a in range(3))
  V=np.array([1j*(B@S[i,a]-S[i,a]@B)/2 for a in range(3)])
  assert np.all(V.real==np.rint(V.real)) and np.all(V.imag==np.rint(V.imag))
  for C in V:assert np.array_equal(C,C.conj().T)
  curr[i,j]=V;curr[j,i]=-V
 # Current integer /16 for O⊗O; independent real/imag exact integer contraction in Mz0.
 def cur_cross(V):
  H=np.zeros((len(ss),len(ss)),np.int64);low=ss&(D-1);high=ss>>N
  for C in V:
   a=C.real.astype(np.int64);b=C.imag.astype(np.int64)
   H+=a[low[:,None],low]*a[high[:,None],high]-b[low[:,None],low]*b[high[:,None],high]
   assert not(np.any(a)and np.any(b))
  assert np.array_equal(H,H.T)
  return [congruent(H,cs)for cs in cols]
 cur=[{}for _ in cols]
 for i,j in combinations(range(N),2):
  for k,M in enumerate(cur_cross(curr[i,j])):cur[k][i,j]=M
 Id=[congruent(np.eye(len(ss),dtype=np.int64),cs)for cs in cols]


 p,n=pats(N,12);assert pats(N,14)==(p,n);assert (len(p),n)=={3:(3,64),4:(9,279),5:(20,1228),6:(61,5452)}[N]
 target=F(-17*N,40)
 for pat in p:
  terms=[(-c/4,'o',(i,i+N))for i in range(N)]
  edges=list(combinations(range(N),2));co=coeffs.get((N,pat),[0]*(len(edges)+N));assert len(co)==len(edges)+N and all(x>=0 for x in co)
  for m,((i,j),t) in enumerate(zip(edges,pat)):
   w=(F(0),J,F(1))[t]/8
   if w:terms.extend([(w,'o',(i,j)),(w,'o',(i+N,j+N)),(-w,'o',(i,j+N)),(-w,'o',(j,i+N))])
   if co[m]:terms.append((-F(co[m],16000),'c',(i,j)))
  hcurr={}
  for i in range(N):
   if co[len(edges)+i]:
    V=sum(int(5*(0,J,1)[t])*curr[i,j]for j in range(N)if j!=i for t in [pat[edges.index(tuple(sorted((i,j))))]])
    hcurr[i]=cur_cross(V);terms.append((-F(co[len(edges)+i],400000),'h',i))
  den=lcm(target.denominator,*(v.denominator for v,_,_ in terms));rec=[]
  for k in range(2):
   if not len(cols[k]):continue
   assert (target*den).denominator==1
   xx=[(v*den,ops[k][ij]if t=='o' else cur[k][ij]if t=='c' else hcurr[ij][k])for v,t,ij in terms]
   assert all(v.denominator==1 for v,X in xx)
   assert abs(int(target*den))*int(np.max(np.abs(Id[k])))+sum(abs(int(v))*int(np.max(np.abs(X)))for v,X in xx)<2**60
   M=-int(target*den)*Id[k]
   for v,X in xx:M+=int(v)*X
   rr=certify(M);rr['den']=den;rr['parity']=(1,-1)[k];rec.append(rr)
  rows.append(dict(N=N,pat=pat,coeff=co,target=str(target),blocks=rec))
  print('PASS',N,pat,'corrected',any(co),rec,flush=True)
print('ALL_PASS',len(rows),'blocks',sum(len(r['blocks'])for r in rows),'dimensions',sum(b['n']for r in rows for b in r['blocks']),flush=True)
print('RECEIPT',json.dumps(rows,separators=(',',':')),flush=True)
