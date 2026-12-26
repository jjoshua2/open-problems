from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import cache
from math import pi
from time import monotonic
from pathlib import Path
import numpy as np,json,sys
C=20
k=sorted((2*x,2*y,3*z)for x,y,z in product(range(-3,4),repeat=3)if 4*x*x+4*y*y+9*z*z<=C)
K=len(k);idx={p:i for i,p in enumerate(k)};assert K==39
low=[i for i,p in enumerate(k)if sum(v*v for v in p)<13];shell=[i for i,p in enumerate(k)if sum(v*v for v in p)==13];assert len(low)==11 and len(shell)==8
occ0=sorted(low+shell);p0=shell[0];m0=idx[tuple(-x for x in k[p0])]
ref=tuple(i for i in occ0 if i!=p0)+tuple(K+i for i in occ0 if i!=m0)
def pcs(s):
 while s:
  b=s&-s;yield b.bit_length()-1;s-=b
def bit(v):return sum(1<<i for i in v)
def parity(s,i):return (-1)**((s&((1<<i)-1)).bit_count())
def act(s,g):
 m=0;p=1
 for i in pcs(s):
  j=g[i];p*=(-1)**((m>>(j+1)).bit_count());m|=1<<j
 return m,p
G=[]
for flip in (0,1):
 for signs in product((-1,1),repeat=3):
  for sw in (0,1):
   p=[idx[(signs[0]*q[flip],signs[1]*q[1-flip],signs[2]*q[2])]for q in k]
   G.append(([p[i%K]+K*((i//K)^sw)for i in range(2*K)],(flip,signs[0]*signs[1]<0,signs[2]<0,sw)))
assert len({tuple(g)for g,c in G})==32
def orbit(s,ch):
 B={}
 for g,c in G:
  d,p=act(s,g);q=p*(-1)**sum(a*b for a,b in zip(ch,c))
  if d in B and B[d]!=q:return None
  B[d]=q
 return B
def norm(i):return sum(x*x for x in k[i%K])
def T(d):return sum(norm(i)for i in pcs(d))
@cache
def diff(i,j):return sum((x-y)**2 for x,y in zip(k[i%K],k[j%K]))
@cache
def terms(d,e):
 if d==e:
  return tuple(Counter(diff(i,j)for i,j in combinations(pcs(d),2)if i//K==j//K).items()) # diag special below
 if (d^e).bit_count()!=4:return ()
 i,j=pcs(d&~e);a,b=pcs(e&~d)
 if i//K+j//K!=a//K+b//K:return ()
 if any(k[i%K][c]+k[j%K][c]!=k[a%K][c]+k[b%K][c]for c in range(3)):return ()
 s=1;n=d
 for q in (i,j,b,a):s*=parity(n,q);n^=1<<q
 assert n==e
 r=Counter()
 if i//K==a//K and j//K==b//K:r[diff(i,a)]+=s
 if j//K==a//K and i//K==b//K:r[diff(j,a)]-=s
 return tuple((m,v)for m,v in r.items()if v)
@cache
def val(d,e):
 return sum((F(-v if d==e else v,m)for m,v in terms(d,e)),F(0))
# Candidate set all single double excitations out of any of 8 base determinants, including every same-sector momentum pair inside cutoff.
groups=defaultdict(list)
def key(i,j):return (i//K+j//K,*[x+y for x,y in zip(k[i%K],k[j%K])])
for i,j in combinations(range(2*K),2):groups[key(i,j)].append((i,j))
ref=bit(ref);base0=orbit(ref,(1,0,1,1));assert len(base0)==8 and T(ref)==314
cand=set()
for d in base0:
 for i,j in combinations(pcs(d),2):
  for a,b in groups[key(i,j)]:
   if d&(1<<a|1<<b):continue
   e=d^(1<<i)^(1<<j)^(1<<a)^(1<<b);cand.add(e)
cand-=set(base0)
print('candidate determinants',len(cand),flush=True)
assert all(T(d)>314 for d in cand)
cases=[(1,0,1,1),(0,0,0,0)]
def candidates(ch,rs):
 B=orbit(ref,ch);assert B is not None and len(B)==8
 seen=set();out=[]
 for d in sorted(cand):
  if d in seen:continue
  O=orbit(d,ch)
  if O is None:
   seen.update(act(d,g)[0]for g,c in G);continue
  assert set(O)<=cand and not seen&set(O);seen.update(O)
  # exact signed residual row (orbit-weighted) from base, kinetic diagonal gap positive.
  a=sum((val(d,e)*v for e,v in B.items()),F(0))
  if not a:continue
  score=F(len(O),8)*a*a/(T(d)-314)
  out.append((score,d,O,a))
 assert seen==cand
 return sorted(out,key=lambda t:(-t[0],t[1]))
def matrix(Os):
 n=len(Os);norms=[sum(z*z for z in O.values())for O in Os];TT=[];VV=[]
 for O in Os:
  TT.append(sum(z*z*T(d)for d,z in O.items()))
 for i,O in enumerate(Os):
  row=[]
  for P in Os:
   row.append(sum((z*w*val(d,e)for d,z in O.items()for e,w in P.items()),F(0)))
  VV.append(row)
 assert all(VV[i][j]==VV[j][i]for i in range(n)for j in range(n))
 return norms,TT,VV
def choose(Os,rs):
 n,T,V=matrix(Os);L=(576*pi)**(1/3)*rs
 H=np.array([[float(V[i][j])*12/(pi*L)/np.sqrt(n[i]*n[j]) for j in range(len(n))]for i in range(len(n))])
 H+=np.diag([2*pi*pi*t/(L*L*m)for t,m in zip(T,n)])
 lam,u=np.linalg.eigh(H);q=np.rint(u[:,0]/np.sqrt(n)*1e9).astype(np.int64).tolist()
 assert any(q)
 if q[0]<0:q=[-z for z in q]
 z=sum(a*a*m for a,m in zip(q,n));t=sum(a*a*m for a,m in zip(q,T));v=sum((q[i]*q[j]*V[i][j]for i in range(len(q))for j in range(len(q))),F(0))
 return q,z,t,v
def full(Os,q):
 d={}
 for O,a in zip(Os,q):
  for e,c in O.items():
   assert e not in d;d[e]=c*a
 z=sum(a*a for a in d.values());t=sum(a*a*T(s)for s,a in d.items())
 V=Counter()
 for s,a in d.items():
  for e,b in d.items():
   for m,v in terms(s,e):V[m]+=a*b*v*(-1 if s==e else 1)
 return z,t,sum((F(v,m)for m,v in V.items()),F(0)),{str(m):str(v)for m,v in sorted(V.items())if v},len(d)
# Rank exact residual score only (no fitted density); choose first 8 and 16 direction cases, hold all selected support.
out=[]
for ch in cases:
 R=candidates(ch,10);print('character',ch,'nonzero orbits',len(R),'first scores',[(str(a),len(o),T(d))for a,d,o,b in R[:4]],flush=True)
 base=orbit(ref,ch)
 for count in (8,16):
  selected=R[:count];Os=[base]+[o for _,_,o,_ in selected]
  for mode in ('complete','incomplete') if ch==cases[0] else ('complete',):
   Z=Os if mode=='complete' else [base]+[{e:c for e,c in o.items()if e!=max(o)}for o in Os[1:]]
   assert all(Z)
   for r in (10,100):
    q,z,t,v=choose(Z,r);a,b,c,vs,n=full(Z,q);assert (a,b,c)==(z,t,v)
    L=(576*pi)**(1/3)*r;dv=(2*pi*pi*(t/z-314)/(L*L)+12*(float(v/z)-float(F(-755035241,28199600)))/(pi*L))/36
    print(ch,count,mode,r,'size',n,'relative best',dv,flush=True)
    out.append(dict(ch=ch,count=count,mode=mode,rs=r,reps=[str(d)for _,d,_,_ in selected],q=q,Z=str(z),T=str(t),V=vs,size=n))
print('ROWS',json.dumps(out,separators=(',',':')))
