from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import cache

from time import monotonic
from pathlib import Path
import json,sys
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
# Frozen integer witnesses only; no eigensolver or floating proposal in proof.
rows=json.loads(Path('witness_rows.json').read_text())
ranked={ch:candidates(ch,10)for ch in cases}
for r in rows:
 ch=tuple(r['ch']);count=r['count'];mode=r['mode'];q=r['q']
 assert len(q)==count+1 and all(isinstance(x,int)and 0<abs(x)<=10**9 for x in q)
 selected=ranked[ch][:count];assert [str(d)for _,d,_,_ in selected]==r['reps']
 Os=[orbit(ref,ch)]+[o for _,_,o,_ in selected]
 if mode=='incomplete':Os=[Os[0]]+[{e:c for e,c in o.items()if e!=max(o)}for o in Os[1:]]
 B={}
 for O,z in zip(Os,q):
  for d,w in O.items():
   assert d not in B;B[d]=z*w
   p=list(pcs(d));assert len(p)==36 and sum(i<K for i in p)==18 and all(sum(k[i%K][j]for i in p)==0 for j in range(3))
 def check(B):
  for g,c in G:
   chi=(-1)**sum(a*b for a,b in zip(ch,c))
   for d,z in B.items():
    e,w=act(d,g);assert e in B and B[e]==z*w*chi
 def reject(B):
  try:check(B)
  except AssertionError:return
  raise AssertionError('asymmetric state passed')
 if mode=='complete':
  check(B)
  C=B.copy();e=next(iter(C));C[e]+=1;reject(C);del C[e];reject(C)
 else:reject(B)
 z,t,v,vs,n=full(Os,q)
 assert (str(z),str(t),vs,n)==(r['Z'],r['T'],r['V'],r['size'])
 if mode=='complete':
  # weighted directed representative rows, independent norm and diagonal convention.
  R=Counter();zz=tt=0
  for O in Os:
   d=next(iter(O));m=len(O);a=B[d];zz+=m*a*a;tt+=m*a*a*T(d)
   for e,b in B.items():
    for shell,v in terms(d,e):R[shell]+=m*a*b*v*(-1 if d==e else 1)
  assert (zz,tt,{str(m):str(v)for m,v in sorted(R.items())if v})==(z,t,vs)
 print('exact',ch,count,mode,r['rs'],'support',n,'orbits',count+1,'PASS',flush=True)
print('all12 frozen CAR streams exact, all completed representative streams equal ordered full')
