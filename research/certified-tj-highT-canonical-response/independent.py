from itertools import product,combinations_with_replacement
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import isqrt
import numpy as np,json
from pathlib import Path
# alternate spin-major mode basis, projected site labels.
def basis(n):return [sum((1<<(i+(s-1)*n)) if s else 0 for i,s in enumerate(x)) for x in product((0,1,2),repeat=n)]
def op(s,i,c):
 if bool(s>>i&1)==c:return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def mat(n,seq):
 B=basis(n);idx={x:i for i,x in enumerate(B)};A=np.zeros((len(B),len(B)),dtype=np.int64)
 for i,s in enumerate(B):
  w=s;v=1
  for j,c in reversed(seq):
   r=op(w,j,c)
   if r is None:break
   w,sg=r;v*=sg
  else:
   if w in idx:A[idx[w],i]+=v
 return A
def ops(n,i,j):
 B=basis(n);I=np.eye(len(B),dtype=np.int64)
 occ=lambda a,s:np.diag([(w>>(a+s*n))&1 for w in B])
 Ni=occ(i,0)+occ(i,1);Nj=occ(j,0)+occ(j,1)
 Zi=occ(i,0)-occ(i,1);Zj=occ(j,0)-occ(j,1)
 A=sum(mat(n,[(i+s*n,True),(j+s*n,False)])for s in (0,1))
 SiP=mat(n,[(i,True),(i+n,False)]);SjP=mat(n,[(j,True),(j+n,False)])
 P2=(Ni@Nj-Zi@Zj)//2-(SiP@SjP.T+SiP.T@SjP)
 assert np.array_equal(A.T@A,(I-Ni)@Nj) and np.array_equal(A@A.T,Ni@(I-Nj))
 assert np.array_equal(P2,P2.T) and np.array_equal(P2@P2,2*P2) and np.any(P2)
 assert np.array_equal(P2@Ni,Ni@P2) and np.array_equal(P2@Nj,Nj@P2)
 return A,P2
for n,i,j in ((2,0,1),(3,0,2),(4,1,3),(4,0,3)):ops(n,i,j)
print('independent spin-major projected norm and singlet projector PASS')
# Exact canonical AP 4-ring: dynamic polynomial trace of -2H,
# distinguish real hop count h / exchange count e / real winding w.
n=4;B=basis(n);N=len(B)
sectors=defaultdict(list)
for i,w in enumerate(B):sectors[(sum((w>>k)&1 for k in range(n)),sum((w>>(k+n))&1 for k in range(n)))].append(i)
trans=defaultdict(list)
for a,b in ((0,1),(1,2),(2,3),(3,0)):
 A,P2=ops(n,b,a);phase=1 if (a,b)==(3,0)else 0;sgn=-1 if phase else 1
 for M,dh,de,w in ((2*sgn*A,1,0,phase),(2*sgn*A.T,1,0,-phase),(P2,0,1,0)):
  for i,j in zip(*np.nonzero(M)):trans[j].append((i,dh,de,w,int(M[i,j])))
tr=[Counter()for _ in range(7)]
for sec,ix in sectors.items():
 for init in ix:
  D={(init,0,0,0):1}
  for k in range(1,7):
   nxt=defaultdict(int)
   for (x,h,e,w),v in D.items():
    if not v:continue
    for y,dh,de,dw,s in trans[x]:nxt[y,h+dh,e+de,w+dw]+=v*s
   D=nxt
   for (x,h,e,w),v in D.items():
    if x==init and v:tr[k][sec,h,e,w]+=v
for k,C in enumerate(tr):
 for (sec,h,e,w),v in C.items():
  if v:
   assert h+e==k and abs(w)*n<=h and C[sec,h,e,-w]==v
  if not h:assert w==0
assert any(v and w and e for (sec,h,e,w),v in tr[5].items())
print('independent AP 4-ring all15 sectors: exact exchange-containing winding and evenness through order6 PASS')
# Independent compare exhaustive actual weighted colored multisets vs ordered
# two-walk sets on ladder. E arc pairs, retain color to recover multiplicities.
def cgraph(arcs,marks):
 D={x:set()for x in marks}
 for a,b,k in arcs:D.setdefault(a,set()).add(b);D.setdefault(b,set()).add(a)
 todo=set(D);out=[]
 while todo:
  s={todo.pop()};q=list(s)
  while q:
   for y in D[q.pop()]:
    if y not in s:s.add(y);todo.discard(y);q.append(y)
  out.append(s)
 return out
edges=((0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5));src=(0,3);dst=(2,5);maxm=6
de=tuple(x for a,b in edges for x in ((a,b),(b,a)));adj=defaultdict(list)
for a,b in de:
 for col in ('H','E'):adj[a].append((a,b,col))
def paths(a,l):
 xs=[(a,())]
 for _ in range(l):xs=[(e[1],p+(e,))for x,p in xs for e in adj[x]]
 return xs
want=Counter(src);want.subtract(dst)
for m in range(2,maxm+1):
 direct=set();encoded=set()
 for k in range(m//2+1):
  h=m-2*k
  for hh in combinations_with_replacement(range(len(de)),h):
   div=Counter(a for i in hh for a,b in (de[i],));div.subtract(b for i in hh for a,b in (de[i],))
   if any(div[x]!=want[x]for x in range(6)):continue
   for ee in combinations_with_replacement(range(len(edges)),k):
    A=[(*de[i],'H')for i in hh]+[(*e,'E')for i in ee for e in (edges[i],edges[i][::-1])]
    if all(S&set(src+dst)for S in cgraph(A,src+dst)):direct.add(tuple(sorted(A)))
 for l in range(1,m):
  for (a,p),(b,q) in product(paths(src[0],l),paths(src[1],m-l)):
   if Counter((a,b))!=Counter(dst):continue
   E=Counter((a,b)for a,b,k in p+q if k=='E')
   if any(E[a,b]!=E[b,a]for a,b in E):continue
   encoded.add(tuple(sorted(p+q)))
 assert direct==encoded
 print('independent exact colored pair graph equality m',m,len(direct))
# Actual threshold crosscheck independent degree census formulas.
p=Path('qmbl_tj_highT_canonical')
if not p.exists():p=Path('.')
rows=json.loads((p/'thresholds.json').read_text())['rows']
def sqrt_upper(x):
 den=10**6;a=isqrt(x.numerator*den*den//x.denominator)
 if F(a,den)**2<x:a+=1
 return F(a,den)
for r in rows:
 name=r['instance'].split('/')[-1];J=F(r['J']);T=r['T_sufficient']
 d=3 if name.startswith(('honeycomb','ladder-2x'))else 4
 amp=F(6) if 'tp0.3_tpp-0.2'in name else F(d)
 Q=amp/T+d*sqrt_upper(J/T)
 assert Q==F(r['Q_upper']) and Q<1
 if T>1:assert amp/(T-1)+d*sqrt_upper(J/(T-1))>=1
print('independent all33 degree/threshold exact PASS')
