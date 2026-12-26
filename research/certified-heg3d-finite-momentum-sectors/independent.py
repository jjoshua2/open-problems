from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from collections import Counter,defaultdict
from math import factorial
import json,sys
def at_interval(q,n):
 t=q;s=F(0)
 for j in range(n):
  s+=t/(2*j+1);t*=-q*q
 return sorted([s,s+t/(2*n+1)])
a,b=at_interval(F(1,5),40);c,d=at_interval(F(1,239),20);pl,ph=16*a-4*d,16*b-4*c
def cube(x,S=10**20):
 # integer floor cube root of floor(x S^3), binary integer arithmetic.
 y=x.numerator*S**3//x.denominator;a=0;b=1
 while b**3<=y:b*=2
 while b-a>1:
  m=(a+b)//2
  if m**3<=y:a=m
  else:b=m
 return F(a,S),F(b,S)
def coeff(N):
 l=cube(4*pl*N/3)[0];h=cube(4*ph*N/3)[1]
 return 2*pl*pl/(N*h*h),2*ph*ph/(N*l*l),h
def parceil(num,den,p):
 q=-(-num//den)
 return q+((p-q)&1)
def convolution(A,B):
 C=Counter()
 for a,n in A.items():
  for b,m in B.items():C[a+b]+=n*m
 return C
def tangents(N):
 # exactly convolve 1D scores incl multiplicities, no 729 3D vector sorting; compute only distinct m sorted.
 scores={}
 for m in range(9):scores[m]=Counter(8*p*p-m*p for p in range(-4,5))
 T=[]
 for m in combinations_with_replacement(range(9),3):
  m=m[::-1];C=convolution(convolution(scores[m[0]],scores[m[1]]),scores[m[2]]);remaining=N//2;t=0
  for k,v in sorted(C.items()):
   take=min(remaining,v);t+=take*k;remaining-=take
   if remaining==0:
    assert k<160;break
  assert remaining==0;T.append((m,2*t))
 z=next(t for m,t in T if m==(0,0,0));assert z%8==0;T0=z//8
 # independent shell and uniqueness, reference total momentum zero.
 V=sorted((sum(x*x for x in p),p)for p in product(range(-4,5),repeat=3));occ=V[:N//2]
 assert occ[-1][0]<V[N//2][0] and all(sum(p[i]for _,p in occ)==0 for i in range(3)) and 2*sum(k for k,p in occ)==T0
 # symmetry count factorial formula, parity.
 rows=[]
 for a in range(N//2+1):
  for b in range(a+1):
   for c in range(b+1):
    p=(a,b,c);s=a+b+c;v=a*a+b*b+c*c
    dot=max(t+m[0]*a+m[1]*b+m[2]*c for m,t in T)
    l=parceil(dot,8,s&1)
    old=max(parceil(v,N,s&1),parceil(T0+int(s>0),1,s&1))
    l=max(l,parceil(T0+int(s>0),1,s&1))
    n=6
    for m in Counter(p).values():n//=factorial(m)
    n*=2**sum(x!=0 for x in p)
    rows.append((p,l,old,n))
 assert sum(n for p,t,o,n in rows)==(N+1)**3
 return T0,rows
def test(A,R):
 c0=F('.898334805074170');n14=coeff(14);hf=F('2.837297479')/(2*n14[2])+F(51,2)/(14*ph*n14[2])
 # Exact same-shell exchange check: each spin 7 modes, unordered pair difference inverse square.
 S=[p for p in product(range(-1,2),repeat=3)if sum(x*x for x in p)<=1]
 assert 2*sum(F(1,sum((x-y)**2 for x,y in zip(p,q)))for p,q in combinations(S,2))==F(51,2)
 cache={}
 for q,r in zip(A,R):
  N=q['N'];rs=F(q['rs']);lo,hi,_=coeff(N);c=lo/rs**2
  if N not in cache:cache[N]=tangents(N)
  T0,V=cache[N]
  U=F(q['U'])if 'U'in q else hi*T0/rs**2-hf/rs
  K=(U+c0/rs)//c
  old=[(p,n)for p,l,o,n in V if o<=K];new=[(p,n)for p,l,o,n in V if l<=K]
  n0=sum(n for p,n in old);n1=sum(n for p,n in new);g=c*min(l for p,l,o,n in V if any(p))-c0/rs-U
  assert (q['id'],N,str(rs),T0,K,n0,n1,len(old),len(new),g)==(r['id'],r['N'],r['rs'],r['T0'],r['total_kinetic_budget'],r['old_count'],r['new_count'],r['oldshape_count'],r['allowed_shape_count'],F(r['nonzero_gap_lower']))
  assert max(sum(x*x for x in p)for p,n in old)==r['oldmaxP2'] and max(sum(x*x for x in p)for p,n in new)==r['maxP2']
  assert (n1==1)==r['P0_only']
  print(q['id'],K,n0,n1,'gap',float(g),flush=True)
 assert len(A)==len(R)==23
 print('all23 alternate exact counters and gaps PASS')
 return cache[14]
def reach(V):
 # independent full one-spin 7-of-modes knapsack by kinetic budget<=14 (T0/2=6 plus8).
 # Each particle appears only once; tuple-key exact min cost for momentum and particle count.
 S=[p for p in product(range(-3,4),repeat=3)if sum(x*x for x in p)<=9]
 S.sort(key=lambda p:(sum(x*x for x in p),p))
 D=[{}for _ in range(8)];D[0][(0,0,0)]=0
 # Prune using minimal remaining distinct mode energies among all modes (safe lower, weak).
 Es=sorted(sum(x*x for x in p)for p in S)
 mincost=[sum(Es[:k])for k in range(8)]
 for p in S:
  e=sum(x*x for x in p)
  for k in reversed(range(1,8)):
   R=D[k]
   for q,v in D[k-1].items():
    t=v+e
    if t+mincost[7-k]>14:continue
    z=tuple(a+b for a,b in zip(p,q));R[z]=min(R.get(z,999),t)
 T={}
 for p,a in D[7].items():
  for q,b in D[7].items():
   t=a+b
   if t>20:continue
   z=tuple(x+y for x,y in zip(p,q));T[z]=min(T.get(z,999),t)
 T0,rows=V
 for d in range(9):
  new={tuple(sorted(map(abs,p),reverse=True))for p,v in T.items()if v<=12+d and max(map(abs,p))<=7}
  old={p for p,t,o,n in rows if t<=T0+d}
  assert new==old
  print('N14 d',d,'shapes',len(new),'signed within boost',sum(1 for p,v in T.items()if v<=12+d and max(map(abs,p))<=7),flush=True)
if __name__=='__main__':
 reach(test(json.load(open(sys.argv[1])),json.load(open(sys.argv[2]))))
