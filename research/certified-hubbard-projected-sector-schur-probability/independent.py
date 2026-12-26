from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter,defaultdict
import json,sys
def car(w,p,creation):
 # tuple wedge alternate interleaved site-spin mode ordering
 if (p in w)==creation:return None
 n=sum(x<p for x in w);v=tuple(sorted((*w,p))) if creation else tuple(x for x in w if x!=p)
 return v,(-1)**n
def ham(N,E,f,U):
 basis=[tuple(sorted([2*i for i in up]+[2*i+1 for i in dn]))for up in combinations(range(N),f)for dn in combinations(range(N),f)]
 diag={w:sum(2*i in w and 2*i+1 in w for i in range(N))for w in basis}
 H={}
 for w in basis:
  M=defaultdict(int);M[w]=U*diag[w]
  for a,b in E:
   for s in [0,1]:
    for i,j in [(2*a+s,2*b+s),(2*b+s,2*a+s)]:
     x=car(w,j,False)
     if x:
      y=car(x[0],i,True)
      if y:M[y[0]]-=x[1]*y[1]
  H[w]=dict(M)
 assert all(H[v].get(w,0)==c for w,R in H.items()for v,c in R.items())
 return basis,diag,H
def toy(N,E,f,U):
 B,D,H=ham(N,E,f,U);out=[]
 for d in [0,f]:
  P=[w for w in B if D[w]==d];Q=set(B)-set(P)
  M={w:{v:abs(c)for v,c in H[w].items()if v in Q and c}for w in P}
  Md=Counter()
  for w,R in M.items():Md.update(R)
  # Explicit squared Gram row, rather than independent column bound only.
  Gram={w:Counter()for w in P}
  for w,R in M.items():
   for z,S in M.items():
    Gram[w][z]=sum(c*S.get(v,0)for v,c in R.items())
  row=max(sum(x.values())for x in Gram.values())
  assert row==max(sum(c*Md[v]for v,c in R.items())for R in M.values())
  dp=max(sum(x.values())for x in M.values());dq=max(Md.values(),default=0)
  L=min(U*d-sum(abs(c)for v,c in H[w].items()if v in P and v!=w)for w in P)
  h=N-2*f;deg=max(sum(i in x for x in E)for i in range(N));p0=2*deg*f;q0=2 if d==f or h==0 else 2*deg
  assert L>=(U*f if d==f else -deg*h) and dp<=p0 and dq<=q0 and row<=p0*q0
  out.append(dict(N=N,f=f,U=U,event=d,basis=len(B),P=len(P),L=str(L),B=str(row),dp=str(dp),dq=str(dq)))
 return out
def dimer(U):
 # independent interleaved basis; spin-major to interleaved transforms down0/up1 ordering, sign for that tuple.
 B,D,H=ham(2,[(0,1)],1,U)
 out=None
 for a,b in product(range(1,33),repeat=2):
  q={}
  for w in B:
   sign=-1 if w==(1,2) else 1
   q[w]=sign*(b if D[w] else a)
  norm=sum(c*c for c in q.values())
  n=sum(c*h*q[v]for w,c in q.items()for v,h in H[w].items())
  z=F(n,norm);assert z==F(U*b*b-4*a*b,a*a+b*b)
  if out is None or z<out[0]:out=(z,a,b)
 return out
def geom(L):
 # literal rows and columns, enumerate unordered pairs by modular adjacency.
 S=list(product(range(L),repeat=2))
 E={tuple(sorted((a,b)))for a,b in combinations(S,2)if ((a[0]==b[0]and (a[1]-b[1])%L in (1,L-1))or(a[1]==b[1]and(a[0]-b[0])%L in (1,L-1)))}
 assert len(E)==2*L*L and all(sum(s in e for e in E)==4 for s in S)
 mat={((x,y),(x+1,y))for x in range(0,L,2)for y in range(L)}
 assert mat<=E and len(set(p for e in mat for p in e))==L*L
 return E
def main(src,expected):
 E=geom(8);assert len(E)==128
 rows=[]
 for m in src:
  f=m['metadata']['params']['Nf'];U=m['metadata']['params']['U'];assert m['metadata']['N']==64 and m['metadata']['boundary']=='P'
  d,a,b=dimer(U);upper=f*d;h=64-2*f
  for event in (0,f):
   L=F(-4*h if event==0 else U*f);p=8*f;q=2 if event==f or h==0 else 8;B=F(p*q);gap=L-upper;strict=gap>0
   cap=B/(B+gap*gap)if strict else F(1);out=-(-cap.numerator*10**9//cap.denominator)
   rows.append((m['id'],f,U,event,L,upper,a,b,p,q,B,gap,strict,cap,out))
 for r,t in zip(rows,expected['rows']):
  k,f,U,event,L,up,a,b,p,q,B,g,strict,cap,out=r
  assert (k,f,U,event)==(t['id'],t['f'],t['U'],t['event'])
  assert (L,up,B,g,cap)==tuple(F(t[x])for x in ['L','upper','B','gap','cap'])
  assert (a,b)==tuple(map(int,t['dimer']))and [p,q]==t['boundary'] and strict==t['strict']and out==int(t['outward_1e9'])
 assert len(rows)==30 and sum(r[12]for r in rows)==26
 toys=[]
 for U in [-4,2,4]:
  for f in [1,2]:toys+=toy(4,[(0,1),(1,2),(2,3),(0,3)],f,U)
 assert toys==expected['toys']
 # Held-out 6-ring count and nonregular open path; no source transfer claimed.
 held=[]
 for E in [[(i,(i+1)%6)for i in range(6)],[(i,i+1)for i in range(5)]]:
  held+=toy(6,E,2,-3)
 # Counterexample to extending eigenstate lemma to mean energy:
 # H=diag(1,-1), P=diag(1,0), u=0, B=0; state (1,1)/sqrt2 has mean0,p=1/2.
 assert F(0)==F(1,2)*1+F(1,2)*(-1) and F(1,2)>0
 print(json.dumps(dict(strict=26,nonwins=4,all_rows=30,toys=toys,heldout=held,mean_energy_negative_control=True),indent=2))
if __name__=='__main__':main(json.load(open(sys.argv[1])),json.load(open(sys.argv[2])))
