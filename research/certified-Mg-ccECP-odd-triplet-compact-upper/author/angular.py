from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
def one(c=1):return {(0,)*6:F(c)}
def v(i):
 k=[0]*6;k[i]=1;return {tuple(k):F(1)}
def add(*ps):
 d=defaultdict(F)
 for p in ps:
  for k,c in p.items():d[k]+=c
 return {k:c for k,c in d.items() if c}
def sc(p,c):return {k:F(c)*v for k,v in p.items() if c*v}
def mul(p,q):
 d=defaultdict(F)
 for a,x in p.items():
  for b,y in q.items():d[tuple(i+j for i,j in zip(a,b))]+=x*y
 return {k:c for k,c in d.items() if c}
def df(n):
 z=1
 while n>0:z*=n;n-=2
 return z
@lru_cache(None)
def moment(k):
 if any(i%2 for i in k):return F(0)
 return F(df(k[0]-1)*df(k[1]-1)*df(k[2]-1),df(sum(k)+1))
def mean(p):return sum((c*moment(k[:3])*moment(k[3:]) for k,c in p.items()),F(0))
dot=add(*(mul(v(i),v(i+3)) for i in range(3)))
A=add(mul(v(5),dot),sc(v(2),F(-1,3)))
B=add(mul(v(2),dot),sc(v(5),F(-1,3)))
P=[one(),dot]
for k in range(1,4):P.append(sc(add(sc(mul(dot,P[-1]),2*k+1),sc(P[-2],-k)),F(1,k+1)))
def pair(a,b):return tuple(sorted((a,b)))
def Rkey(a,b,k):return (*sorted((a,b)),k)
def hkey(a,b,l):return (*pair(a,b),l)
def terms():
 # IDs: 0 old s,1 old p,2 s0,3 s2,4 p1,5 p2,6 d
 sp=[(0,1),(2,4),(2,5),(3,4),(3,5)]
 return [[(a,b,0,1,v(5)),(b,a,1,0,sc(v(2),-1))] for a,b in sp]+[[(4,6,1,2,A),(6,4,2,1,sc(B,-1))]]
def key_plan():
 K=terms();cells=[];Rkeys=set();Hkeys=set();Gkeys=set()
 for i,left in enumerate(K):
  for j in range(i,len(K)):
   gg=defaultdict(F);hh=defaultdict(F);rr=defaultdict(F)
   for a,b,l,m,F1 in left:
    for c,d,ll,mm,F2 in K[j]:
     pol=mul(F1,F2);g=mean(pol)
     if g:
      if not(l==ll and m==mm):raise ValueError('angular orthogonality')
      pr,ps=pair(a,c),pair(b,d);gg[tuple(sorted((pr,ps)))]+=g
      hh[(hkey(a,c,l),ps)]+=g;hh[(hkey(b,d,m),pr)]+=g
     for k in range(5):
      w=mean(mul(pol,P[k]))
      if w:rr[Rkey(pair(a,c),pair(b,d),k)]+=w
   gg={x:v for x,v in gg.items() if v};hh={x:v for x,v in hh.items() if v};rr={x:v for x,v in rr.items() if v}
   for x,y in gg:Gkeys.update((x,y))
   for x,y in hh:Hkeys.add(x);Gkeys.add(y)
   Rkeys.update(rr)
   cells.append((i,j,gg,hh,rr))
 return cells,sorted(Gkeys),sorted(Hkeys),sorted(Rkeys)
def check():
 assert mean(mul(A,A))==F(2,27) and mean(mul(A,B))==0 and mean(mul(v(5),v(5)))==F(1,3)
 assert mean(mul(v(5),A))==0 and mean(mul(v(5),B))==0
 assert mean(mul(mul(v(5),A),dot))==F(2,27) and mean(mul(mul(v(5),B),P[2]))==F(2,45)
 assert mean(mul(mul(A,A),P[2]))==F(2,135) and mean(mul(mul(A,B),P[1]))==F(2,405) and mean(mul(mul(A,B),P[3]))==F(2,105)
