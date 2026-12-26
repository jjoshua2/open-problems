from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
import json,sys
S=16
def diag(x):return [[x(i) if i==j else F(0) for j in range(S)]for i in range(S)]
def mat(fn):return [[fn(i,j)for j in range(S)]for i in range(S)]
I=diag(lambda x:F(1));Z=diag(lambda x:F(0))
def add(A,B):return [[x+y for x,y in zip(a,b)]for a,b in zip(A,B)]
def sc(x,A):return [[x*y for y in row]for row in A]
def mm(A,B):return [[sum(x*y for x,y in zip(a,b))for b in zip(*B)]for a in A]
def tr(A):return sum(A[i][i]for i in range(S))
def jp(sites):
 R=mat(lambda i,j:F(sum(i==(j|1<<k) and not(j>>k&1) for k in sites)))
 L=list(map(list,zip(*R)));Sz=diag(lambda i:F(sum(2*(i>>k&1)-1 for k in sites),2))
 return add(mm(Sz,Sz),sc(F(1,2),add(mm(R,L),mm(L,R))))
def project(A,ev,allv):
 P=I
 for x in allv:
  if x!=ev:P=mm(P,sc(F(1,ev-x),add(A,sc(-x,I))))
 return P
N=jp((1,2,3));C=jp(range(4));ns=[F(3,4),F(15,4)];cs=[F(0),F(2),F(6)]
P=[mm(project(N,j,ns),project(C,t,cs)) for j,t in [(ns[0],cs[0]),(ns[0],cs[1]),(ns[1],cs[1]),(ns[1],cs[2])]]
assert [tr(p)for p in P]==[2,6,3,5]
R=Z
for i,p in enumerate(P):
 assert p==list(map(list,zip(*p)))
 for j,q in enumerate(P):assert mm(p,q)==(p if i==j else Z)
 R=add(R,p)
assert R==I
def lv(g):return [-F(3,8)-3*g/4,F(1,8)-3*g/4,-F(5,8)+3*g/4,F(3,8)+3*g/4]
for g in [F(1,4),F(3,10)]:
 H=add(sc(F(1,4),add(add(C,sc(-1,N)),sc(-F(3,4),I))),sc(g/2,add(N,sc(-F(9,4),I))))
 for e,p in zip(lv(g),P):assert mm(H,p)==sc(e,p)
 # independent direct two-spin ladder using Jpair^2-3/2
 H2=Z
 for i,j in combinations(range(4),2):
  H2=add(H2,sc(F(1,4) if i==0 else g/2,add(jp((i,j)),sc(-F(3,2),I))))
 assert H==H2
for L in [3,4,5,8]:
 # literal A→B edge census; construct neighbor inverse via sets
 G={i:set() for i in product(range(L),range(L),(0,1))}
 for x,y in product(range(L),repeat=2):
  A=(x,y,0)
  for B in [(x,y,1),((x-1)%L,y,1),(x,(y-1)%L,1)]:G[A].add(B);G[B].add(A)
 c=Counter();nn=Counter();nnn=Counter()
 for v,ns in G.items():
  c.update([v,*ns]);nn.update(frozenset((v,n))for n in ns);nnn.update(frozenset(e) for e in combinations(ns,2))
 assert set(c.values())=={4} and set(nn.values())=={2} and set(nnn.values())=={1}
 assert len(nn)==3*L*L and len(nnn)==6*L*L and not nn.keys()&nnn.keys()
print('separate ladder Casimir matrices and literal inverse incidence all PASS')
G=10**32
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def expup(x):
 assert x>=0
 k=0
 while x>F(1,2):x/=2;k+=1
 t=s=F(1)
 for j in range(1,51):t*=x/j;s+=t
 l,u=fl(G/s/(1+t*x/51/(1-x/52)/s)),ce(G/s)
 for _ in range(k):l,u=l*l//G,-(-u*u//G)
 return F(u,G)
def logpair(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def a(x):
  z=(x-1)/(x+1);s=2*sum(z**(2*j+1)/(2*j+1) for j in range(80));return s,s+2*z**161/(161*(1-z*z))
 l,u=a(x);l2,u2=a(F(2));return l+k*l2,u+k*u2
U={F(1,4):F('-.426719952'),F(3,10):F('-.417390351')}
p0=(F(-2,5)-U[F(3,10)])/F(1,5)
assert p0==F(".086951755")
for g,u in U.items():
 e=lv(g);p2=(u-min(e))/(e[3]-min(e))
 print('ground',g,p2)
rows=json.load(sys.stdin)
wins=0;nonwins=0
for gs,ts,k,vs,a in rows:
 g,T,v=F(gs),F(ts),F(vs);u=U[g];es=lv(g);mu=T*logpair(F(2))[0]
 baseline=max(0,(-F(2,5)-u-mu)/F(1,5)) if k=='singlet' and g==F(3,10) else 0 if k=='singlet' else min(1,(u+mu-min(es))/(es[3]-min(es)))
 wins+=int(v>baseline if k=='singlet' else v<baseline)
 if a=='None':
  assert v==0 and k=='singlet'
  # any positive tilt's free lower ≤ restricted complement F. 3× degeneracy of min for j3/2,F1.
  m=es[2]
  # ln3 = ln(3/2)+ln2 exact lower via logpair.
  assert m-T/4*logpair(F(3))[0]<u
  nonwins+=1;continue
 a=F(a);es[0 if k=='singlet' else 3]+=a if k=='singlet' else -a
 m=min(es);z=sum(d*expup(4*(e-m)/T)for d,e in zip([2,6,3,5],es))
 FLo=m-T*logpair(z)[1]/4
 b=(FLo-u)/a
 if k=='singlet':assert F(fl(b*10**12),10**12)>=v
 else:assert F(ce(-b*10**12),10**12)<=v
assert wins==27 and nonwins==13
print('40 exact alternative entropy rows,27 strict and13 all-tilt obstructions PASS')
