# Independent direct global wedge tile and occupation-mode witness check
from fractions import Fraction as F
from itertools import product
from math import comb,isqrt
def hop(s,i,j):
 if ((s>>i)&1)==((s>>j)&1):return None
 # symmetric move for occupied i, empty j only
 if not(s>>i&1):return None
 l,h=sorted((i,j));sg=(-1)**((s&((1<<h)-(1<<(l+1)))).bit_count())
 return (s^(1<<i)^(1<<j),sg)
L=4;n=L*L;tileL=2;V=4;r=F(410,10000)
a=(1-4*r*r)/(1+4*r*r);b=2*r/(1+4*r*r)
edges=[(x*L+y,((x+1)%L)*L+y)for x in range(L)for y in range(L)]+[(x*L+y,x*L+(y+1)%L)for x in range(L)for y in range(L)]
blocks=[[((2*x+i)*L+2*y+j)for i in range(2)for j in range(2)]for x,y in product(range(2),repeat=2)]
# each local wedge uses ascending physical site order; global reorder has exact inversion sign.
states=[]
for sites in blocks:
 occ=sum(1<<i for i,s in enumerate(sites)if ((s//L+s%L)&1)==0)
 ed=[(i,j)for i,j in [(0,1),(0,2),(1,3),(2,3)]]
 v={occ:a}
 for i,j in ed:
  t,sg=hop(occ,i,j) or hop(occ,j,i);v[t]=sg*b
 states.append([(tuple(sites[i]for i in range(4)if m>>i&1),c)for m,c in v.items()])
w={}
for P in product(*states):
 xs=sum([p[0]for p in P],());sign=(-1)**sum(x>y for k,x in enumerate(xs)for y in xs[k+1:]);m=sum(1<<i for i in xs);q=F(sign)
 for p in P:q*=p[1]
 w[m]=q
assert sum(q*q for q in w.values())==1 and len(w)==625 and all(m.bit_count()==8 for m in w)
K=I=G=F(0)
for i,j in edges:
 d=[F(0)]*4;g=F(0)
 for s,c in w.items():
  d[2*((s>>i)&1)+((s>>j)&1)]+=c*c
  h=hop(s,i,j)
  if h:g+=c*h[1]*w.get(h[0],0)
 assert sum(d)==1
 assert d[1]*d[2]>=g*g
 # lower root: sqrt((d0-d3)^2+4g²)>=2|g|, PSD check analytically.
 # No absolute approximation; compare determinant of post-PT block for selected negative eigenvalue.
 B=g-(d[0]+d[3])/2
 if B>0:assert g*g>d[0]*d[3]
 G+=B;K-=2*g;I+=d[3]
assert G==-K/2-I
assert (K+V*I)/n==-F(328288772882753119000,4012376918464166229121)
print("global wedge",len(w),"E/site",(K+V*I)/n,"mode witness",G/(2*n))
# independent exact enumeration of kinetic floor shell via integer field components
cos8=[(1,0),(0,1),(0,0),(0,-1),(-1,0),(0,-1),(0,0),(0,1)]
shell=[]
for a,b in product(cos8,repeat=2):shell.append((-2*(a[0]+b[0]),-(a[1]+b[1])))
q=10**25;lo=F(isqrt(2*q*q),q);hi=lo+1/F(q)
assert lo*lo<=2<hi*hi
neg=[];zero=0
for a,b in shell:
 if a==b==0:zero+=1;continue
 x=a+b*(lo if b>=0 else hi);y=a+b*(hi if b>=0 else lo)
 assert x>0 or y<0
 if y<0:neg.append((a,b))
assert len(neg)==25 and zero==14
A=sum(a for a,b in neg);B=sum(b for a,b in neg);k0=(A+B*(lo if B>=0 else hi))/64
assert k0>-F(791053391,10**9)
print("free shell",len(neg),zero,A,B,"floor",float(k0))
# exact entropy and thresholds independent upper by simple partial exponential
def enexp(x,n):return sum(x**k/F(__import__('math').factorial(k))for k in range(n+1))
assert enexp(F(694,1000),8)>2 and enexp(64*F(658,1000),150)>comb(64,32)
for V,U,t in [(1,-F(285097013,625000000),F(9,100)),(2,-F(2891613809,10**10),F(2,5)),(4,-F(1597047107,10**10),F(6,25))]:
 e=U+t*F(658,1000);B=(k0-2*e)/4 if V==1 else -e/4
 assert B>0
 print("actual",V,"T",t,"B",float(B))
