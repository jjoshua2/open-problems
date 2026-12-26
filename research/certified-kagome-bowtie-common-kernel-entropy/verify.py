from fractions import Fraction as F
from itertools import product
import json
# exp(-x) enclosure via x/2**k <= 1, alternating series then repeated squaring
def expneg(x):
 assert x>=0
 k=0
 while x>1:x/=2;k+=1
 t=F(1);a=t
 for j in range(1,42):
  t*= -x/j;a+=t
 b=a+t*(-x)/42
 lo,hi=a,b
 D=10**20
 lo=F(lo.numerator*D//lo.denominator,D);hi=F(-(-hi.numerator*D//hi.denominator),D)
 for _ in range(k):
  lo=F(lo.numerator**2*D//lo.denominator**2,D);hi=F(-(-hi.numerator**2*D//hi.denominator**2),D)
 return lo,hi
def logup(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def au(x):
  z=(x-1)/(x+1);s=sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
  return s+2*z**81/(81*(1-z*z))
 return au(x)+k*au(F(2))
def up(x):
 return F(-(-x.numerator*10**12//x.denominator),10**12)
def dn(x):return -up(-x)
def levels(g):return [-F(3,8)-3*g/4,F(1,8)-3*g/4,-F(5,8)+3*g/4,F(3,8)+3*g/4]
def lowerf(g,T,a,index):
 e=levels(g);e[index]+=a
 m=min(e);z=sum(k*expneg(4*(x-m)/T)[1]for k,x in zip([2,6,3,5],e));return m-T/4*logup(z)

from itertools import product
levels=[]
for a,b in product(range(2),repeat=2):
 for j in range(abs(a-b),a+b+1):
  for z in set([2*j+1,abs(2*j-1)]):
   f=F(z,2);E=F(a*(a+1)+b*(b+1)-3,2)+F(1,2)*(f*(f+1)-j*(j+1)-F(3,4))
   levels.append((a,b,j,z,E,z+1))
assert sum(x[-1]for x in levels)==32
def part(T,a,kind):
 P=[int(E==-F(3,2)) if kind=='common' else int(z==5) for A,B,j,z,E,d in levels]
 el=[E+a*p for p,(_,_,_,_,E,d) in zip(P,levels)]
 m=min(el)
 Z=sum(l[-1]*expneg(5*(e-m)/(3*T))[1] for e,l in zip(el,levels))
 return m/3-T/5*logup(Z)
U=F('-.4339677')

# Literal independent spin swap H4 and total-spin Casimir (4J²).
from itertools import combinations
def Id(n):return [[int(i==j)for j in range(n)]for i in range(n)]
def add(a,b):return [[x+y for x,y in zip(r,s)]for r,s in zip(a,b)]
def mul(a,b):return [[sum(x*y for x,y in zip(r,s))for s in zip(*b)]for r in a]
def sc(c,a):return [[c*x for x in r]for r in a]
def tr(a):return sum(a[i][i]for i in range(len(a)))
I=Id(32);Z0=sc(0,I)
def ss4(i,j):
 a=sc(-1,I)
 for s in range(32):
  t=s
  if ((s>>i)^(s>>j))&1:t^=(1<<i)|(1<<j)
  a[t][s]+=2
 return a
tri=[]
for S in ((0,1,2),(0,3,4)):
 H=Z0
 for i,j in combinations(S,2):H=add(H,ss4(i,j))
 tri.append(H)
H=add(*tri)
def proj(X,e,spec):
 P=I
 for f in spec:
  if f!=e:P=sc(F(1,e-f),mul(P,add(X,sc(-f,I))))
 return P
spec=[-6,-4,-2,0,2,4,6]
P=[proj(H,e,spec)for e in spec]
assert [tr(p)for p in P]==[6,4,2,8,2,4,6]
S=Z0
for idx,p in enumerate(P):
 S=add(S,p);assert p==[list(r)for r in zip(*p)] and mul(p,p)==p and mul(H,p)==sc(spec[idx],p)
 for q in P[:idx]:assert mul(p,q)==Z0
assert S==I
# Triangle shifted energies 4H_t+3I>=0, rank? eigenvalues 0,6.
for h in tri:
 X=add(h,sc(3,I));assert mul(X,X)==sc(6,X) and tr(X)==96
 assert mul(X,P[0])==Z0
# P0=intersection of kernels: if both X annihilate then H4=-6, P0 acts identity by spectral theorem.
C=sc(15,I)
for i,j in combinations(range(5),2):C=add(C,sc(2,ss4(i,j)))
Q=[proj(C,e,[3,15,35])for e in [3,15,35]]
assert [tr(q)for q in Q]==[10,16,6]
for i,q in enumerate(Q):
 assert mul(q,q)==q and mul(C,q)==sc([3,15,35][i],q)
assert Q[2]==P[-1]
# Actual honeycomb line graph literal periodic incidence per site/bond.
from collections import Counter
D=((0,0),(-1,0),(0,-1))
for L in (3,4,6,8):
 sites=list(product(range(L),range(L),range(3)))
 def A(x,y):return [(x,y,s)for s in range(3)]
 def B(x,y):return [((x-dx)%L,(y-dy)%L,s)for s,(dx,dy)in enumerate(D)]
 T={tuple(sorted(t))for x,y in product(range(L),repeat=2)for t in [A(x,y),B(x,y)]}
 assert len(T)==2*L*L
 b=Counter(tuple(sorted(pair))for t in T for pair in combinations(t,2))
 assert len(b)==6*L*L and set(b.values())=={1}
 cov=Counter();ec=Counter()
 for x,y,s in sites:
  dx,dy=D[s];a=A(x,y);bb=B((x+dx)%L,(y+dy)%L)
  assert set(a)&set(bb)=={(x,y,s)}
  cov.update(set(a)|set(bb))
  ec.update(tuple(sorted(pair))for t in (a,bb)for pair in combinations(t,2))
 assert set(cov.values())=={5} and set(ec.values())=={3} and set(ec)==set(b)
# Ground sector endpoints and selected thermal coefficients.
assert 2*(-1-3*U)==F('.6038062') and U+F(1,2)==F('.0660323')
ROWS=[["1/100","common","144043794721/250000000000","1/2"],["1/100","quintet","14030722907/200000000000","149/50"],["1/50","common","68568019721/125000000000","1/2"],["1/50","quintet","7425747153/100000000000","297/100"],["3/100","common","521124171981/1000000000000","51/100"],["3/100","quintet","78446137419/1000000000000","74/25"],["1/25","common","61796702273/125000000000","51/100"],["1/25","quintet","82650503707/1000000000000","147/50"],["1/20","common","93531827773/200000000000","13/25"],["1/20","quintet","86903171999/1000000000000","293/100"],["3/50","common","17664888187/40000000000","13/25"],["3/50","quintet","5700005429/62500000000","73/25"],["2/25","common","195618665847/500000000000","27/50"],["2/25","quintet","99904842273/1000000000000","289/100"],["1/10","common","34349127403/100000000000","14/25"],["1/10","quintet","10875213079/100000000000","287/100"],["3/20","common","118943152353/500000000000","16/25"],["3/20","quintet","131530901709/1000000000000","283/100"],["1/5","common","76113068167/500000000000","3/4"],["1/5","quintet","155327237219/1000000000000","14/5"],["1/4","common","42439455131/500000000000","91/100"],["1/4","quintet","22523674229/125000000000","139/50"],["3/10","common","33602059321/1000000000000","117/100"],["3/10","quintet","206072235387/1000000000000","69/25"],["2/5","common","0","None"],["2/5","quintet","16274745179/62500000000","277/100"],["1/2","common","0","None"],["1/2","quintet","317060713611/1000000000000","281/100"],["7/10","common","0","None"],["7/10","quintet","215989089763/500000000000","299/100"],["1","common","0","None"],["1","quintet","295930458821/500000000000","173/50"]]
for ts,kind,vs,a in ROWS:
 T,v=F(ts),F(vs);sgn=1 if kind=='common'else -1
 if a=='None':
  assert v==0 and kind=='common'
  # Four unpenalized E=-1 states remain, for ALL a>0.
  z=F(1,3);l2=sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
  assert -F(1,3)-2*T*l2/5<U
  continue
 a=F(a);bnd=3*(part(T,a*sgn,kind)-U)/a
 assert v==(dn(bnd)if sgn==1 else up(-bnd))
print('literal 32-state projectors, common kernel, total5/2 and 4 tori exact PASS; all32 selected rows replay')
def logbounds(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 def af(x):
  z=(x-1)/(x+1);s=sum(2*z**(2*j+1)/(2*j+1)for j in range(40));return s,s+2*z**81/(81*(1-z*z))
 a,b=af(x);c,d=af(F(2));return a+k*c,b+k*d
def lin(c,terms):
 ls=[logbounds(F(x))for x,z in terms];lo=sum(z*p[0 if z>0 else 1] for p,(x,z) in zip(ls,terms))+c;hi=sum(z*p[1 if z>0 else 0] for p,(x,z)in zip(ls,terms))+c;return lo,hi
# T_A=ln10 − .5 ln13 +.25 ln(13/5), P_A=ln(7/2)−1/3ln(13/4)
A=lin(0,[(10,F(2,3)),(13,-F(1,3)),(F(13,5),F(1,6)),(F(7,2),F(1,3)),(F(13,4),-F(1,9))])
# T_b=ln13 - .5 ln(13/5), P_b=2/3 ln(13/4)
b=lin(0,[(13,F(2,3)),(F(13,5),-F(1,3)),(F(13,4),F(2,9))])
print('markov',float(A[1]),float(b[0]))

gains=Counter();rescues=0;outs=[]
for ts,kind,vs,a in ROWS:
 T,v=F(ts),F(vs)
 # Fixed exact previously audited hex-star affine entropy and Markov reference comparisons.
 prior=[(F('1.314533591589'),F('2.0475')),(F('1.237910561529'),F('1.8675')),(F('1.144197837812'),F('1.6425')), (A[1],b[0]),(logbounds(F(2))[1],F(0))]
 e=min([F(0)]+[(U+T*X)/(1-T*Y)for X,Y in prior if 1-T*Y>0])
 old=max(F(0),(-1-3*e)*2) if kind=='common' else min(F(1),e+F(1,2))
 gain=v>old if kind=='common'else v<old;gains[kind]+=gain
 rescues+=kind=='common'and v>0 and old==0
 old=dn(old)if kind=='common'else up(old)
 outs.append([ts,kind,vs,str(old),gain])
assert gains=={'common':7,'quintet':15} and rescues==3
print('exact fixed prior comparisons: gains',gains,'rescues',rescues,'nonwins',32-sum(gains.values()))
print('COMPARE',json.dumps(outs))
