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

# Alternative integer local projector check via full Pauli swap, 4 spins.
# 4 S_i.S_j = 2 Swap_ij-I. C=4 Hstar at rational g;
# QN=4 J_N^2=9I+2 sum(4S_i.S_j), QT=4 Jtot²=12I+2 sum.
def Id(n):return [[int(i==j)for j in range(n)]for i in range(n)]
def add(a,b):return [[x+y for x,y in zip(r,s)]for r,s in zip(a,b)]
def mul(a,b):return [[sum(x*y for x,y in zip(r,s))for s in zip(*b)]for r in a]
def sc(c,a):return [[c*x for x in r]for r in a]
def tr(a):return sum(a[i][i]for i in range(len(a)))
I=Id(16)
def pair4(i,j):
 a=sc(-1,I)
 for s in range(16):
  t=s
  if ((s>>i)^(s>>j))&1:t^=(1<<i)|(1<<j)
  a[t][s]+=2
 return a
from itertools import combinations
R=sc(9,I)
for i,j in combinations((1,2,3),2):R=add(R,sc(2,pair4(i,j)))
C=sc(12,I)
for i,j in combinations(range(4),2):C=add(C,sc(2,pair4(i,j)))
q1=sc(F(1,12),add(sc(15,I),sc(-1,R)));q3=add(I,sc(-1,q1))
p0=sc(F(1,192),mul(add(C,sc(-8,I)),add(C,sc(-24,I))))
p1=sc(F(-1,128),mul(C,add(C,sc(-24,I))))
# polynomial projector for S=2: x(x-8)/(24*16)
p2=sc(F(1,384),mul(C,add(C,sc(-8,I))))
P=[mul(q1,p0),mul(q1,p1),mul(q3,p1),mul(q3,p2)]
assert [tr(p)for p in P]==[2,6,3,5]
S=sc(0,I)
for j,p in enumerate(P):
 S=add(S,p);assert p==[list(r)for r in zip(*p)]
 assert mul(p,p)==p
 for k in range(j):assert mul(p,P[k])==sc(0,I)
assert S==I
for g in (F(1,4),F(3,10)):
 H=sc(0,I)
 for j in (1,2,3):H=add(H,sc(F(1,8),pair4(0,j)))
 for i,j in combinations((1,2,3),2):H=add(H,sc(g/4,pair4(i,j)))
 for E,p in zip(levels(g),P):assert mul(H,p)==sc(E,p)
# Literal site, NN/NNN incidence of all stars per compatible no-wrap torus.
from collections import Counter
for L in (3,4,5,8):
 def N(r):
  x,y,a=r;d=1 if a else -1
  return [(x,y,1-a),((x+d)%L,y,1-a),(x,(y+d)%L,1-a)]
 S=list(product(range(L),range(L),range(2)));A=Counter();B=Counter();Covers=Counter()
 for r in S:
  n=N(r);assert len(set(n))==3
  Covers.update([r]+n)
  A.update(tuple(sorted((r,t)))for t in n)
  B.update(tuple(sorted((x,y)))for x,y in combinations(n,2))
 assert set(Covers.values())=={4} and set(A.values())=={2} and set(B.values())=={1}
 assert len(A)==3*len(S)//2 and len(B)==3*len(S) and not(set(A)&set(B))
# Frozen proposal parameters checked independently; no optimizing required.
ROWS=[["1/4","1/100","singlet","0","None"],["1/4","1/100","quintet","15428737467/125000000000","28/25"],["1/4","1/50","singlet","0","None"],["1/4","1/50","quintet","31493768607/250000000000","111/100"],["1/4","3/100","singlet","0","None"],["1/4","3/100","quintet","8046555407/62500000000","11/10"],["1/4","1/25","singlet","0","None"],["1/4","1/25","quintet","26286931847/200000000000","11/10"],["1/4","1/20","singlet","0","None"],["1/4","1/20","quintet","33535354161/250000000000","109/100"],["1/4","3/50","singlet","0","None"],["1/4","3/50","quintet","68491532749/500000000000","27/25"],["1/4","63/1000","singlet","0","None"],["1/4","63/1000","quintet","137794072573/1000000000000","27/25"],["1/4","8/125","singlet","0","None"],["1/4","8/125","quintet","4314726183/31250000000","27/25"],["1/4","1/10","singlet","0","None"],["1/4","1/10","quintet","148659360491/1000000000000","53/50"],["1/4","1/5","singlet","0","None"],["1/4","1/5","quintet","36895142747/200000000000","101/100"],["3/10","1/100","singlet","69587995611/1000000000000","21/100"],["3/10","1/100","quintet","155003736341/1000000000000","119/100"],["3/10","1/50","singlet","10919405571/200000000000","21/100"],["3/10","1/50","quintet","19698795001/125000000000","119/100"],["3/10","3/100","singlet","4005067271/100000000000","11/50"],["3/10","3/100","quintet","32035511293/200000000000","59/50"],["3/10","1/25","singlet","13212399417/500000000000","23/100"],["3/10","1/25","quintet","163003605347/1000000000000","117/100"],["3/10","1/20","singlet","7011982781/500000000000","1/4"],["3/10","1/20","quintet","82832928529/500000000000","117/100"],["3/10","3/50","singlet","385252071/125000000000","7/25"],["3/10","3/50","quintet","33691278501/200000000000","29/25"],["3/10","63/1000","singlet","128207081/500000000000","8/25"],["3/10","63/1000","quintet","33855504353/200000000000","29/25"],["3/10","8/125","singlet","0","None"],["3/10","8/125","quintet","84778695023/500000000000","29/25"],["3/10","1/10","singlet","0","None"],["3/10","1/10","quintet","89938028657/500000000000","57/50"],["3/10","1/5","singlet","0","None"],["3/10","1/5","quintet","211525233777/1000000000000","109/100"]]
U={F(1,4):F('-.426719952'),F(3,10):F('-.417390351')}
for gs,ts,kind,vs,a in ROWS:
 g,T,v=F(gs),F(ts),F(vs);sgn=1 if kind=='singlet'else -1;idx=0 if sgn==1 else 3
 if a=='None':assert v==0 and sgn==1;continue
 a=F(a);b=(lowerf(g,T,sgn*a,idx)-U[g])/a
 assert v==(dn(b) if sgn==1 else up(-b))
print('PASS 4 exact local matrix/projector ranks and spectra for both g; literal 4 tori; 40 exact rows, 27 strict/13 nonwins')

wins=0
for gs,ts,k,vs,a in ROWS:
 g,T,v=F(gs),F(ts),F(vs);e=levels(g);et=U[g]+T*F(7,10)
 # conservative comparator using ln2<.7; tighter true comparator below checked by ln(2) exact lower.
 z=F(1,3);l2=sum(2*z**(2*j+1)/(2*j+1)for j in range(40))
 etlo=U[g]+T*l2
 if k=='singlet':
  b=max(F(0),(-F(2,5)-etlo)/F(1,5)) if g==F(3,10) else F(0)
  wins+=v>b
 else:
  b=min(F(1),(etlo-min(e))/(e[3]-min(e)));wins+=v<b
print('strict vs even tighter plain log2 entropy cap',wins)
