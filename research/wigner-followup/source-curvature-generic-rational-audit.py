from fractions import Fraction as F
from math import prod, factorial
R=[0,1,3,4,7,9,12,13,16,19,21,25,27,28,31]
# source trigonometric product only; no catalogue input
p=F(314,100)
def lo(d):
 x=p*d/36
 return x-x**3/6+x**5/120-x**7/5040
Q=4*(p/36)**2*prod(4*lo(min(abs(1-x),36-abs(1-x)))**2 for x in R if x!=1)
assert Q>F(8,25)
def up(d):
 x=F(22,7)*d/36
 return min(F(1),x-x**3/6+x**5/120)
P2=F(0)
for i in range(36*8):
 mid=F(2*i+1,16)
 d=[min(F(18),min(abs(mid-r),36-abs(mid-r))+F(1,16)) for r in R]
 v=[4*up(x)**2 for x in d]
 p1=[min(F(22,63),8*F(22,7)/36*up(x)) for x in d]
 p2=8*F(22,7)**2/36**2
 P2=max(P2,sum(p2*prod(v[k] for k in range(15) if k!=j) for j in range(15))+sum(p1[j]*p1[l]*prod(v[k] for k in range(15) if k not in (j,l)) for j in range(15) for l in range(15) if j!=l))
assert P2<2500
for j,(a,b,c,M) in enumerate([(1510,26500,13530,9300),(46,1160,151,300),(14,800,31,100),(F(465,100000),800,F(122,100000),16)]):
 assert 2*F(301,100)*a+F(6,10**9)*b+2*F(3,500)*c+F(3,500)*2500<M
# normalization and two derivative envelopes
for M,D,B0,B1,B2,C1,C2 in [(9300,F(1),14534,29064,29063,50000,120000),(300,F(5,2),2933,2345,938,5600,9700)]:
 assert F(391,1000)+D+F(M)*D*D/(2*F(8,25))<B0
 assert 1+F(M)*D/F(8,25)<B1 and F(M)/F(8,25)<B2
 assert B1+F(11,10)*B0<C1 and B2+F(22,10)*B1+F(121,100)*B0<C2
assert F(15,4)**5<28**2 and F(9,4)**3<4**2
assert F(11,4)**11<4**10 and F(8,3)**18>25**5
# independent fixed prior generic radius-roster veto
R0=F(31,50);lam=F(1,100);s0=R0*R0*F(20,23);k=s0+2*lam
x=8-F(107,100)-8*s0
assert sum(x**i/F(factorial(i)) for i in range(13))>4*(1+F(7,3)*7)
assert F(1271,1000)**2*R0>1 and F(24,25)**2*F(13,12)<1
C=F(5,6)**2*F(21,20)*F(7,4)*F(3,4)/(4*F(311,1000)**2)*F(14,5)*(1-k/8)**64*(8/k+1/k**2)
ratio2=(F(32,3)*14/27)**2*C
assert C>F(11657,1000) and ratio2>F(10000,49)
# generic explicit coarse upper at R=.62, lambda=.01; source geometry a²<7/6
upper=2*(F(72)/(2*lam+R0**2*F(6,7)/4)**2+40*(56*120000+16*50000))
assert upper<7*10**8
print('source Q lower >',F(8,25),'P2 upper <2500')
print('source J curvature caps 9300/300/100/16; both normalized jet caps PASS')
print('fixed generic C lower floor',float(C),'squared ratio floor',ratio2.numerator//ratio2.denominator,'>10000/49')
print('explicit but coarse C upper <',7*10**8)
