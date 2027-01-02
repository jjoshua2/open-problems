from fractions import Fraction as Q
from math import prod,factorial
res=(0,1,3,4,7,9,12,13,16,19,21,25,27,28,31)
def circ(x,r):return min(abs(x-r),36-abs(x-r))
def sinlo(x):return sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(4))
def sinhi(x):return min(1,sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(3)))
L=Q(157,50)/36;U=Q(22,7)/36
q=4*L**2*prod(4*sinlo(L*circ(1,r))**2 for r in res if r!=1)
assert q>Q(8,25)
mx=0
for k in range(288):
    mid=Q(2*k+1,16);v=[sinhi(U*min(18,circ(mid,r)+Q(1,16))) for r in res]
    f=[4*a*a for a in v];d=[min(4*U,8*U*a)for a in v]
    P=prod(f)
    # independent product-rule algebra, every upper f positive on these cells
    upper=P*(sum(8*U*U/a for a in f)+sum(d[i]*d[j]/(f[i]*f[j]) for i in range(15)for j in range(i+1,15))*2)
    mx=max(mx,upper)
assert mx<2500
for f,t,c,m in [(1510,26500,13530,9300),(46,1160,151,300),(14,800,31,100),(Q(465,100000),800,Q(122,100000),16)]:
    assert Q(602,100)*f+Q(6,10**9)*t+Q(6,500)*c+Q(3,500)*2500<m
for M,d,a,b,c,c1,c2 in [(9300,Q(1),14534,29064,29063,50000,120000),(300,Q(5,2),2933,2345,938,5600,9700)]:
    assert Q(391,1000)+d+M*d*d/(2*Q(8,25))<a and 1+M*d/Q(8,25)<b and M/Q(8,25)<c
    assert b+Q(11,10)*a<c1 and c+Q(22,10)*b+Q(121,100)*a<c2
assert Q(15,4)**5<28**2 and Q(9,4)**3<4**2 and Q(11,4)**11<4**10 and Q(8,3)**18>25**5
R=Q(31,50);s=R*R*Q(20,23);k=s+Q(1,50);x=8-Q(107,100)-8*s
assert sum(x**i/factorial(i)for i in range(13))>4*(1+Q(49,3))
assert Q(1271,1000)**2*R>1 and Q(24,25)**2*Q(13,12)<1
C=Q(25,36)*Q(21,20)*Q(7,4)*Q(3,4)*Q(14,5)*(1-k/8)**64*(8/k+1/k**2)/(4*Q(311,1000)**2)
rr=(Q(32,3)*14/27)**2*C
assert C>Q(11657,1000) and rr>Q(10000,49)
upper=2*(72/(Q(1,50)+R*R*Q(6,7)/4)**2+40*(56*120000+16*50000))
assert upper<700000000
print('Q lower floor micro',q.numerator*10**6//q.denominator,'Psecond upper ceil',-(-mx.numerator//mx.denominator),'C lower floor micro',C.numerator*10**6//C.denominator,'ratio squared floor',rr.numerator//rr.denominator,'coarse upper ceil',-(-upper.numerator//upper.denominator))
