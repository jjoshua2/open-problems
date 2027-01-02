from fractions import Fraction as Q
from math import isqrt,factorial
S=10**12
def down(x):return Q(x.numerator*S//x.denominator,S)
def up(x):return -down(-x)
def ex(x):
    assert 0<=x<=64
    z=-x/64
    l=sum((z**i/Q(factorial(i)) for i in range(8)),Q(0))
    u=l+z**8/Q(factorial(8))
    assert 0<l<=u<=1
    return down(l**64),up(u**64)
def gap(r):
    acc=Q(0)
    for i in range(32,512):
        x,y=Q(i,8),Q(i+1,8);z=x-Q(107,100)
        G=ex(Q(20,23)*r*r*y)[0]
        F=ex(z)[1]*(1+Q(7,3)*z)
        sq=Q(isqrt((x*S*S).numerator//(x*S*S).denominator),S)
        W=Q(5,6)*sq*ex(y/100)[0]
        acc+=down(max(0,G-F)*W/8)
    return acc
H=Q(14);d=Q(63,20);D=Q(3);b0=Q(1,10)
rr=[Q(i,100) for i in range(44,64,2)]
g={r:gap(r) for r in rr}
def b(r):
    u=r/d
    p=((1-u)**(-3)+(1+u)**(-3))/2
    return min(H,max(r**(-3)+19*p/d**3,117/d**3))
def chi(t):return 1-10*t**3+15*t**4-6*t**5
mx=(Q(0),None,None)
for i in range(1000):
    lo,hi=Q(i,1000),Q(i+1,1000)
    z=min(max(Q(1,2),lo),hi)
    radii=[r for r in rr if g[r]>b0+D*hi]
    r=max(radii) if radii else None
    val=120*chi(lo)**2*z*z*(1-z)**2*(b(r) if r else H)
    if val>mx[0]:mx=(val,i,r)
assert Q(173,1000)**3*H**2>1
assert (Q(173,1000)+Q(7,600))**3 *Q(63,5)**2<1
assert mx[0]<Q(23)
print([(str(r),str(g[r])) for r in rr])
print(mx[1],str(mx[2]),str(up(mx[0])),str(mx[0]),"reductions",Q(105)/up(mx[0])>Q(457,100),Q(105,2)/up(mx[0])>Q(228,100))
