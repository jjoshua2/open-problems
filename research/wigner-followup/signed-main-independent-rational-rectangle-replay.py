# Independent generic proof rectangle check, no catalogue inputs.
from fractions import Fraction as Q
S=10**6
def rootint(q,d):
    n=q.numerator*S**d;den=q.denominator
    l=0; h=1
    while h**d*den<=n:h*=2
    while h-l>1:
        m=(h+l)//2
        if m**d*den<=n:l=m
        else:h=m
    assert l**d*den<=n<(l+1)**d*den
    return Q(l,S),Q(l+1,S)
def a23(x):return rootint(1/(x*x),3)
def a32(x):return rootint(1/(x*x*x),2)
T0=Q(4429,500)
assert 64*Q(157,50)**3*Q(35997,100000)**4>Q(12,5)**4
assert Q(729,8)/Q(12,5)**2<16
assert T0*T0*Q(6,25)**3>1 and 17**2*Q(3,20)**3<1 and Q(23,20)**2<Q(4,3)
assert Q(9,91)<Q(1,10)
assert Q(39,5)**2>Q(80,23)**3
assert 4*Q(59,3)*Q(3,8)**6<Q(1,4)
assert Q(22,7)*Q(17,50)<Q(11,10)
assert Q(11,4)*Q(10,9)<4
assert Q(2187,32)*Q(7,4)*Q(14,5)/(Q(64,27)*Q(11,10))>128
def bound_int(k):
    x=8*k;assert 0<x<64
    # Independent repeated integration-by-parts polynomial generation
    s=Q(0);v=1
    for j in range(5):
        s+=v*Q(8**(4-j))/k**(j+1)
        v*=4-j
    return s*(1-x/Q(64))**64
count=excluded=0;worst=None;at=None;failed=0
for h in range(78,160):
    Hlo=Q(h,10);Hhi=Hlo+Q(1,10)
    kbase=a23(Hlo)[1]*Q(20,23)
    gy=a23(Hhi+1)[0]
    for j in range(50):
        count+=1
        llo=Q(j,500);lhi=llo+Q(1,500)
        g=a32(gy+Q(23,20)*llo)[1]-T0*a32(1+lhi)[0]
        if g<=0:excluded+=1;continue
        k=kbase+Q(5,4)*lhi
        x=Q(512,6561)*bound_int(k)/(g*g) # (2/81)^2*128
        if x<=Q(10000,49):failed+=1
        if worst is None or x<worst:worst=x;at=(h,j,g,k)
assert (count,excluded,count-excluded,failed)==(4100,1860,2240,0)
assert worst>512 and worst<Q(513) and at[:2]==(159,1)
print(count,excluded,count-excluded,failed,at,worst.numerator//worst.denominator, 'strict>512:',worst>512)
