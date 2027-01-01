"""Additional independent audit of PEAK.md. All computations rational."""
from fractions import Fraction as Q
def jacobi(g,d):
    # Leading minors on 0..63 and a final surrogate node for the whole tail.
    # Recurrence det(n)=a_n det(n-1)-b_(n-1)^2 det(n-2).
    y=g*g/4
    for h in [-1,1]:
        u,v=0,1
        for i in range(65):
            a=(Q(i,2)+y+h*(-1)**i if i<64 else 15-y)+d
            u,v=v,a*v-y*i*u/2
            assert v>0
# Completed two-site energy monotonicity, independent regular mesh.
# Truncate from above by the localized product trial beyond 4.
for i in range(2800,4001):
    g=Q(i,1000)
    q=(g+Q(1,1000))**2
    saving=1/(2*q)-Q(13,100)/q**3 if i<4000 else 0
    jacobi(g,Q('.07503')+saving)
print('1201 dimer endpoints incl. tail verified')
q3=Q('3.058')**2
jacobi(Q('3.058'),Q('.113682268'))
# Ordinary unshifted energy floors.
def line(a,b,A,B,q):
    return ((b-q)*A+(q-a)*B)/(b-a)
q0,q1,q2=Q('.25'),Q('2.25'),Q(4)
a,b,c,d=map(Q,['-.7484438635','-1.466','-2.1840572','-.113682268'])
assert Q(1,16)<Q('.07503')
for t in (q0,Q('.69')**2):
    assert -Q('.636619')-t/4-line(q0,q1,a,b,t)<Q('.07503')
# Piecewise fixed field. Average sqrt via even cosine moments up to order 8.
# Bound the remainder in absolute value by the geometric tail at order 9.
def cap(p,t):
    rise=Q(1);mean=Q(1)
    for i in range(1,5):
        # rise = binom(1/2,2i) * binom(2i,i) / p^(4i)
        rise *= (Q(5,2)-2*i)*(Q(3,2)-2*i)/(i*i*p**4)
        mean+=rise
    r=2/p**2
    sep=-t/4+(p*p-2)/(4*t)-p*(mean-r**9/(1-r))/2
    floor=line(q1,q2,b,c,t) if t<=4 else line(q2,q3,c,d-q3/2,t)
    return sep-floor
worst=(0,0)
for i in range(1881,3920):
    p=Q(2*i+1,1000)
    for q in (Q(i,500),Q(i+1,500)):
        worst=max(worst,(cap(p,q),q))
print('max upper on q in [3.762,7.84]',float(worst[0]),'at q',worst[1])
assert worst[0]<Q('.07503')<Q('.075033661091')
print('PASS')
