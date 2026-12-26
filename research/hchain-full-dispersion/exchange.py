"""Exchange bound for the uncut hydrogenic trial, including norm correction."""
from fractions import Fraction as F
from math import factorial as fact, comb
from functools import cache
from itertools import permutations
from transfer import moment,A,B,exp_interval

def weights(R):
    # zeta(3)<=5/4, zeta(4)<=10/9
    a=F(5,2)*A/R**3+F(20,9)*B/R**4
    b=F(5,9)*B/R**4
    return [F(1),F(),a,a/2,a/16+b]

@cache
def overlaps(R,d):
    p=weights(R)
    assert all(0<=c<=F(1,fact(j)) for j,c in enumerate(p))
    if not d:
        mass=sum(a*b*moment(i+j) for i,a in enumerate(p) for j,b in enumerate(p))
        return mass,F(1,2)+2*mass
    assert d>=20 and d%(2*R)==0
    # Integral of exp(-t)*t^s over [d,infinity), divided by exp(-d).
    tail=[1]
    for s in range(1,11):
        tail.append(d**s+s*tail[-1])
    total=F(0)
    for i,ci in enumerate(p):
        for j,cj in enumerate(p):
            for a in range(i+2):
                for b in range(j+2):
                    if (a+b)%2==0:
                        total+=ci*cj*comb(i+1,a)*comb(j+1,b)*(-1)**b*2*d**(a+b)*tail[i+j+2-a-b]/((a+b+1)*2**(i+j+2))
    e=exp_interval(2*R)[1]**(d//(2*R))
    density=e*sum(c*d**j for j,c in enumerate(p))**2
    mass=e*total
    return mass, density/2+2*mass

def exchange(R,N):
    mats=[overlaps(R,d*R) for d in range(0,N,2)]
    C=max(p/m for m,p in mats)
    # sum of off-diagonal permutations for one spin
    assert N*(N-1)//2 * (2*A/R**3+B/R**4) <= 1
    p=F()
    for perm in permutations(range(N//2)):
        w=F(1)
        for i,j in enumerate(perm):
            w*=mats[abs(i-j)][0]
        p+=w
    mass=p**2-mats[0][0]**N
    cost=mass*(3+comb(N,2)*(3*C+F(1,R)))
    return mass,cost,C
