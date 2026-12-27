"""Rigorous direct and exchange bounds for a hydrogen chain. No dependencies."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import factorial as fact

@cache
def exp_interval(a):
    """Bound e^(-a). Beyond degree 120 every ratio is <1/4."""
    assert 0 < a <= 30
    partial = sum(F(a**i, fact(i)) for i in range(121))
    return 1/(partial + F(a**120, fact(120))), 1/partial


S = 0
P = (1, 2, 3)
Q = (4, 5, 6)
A, B = F(41, 100), F(8, 5)
# Unnormalized local polynomials times the normalized 1s.
# terms are (x power, y power, z power, radial power, coefficient)
orbitals = [
    [(0,0,0,0,1)],
    [(1,0,0,0,1), (1,0,0,1,F(1,4))],
    [(0,1,0,0,1), (0,1,0,1,F(1,4))],
    [(0,0,1,0,1), (0,0,1,1,F(1,4))],
    [(1,0,1,0,1)],
    [(0,1,1,0,1)],
    [(0,0,2,0,1),(2,0,0,0,F(-1,2)),(0,2,0,0,F(-1,2))],
]
# Exact 1s moments, angular averages and shifted atomic energies.
def moment(k):
    return F(fact(k+2), 2**(k+1))

mp = (moment(2) + moment(3)/2 + moment(4)/16)/3
tp = (1 + 2*(moment(1)/4) + moment(2)/16
      + (2*(moment(1)/4 + moment(2)/16) + moment(2)/16)/3)/2
m = [F(1),mp,mp,mp,F(3,2),F(3,2),F(9,2)]
t = [F(0),tp,tp,tp,F(1),F(1),F(3)]

def add_index(a, i, n):
    return a[:i] + (a[i]+n,) + a[i+1:]


@cache
def transform(x, y, z, r):
    """Transform of x^i y^j z^k r^l exp(-2r)/pi in w=ik, K=(1+k^2/4)^-1."""
    init = [{2:1}, {2:F(-1,2),3:2}, {3:-3,4:6}][r]
    terms = {(0,0,0,n):F(c) for n,c in init.items()}
    for i, e in enumerate((x,y,z)):
        for _ in range(e):
            out = defaultdict(F)
            for a,c in terms.items():
                if a[i]:
                    out[add_index(a,i,-1)] += c*a[i]
                out[add_index(add_index(a,i,1),3,1)] += c*a[-1]/2
            terms = out
    return terms


@cache
def charge(i,j):
    rho = defaultdict(F)
    if i==j:
        rho[0,0,0,0] = m[i]
    for u in orbitals[i]:
        for v in orbitals[j]:
            for a,c in transform(*(a+b for a,b in zip(u[:4],v[:4]))).items():
                rho[a] -= c*u[4]*v[4]
    assert sum(c for (x,y,z,n),c in rho.items() if x==y==z==0) == 0
    return {a:c for a,c in rho.items() if c}


@cache
def pole(n):
    """Y_n = exp(-2r)/r times polynomial in s=2r. Y_1=exp(-2r)/r."""
    if n == 1:
        return {0:F(1)}
    p = defaultdict(F)
    j = n-1
    for a,c in pole(j).items():
        p[a] += c*(2*j-2-a)/(2*j)
        p[a+1] += c/(2*j)
    return p


@cache
def kernel(x,y,z,n):
    """Return rational Laurent polynomials for bare + exponential parts on axis."""
    factor = F(fact(2*x)*fact(2*y),2**(x+y)*fact(x)*fact(y))
    result = []
    for rate in (0,2):
        p = defaultdict(F)
        if rate:
            for a in range(1,n+1):
                for b,c in pole(a).items():
                    p[b-1] -= c*2**b
        else:
            p[-1] = F(1)
        for step in [2]*(x+y)+[1]*z:
            q = defaultdict(F)
            for j,c in p.items():
                q[j-step] += c*j
                if rate:
                    q[j+1-step] -= rate*c
            p = q
        result.append({j:c*factor for j,c in p.items() if c})
    return result


@cache
def interaction(i,j,k,l):
    """Direct neutral pairing <i,k|W|j,l>, left site first, d>0."""
    result = [defaultdict(F),defaultdict(F)]
    for a,c in charge(i,j).items():
        for b,e in charge(k,l).items():
            x,y,z,n = (u+v for u,v in zip(a,b))
            if x%2 or y%2:
                continue
            sign = (-1)**sum(a[:3])
            for target, poly in zip(result,kernel(x//2,y//2,z,n)):
                for power, coef in poly.items():
                    target[power] += sign*c*e*coef
    return tuple({j:c for j,c in poly.items() if c} for poly in result)


@cache
def W(i,j,k,l,d):
    """Return rational (bare, coefficient of exp(-2d))."""
    return tuple(sum((c*F(d)**p for p,c in poly.items()), F(0))
                 for poly in interaction(i,j,k,l))


def direct(R,N,quad=True):
    assert R in (10, 15) and N in (2, 4, 6, 8, 10)
    # Basis states labeled by excited sites only. Sum all direct matrix
    # elements, with atomic and norm matrices diagonal.
    states = [({},F(1))]
    for i in range(N):
        for j in range(i+1,N):
            d = (j-i)*R
            for a,b,D,L in zip(P,Q,(1,1,-2),(1,1,-1)):
                states.append(({i:a,j:a},-A*D/d**3))
                if quad:
                    states.append(({i:a,j:b},B*L/d**4))
                    states.append(({i:b,j:a},-B*L/d**4))
    norm = F(0)
    total = defaultdict(F)  # coefficient of exp(-2d), d=0 for bare
    for k,(u,x) in enumerate(states):
        for l in range(k+1):
            v,y = states[l]
            diff = [i for i in set(u)|set(v) if u.get(i)!=v.get(i)]
            if len(diff)>2:
                continue
            z = x*y*(1 if k==l else 2)
            for i in u:
                if i not in diff:
                    z *= m[u[i]]
            if not diff:
                norm += z
                total[0] += z*sum(t[a]/m[a] for a in u.values())
            if len(diff)==2:
                pairs = [sorted(diff)]
            elif len(diff)==1:
                a = diff[0]
                pairs = [sorted((a,i)) for i in range(N) if i!=a]
            else:
                pairs = [(i,j) for i in range(N) for j in range(i+1,N)]
            for i,j in pairs:
                h = z
                for a in (i,j):
                    if a in u and a not in diff:
                        h /= m[u[a]]
                d = (j-i)*R
                val,tail = W(u.get(i,0),v.get(i,0),u.get(j,0),v.get(j,0),d)
                total[0] += h*val
                total[d] += h*tail
    return norm,total
