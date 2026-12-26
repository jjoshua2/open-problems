"""Independent exact replay. Pass the path to bounds.csv. Python 3.9+, standard library."""
import csv
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, factorial as fac, prod

A, B = Q(41, 100), Q(8, 5)
# x,y,z,r monomials. Use q_z=(3z^2-r^2)/2.
orb = [{(0,0,0,0): 1}]
for xyz in ((1,0,0),(0,1,0),(0,0,1)):
    orb.append({(*xyz,0): 1, (*xyz,1): Q(1,4)})
orb.extend([{(1,0,1,0): 1}, {(0,1,1,0): 1},
            {(0,0,2,0): Q(3,2), (0,0,0,2): Q(-1,2)}])


@cache
def ft(power):
    # Coefficient extraction for 8(2+t)/(4+k^2+4t+t^2-2w.u-u^2)^2, w=ik.
    terms = defaultdict(int)
    for counts in product(*(range(p//2+1) for p in power)):
        # counts: quadratic factors in x,y,z,t. rem: linear factors.
        for num, scale in [(0,16),(1,8)]:
            rem = [p-2*n for p,n in zip(power,counts)]
            rem[3] -= num
            if rem[3] < 0:
                continue
            order = sum(counts)+sum(rem)
            coef = Q(fac(order+1)*prod(map(fac,power)),prod(map(fac,(*counts,*rem))))
            coef *= (-1)**(order + power[3]+sum(counts[:3])) * (-2)**sum(rem[:3])
            terms[(*rem[:3],order+2)] += coef * scale * 4**rem[3]
    return terms


@cache
def density(i,j):
    out = defaultdict(Q)
    for u,c in orb[i].items():
        for v,b in orb[j].items():
            for term,y in ft(tuple(a+d for a,d in zip(u,v))).items():
                out[term] -= c*b*y
    out[0,0,0,0] = -sum(y/4**n for (x,w,z,n),y in out.items() if x+w+z == 0)
    return {k:v for k,v in out.items() if v}


# Atomic energy of a degree-l solid harmonic times r^j, shifted by 1/2.
def radial(n):
    return Q(fac(n+2))*Q(2)**(-n-1)


m, t = [], []
for i,(l,ang) in enumerate([(0,1)]+[(1,Q(1,3))]*3+[(2,Q(1,15))]*2+[(2,Q(1,5))]):
    g = [1,Q(1,4)] if l == 1 else [1]
    m.append(sum(ang*a*b*radial(2*l+j+h) for h,a in enumerate(g) for j,b in enumerate(g)))
    t.append(sum(ang*a*b*((l+j)*radial(2*l+j+h-1)
             - Q(j*(j+2*l+1),2)*radial(2*l+j+h-2))
             for h,a in enumerate(g) for j,b in enumerate(g)))
    for j in range(i+1):
        assert density(i,j).get((0,0,0,0),0) == (m[i] if i==j else 0)


@cache
def radial_kernel(n,z,d):
    # Axis derivative of Fourier inverse of 4pi/[k^2(k^2+4)^n].
    # Simple pole at zero and order-n pole at 2i, by direct residue expansion.
    bare = Q((-1)**z*fac(z),4**n*d**(z+1))
    tail = Q()
    for a in range(n):
        r = sum(Q(comb(n+c-1,c),fac(a)*2**(n-1-a-c)*4**(n+c))
                for c in range(n-a))
        for j in range(z+1):
            falling = prod(a-1-i for i in range(j))
            tail -= r*comb(z,j)*(-2)**(z-j)*falling*Q(d)**(a-1-j)
    return bare,tail


@cache
def axial(i,j,h,l):
    # Average azimuth before integrating momentum. Then replace
    # w_x^2+w_y^2 = 4 - (k^2+4) - w_z^2 in the resulting powers.
    weights = defaultdict(Q)
    for (x,y,z,n),v in density(i,j).items():
        for (X,Y,Z,M),u in density(h,l).items():
            if (x+X)%2 or (y+Y)%2:
                continue
            a,b = (x+X)//2,(y+Y)//2
            p = a+b
            avg = Q(fac(2*a)*fac(2*b),4**p*fac(a)*fac(b)*fac(p))
            f = v*u*(-1)**(x+y+z)*avg
            for j1 in range(p+1):
                for j2 in range(p+1-j1):
                    weights[n+M-j1,z+Z+2*j2] += (f*comb(p,j1)*comb(p-j1,j2)
                                              *(-1)**(j1+j2)*4**(p-j1-j2))
    return {k:v for k,v in weights.items() if v}


def pairs(N,R,quad):
    yield (0,)*N, Q(1)
    for i,j in combinations(range(N),2):
        d = (j-i)*R
        for p in (1,2,3):
            pp = -A*(1 if p<3 else -2)/d**3
            pq = B*(1 if p<3 else -1)/d**4
            s = [0]*N
            for a,b,w in [(p,p,pp)]+([(p,p+3,pq),(p+3,p,-pq)] if quad else []):
                s[i],s[j] = a,b
                yield tuple(s),w


def direct(N,R,quad):
    states = list(pairs(N,R,quad))
    norm = sum(w*w*prod(m[a] for a in s) for s,w in states)
    shift = sum(w*w*prod(m[a] for a in s)*sum(t[a]/m[a] for a in s) for s,w in states)
    # Form a reduced pair density matrix by tracing spectator states.
    rho = defaultdict(Q)
    for i,j in combinations(range(N),2):
        blocks = defaultdict(list)
        for s,w in states:
            blocks[s[:i]+s[i+1:j]+s[j+1:]].append((s[i],s[j],w))
        for rest,group in blocks.items():
            spectator = prod(m[a] for a in rest if a)
            for a,b,w in group:
                for c,e,y in group:
                    rho[(j-i)*R,a,c,b,e] += spectator*w*y
    terms = defaultdict(Q)
    for (d,*inds),coef in rho.items():
        for (n,z),v in axial(*inds).items():
            terms[d,n,z] += v*coef
    result = defaultdict(Q)
    result[0] = shift
    for (d,n,z),v in terms.items():
        x,y = radial_kernel(n,z,d)
        result[0] += x*v
        result[2*d] += y*v
    return norm, sum(c*exponent(k,c>0) for k,c in result.items())


# Alternating series through degrees 32 (upper) and 33 (lower) for exp(-1).
U = sum(Q((-1)**j,fac(j)) for j in range(33))
L = U-Q(1,fac(33))


@cache
def exponent(k,upper):
    return (U if upper else L)**k


@cache
def overlap(R,d):
    a = (Q(5,2)*A+Q(20,9)*B/R)/R**3
    poly = [1,0,a,a/2,a/16+Q(5,9)*B/R**4]
    assert all(0 <= v <= Q(1,fac(j)) for j,v in enumerate(poly))
    # Integrate r=u/2+d y and r'=u/2+d(1-y) by gamma and beta moments.
    J = Q()
    for i,x in enumerate(poly,1):
        for j,y in enumerate(poly,1):
            for b,c in product(range(i+1),range(j+1)):
                k = i+j-b-c
                J += (2*x*y*comb(i,b)*comb(j,c)*d**(b+c)
                      *Q(fac(b)*fac(c)*fac(k),fac(b+c+1)*2**k))
    F = sum(x*d**j for j,x in enumerate(poly))
    return exponent(d,True)*J, 2+F*F/(2*J)


def exchange(N,R):
    size = N//2
    assert comb(N,2)*(2*A/R**3+B/R**4)<1
    J,C = zip(*(overlap(R,2*j*R) for j in range(size)))
    # Ryser inclusion-exclusion for one spin, squared for both species.
    per = sum((-1)**(size-k)*prod(sum(J[abs(i-j)] for j in subset) for i in range(size))
              for k in range(1,size+1) for subset in combinations(range(size),k))
    loss = per**2-J[0]**N
    return loss,loss*(3+comb(N,2)*(3*max(C)+Q(1,R)))


def audit(path):
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f))
    assert [(int(r['R']),int(r['N'])) for r in rows] == list(product([10,15],range(2,11,2)))
    unit = 10**15
    for row in rows:
        R,N = int(row['R']),int(row['N'])
        loss,cost = exchange(N,R)
        assert -(-cost*unit//1) == int(row['exchange_numerator_hi_fHa'])
        for quad,field in [(False,'dipole_binding_lo_fHa'),(True,'binding_lo_fHa')]:
            norm,value = direct(N,R,quad)
            assert norm > loss >= 0 and value+cost < 0
            binding = -(value+cost)*unit//(norm+loss)
            assert binding == int(row[field]), (N,R,binding,row[field])
        assert -N*unit//2-binding == int(row['energy_hi_fHa'])
        assert binding > max(int(row['prior_binding_lo_fHa']),int(row['dipole_binding_lo_fHa']))
        print(R,N,binding,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    audit(sys.argv[1])
