"""Floating-point stress checks only. Periods and positions are rows, density one."""
from itertools import combinations, product
from math import exp, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc

b = sqrt(3)/2
a = 1/sqrt(b)
A = a*np.array([[1.,0.],[.5,b]])
O = np.zeros((1,2))
T = pi*a*a


def grid(R):
    return np.array(list(product(range(-R,R+1), repeat=2)))


def lengths(L, x):
    n = len(x)
    assert abs(np.linalg.det(L)-n) < 2e-12
    d = x[:,None,:]-x[None,:,:]
    all_d = d[:,:,None,:]+grid(7)@L
    r = np.linalg.norm(all_d,axis=-1)
    pos = r[r>0].reshape(n,-1)
    k = grid(20)@np.linalg.inv(L).T
    k = k[np.linalg.norm(k,axis=1)>0]
    rho2 = abs(np.exp(2j*pi*(x@k.T)).sum(axis=0))**2
    return pos, np.linalg.norm(k,axis=1), rho2


def ewald(terms,z):
    r,k,S = terms
    n = len(r)
    direct = np.sum(erfc(z*r)/r)/n
    reciprocal = (S*erfc(pi*k/z)/k).sum()/n**2
    return .5*(direct + reciprocal - 2*sqrt(pi)/z - 2*z/sqrt(pi))


def real_rows(terms,t):
    return np.exp((-t/a**2)*terms[0]**2).sum(axis=1)


def dual(terms,t):
    r,k,S = terms
    return pi*a*a/t*np.sum(np.exp(-(pi*a*k)**2/t)*S)/len(r)**2


def check_fixture(name,L,x):
    P,ref = lengths(L,x), lengths(A,O)
    n = len(x)
    W = [ewald(P,z) for z in (1.3,2.0)]
    diff = W[0]-ewald(ref,1.3)
    assert abs(W[0]-W[1])<2e-12 and diff > -1e-12

    def integrand(y):
        t = y*y
        if t < T:
            return dual(P,t)-dual(ref,t)
        return real_rows(P,t).mean()-real_rows(ref,t)[0]

    area = sum(quad(integrand,u,v,epsabs=1e-12,epsrel=1e-12)[0]
               for u,v in ((0,sqrt(T)),(sqrt(T),np.inf)))/(a*sqrt(pi))
    assert abs(area-diff)<3e-12
    subset_count = 0
    for t in (1.5,3.,5.,10.,12.,24.,36.):
        y,base = real_rows(P,t),real_rows(ref,t)[0]
        gap = y.sum()-n*base
        assert gap > -2e-12
        # For each subset size the extreme subset sums are the sorted prefixes.
        for ordered in (np.sort(y),np.sort(y)[::-1]):
            for j,s in enumerate(np.cumsum(ordered),1):
                assert max(0,abs(s-j*base)-gap)**2 <= max(0,gap)*(j+s)+2e-11
                subset_count += 1
    # The proof accepts a label only if all three moments pass.
    e = .001
    good = np.ones(n,dtype=bool)
    for j in (1,2,3):
        t = j*12
        good &= exp(t)*abs(real_rows(P,t)-real_rows(ref,t)[0]) <= e**2/100
    s = np.sort(P[0]/a,axis=1)
    if good.any():
        assert np.max(abs(s[good,:6]-1)) < e and np.min(s[good,6]) > sqrt(2)
    print(f"{name:14} {n:3d} {diff:14.8g} {abs(area-diff):10.2g} {subset_count:4} {sum(good):4}")
    return diff, int(sum(good))


def thinned():
    # Exhaust all deletions on a strained four-site triangular supercell.
    n,m = 3,4
    L = sqrt(n)*np.eye(2)
    x = sqrt(n)*np.array([[0.,0.],[.5,0.],[.25,.5],[.75,.5]])
    z = sqrt(pi)
    full = ewald(lengths(L*sqrt(m/n),x*sqrt(m/n)),z)*sqrt(m/n)
    h = ewald(lengths(np.eye(2),O),z)/sqrt(n)
    predicted = h+(n-1)/(m-1)*(full-h)
    values = [ewald(lengths(L,x[list(ids)]),z) for ids in combinations(range(m),n)]
    assert abs(predicted-np.mean(values))<2e-12
    print(f"deletion average error {abs(predicted-np.mean(values)):.2g}")


def main():
    assert __debug__
    w = ewald(lengths(A,O),sqrt(pi))
    assert -1.960515789320 < w < -1.960515789319
    print("fixture          N        excess   |E-int| cuts good")
    x = np.array(list(product(range(3),repeat=2)))@A
    L = 3*A
    _,g = check_fixture("triangular",L,x)
    assert g == 9
    costs = []
    for y in (.01,.005,.0025):
        G = np.diag([exp(y),exp(-y)])
        d,g = check_fixture("strain "+str(y),L@G,x@G)
        assert not g
        # A 90 degree rotation is not a lattice symmetry. Remove the odd part.
        F = np.linalg.inv(G)
        reverse,_ = check_fixture("strain -"+str(y),L@F,x@F)
        costs.append((d+reverse)/(2*y**2))
    print("symmetric excess/strain^2", [round(float(u),8) for u in costs])
    assert max(costs)/min(costs)<1.002
    assert abs(costs[-1]+w/4) < 1e-6
    p = x.copy()
    p[0] += [.12,.05]
    check_fixture("displacement",L,p)
    p[1] = p[0]+[.025,0]
    check_fixture("cluster",L,p)
    check_fixture("square",3*np.eye(2),np.array(list(product(range(3),repeat=2))))
    check_fixture("short period",np.diag([.6,5.]),np.array([[0.,0.],[0.,1.3],[0.,3.1]]))
    thinned()


if __name__ == "__main__":
    main()
