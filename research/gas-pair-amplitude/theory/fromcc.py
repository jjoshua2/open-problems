"""State whose numbers come from coupled-cluster doubles amplitudes of the same cell, nothing fitted to an energy.
N T(k l -> K L) F(q)^-1 = f(q; x, x') + lift (unlike spins),  = f(q)/F(q) - f(q~)/F(q~) (like spins),  f = u + y (x+x') - s (x^2+x'^2) + t x x',
least squares weighted with the energy of the double excitation. F(q) = 1/(1 + N T_c S0): a pair function also takes pairs away, so it has to be larger than T.
usage: fromcc.py N_up rs amplitudes.txt out.txt qJ qS dL"""
import sys, itertools, numpy as np
from coef import contact
n1, rs, f, out, qJ, qS, dL = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7])
N = 2*n1; L = (4*np.pi*N/3)**(1/3); b = 2*np.pi/L; sq = lambda a: (a*a).sum(-1)
A = np.loadtxt(f); k, l, K, un, T = A[:, :3].astype(int), A[:, 3:6].astype(int), A[:, 6:9].astype(int), A[:, 9] == 1, A[:, 10]; Q = k+l-K
W = np.array(sorted(itertools.product(range(-6, 7), repeat=3), key=lambda a: (sum(c*c for c in a), a))); occ = W[:n1]; occs = {tuple(o) for o in occ}
key = lambda a: (sum(c*c for c in a), tuple(sorted(map(abs, a), reverse=True)))
stars = sorted({key(a) for a in map(tuple, W) if 0 < sum(c*c for c in a) <= max(qJ, qS)}, key=lambda s: (s[0], s[1])); ix = {s: i for i, s in enumerate(stars)}
S0 = np.array([np.mean([tuple(o+np.array(s[1])) not in occs for o in occ]) for s in stars]); q = b*np.sqrt([s[0] for s in stars])
D = sq(K)+sq(Q)-sq(k)-sq(l); w = np.sqrt(D*1.)
star = lambda d: np.array([ix.get(key(tuple(a)), -1) for a in d])
def poly(d, k, l, st):
    """rows of 1, x+x', -(x^2+x'^2), x x' for the transfer d of the electrons k and l"""
    g = d/np.sqrt(sq(d))[:, None]; x, y = b*(k*g).sum(1), -b*(l*g).sum(1); return np.array([np.ones(len(x)), x+y, -(x*x+y*y), x*y])
direct, other = K-k, Q-k; s1, s2 = star(direct), star(other); P1, P2 = poly(direct, k, l, s1), poly(other, k, l, s2)
ns = len(stars); tens = np.array([s[0] <= qS for s in stars]); F = np.ones(ns); res = {}
cl = np.zeros((len(k), 6), int); a1, a2, b1, b2 = sq(k), sq(l), sq(K), sq(Q); sw = (a1 > a2) | ((a1 == a2) & (b1 > b2))
cl[:, 0], cl[:, 1], cl[:, 2], cl[:, 3], cl[:, 4], cl[:, 5] = np.where(sw, a2, a1), np.where(sw, a1, a2), np.where(sw, b2, b1), np.where(sw, b1, b2), sq(direct), sq(other)
cls = sorted({tuple(c) for c in cl[un & (D <= dL)]}, key=lambda c: (c[2]+c[3]-c[0]-c[1], c)); ci = {c: i for i, c in enumerate(cls)}
for it in range(4): # F depends on the result
    for ty in (0, 1):
        m = (un == (ty == 1)) & (s1 >= 0) & ((s2 >= 0) | (ty == 1)); n = m.sum(); r = np.arange(n); X = np.zeros((n, 4*ns+len(cls)))
        for c in range(4): X[r, 4*s1[m]+c] += P1[c][m]/F[s1[m]]
        if ty == 0:
            for c in range(4): X[r, 4*s2[m]+c] -= P2[c][m]/F[s2[m]]
        else:
            for j, a in enumerate(np.where(m)[0]):
                if D[a] <= dL: X[j, 4*ns+ci[tuple(cl[a])]] = 1/F[s1[a]]
        off = [4*i+c for i in range(ns) if not tens[i] for c in (2, 3)]; X[:, off] = 0
        z0 = np.zeros(X.shape[1]); z0[:4*ns:4] = [(.25+.25*ty)*contact(a, L)*N/L**3*rs for a in q]                      # the contact terms are there already
        A1 = X*w[m][:, None]; B = A1.T@A1; ridge = 1e-3*np.diag(B)+1e-9; ridge[4*ns:] *= 10                                # a weak pull to small numbers fixes what is not determined
        z = z0+np.linalg.solve(B+np.diag(ridge), A1.T@((T[m]-X@z0)*w[m])); res[ty] = z
        print('spins %s: rest of the amplitudes %.4f of their weight' % (('like', 'unlike')[ty], ((X@z-T[m])**2*w[m]**2).sum()/(T[m]**2*w[m]**2).sum()))
    tc = np.array([np.mean([res[ty][4*i]/F[i] for ty in (0, 1)]) for i in range(ns)]); F = 1/np.maximum(.3, 1+tc*S0)
print('F', np.round(F[:8], 3))
with open(out, 'w') as g:
    g.write('# %d %d %g from coupled-cluster doubles amplitudes, nothing fitted to an energy\n' % (n1, n1, rs))
    for i, s in enumerate(stars):
        ct = contact(q[i], L)*N/L**3*rs
        for ty in (0, 1):
            u, y, S, t = res[ty][4*i:4*i+4]
            if s[0] <= qJ: g.write('U %d %d %.10g\nY %d %d %.10g\n' % (ty, i, u-(.25+.25*ty)*ct, ty, i, y))
            if s[0] <= qS: g.write('S %d %d %.10g\nT %d %d %.10g\n' % (ty, i, S, ty, i, t))
    for c, x in zip(cls, res[1][4*ns:]): g.write('L %d %d %d %d %d %d %.10g\n' % (*c, x))
