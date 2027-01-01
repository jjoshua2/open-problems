"""Second check of the operator K of floor.py: for a product state whose spins repeat with a random pattern, the average of <K> over all lattice symmetries
must be the energy per site.  Products of one-spin density matrices span all operators, so this tests the site maps and the data as the program uses them.
    python check_average.py c16_J2_0.npz        (numpy, about 2 minutes)"""
import sys
import numpy as np
import floor as F

STEPS = [(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)]

def coefficients(spinors, P):
    """Components of many product states on the paths: spinors (states, sites, 2) -> {S: (paths, states, 2S+1)}."""
    st = {(0,): np.ones((len(spinors), 1), complex)}
    for i in range(spinors.shape[1]):
        a = spinors[:, i]; new = {}
        for p, v in st.items():
            j2 = p[-1]; j = j2/2
            for J2 in (j2+1, j2-1):
                if J2 < 0: continue
                M = J2/2-np.arange(J2+1); w = np.zeros((len(a), J2+1), complex)
                for s, m in ((0, M), (1, -M)):
                    mj = M-(.5 if s == 0 else -.5); ok = abs(mj) <= j+1e-9; k = np.round(j-mj[ok]).astype(int)
                    c = np.sqrt((j+m[ok]+.5)/(2*j+1)) if J2 > j2 else (-1 if s == 0 else 1)*np.sqrt((j-m[ok]+.5)/(2*j+1))
                    w[:, ok] += c*v[:, k]*a[:, s:s+1]
                new[p+(J2,)] = w
        st = new
    return {S: np.array([st[p] for p in v]) for S, v in P.p.items()}

def averages(bas, A, T, J2, L, rng):
    n = rng.normal(size=(L, L, 3)); n /= np.linalg.norm(n, axis=2)[..., None]; th, ph = np.arccos(n[..., 2]), np.arctan2(n[..., 1], n[..., 0])
    sp = np.stack([np.cos(th/2)+0j, np.sin(th/2)*np.exp(1j*ph)], -1)
    ops = [(a, b) for a in STEPS for b in STEPS if {(x*a[0]+y*b[0], x*a[1]+y*b[1]) for x, y in STEPS} == set(STEPS)]; assert len(ops) == 12
    states = np.array([[sp[(x*a[0]+y*b[0]+s) % L, (x*a[1]+y*b[1]+t) % L] for x, y in F.SITES] for a, b in ops for s in range(L) for t in range(L)])
    co = coefficients(states, F.paths(len(F.SITES))); tot = 0.
    for (S, g, d, U, _), Z in zip(bas.blocks, A):
        c = co[S].reshape(len(co[S]), -1)
        for u in U: y = u.T@c; tot -= T*np.sum(np.conj(y)*(Z@y)).real
    bonds = [(1, s) for s in STEPS[:3]]+[(J2, s) for s in ((1, 1), (2, -1), (1, -2))]
    return tot/len(states), sum(J*(n[x, y]@n[(x+a) % L, (y+b) % L])/4 for x in range(L) for y in range(L) for J, (a, b) in bonds)/L**2

if __name__ == '__main__':
    T, J2, X = F.load(sys.argv[1]); bas = F.Basis(); A, _ = F.exponent(bas, X, T); rng = np.random.default_rng(11)
    for L in (3, 4, 5):
        a, b = averages(bas, A, T, float(J2), L, rng); print(f'pattern of {L*L} random spins: average of K {a:.15f}, energy per site {b:.15f}, difference {a-b:.0e}', flush=True); assert abs(a-b) < 1e-12
    print('OK')
