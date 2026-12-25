"""Second check of the operator K of run.py: for a product state whose spins repeat with a random pattern, the average of <K> over all symmetries of the kagome
lattice must be the energy per site.  Products of one-spin density matrices span all operators, so this tests the site maps and the data as the program uses them.
    python check_average.py        (numpy, about a minute)"""
import os
import numpy as np
G = {'__name__': 'run'}; exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'run.py')).read(), 'run.py', 'exec'), G)

class Names:
    def __getattr__(s, k): return G[k]
F = Names(); STEPS = [(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)]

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

def averages(A, T, L, rng):
    """L x L cells of side 2: spins on the points (x, y) mod 2L that are not both even."""
    m = 2*L; n = rng.normal(size=(m, m, 3)); n /= np.linalg.norm(n, axis=2)[..., None]; th, ph = np.arccos(n[..., 2]), np.arctan2(n[..., 1], n[..., 0])
    sp = np.stack([np.cos(th/2)+0j, np.sin(th/2)*np.exp(1j*ph)], -1); sp[::2, ::2] = np.nan          # the empty points must never be used
    ops = [(a, b) for a in STEPS for b in STEPS if {(x*a[0]+y*b[0], x*a[1]+y*b[1]) for x, y in STEPS} == set(STEPS)]; assert len(ops) == 12
    states = np.array([[sp[(x*a[0]+y*b[0]+s) % m, (x*a[1]+y*b[1]+t) % m] for x, y in F.SITES] for a, b in ops for s in range(0, m, 2) for t in range(0, m, 2)])
    C = F.paths(len(F.SITES)); co = coefficients(states, C); tot = 0.
    for S, blocks in A.items():
        c = co[S].reshape(len(co[S]), -1); c = C.apply(F.TURN, S, c.real)+1j*C.apply(F.TURN, S, c.imag)
        for Z, k in zip(blocks, F.SECTORS[S]): tot -= T*np.sum(np.conj(c[k])*(Z@c[k])).real
    site = lambda x, y: x % 2 or y % 2; e = sum(n[x, y]@n[(x+a) % m, (y+b) % m]/4 for x in range(m) for y in range(m) for a, b in STEPS[:3] if site(x, y) and site(x+a, y+b))
    return tot/len(states), e/(3*L*L)

if __name__ == '__main__':
    G['SECTORS'] = {S: F.sectors(S) for S in F.paths(F.N).dim}; assert F.geometry_ok(); rng = np.random.default_rng(11)
    X = [{S: F.TEMP*x for S, x in F.unpack(R, F.classes(R, c, F.BETA_X, 5+j), odd, F.STEP_X*F.numbers(d)).items()} for j, ((R, _), c, odd, d) in enumerate(zip(F.OVERLAPS, F.CLASSES, F.ODD, F.DATA_X))]; A, _ = F.exponent(X, F.TEMP)
    for L in (2, 3):
        a, b = averages(A, F.TEMP, L, rng); print(f'pattern of {3*L*L} random spins: average of K {a:.15f}, energy per site {b:.15f}, difference {a-b:.0e}', flush=True); assert abs(a-b) < 1e-12
    print('OK')
