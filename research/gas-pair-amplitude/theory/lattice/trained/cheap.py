"""can something cheaper than H on the full state do the same?  cheap.py U"""
import sys; U = float(sys.argv[1]); sys.path.insert(0, '/home/user/open-problems/research/gas-pair-amplitude/theory/lattice'); import numpy as np, ed
H = lambda M: ed.H(M, U); dot = lambda a, b: float((a * b).sum()); M0 = np.load('tr_%g.npy' % U); M1 = np.load('rs_%g.npy' % U); X = np.load('/home/user/scratch/lattice/psi_%g.npy' % U); X /= np.linalg.norm(X); E0 = dot(X, H(X)); M0 /= np.linalg.norm(M0); M1 /= np.linalg.norm(M1); M1 *= np.sign(dot(M1, X)); M0 *= np.sign(dot(M0, X)); E1 = dot(M1, H(M1)); g = E1 - E0
def low(V):
    V = [v / np.linalg.norm(v) for v in V]; HV = [H(v) for v in V]; S = np.array([[dot(a, b) for b in V] for a in V]); h = np.array([[dot(a, b) for b in HV] for a in V]); w, z = np.linalg.eigh(S); k = w > 1e-9; x = z[:, k] / np.sqrt(w[k]); return np.linalg.eigvalsh(x.T @ ((h + h.T) / 2) @ x)[0]
s = lambda n, V: print('%-62s closes %.1f%%' % (n, 100 * (E1 - low([M1] + V)) / g), flush=True)
sf = lambda a: np.where(abs(a) < 1e-12, 1e-12, a); h0, h1 = H(M0), H(M1); ph = M1 / sf(M0); ph = np.clip(ph, -9, 9); e0 = np.clip(h0 / sf(M0), -40, 40); e1 = np.clip(h1 / sf(M1), -40, 40); c0 = dot(M0, h0)
print('U', U, 'missing', g); s('H on the full state', [h1]); s('H on the parent', [h0]); s('H on the parent, parent itself', [h0, M0]); s('local energy of the parent times the full state', [M1 * e0]); s('both', [h0, M0, M1 * e0]); s('  and response squared', [h0, M0, M1 * e0, M1 * ph]); s('response squared', [M1 * ph, M0])
b = lambda e, c, w: np.tanh((e - c) / w)
for w in (.5, 1.5, 4): s('bounded, width %.1f: full' % w, [M1 * b(e1, E1, w)]); s('bounded, width %.1f: parent' % w, [M1 * b(e0, c0, w)]); s('bounded, width %.1f: parent, times parent' % w, [M1 * b(e0, c0, w), M0 * b(e0, c0, w)])
s('H twice on the full state', [h1, H(h1)]); s('H on full and parent', [h1, h0, M0])
D = ed.dbl; s('double occupancy, local energy of parent, product', [M1 * D, M1 * e0, M1 * e0 * D])
one = [np.where(M0 == 0, 0, M0 * np.clip(ph - ph.mean(), -5, 5)**k) for k in range(5)]; s('powers of the response', one); s('powers of response and parent energy', one + [M1 * e0, h0, M1 * e0**2, M1 * e0 * ph])
