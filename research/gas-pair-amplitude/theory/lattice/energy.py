"""The three-electron formula on a lattice, tested without any sampling: energies of trial states on the 4x4 Hubbard cell as exact sums over all configurations.

    energy.py U        (only the Hamiltonian and geometric symmetries are used)

First state: pair factor, exp of densities at all distances, times the Fermi sea.  Second state: the amplitudes of all pairs of unlike spins over the sea are free on top of it.  Both are measured as they are and
with the triples of the formula in place of their own.  Triples of the formula: one electron takes up the momenta of two others, t3 = -(g/N) [t2(first kick) + t2(second kick)] / D3, with the hole terms and the exchange,
t2: pair amplitudes that the state itself has, g: mean of -N t2 D2 over its pairs, D2 and D3: band energies that two and three electrons gain.  The triples strength is fixed to one."""
import itertools, sys, time
import numpy as np
# ed.py constructs the lattice and Hamiltonian at import. Its eigensolver is
# guarded by __main__ and is not part of the trial-state calculation.
from ed import H, N, det, empty, eps, full, kk, n, occ, reps, sea

if len(sys.argv) != 2:
    raise SystemExit("Usage: python3 energy.py U")

U = float(sys.argv[1]); t0 = time.time(); mode = lambda q: tuple(np.round(q / np.pi * 2).astype(int) % 4); order = np.concatenate([sea, empty]); e = eps[order]; K = np.array([mode(kk[s]) for s in order]); pos = {tuple(K[a]): a for a in range(N)}
add = lambda *z: tuple(sum(np.array(q) * s for q, s in z) % 4)
sg = [()] + [((i, a),) for i in range(n) for a in range(n, N)]; db = [((i, a), (j, b)) for i, j in itertools.combinations(range(n), 2) for a, b in itertools.combinations(range(n, N), 2)]
def cols(z):
    c = list(sea)
    for i, a in z: c[i] = order[a]
    return c
S1 = np.array([det(cols(z)) for z in sg]); D1 = np.array([det(cols(z)) for z in db]); ph = np.exp(-1j * np.angle(S1[0][np.abs(S1[0]).argmax()])); S1, D1 = S1 * ph, D1 * ph
pairs = [(x, y, *z[0], *w[0]) for x, z in enumerate(sg[1:], 1) for y, w in enumerate(sg[1:], 1) if add((K[z[0][1]], 1), (K[z[0][0]], -1), (K[w[0][1]], 1), (K[w[0][0]], -1)) == (0, 0)]
trip = [(x, y, z[0], w) for x, z in enumerate(sg[1:], 1) for y, w in enumerate(db) if add((K[z[0][1]], 1), (K[z[0][0]], -1), *[(K[b], 1) for _, b in w], *[(K[p], -1) for p, _ in w]) == (0, 0)]
real = lambda M: (M.real, abs(M.imag).max())[0]; Sea = real(np.outer(S1[0], S1[0][reps])); dot = lambda a, b: float((a * b).sum())
v2 = lambda t: real(S1[1:].T @ t[1:, 1:] @ S1[1:][:, reps]); 
def v3(t): return real(S1[1:].T @ t[1:] @ D1[:, reps]) + real((D1.T @ t[1:].T) @ S1[1:][:, reps])
def project(M):                                                                                  # pair and triple amplitudes that a state has
    F = full(M); A = S1.conj() @ F; c0 = A[0] @ S1[0].conj(); return (A @ S1.conj().T / c0).real, (A @ D1.conj().T / c0).real, abs(c0)**2 / dot(F, F)
def formula(t2):                                                                                 # triples from the pairs: strength of the interaction from the pairs themselves
    D2 = {(i, a, j, b): e[a] - e[i] + e[b] - e[j] for _, _, i, a, j, b in pairs}; T = {(i, a, j, b): t2[x, y] for x, y, i, a, j, b in pairs}; am = np.array([T[q] for q in T]); g = -N * (am**3 * np.array([D2[q] for q in T])).sum() / (am**2).sum(); out = np.zeros((len(sg), len(db)))
    for x, y, (i, a), ((p1, b1), (p2, b2)) in trip:
        D3 = e[a] - e[i] + e[b1] + e[b2] - e[p1] - e[p2]; s = 0.
        for sgn, (q1, q2) in ((1, (b1, b2)), (-1, (b2, b1))):
            for (ja, ba), (jb, bb) in (((p1, q1), (p2, q2)), ((p2, q2), (p1, q1))):
                m = pos[add((K[i], 1), (K[ja], 1), (K[ba], -1))]; s += -sgn * T[i, m, ja, ba] if m >= n else sgn * T[m, a, jb, bb]
        out[x, y] = g / N * s / D3
    return out, g
mask = np.zeros((len(sg), len(db)), bool); mask[[z[0] for z in trip], [z[1] for z in trip]] = True
# pair factor: exp of densities at distance d, unlike and like spins, five classes of distances
hx = lambda s, q: (lambda dx, dy: min(dx, 4 - dx) + min(dy, 4 - dy))((s % 4 - q % 4) % 4, (s // 4 - q // 4) % 4)
dist = np.array([[hx(s, q) for q in range(N)] for s in range(N)]); O = [(occ @ (dist == d) @ occ[reps].T).astype(float) for d in range(5)]; same = [np.einsum('ai,ij,aj->a', occ, dist == d, occ) / 2. for d in range(1, 5)]; O += [s[:, None] + s[reps][None] for s in same]
O = [o for k, o in enumerate(O) if k not in (4, 8)]                                              # one distance each is fixed by the number of electrons
def linear(vecs, start=0):                                                                       # lowest state in the span
    HV = [H(v, U) for v in vecs]; S = np.array([[dot(a, b) for b in vecs] for a in vecs]); h = np.array([[dot(a, b) for b in HV] for a in vecs]); w, z = np.linalg.eigh(S); k = w > 1e-10 * w.max(); X = z[:, k] / np.sqrt(w[k]); ev, y = np.linalg.eigh(X.T @ ((h + h.T) / 2) @ X); c = X @ y[:, 0]; return ev[0], c, h, S
x = np.zeros(len(O)); x[0] = -.12 * U**.8
for it in range(6):
    J = np.exp(sum(a * o for a, o in zip(x, O))); P = J * Sea; P /= np.linalg.norm(P); E, c, h, S = linear([P] + [o * P for o in O]); step = c[1:] / (c[0] + sum(c[1:] * S[0, 1:]))
    x += step * min(1, 1 / max(1e-9, abs(step).max()))
    if abs(step).max() < 1e-4: break
J = np.exp(sum(a * o for a, o in zip(x, O))); P = J * Sea; J /= np.linalg.norm(P); P /= np.linalg.norm(P); EJ = dot(P, H(P, U)); print('U %g  plain sea %.6f, pair factor %.6f (%d rounds, %.0f s)  numbers' % (U, dot(Sea, H(Sea, U)) / dot(Sea, Sea), EJ, it + 1, time.time() - t0), np.round(x, 3), flush=True)
def report(name, M, W):
    HM, HW = H(M, U), H(W, U); s = [dot(M, M), dot(M, W), dot(W, W)]; h = [dot(M, HM), dot(M, HW), dot(W, HW)]; en = lambda l: (h[0] + 2 * l * h[1] + l * l * h[2]) / (s[0] + 2 * l * s[1] + l * l * s[2])
    print('%-34s energy %.10f; with formula %.10f; gain %.10f; opposite sign %.10f' % (name, en(0), en(1.), en(0)-en(1.), en(-1.)), flush=True)
t2, t3, w0 = project(P); f3, g = formula(t2); print('pair factor: weight of the sea %.3f, strength from its pairs %.3f; its triples against the formula: slope %.3f' % (w0, g, (t3[mask] @ f3[mask]) / (f3[mask] @ f3[mask])))
report('pair factor', P, J * v3((f3 - t3) * mask))
# A single replacement carries no sign under a common permutation of
# reference and excited columns. The two sea permutation signs cancel.
def orbit_key(i, a, j, b):
    keys = []
    for sx, sy in itertools.product((-1, 1), repeat=2):
        for swap_axes in (False, True):
            def image(h):
                u, v = K[h]
                if swap_axes:
                    u, v = v, u
                return (sx * u % 4, sy * v % 4)
            z = (image(i), image(a), image(j), image(b))
            keys.extend([z, z[2:] + z[:2]])
    return min(keys)

cl = {}
for x_, y_, i, a, j, b in pairs:
    cl.setdefault(orbit_key(i, a, j, b), []).append((x_, y_))
assert len(cl) == 28 and sum(map(len, cl.values())) == len(pairs)
V = []
for q in cl.values(): t = np.zeros((len(sg), len(sg))); t[tuple(np.array(q).T)] = 1.; V.append(J * v2(t))
E2, c, _, _ = linear([P] + V); P2 = c[0] * P + sum(a * v for a, v in zip(c[1:], V)); J2 = J / np.linalg.norm(P2) * c[0]; P2 = P2 / np.linalg.norm(P2); t2, t3, w0 = project(P2); f3, g = formula(t2); print('+ free pair amplitudes (%d symmetry classes): strength from its pairs %.3f, %.0f s' % (len(cl), g, time.time() - t0))
report('pair factor, free pair amplitudes', P2, J2 * v3((f3 - t3) * mask))
