"""What a finished state would gain from any other function of three electron positions.

usage: three_left.py samples.bin N_up N_down rs Q3 Q2
  samples.bin: from engine/dump (positions, local energy, weight)
Every class of waves G + H + K = 0 with |.|^2 up to Q3 and every spin pattern (n: density, m: spin density) is one function
F = sum Re rho_a(G) rho_b(H) rho_c(K). The functions of two electrons up to Q2 go along. psi (1 + c F) changes the energy by
2 c <F (E_L - E)> + c^2 <|grad F|^2> / 2. The step is made on one half of the samples and read on the other. Simple cubic cells only."""
import itertools
import sys

import numpy as np

RIDGE, BATCH = 1e-3, 2000
file, up, down, rs, Q3, Q2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
N = up + down
data = np.fromfile(file)
data = data[:len(data) // (3 * N + 4) * (3 * N + 4)].reshape(-1, 3 * N + 4)
M, L = len(data), (4 * np.pi * N / 3)**(1 / 3)
r, E, w = data[:, :3 * N].reshape(M, N, 3), data[:, 3 * N], data[:, 3 * N + 1] / data[:, 3 * N + 1].mean()
if abs(E.mean()) < 0.3:
    E = E * N  # the file holds the energy per electron
mean = (w * E).mean()
print('E per electron %.7f +- %.7f, %d samples' % (mean / N, np.std(w * (E - mean)) / N / M**.5, M))

top = int(max(Q3, Q2)**.5) + 1
waves = np.array([v for v in itertools.product(range(-top, top + 1), repeat=3) if 0 < sum(c * c for c in v) <= max(Q3, Q2)])
q2, G = (waves**2).sum(1), (2 * np.pi / L * waves).astype(np.float32)
place = {tuple(v): i for i, v in enumerate(waves)}
spin = np.r_[np.ones(up), -np.ones(down)].astype(np.float32)

classes = {}  # triples of waves with sum zero, by the three lengths
short = [i for i in range(len(waves)) if q2[i] <= Q3]
for i, j in itertools.product(short, short):
    k = place.get(tuple(-(waves[i] + waves[j])))
    if k is not None and q2[i] <= q2[j] <= q2[k] <= Q3:
        classes.setdefault((q2[i], q2[j], q2[k]), []).append((i, j, k))
functions = []  # (name, pattern, triples)
for lengths, triples in sorted(classes.items()):
    patterns = ['nnn'] + (sorted({''.join('n' if lengths[c] == length and c == lengths.index(length) else 'm' for c in range(3)) for length in lengths}) if down else [])
    functions += [('%d %d %d ' % lengths + p, p, np.array(triples)) for p in patterns]
pairs = [(q, p) for q in sorted(set(q2[q2 <= Q2])) for p in ('nm' if down else 'n')]
names = [f[0] for f in functions] + ['%d %s%s' % (q, p, p) for q, p in pairs]
n3, nf = len(functions), len(names)


def evaluate(x):
    """all functions of a batch and their gradients"""
    phase = np.exp(1j * np.einsum('bic,gc->big', x, G)).astype(np.complex64)
    rho = {'n': phase.sum(1), 'm': np.einsum('big,i->bg', phase, spin)}
    F, D = np.empty((len(x), nf), np.float32), np.empty((len(x), nf, N, 3), np.float32)

    def slope(field):  # gradient of Re sum_G [rho_n(G) field_n(G) + rho_m(G) field_m(G)] at fixed fields
        t = 1j * phase * (field['n'][:, None, :] + spin[None, :, None] * field['m'][:, None, :])
        return np.real(t @ G.astype(np.complex64))

    for z, (_, pattern, t) in enumerate(functions):
        part = [rho[p][:, t[:, c]] for c, p in enumerate(pattern)]
        F[:, z] = np.real(part[0] * part[1] * part[2]).sum(1)
        field = {p: np.zeros_like(phase[:, 0]) for p in 'nm'}
        for c, p in enumerate(pattern):
            select = np.zeros((len(t), len(waves)), np.float32)
            select[np.arange(len(t)), t[:, c]] = 1
            field[p] += (part[c - 1] * part[c - 2]) @ select
        D[:, z] = slope(field)
    for z, (q, p) in enumerate(pairs, n3):
        on = q2 == q
        F[:, z] = (abs(rho[p][:, on])**2).sum(1)
        field = {c: np.where(on, 2 * np.conj(rho[c]), 0).astype(np.complex64) if c == p else np.zeros_like(phase[:, 0]) for c in 'nm'}
        D[:, z] = slope(field)
    return F, D


blocks = np.array_split(np.arange(M), max(2, 2 * (M // (2 * BATCH))))
weight, first, force, bend, average = [], [], [], [], []
for ii in blocks:
    F, D = evaluate(r[ii])
    D = (D * np.sqrt(w[ii])[:, None, None, None]).transpose(1, 0, 2, 3).reshape(nf, -1)
    weight.append(w[ii].sum())
    force.append(((w[ii] * (E[ii] - mean))[:, None] * F).sum(0))
    first.append((w[ii] * (E[ii] - mean)).sum())
    average.append((w[ii][:, None] * F).sum(0))
    bend.append(D @ D.T / (2 * rs * rs))
weight, bend = np.array(weight), np.array(bend)
center = np.sum(average, 0) / weight.sum()
force = np.array(force) - np.outer(first, center)


def gain(i):
    """energy per electron, uHa: step from one half read on the other (twice), and all samples"""
    def half(s):
        return force[s].sum(0)[i] / weight[s].sum(), bend[s].sum(0)[np.ix_(i, i)] / weight[s].sum()

    def step(g, K):
        d = np.sqrt(np.diag(K))
        return -np.linalg.solve(K / np.outer(d, d) + RIDGE * np.eye(len(i)), g / d) / d

    even, odd, everything = (half(s) for s in (slice(0, None, 2), slice(1, None, 2), slice(None)))
    out = [2 * c @ g + c @ K @ c for c, (g, K) in ((step(*even), odd), (step(*odd), even), (step(*everything), everything))]
    return np.array(out) / N * 1e6


for name, i in (('two electrons', np.arange(n3, nf)), ('three electrons', np.arange(n3)), ('both', np.arange(nf))):
    print('%-16s %3d functions: %5.1f %5.1f on the other half, %5.1f on the same samples' % (name, len(i), *gain(i)))
