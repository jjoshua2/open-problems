"""Wigner crystals in finite periodic cells: E/N = -0.895929 / rs + z / rs^1.5 + c / rs^2 Ha. Writes crystals.csv.

The first two terms are exact for each cell: the static energy of the lattice and the zero-point energy of the phonons that fit into the cell. (The three modes without a
wave vector move the whole crystal and cost nothing.) c holds the anharmonic part. Published fixed-node energies of 27 to 512 electrons give the same smooth c for both
spin orders within about .01, or 1 uHa at rs 100. So they are near exact, and an energy far from the curve is wrong.

    python3 gas3d/crystal.py      from the folder above: check of the sums, c for every published energy, and the targets
"""
import csv, math, os, sys
import numpy as np
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from groups import byid
from heg import madelung


def supercell(kind, N):
    """cell vectors (rows) and electron sites for rs = 1"""
    a = (8 * math.pi / 3) ** (1 / 3)                          # cubic bcc cell with two electrons
    grid = lambda n: np.array(np.meshgrid(*map(range, n), indexing='ij')).reshape(3, -1).T
    if kind == 'bcc':
        n = round(N ** (1 / 3)); P = a / 2 * np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1.]])
        return n * P, grid((n,) * 3) @ P
    n = (3, 3, 2) if kind == 'rect-3x3x2' else (round((N / 2) ** (1 / 3)),) * 3
    return a * np.diag(np.array(n, float)), a * np.concatenate([grid(n), grid(n) + .5])


def hessian(A, r):
    """Ewald pair potential at the vectors r, and its second derivatives"""
    V = abs(np.linalg.det(A)); k = math.sqrt(math.pi) / V ** (1 / 3); m = np.arange(-5, 6)
    n = np.array(np.meshgrid(m, m, m, indexing='ij')).reshape(3, -1).T; H, U = np.zeros((len(r), 3, 3)), np.zeros(len(r))
    for shift in n @ A:
        x = r + shift; d = np.linalg.norm(x, axis=1); e = erfc(k * d); g = 2 * k / math.sqrt(math.pi) * np.exp(-(k * d) ** 2)
        f1 = -e / d ** 2 - g / d; f2 = 2 * e / d ** 3 + 2 * g / d ** 2 + 2 * k * k * g; U += e / d
        H += (f1 / d)[:, None, None] * np.eye(3) + ((f2 - f1 / d) / d ** 2)[:, None, None] * x[:, :, None] * x[:, None, :]
    G = n @ (2 * math.pi * np.linalg.inv(A).T); G = G[(G ** 2).sum(1) > 1e-9]; g2 = (G ** 2).sum(1)
    w = 4 * math.pi / V * np.exp(-g2 / 4 / k / k) / g2; c = np.cos(r @ G.T) * w
    return H - np.einsum('ij,ja,jb->iab', c, G, G), U + c.sum(1) - math.pi / k / k / V


def crystal(kind, N):
    """static energy, zero-point energy, and how far the sum rule for the squared frequencies is off"""
    A, R = supercell(kind, N); assert len(R) == N and abs(abs(np.linalg.det(A)) / (4 * math.pi / 3 * N) - 1) < 1e-9
    d = R[1:] - R[0]; H, U = hessian(A, d); static = .5 * (U.sum() + madelung(A))
    m = np.arange(-9, 10); K = np.array(np.meshgrid(m, m, m, indexing='ij')).reshape(3, -1).T @ (2 * math.pi * np.linalg.inv(A).T)
    K = K[np.argsort((K ** 2).sum(1), kind='stable')]; seen, q = set(), []
    for k, p in zip(K, np.exp(1j * K @ R.T)):                 # wave vectors that differ on the sites
        t = tuple(np.round(p, 6).view(float).round(5) + 0.)
        if t not in seen: seen.add(t); q.append(k)
        if len(q) == N: break
    w2 = np.linalg.eigvalsh(np.einsum('jab,qj->qab', H, 1 - np.cos(np.array(q) @ d.T))); assert w2.min() > -1e-9
    return static, np.sqrt(w2.clip(0)).sum() / 2 / N, abs(w2.sum() / N - 3 * (1 - 1 / N))


CELLS = ('bcc', 27), ('bcc', 64), ('bcc', 216), ('bcc', 512), ('sc', 54), ('sc', 128), ('rect-3x3x2', 36)
if __name__ == '__main__':
    Z = {}
    for cell in CELLS:
        Z[cell] = crystal(*cell); print('%-10s %3d  static %.7f  zero point %.6f  sum rule off by %.0e' % (*cell, *Z[cell]))
    out, curve = [], {}
    for i in sorted(byid):
        if not i.startswith('HEG3D'): continue
        a = i.split('/')[1].split('_'); cell, rs, alike = (a[0], int(a[1])), float(a[-1]), int(a[-2]) == 0
        if cell not in Z or rs < 80: continue
        harmonic = Z[cell][0] / rs + Z[cell][1] / rs ** 1.5; c = lambda r: (r['E'] / cell[1] - harmonic) * rs ** 2
        for r in sorted(byid[i], key=c):
            if r['method'] in ('VMC', 'FN-DMC'): print('%-32s %-6s %-8s %.7f  c %.3f  %s' % (i[6:], r['method'], r['ansatz'], r['E'] / cell[1], c(r), str(r['detail'])[:44]))
        if cell in (('bcc', 64), ('bcc', 216), ('bcc', 512)):
            e = min(r['E'] for r in byid[i] if r['method'] == 'FN-DMC') / cell[1]; curve[cell[1], alike, rs] = (e - harmonic) * rs ** 2
            # fixed nodes cost about 1 to 2 uHa with all spins alike. Neural states of 36 and 54 electrons with two spins lie about 3 lower than fixed nodes would
            out.append((i, e - (1.5e-6 if alike else 3e-6), 1.5e-6 if alike else 3e-6, 'published fixed-node energy less the usual error of its nodes'))
    # 128 electrons: c between those of 64 and 216, both with two spins
    for rs, c0, s in ((110, np.interp(110, (100, 125), [np.interp(1 / 128, (1 / 216, 1 / 64), (curve[216, False, r], curve[64, False, r])) for r in (100, 125)]), .03), (200, -.40, .06)):
        e = Z['sc', 128][0] / rs + Z['sc', 128][1] / rs ** 1.5 + c0 / rs ** 2
        out.append(('HEG3D/sc_128_P_64_64_%g' % rs, e - 1e-6, s / rs ** 2, 'phonon formula; the listed energy is lower than any state can reach'))
    with open(HERE + '/crystals.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerow(('instance_id', 'energy', 'sigma', 'note'))
        for i, e, s, note in out: w.writerow((i, '%.7f' % e, '%.1e' % s, note))
    print(*open(HERE + '/crystals.csv').read().split('\n')[-6:], sep='\n')
