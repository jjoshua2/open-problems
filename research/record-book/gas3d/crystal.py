"""Wigner crystals in finite periodic cells: E/N = -0.895929 / rs + z / rs^1.5 + (-0.365 + b / rs + a / N) / rs^2 Ha. Writes crystals.csv.

The first two terms are exact for each cell: the static energy of the lattice and the zero-point energy of the phonons that fit into the cell. (The three modes without a
wave vector move the whole crystal and cost nothing.) -0.365 is the anharmonic term of the infinite crystal (W. J. Carr et al., Phys. Rev. 124, 747 (1961)). b and a are
fitted to the ten neural-network crystals of 54 and 128 electrons in neural_2026.csv, rs 85 to 150. With -0.365 left free the fit returns -0.362. a is another number for
cells of the primitive shape and for the flat cell of 36 electrons, each from one crystal of the same paper. The energy hardly depends on the order of the spins: exchange is 1e-8 Ha at rs 100 (S9 there).

    python3 gas3d/crystal.py      from the folder above: check of the sums, the fit, every published energy against the formula, and the targets
"""
import csv, math, os, sys
import numpy as np
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.dirname(HERE), HERE]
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


SIZE, B, C0, Z_INF = {'sc': 2.06, 'bcc': 5.5, 'rect-3x3x2': 1.85}, -14.5, -.365, 1.328620       # SIZE: a; Z_INF: zero-point energy of the infinite bcc crystal
bulk_energy = lambda rs: -.895929 / rs + Z_INF / rs ** 1.5 + (C0 + B / rs) / rs ** 2
CELLS = ('bcc', 27), ('bcc', 64), ('bcc', 216), ('bcc', 512), ('sc', 16), ('sc', 54), ('sc', 128), ('rect-3x3x2', 36)
if __name__ == '__main__':
    from neural import states
    Z = {}
    for cell in CELLS:
        Z[cell] = crystal(*cell); print('%-10s %3d  static %.7f  zero point %.6f  sum rule off by %.0e' % (*cell, *Z[cell]))
    rest = lambda cell, rs, e: (e - Z[cell][0] / rs - Z[cell][1] / rs ** 1.5) * rs ** 2                                # what is left of an energy in units of 1/rs^2
    new = [((c.split('_')[0], int(c.split('_')[1])), rs, v) for (c, rs, phase), v in states().items() if phase == 'crystal']; big = [q for q in new if q[0] in (('sc', 54), ('sc', 128))]
    rs = np.array([q[1] for q in big]); n = np.array([q[0][1] for q in big]); y = np.array([rest(*q[:2], q[2][1]) for q in big]); one = np.ones(len(y))
    for name, A, t in (('free constant', np.c_[one, 1 / rs, 1 / n], y), ('constant %.3f' % C0, np.c_[1 / rs, 1 / n], y - C0)):
        p = np.linalg.lstsq(A, t, rcond=None)[0]; print('%-16s %s   typical miss %.4f' % (name, ' '.join('%.3f' % v for v in p), ((t - A @ p) ** 2).sum() ** .5 / (len(y) - len(p)) ** .5))
    formula = lambda cell, r: Z[cell][0] / r + Z[cell][1] / r ** 1.5 + (C0 + B / r + SIZE[cell[0]] / cell[1]) / r ** 2
    for cell, r, v in new: print('%-10s %3d  rs %-3g  neural state %.2f, exact about %.2f, formula %.2f uHa' % (*cell, r, 1e6 * v[0], 1e6 * v[1], 1e6 * formula(cell, r)))
    out = []
    for i in sorted(byid):
        if not i.startswith('HEG3D'): continue
        a = i.split('/')[1].split('_'); cell, r = (a[0], int(a[1])), float(a[-1])
        if cell not in Z or cell[1] < 30 or r < 80: continue
        for q in sorted(byid[i], key=lambda q: q['E'])[:3]: print('%-28s %-6s %-8s %10.2f   above the formula by %6.2f uHa' % (i[6:], q['method'], q['ansatz'], 1e6 * q['E'] / cell[1], 1e6 * (q['E'] / cell[1] - formula(cell, r))))
        if cell[0] == 'bcc' or cell == ('sc', 128): out.append((i, formula(cell, r), .008 / r ** 2, 'phonons and anharmonic term' + ('; the listed energy is lower than any state can reach' if cell[0] == 'sc' else '')))
    # at rs 100, 54 electrons are still liquid and 36 are not
    out.append(('HEG3D/rect-3x3x2_36_P_18_18_100', formula(('rect-3x3x2', 36), 100.), 1e-6, 'phonons and anharmonic term; the listed states are liquids'))
    with open(HERE + '/crystals.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerow(('instance_id', 'energy', 'sigma', 'note'))
        for i, e, s, note in out: w.writerow((i, '%.8f' % e, '%.1e' % s, note))
