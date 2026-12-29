"""What a trained small cell teaches about the pair amplitude: trained / theory as a smooth function of q and of the pair's energy D = d + d', for unlike and like spins (5 numbers each).
D in units of kF^2, x = D / (1 + D): ratio = a0 + a1 q + a2 q^2 + a3 x + a4 q x for unlike and a0 + a1 q for like spins, with q in kF, up to 3.5.
usage: carry.py lattice N_up rs trained.txt qJ qS dL q3 [ratio.txt to write | ratio.txt to test with ?]"""
import sys, itertools, numpy as np
from derive import Cell, contact, three
KF = (2.25 * np.pi) ** (1 / 3)
USE = [0, 1, 2, 3, 4], [0, 1]                                       # terms for unlike and like spins: more of them do not carry to other sizes for like spins
def terms(q, D): q = np.minimum(q / KF, 3.5); x = D / KF ** 2; x = x / (1 + x); return np.stack(np.broadcast_arrays(np.ones_like(x), q, q * q, x, q * x), -1)
def apply(c, a):
    """multiplies the amplitudes of the cell c by the ratio a = (unlike, like)"""
    for i in range(len(c.stars)): D = np.add.outer(c.d[i], c.d[i]) * c.b ** 2 / 2; F = terms(c.q[i], D); c.amp[i] = c.amp[i] * (F @ a[0]); c.amp_like[i] = c.amp_like[i] * (F @ a[1])
def read(c, file, q3):
    n = sum(q2 <= q3 * c.scale_q * (1 + 1e-9) for q2, _ in c.stars); legs = three.Legs(c, n); p = {}; y = np.zeros(2 * legs.m); f = np.zeros((2, c.nJ, 4))
    for line in open(file):
        w = line.split()
        if w[0] == 'L': p[tuple(map(int, w[1:7]))] = float(w[7])
        elif w[0] in ('3v', '3a'): a, b = [int(v) // 100 * legs.n + int(v) % 100 for v in w[1:3]]; y[legs.table[a, b] + (legs.m if w[0] == '3a' else 0)] = float(w[3])
        elif w[0] in 'UYST' and int(w[2]) < c.nJ: f[int(w[1]), int(w[2]), 'UYST'.index(w[0])] = float(w[3])
    return p, three.room(c, legs, y), f
def rows(c, file, q3):
    """theory (times the 5 terms), trained amplitude and weight in uHa per electron of every pair excitation"""
    p, (more, more_like), f = read(c, file, q3); many = np.bincount(c.star); unit = c.b ** 2 / 2 / c.rs ** 2 / c.N ** 3 * 1e6; ct = contact(c.q, c.radius) * 3 / 4 / np.pi * c.rs; full = [[], []]; F, T, W = [], [], []
    for t in (0, 1):
        for i in range(c.nJ):
            X, Y = np.meshgrid(c.d[i], c.d[i], indexing='ij'); full[t].append(sum(a * b for a, b in zip(f[t, i], c.basis(i, X, Y))) + (.25 + .25 * t) * ct[i] + (more_like, more)[t][i])
    for i in range(c.nJ):
        G = np.array(c.stars[i][1]); k = c.k[i]
        for a in range(len(k)):
            for e in range(len(k)):
                K, l = k[a] + G, -k[e]; L = l - G; z = L - k[a]; one, two = sorted([(k[a] @ k[a], K @ K), (l @ l, L @ L)]); full[1][i][a, e] += p.get((one[0], two[0], one[1], two[1], G @ G, z @ z), 0.)
        D = np.add.outer(c.d[i], c.d[i]); F.append((terms(c.q[i], D * c.b ** 2 / 2) * c.amp[i][..., None]).reshape(-1, 5)); T.append(full[1][i].ravel()); W.append(D.ravel() * many[i] * unit)
    un = tuple(map(np.concatenate, (F, T, W))); F, T, W = [], [], []; E = c.waves[c.up:]
    for a in range(c.up):
        for b in range(a):
            k, l = c.sea[a], c.sea[b]; L = k + l - E; q, r = E - k, L - k; ok = ((L ** 2).sum(1) > c.fermi) & ((q * q).sum(1) <= c.far) & ((r * r).sum(1) <= c.far); q, r = q[ok], r[ok]
            sq, sr = c.star[c.at[tuple(q.T)]], c.star[c.at[tuple(r.T)]]; ok = (sq < c.nJ) & (sr < c.nJ); q, r, sq, sr = q[ok], r[ok], sq[ok], sr[ok]; D = 2 * ((q * q).sum(1) + q @ (k - l)); g, t = 0., 0.
            for v, st, sign in ((q, sq, 1.), (r, sr, -1.)):
                at = c.at[tuple(v.T)]; i1, i2 = c.where[0, at, a], c.where[1, at, b]; A = np.array([c.amp_like[i][x, y] for i, x, y in zip(st, i1, i2)]); B = np.array([full[0][i][x, y] for i, x, y in zip(st, i1, i2)]); g = g + sign * terms(c.q[st], D * c.b ** 2 / 2) * A[:, None]; t = t + sign * B
            F.append(g); T.append(t); W.append(D * unit / 2 * 2)                                                  # every final pair appears twice; two spins
    return un, tuple(map(np.concatenate, (F, T, W)))
if __name__ == '__main__':
    lattice, up, rs, file, qJ, qS, dL, q3 = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], *map(float, sys.argv[5:9]); c = Cell(lattice, up, up, rs, qJ, qS, dL); test = [np.loadtxt(f[1:]) for f in sys.argv[9:] if f[0] == '?']; out = []
    for name, (F, T, W), t in zip(('unlike', 'like'), rows(c, file, q3), (0, 1)):
        s = np.sqrt(W)[:, None]; a = np.zeros(5); a[USE[t]] = np.linalg.lstsq(F[:, USE[t]] * s, T * s[:, 0], rcond=1e-8)[0]; loss = lambda a: (W * (T - F @ a) ** 2).sum(); out.append(a); print('%s %d rs %g %-6s size %.0f, theory against trained %.1f, own ratio leaves %.1f' % (lattice, up, rs, name, (W * T * T).sum(), loss(np.eye(5)[0]), loss(a)), *['carried ratio leaves %.1f' % loss(b[t]) for b in test], '| ratio', np.round(a, 3).tolist())
    for f in sys.argv[9:]:
        if f[0] != '?': np.savetxt(f, out)
