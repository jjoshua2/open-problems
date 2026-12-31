"""Mean-field (unrestricted Hartree-Fock) energy of the Hubbard cells of the record book: the unit in which the errors of better states are compared.

H = -t1 sum_nn - t2 sum_nnn + U sum n_up n_down. Every cell is started from a uniform antiferromagnet, from stripes of several lengths along both axes, and from
random fields. The lowest energy is kept, so the result is an upper bound to the lowest mean-field energy.

    python3 uhf.py ID [ID ...]        one cell, with every start
    python3 uhf.py all                 every cell up to 400 sites with U > 0, four at a time, into uhf.csv"""
import csv, json, math, multiprocessing, sys, time

import numpy as np

CELLS = {x['instance_id']: x for x in json.load(open('data/qmbl.json'))['instances'] if x['model'] == 'Hubbard'}


def lattice(x):
    """sites, and the two cell vectors with their boundary signs (0 = open)"""
    n, name, b = x['n_sites'], x['lattice'], x['boundary']
    sign = {'P': 1, 'A': -1, 'O': 0}
    if name.startswith('rectangular'):
        ly, lx = sorted(int(v) for v in name.split('-')[1].split('x'))
        # the first letter belongs to the short side, as in 4x16 with PO: periodic around, open along
        by, bx = (b, b) if len(b) == 1 else (b[0], b[1])
    elif name == 'chain':
        lx, ly, bx, by = n, 1, b, 'O'
    elif name == 'square' and round(n ** .5) ** 2 == n:
        lx = ly = round(n ** .5)
        by, bx = (b, b) if len(b) == 1 else (b[0], b[1])
    elif name == 'square':
        m = round((n / 2) ** .5)
        assert 2 * m * m == n and b == 'P'
        sites = [(i, j) for i in range(2 * m) for j in range(-m, m) if 0 <= i + j < 2 * m and 0 <= i - j < 2 * m]
        return sites, ((m, m), 1), ((m, -m), 1)
    else:
        raise ValueError(name)
    return [(i, j) for i in range(lx) for j in range(ly)], ((lx, 0), sign[bx]), ((0, ly), sign[by])


def hopping(x):
    p = x['params']
    sites, (a, sa), (b, sb) = lattice(x)
    index = {s: k for k, s in enumerate(sites)}
    det = a[0] * b[1] - a[1] * b[0]
    h = np.zeros((len(sites),) * 2)

    def add(k, s, t):
        # wrap s back into the cell, with the sign of every wall that was crossed
        for na in (0, 1, -1, 2, -2):
            for nb in (0, 1, -1, 2, -2):
                q = (s[0] - na * a[0] - nb * b[0], s[1] - na * a[1] - nb * b[1])
                if q in index:
                    w = sa ** abs(na) * sb ** abs(nb)
                    if w and not (index[q] == k):
                        h[k, index[q]] -= t * w
                    return

    t1, t2 = p.get('t1', 1), p.get('t2', 0)
    for s, k in index.items():
        near = [(1, 0), (-1, 0)] + ([] if x['lattice'] == 'chain' else [(0, 1), (0, -1)])
        for d in near:
            add(k, (s[0] + d[0], s[1] + d[1]), t1)
        if t2 and x['lattice'] != 'chain':
            for d in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                add(k, (s[0] + d[0], s[1] + d[1]), t2)
    assert np.allclose(h, h.T)
    return np.array(sites), h


def solve(h, u, nup, ndn, n0, steps=250, tol=1e-7):
    """self-consistent densities from a start n0 = (up, down), with Anderson mixing"""
    v = np.concatenate(n0)
    n = len(h)
    X, F, last = [], [], 9.
    for it in range(steps):
        out, e = [], 0.
        for s, occ in ((0, nup), (1, ndn)):
            w, c = np.linalg.eigh(h + np.diag(u * v[(1 - s) * n:(2 - s) * n]))
            out.append((c[:, :occ] ** 2).sum(1))
            e += np.einsum('ik,ij,jk', c[:, :occ], h, c[:, :occ], optimize=True)
        out = np.concatenate(out)
        e += u * (out[:n] * out[n:]).sum()          # energy of the determinant itself, a true upper bound
        f = out - v
        X.append(v); F.append(f)
        X, F = X[-6:], F[-6:]
        if abs(f).max() < 1e-5 or (it > 30 and abs(e - last) < tol * n and abs(f).max() < 1e-3):
            break
        last = e
        if len(F) > 1 and it > 5:
            dF = np.array([F[k + 1] - F[k] for k in range(len(F) - 1)]).T
            dX = np.array([X[k + 1] - X[k] for k in range(len(X) - 1)]).T
            g = np.linalg.lstsq(dF, f, rcond=1e-8)[0]
            v = v + .4 * f - (dX + .4 * dF) @ g
        else:
            v = v + .5 * f
        v = np.clip(v, 0, 1)
    return e, out, it


def starts(sites, nup, ndn, rng, u):
    n = len(sites)
    r0, x, y = (nup + ndn) / n, sites[:, 0], sites[:, 1]
    lx, ly = x.max() + 1, y.max() - y.min() + 1
    af, m, hole = (-1.) ** (x + y), min(.45, .08 * u) * min(1, r0, 2 - r0), 1 - r0
    yield (r0 / 2 + m * af, r0 / 2 - m * af)
    if hole and u > 0:
        for z, l in ((x, lx), (y, ly)):
            for k in range(1, l // 4 + 1):
                if l < 4 or not .4 <= abs(hole) * l / k <= 1.3:      # holes per site of a line
                    continue
                q = math.pi * k * 2 / l          # k charge lines, k/2 spin periods: the staggered field changes sign at every line
                for shift in (0., .5):
                    s = np.cos(q / 2 * (z + shift)) if k % 2 == 0 else np.sign(np.cos(q / 2 * (z + shift)))
                    d = .5 * hole * np.cos(q * (z + shift))
                    yield (np.clip(r0 / 2 + d / 2 + m * af * s, .02, .98), np.clip(r0 / 2 + d / 2 - m * af * s, .02, .98))
    for _ in range(2):
        a, b = rng.random(n), rng.random(n)
        yield (nup / n + .3 * (a - .5) + .5 * m * af, ndn / n + .3 * (b - .5) - .5 * m * af)


def energy(i, seed=1, verbose=False):
    x = CELLS[i]
    p = x['params']
    nup, ndn = (p['Nf'], p['Nf']) if 'Nf' in p else (p['Nup'], p['Ndn'])
    sites, h = hopping(x)
    best = None
    for n0 in starts(sites, nup, ndn, np.random.default_rng(seed), p['U']):
        e, dens, it = solve(h, p['U'], nup, ndn, n0)
        if verbose:
            print('   %.6f after %d' % (e / len(h), it))
        if best is None or e < best[0] - 1e-7:
            best = e, dens
    n = len(h)
    return best[0] / n, best[1][:n], best[1][n:]


def row(i):
    t = time.time()
    e, a, b = energy(i)
    return i, e, abs(a - b).max() / 2, (a + b).min(), (a + b).max(), time.time() - t


if __name__ == '__main__' and sys.argv[1:] == ['all']:
    ids = sorted((i for i, x in CELLS.items() if x['params']['U'] > 0 and x['n_sites'] <= 400 and 'V1' not in x['params']), key=lambda i: CELLS[i]['n_sites'])
    with multiprocessing.Pool(4) as pool, open('uhf.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('instance_id mean_field largest_moment lowest_density highest_density'.split())
        for i, *v, t in pool.imap(row, ids):
            w.writerow([i, *('%.6f' % a for a in v)])
            f.flush()
            print('%-50s %.6f %.0f s' % (i, v[0], t), flush=True)
elif __name__ == '__main__':
    for i in sys.argv[1:]:
        e, a, b = energy(i, verbose=True)
        print('%-50s %.6f  largest moment %.3f, density from %.3f to %.3f' % (i, e, abs(a - b).max() / 2, (a + b).min(), (a + b).max()))
