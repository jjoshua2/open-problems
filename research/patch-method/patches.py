"""Ground-state energy of one open rectangular patch, by spin-symmetric DMRG (block2).

python3 patches.py MODEL COUPLING LX LY MULTIPLETS [THREADS]

MODEL is j1j2 (J1 = 1, COUPLING = J2) or ss (Shastry-Sutherland, dimer bond = 1, COUPLING = J).
Appends one line to patches.jsonl: the energy at each bond dimension, the discarded weights, and the energy extrapolated to zero discarded weight.
Energies are totals with S.S.
"""
import json, shutil, sys, tempfile, time
import numpy as np


def bonds(model, g, lx, ly):
    """(site, site, coupling); sites run back and forth along the short side ly"""
    at = lambda x, y: x * ly + (ly - 1 - y if x % 2 else y)
    out = []
    for x in range(lx):
        for y in range(ly):
            for dx, dy in ((1, 0), (0, 1)):
                if x + dx < lx and y + dy < ly:
                    out.append((at(x, y), at(x + dx, y + dy), 1.0 if model == 'j1j2' else g))
            if x + 1 < lx and y + 1 < ly:
                rising, falling = (at(x, y), at(x + 1, y + 1)), (at(x, y + 1), at(x + 1, y))
                if model == 'j1j2':
                    if g:
                        out += [(*rising, g), (*falling, g)]
                elif (x + y) % 2:      # squares at even-even corners stay empty: they tile the patch, as the plaquette singlets do
                    out.append((*(rising if x % 2 else falling), 1.0))
    return out


def exact(terms, n):
    """exact diagonalization, Sz = 0, for checks up to about 20 sites"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import eigsh
    s = np.array([c for c in range(1 << n) if bin(c).count('1') == n // 2]) if n <= 16 else np.flatnonzero(
        sum((np.arange(1 << n) >> k) & 1 for k in range(n)) == n // 2)
    diag, rows, cols, vals = np.zeros(len(s)), [], [], []
    for i, j, c in terms:
        differ = ((s >> i) ^ (s >> j)) & 1 == 1
        diag += np.where(differ, -c / 4, c / 4)
        k = np.flatnonzero(differ)
        rows.append(k), cols.append(np.searchsorted(s, s[k] ^ ((1 << i) | (1 << j)))), vals.append(np.full(len(k), c / 2))
    rows.append(np.arange(len(s))), cols.append(np.arange(len(s))), vals.append(diag)
    h = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols)))).tocsr()
    return float(eigsh(h, k=1, which='SA', tol=1e-11)[0][0])


def dmrg(terms, n, top, threads=1):
    """multiplets, discarded weights and energies, largest bond dimension first.  The spin setup is that of Q-19 (branch claude-q19-dmrg-20261223)"""
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes
    scratch = tempfile.mkdtemp(prefix='patch-')
    d = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SAnySU2, n_threads=threads, stack_mem=int(2.5e9))
    d.set_symmetry_groups('U1Fermi', 'SU2', 'SU2')
    q = d.bw.SX
    d.initialize_system(n_sites=n, vacuum=q(0, 0, 0), target=q(n, 0, 0), hamil_init=False)
    ops = {'': np.eye(2), 'C': np.array([[0, 0], [1., 0]]), 'D': np.array([[0, 2 ** .5], [0, 0.]])}
    d.ghamil = d.get_custom_hamiltonian([[(q(0, 0, 0), 1), (q(1, 1, 1), 1)]] * n, [ops] * n)
    b = d.expr_builder()
    for i, j, c in terms:
        b.add_term('((C+D)2+(C+D)2)0', [i, i, j, j], -np.sqrt(3) / 2 * c)
    mpo = d.get_mpo(b.finalize(adjust_order=True), algo_type=None, iprint=0)
    ket = d.get_random_mps(tag='KET', bond_dim=100, nroots=1)

    def sweep(m, count, noise):
        e = d.dmrg(mpo, ket, n_sweeps=count, bond_dims=[m] * count, noises=[noise] * count, thrds=[1e-7] * count, iprint=0, tol=0)
        w, e = float(np.max(d._dmrg.discarded_weights[-1])), float(np.ravel(e)[0])
        print(m, noise, w, e, round(time.time() - start), flush=True)
        return m, w, e

    start = time.time()
    sweep(min(100, top), 4, 1e-4)
    for m in (200, 400, 700, 1000, 1500, 2000, 3000):
        if m < top:
            sweep(m, 2, 1e-5)
    sweep(top, 2, 1e-6)
    rows = [sweep(top, 2, 0)]
    # back down without noise: the clean way to energy against discarded weight
    rows += [sweep(int(top * f), 2, 0) for f in (0.7, 0.5, 0.35)]
    shutil.rmtree(scratch, ignore_errors=True)
    return [list(c) for c in zip(*rows)]


def limit(ws, es):
    """energy at zero discarded weight, and an error: a third of the step beyond the best energy, or of the last step in bond dimension"""
    e0 = es[0]
    if max(ws) - min(ws) > 1e-12:
        e0 = min(e0, float(np.polyfit(ws, es, 1)[1]))
    return e0, (max(es[0] - e0, es[1] - es[0], 0) + 1e-7) / 3


if __name__ == '__main__':
    model, g, lx, ly, top = sys.argv[1], float(sys.argv[2]), *map(int, sys.argv[3:6])
    threads = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    t = time.time()
    terms = bonds(model, g, lx, ly)
    ms, ws, es = dmrg(terms, lx * ly, top, threads)
    e, err = limit(ws, es)
    row = dict(model=model, g=g, lx=lx, ly=ly, energy=e, error=err, multiplets=ms, weights=ws, energies=es, seconds=round(time.time() - t))
    with open('patches.jsonl', 'a') as f:
        f.write(json.dumps(row) + '\n')
    print(row)
