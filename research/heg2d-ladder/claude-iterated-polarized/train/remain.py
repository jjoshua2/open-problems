"""How far is a trained state from the minimum over its own numbers?  python remain.py STATE.npz[@avg] ROUNDS [out.npz]
Overlaps S, curvatures D (one move, as in vmc.Curvature) and forces g from ROUNDS x 4,096 walkers in four folds; a Newton step from three folds is scored on the fourth
"""

from shared import *


def collect(f, rounds, F=4, nst=12):
    s, p = load(f)
    c = make_cfg(**json.loads(str(s['cfg'])))
    E, keys = Engine(c, p), [str(k) for k in s['keys']]
    x, mc, cap2 = s['x'][:4096], float(s['mc']), 25 * (5 / c.rs) ** 1.55
    x, _ = E.sample(p, x, mc, 60, cap2, 5)
    P, box = flat(p, keys).size, c.L * c.rs
    S, D, g, m, n, en = np.zeros((F, P, P), np.float32), np.zeros((F, P, P), np.float32), np.zeros((F, P)), np.zeros((F, P)), np.zeros(F), []
    e0 = None
    for i in range(rounds):
        k = i % F
        x, _ = E.sample(p, x, mc, nst, cap2, 1000 + 2 * i)
        e, O = E.energy(p, x)[0], E.numbers(p, x, keys)
        z, _ = E.sample(p, x, mc, 1, cap2, 1001 + 2 * i)
        d = z - x
        d -= box * np.round(d / box)
        dO = E.numbers(p, z, keys) - O
        if e0 is None:
            O0 = O.mean(0)
            e0 = np.median(e)
            w5 = 12 * np.median(abs(e - e0))
        e = np.clip(e, e0 - w5, e0 + w5)
        O = O - O0
        S[k] += O.T @ O / len(O)
        D[k] += dO.T @ dO / np.float32(2 * np.mean(d * d) * len(O))
        g[k] += (e - e0) @ O / len(O)
        m[k] += O.mean(0)
        n[k] += 1
        en.append(e.mean())
    return dict(S=S, D=D, g=g, m=m, n=n, e0=e0, en=np.array(en), keys=keys, c=c, p=p, sizes=[np.size(p[k]) for k in keys])


def merge(r, idx):
    n = r['n'][idx].sum()
    m = r['m'][idx].sum(0) / n
    e = r['en'].mean() - r['e0']
    S = r['S'][idx].sum(0) / np.float32(n) - np.outer(m, m).astype(np.float32)
    return S.astype(float), (r['D'][idx].sum(0) / np.float32(n)).astype(float), r['g'][idx].sum(0) / n - m * e


if __name__ == '__main__':
    t0 = time.time()
    f = sys.argv[1]
    r = collect(f, int(sys.argv[2]))
    c, F = r['c'], 4
    U = 1e6 / c.n
    unit = (2 * np.pi / c.L) ** 2 / (2 * c.rs**2)
    print(
        '%s: E %.2f +- %.2f, lowest wave energy %.2e Ha, %.0f s'
        % (f[-40:], r['en'].mean() * U, r['en'].std() / np.sqrt(len(r['en'])) * U, unit, time.time() - t0),
        flush=True,
    )
    sets = [np.delete(np.arange(F), k) for k in range(F)]
    tr, te = [merge(r, i) for i in sets], [merge(r, [k]) for k in range(F)]
    sc = np.sqrt(np.maximum(np.diag(tr[0][0]), 0) + 0.2**2)
    best = None
    for damp in (1e-3, 1e-2, 1e-1):
        for low in (0.5, 5, 50, 500):
            out = []
            for (S, D, g), (S2, D2, g2) in zip(tr, te):
                M = (D + low * unit * S) / sc[:, None] / sc
                M[np.diag_indices(len(M))] += damp * np.median(np.diag(M))
                q = -sl.cho_solve(sl.cho_factor(M, lower=True), g / sc) / sc
                out.append([2 * q @ g2 + q @ D2 @ q, 2 * q @ g + q @ D @ q, np.sqrt(max(0, q @ S2 @ q))])
            out = np.array(out)
            a = -(out[:, 0]).mean() * U
            print(
                'damping %.0e, lowest energy %g units: scored gain %.2f +- %.2f, on its own samples %.2f, size of the step %.2f'
                % (damp, low, a, out[:, 0].std(ddof=1) / 2 * U, -out[:, 1].mean() * U, out[:, 2].mean()),
                flush=True,
            )
    S, D, g = merge(r, np.arange(F))
    # spectrum: energies of the modes, and the force on them
    A = S / sc[:, None] / sc
    A[np.diag_indices(len(A))] += 1e-4 * np.median(np.diag(A))
    w, V = sl.eigh((D / sc[:, None] / sc), A)
    gm = V.T @ (g / sc)
    sig = np.sqrt(np.mean([(V.T @ ((merge(r, [k])[2] - g) / sc)) ** 2 for k in range(F)], 0) / (F - 1))
    print('modes by energy (units of the lowest wave), number, force^2 / noise^2, naive gain')
    e = w / unit
    b = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 1e9]
    for lo, hi in zip(b, b[1:]):
        i = (e >= lo) & (e < hi)
        if i.any():
            print(
                '  %5g to %5g: %5d   %.2f   %.2f, of it noise %.2f'
                % (lo, hi, i.sum(), (gm[i] ** 2).sum() / (sig[i] ** 2).sum(), (gm[i] ** 2 / w[i]).sum() * U, (sig[i] ** 2 / w[i]).sum() * U)
            )
    if len(sys.argv) > 3:
        np.savez(sys.argv[3], w=w, V=V.astype(np.float32), gm=gm, sig=sig, sc=sc, keys=np.array(r['keys']), sizes=np.array(r['sizes']), unit=unit)
    print('%.0f s' % (time.time() - t0))
