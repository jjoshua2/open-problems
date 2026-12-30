"""A Q-15 state (Slater-Jastrow-backflow with a three-body factor, fcc cells) written in the numbers of qmbl-gas-rounds: round 0 holds it, everything else starts at zero.
python fromq.py Q15.npz INSTANCE.json OUT.npz [--teach TRAINED.npz PLAIN.npz]: with --teach plus what training changed in another cell."""
import sys; sys.path.insert(0, '.')
from carry import *
from state import contact


def plain(q, inst, _=False):  # quiet when _
    ups, downs, rs = int(inst['params']['N_up']), int(inst['params']['N_dn']), float(inst['params']['rs']); n = ups + downs
    c = Cell(inst['lattice'], n); rc = c.rc; ch = 2 if downs else 1
    K, sh, G, L, R, first, reach = int(np.ceil(rc / STEP)) + 1, len(q['pc']), 6, 3, 2, 1, min(4.0, rc)  # radial functions, shells, sums, tensors, rounds; centres from 0.5 rs on
    r = np.linspace(0.01, rc, 800); x = r / rc
    poly = lambda a: (x - 1) ** 3 * np.polyval(a[::-1], x)
    p = {}
    w = np.where(r < 0.3, 0.02, 1.0) * r
    A = np.asarray(radial(jnp.asarray(r), rc, K)); u = []
    for a, eq, sg in ((q['u_same'], True, 1), (q['u_opp'], False, -1))[:ch]:
        f = poly(a) - np.asarray(contact(jnp.asarray(r), rc, rs, 3, eq))
        u.append(np.linalg.lstsq(np.concatenate([A * w[:, None], 1e-3 * np.diff(np.eye(K), 2, axis=0)]), np.concatenate([f * w, np.zeros(K - 2)]), rcond=None)[0])
        _ or print('pair function: largest misfit %.4f, beyond 0.6 rs %.4f' % (abs(A @ u[-1] - f).max(), abs(A @ u[-1] - f)[r > 0.6].max()))
    p['u0'] = np.array(u)
    for k in range(1, R): p[f'u{k}'] = np.zeros((ch, K))
    p['c'], p['b'], p['cs'], p['bs'] = q['pc'] * n, np.zeros(sh), np.array([0 * q['ps'], q['ps'] * n])[:, : sh if downs else 0], np.zeros((2, sh if downs else 0))
    gl = np.asarray(radial(jnp.asarray(r), reach, G, first)) * (r < reach)[:, None]
    wg = np.where(r < 0.3, 0.05, 1.0) * r**2
    fit = lambda f: np.linalg.lstsq(np.concatenate([gl * wg[:, None], 1e-3 * np.eye(G)]), np.concatenate([f * wg, np.zeros(G)]), rcond=None)[0]
    names = ('eta_same', 'eta_opp')[:ch]
    e = [fit(poly(q[k])) for k in names]
    _ or print('backflow: largest misfit of eta r %.4f of %.4f' % (max(abs((gl @ a - poly(q[k])) * r).max() for a, k in zip(e, names)), max(abs(poly(q[k]) * r).max() for k in names)))
    p['e0'] = np.concatenate(e)
    P = np.array([fit((x - 1) ** 3 * x**k) for k in range(4)]); P = np.kron(np.eye(ch), P)
    M = P.T @ (q['T'][: 4 * ch, : 4 * ch] * rs**2) @ P  # V in bohr there, in rs here
    i, j = np.triu_indices(ch * G); p['V0'] = np.where(i == j, 1, 2) * M[i, j]
    for k in range(R):
        N, M_ = ch * G, ch * L
        p |= {f'{a}{k}': np.zeros(v) for a, v in dict(h=N, H=N * (N + 1) // 2, V=N * (N + 1) // 2, W=M_ * (M_ + 1) // 2, e=N, E=(N, N), B=(M_, N), C=(N, N), A=(N, N), L=(N, N)).items() if f'{a}{k}' not in p}
    p['top'], p['first'], p['reach'], p['t'], p['wide'] = np.tile([2.0, 1.0], (R, 1)), np.array(first), np.array(reach), np.array([0.0, 0, 0]), np.array(1.0)
    p |= seen(p, 0)
    p['cq'] = np.zeros((len(LIFT_B) if downs else 0, len(LIFT_S)))
    wv = [orbitals(c, m) for m in (ups, downs) if m]; most = max(map(len, wv)); p['wave'] = np.stack([np.concatenate([v, np.zeros((most - len(v), *v.shape[1:]))]) for v in wv])
    c.n = n
    return p, c

def teach(p, c, rs, trained, source):  # adds what training changed in another cell: trained state minus the plain state it came from. Numbers in log psi grow like sqrt(rs), moves stay
    s, i0, t = load(trained); t = complete(t); m, rs0 = i0['params'], float(i0['params']['rs'])
    b, c0 = plain(dict(np.load(source)), i0, True); b = complete(b); g = np.sqrt(rs / rs0); ch, L0, L1 = len(p['u0']), len(b['c']), len(p['c'])
    assert ch == len(t['u0']) and t['e0'].shape == p['e0'].shape
    r = np.linspace(0.02, c.rc, 400); K0, K1 = t['u0'].shape[1], p['u0'].shape[1]; value = np.asarray(radial(jnp.asarray(np.minimum(r, c0.rc)), c0.rc, K0))
    A = np.concatenate([np.asarray(radial(jnp.asarray(r), c.rc, K1)) * r[:, None], 1e-5 * np.diff(np.eye(K1), 2, axis=0)])
    grid = lambda d: d if not d.shape[-1] else np.apply_along_axis(lambda v: np.interp(np.sqrt(c.shells[:L1]), np.sqrt(c0.shells[:L0]), v), -1, d)
    for k in p:
        a = k.rstrip('0123456789')
        if a == 'u':
            p[k] = p[k] + g * np.array([d if c.rc == c0.rc else np.linalg.lstsq(A, np.concatenate([value @ d * r, np.zeros(K1 - 2)]), rcond=None)[0] for d in t[k] - b[k]])
        elif k in ('c', 'cs', 'b', 'bs'):
            p[k] = p[k] + grid(t[k] - b[k]) * (g if k[0] == 'c' else 1)
        elif k == 'cq' or a in ('H', 'V', 'W'):
            p[k] = p[k] + g * (t[k] - b[k])
        elif k[-1].isdigit() and a in ('e', 'E', 'B', 'C', 'A', 'L'):
            p[k] = p[k] + t[k] - b[k]
    x = s['x'][:256]; E = Engine(i0, t); h = E.means(t, x)[0]
    p |= {f'h{k}': t[f'h{k}'] for k in range(len(t['top']))}
    return p, {f'h{k}': t[f'h{k}'] - h[k][: t['e0'].size] for k in range(len(t['top']))}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('q15'); ap.add_argument('instance'); ap.add_argument('out'); ap.add_argument('--walkers', type=int, default=256)
    ap.add_argument('--teach', nargs=2, metavar=('TRAINED', 'PLAIN'), help='a trained state and the plain state of its cell'); ap.add_argument('--seconds', type=float, default=150)
    a = ap.parse_args(); inst, walkers = json.load(open(a.instance)), a.walkers; p, c = plain(dict(np.load(a.q15)), inst); n, rs = c.n, float(inst['params']['rs']); off = None
    p0 = p
    if a.teach: p, off = teach(p, c, rs, *a.teach)
    rng, t0 = np.random.default_rng(0), time.time(); x = (rng.random((walkers, n, 3)) * c.box).reshape(walkers, -1) * rs
    tau, first = 0.01 * rs**2, 0  # with --teach the samples come to rest in a state close by first: the trained one of the same cell, or the plain one
    if a.teach:
        s, i0, _ = load(a.teach[0])
        if i0['params']['N_up'] == inst['params']['N_up'] and i0['params']['N_dn'] == inst['params']['N_dn']:
            x = np.resize(s['x'], (walkers, x.shape[1])) * rs / float(i0['params']['rs']); tau = 0.05 * float(s['tau']) * (rs / float(i0['params']['rs']))**1.5
        else:
            E = Engine(inst, complete(p0))
            while time.time() - t0 < a.seconds / 2: x, l, ac = E.sample(p0, x, tau, 10, first, drift=0); tau *= np.exp(ac - 0.45); first += 1
            print('plain state: E %.1f +- %.1f' % tuple(f(E.energy(complete(p0), x)[0] / n * 1e6) for f in (np.mean, lambda e: e.std() / walkers**.5)), flush=True)
    E, k = Engine(inst, p), 0
    while time.time() - t0 < a.seconds:
        x, l, ac = E.sample(p, x, tau, 10, k, drift=0); tau *= np.exp(ac - 0.45); k += 1
        if k > (5 if a.teach else 30):  # near rest: moves along the drift are faster
            x, l, ad = E.sample(p, x, T, 10, 10**6 + k); T *= np.exp(ad - 0.6)
        else: T = tau
        if k in (3, 6, 12) and (off is None or a.teach): h = E.means(p, x)[0]; p |= {f'h{q}': h[q][: p['e0'].size] + (off[f'h{q}'] if off else 0) for q in range(len(p['top']))}; E = Engine(inst, p)
        if k % 10 == 0 or k == 2: e = E.energy(p, x)[0] / n * 1e6; print(k, 'E %.1f +- %.1f median %.1f sd %.1f lnpsi %.1f acc %.2f tau/rs2 %.4f t %.0f' % (e.mean(), e.std() / walkers**.5, np.median(e), e.std(), l.mean(), ac, T / rs**2, time.time() - t0), flush=True)
    np.savez(a.out, instance=json.dumps(inst), x=x, tau=T, **{'p_' + k: np.asarray(v) for k, v in p.items()})
