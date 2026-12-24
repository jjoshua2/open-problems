"""A Q-15 state (Slater-Jastrow-backflow with a three-body factor, fcc cells) written in the numbers of qmbl-gas-rounds: round 0 holds it, everything else starts at zero.
python fromq.py Q15.npz INSTANCE.json SHAPE.npz - OUT.npz [walkers]"""
import sys; sys.path.insert(0, '.')
from carry import *
from state import contact
q, inst, out = dict(np.load(sys.argv[1])), json.load(open(sys.argv[2])), sys.argv[4]
walkers = int(sys.argv[5]) if len(sys.argv) > 5 else 512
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
    print('pair function: largest misfit %.4f, beyond 0.6 rs %.4f' % (abs(A @ u[-1] - f).max(), abs(A @ u[-1] - f)[r > 0.6].max()))
p['u0'] = np.array(u)
for k in range(1, R): p[f'u{k}'] = np.zeros((ch, K))
p['c'], p['b'], p['cs'], p['bs'] = q['pc'] * n, np.zeros(sh), np.array([0 * q['ps'], q['ps'] * n])[:, : sh if downs else 0], np.zeros((2, sh if downs else 0))
gl = np.asarray(radial(jnp.asarray(r), reach, G, first)) * (r < reach)[:, None]
wg = np.where(r < 0.3, 0.05, 1.0) * r**2
fit = lambda f: np.linalg.lstsq(np.concatenate([gl * wg[:, None], 1e-3 * np.eye(G)]), np.concatenate([f * wg, np.zeros(G)]), rcond=None)[0]
names = ('eta_same', 'eta_opp')[:ch]
e = [fit(poly(q[k])) for k in names]
print('backflow: largest misfit of eta r %.4f of %.4f' % (max(abs((gl @ a - poly(q[k])) * r).max() for a, k in zip(e, names)), max(abs(poly(q[k]) * r).max() for k in names)))
p['e0'] = np.concatenate(e)
P = np.array([fit((x - 1) ** 3 * x**k) for k in range(4)]); P = np.kron(np.eye(ch), P)
M = P.T @ (q['T'][: 4 * ch, : 4 * ch] * rs**2) @ P  # V in bohr there, in rs here
i, j = np.triu_indices(ch * G); p['V0'] = np.where(i == j, 1, 2) * M[i, j]
for k in range(R):
    N, M_ = ch * G, ch * L
    p |= {f'{a}{k}': np.zeros(v) for a, v in dict(h=N, H=N * (N + 1) // 2, V=N * (N + 1) // 2, W=M_ * (M_ + 1) // 2, e=N, E=(N, N), B=(M_, N), C=(N, N), A=(N, N), L=(N, N)).items() if f'{a}{k}' not in p}
p['top'], p['first'], p['reach'], p['t'], p['wide'] = np.tile([2.0, 1.0], (R, 1)), np.array(first), np.array(reach), np.array([0.0, 0, 0]), np.array(1.0)
p |= seen(p, 0); p['cq'] = np.zeros((len(LIFT_B) if downs else 0, len(LIFT_S)))
wv = [orbitals(c, m) for m in (ups, downs) if m]; most = max(map(len, wv)); p['wave'] = np.stack([np.concatenate([v, np.zeros((most - len(v), *v.shape[1:]))]) for v in wv])
rng = np.random.default_rng(0); y = (rng.random((walkers, n, 3)) * c.box).reshape(walkers, -1) * rs
E = Engine(inst, p); tau, t0 = 0.01 * rs**2, time.time()
for k in range(60):
    y, l, ac = E.sample(p, y, tau, 10, k, drift=0); tau *= np.exp(ac - 0.45)
    if k % 10 == 9: e = E.energy(p, y)[0] / n * 1e6; print(k, 'E %.1f +- %.1f median %.1f sd %.1f lnpsi %.1f acc %.2f tau/rs2 %.4f t %.0f' % (e.mean(), e.std() / walkers**.5, np.median(e), e.std(), l.mean(), ac, tau / rs**2, time.time() - t0), flush=True)
h = E.means(p, y)[0]
for k in range(R): p[f'h{k}'] = h[k][: ch * G]
np.savez(out, instance=json.dumps(inst), x=y, tau=tau, **{'p_' + k: np.asarray(v) for k, v in p.items()})
