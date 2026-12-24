"""Kinetic gap of selected configs at several FD steps, using the reference NumPy evaluator (no JAX, low memory).
Also gradient norm by central differences, distance to the nearest node along random lines, and sign changes.
usage: kgap_fd_np.py STATE"""
import numpy as np, json, sys, os, glob, importlib.util, resource, time
R = '../heg-periodic-fields/'
def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path); o = importlib.util.module_from_spec(spec); spec.loader.exec_module(o); return o
which = sys.argv[1]
INST = dict(model='HEG3D', lattice='sc', params=dict(N_up=7, N_dn=7, rs=30))
if which == 'star':
    mod = module(R + 'shells/state3.py', 'st3'); p = dict(np.load(R + 'shells/star14_30.npz'))
else:
    mod = module(R + 'modes/state.py', 'modes'); p = dict(np.load(R + 'modes/cycle-14_30.npz'))
fn = mod.make(INST, np)
def lp(x):
    s, l = fn(p, np.asarray(x, float)); return float(s), float(l)
top = json.load(open('kgap_top.json'))[which][:10]
fs = sorted(glob.glob(f'blocks_{which}/block_*.npz'))
G = np.concatenate([np.load(f)['eloc'] - np.load(f)['kgrad'] for f in fs], 1)
flat_idx = np.argsort(np.abs(G.ravel() - np.median(G)))[:10]
sel = [(r['block'], r['chain'], r['slot'], 'worst') for r in top]
for i in flat_idx:
    c, t = np.unravel_index(i, G.shape); sel.append((int(t // 4), int(c), int(t % 4), 'median'))
hs = [1e-4, 5e-5, 2.5e-5, 1e-5, 1e-3]
E = np.eye(42)
rng = np.random.default_rng(1)
out = []
for b, c, s, kind in sel:
    z = np.load(f'blocks_{which}/block_{b:04d}.npz')
    x = z['x'][c, s].astype(float)
    sg0, l0 = lp(x)
    rec = dict(kind=kind, block=b, chain=c, slot=s, stored_gap=float(z['eloc'][c, s] - z['kgrad'][c, s]), stored_eloc=float(z['eloc'][c, s]),
               logpsi=l0, sign=sg0, V_Ha=float(z['V'][c, s]))
    # gradient by central differences, h=1e-6 (checked vs 1e-5)
    for hg in (1e-5, 1e-6):
        g = np.array([(lp(x + hg * E[i])[1] - lp(x - hg * E[i])[1]) / (2 * hg) for i in range(42)])
        rec[f'grad_norm_h{hg:g}'] = float(np.sqrt((g**2).sum())); rec[f'max_abs_grad_h{hg:g}'] = float(np.abs(g).max())
        if hg == 1e-6: g2 = float((g**2).sum()); gg = g
    rec['kgrad_recomputed'] = float(1e6 / 14 * (rec['V_Ha'] + 0.5 * g2))
    rec['kgrad_stored'] = float(z['kgrad'][c, s])
    for h in hs:
        vals = np.array([[lp(x + h * E[i])[1], lp(x - h * E[i])[1]] for i in range(42)])
        signs = [lp(x + h * E[i])[0] != sg0 or lp(x - h * E[i])[0] != sg0 for i in range(42)]
        lap = (vals[:, 0] + vals[:, 1] - 2 * l0).sum() / h**2
        rec[f'gap_h{h:g}'] = float(1e6 / 14 * (-0.5 * lap - g2))
        rec[f'eloc_h{h:g}'] = float(1e6 / 14 * (rec['V_Ha'] - 0.5 * (lap + g2)))
        rec[f'n_stencil_sign_changes_h{h:g}'] = int(sum(signs))
        # per-direction second derivative, largest positive
        d2 = (vals[:, 0] + vals[:, 1] - 2 * l0) / h**2
        rec[f'max_d2_h{h:g}'] = float(d2.max()); rec[f'argmax_d2_h{h:g}'] = int(d2.argmax())
    # Laplacian from central differences of the FD gradient (h=1e-5)
    for h in (1e-5,):
        lapg = 0.
        for i in range(42):
            gp = np.array([(lp(x + h * E[i] + 1e-6 * E[j])[1] - lp(x + h * E[i] - 1e-6 * E[j])[1]) / 2e-6 for j in (i,)])
            gm = np.array([(lp(x - h * E[i] + 1e-6 * E[j])[1] - lp(x - h * E[i] - 1e-6 * E[j])[1]) / 2e-6 for j in (i,)])
            lapg += (gp[0] - gm[0]) / (2 * h)
        rec['gap_gradlap'] = float(1e6 / 14 * (-0.5 * lapg - g2))
    # distance to nearest node along the steepest-gradient direction and random directions: scan sign changes
    def node_dist(direction, tmax=3.0, n=300):
        direction = direction / np.linalg.norm(direction)
        for sgn in (1, -1):
            prev = sg0
            for t in np.linspace(tmax / n, tmax, n):
                s2 = lp(x + sgn * t * direction)[0]
                if s2 != prev: return float(t)
        return None
    dn = node_dist(gg)
    rec['node_dist_along_grad'] = dn
    ds = [node_dist(rng.normal(size=42), n=150) for _ in range(6)]
    rec['node_dist_random_dirs'] = ds
    out.append(rec)
    print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
json.dump(out, open(f'kgap_fd_np_{which}.json', 'w'), indent=1)
print('maxrss MB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
