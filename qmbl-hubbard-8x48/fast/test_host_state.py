"""The fast host state against the original one, driven like the verifier's sampler.
usage: python test_host_state.py <start.occ or rand> <proposals> <seed> [n_chains] [seconds]"""
import importlib.util, json, pathlib, sys, time
import numpy as np
here = pathlib.Path(__file__).resolve().parent
def mod(name, p):
    s = importlib.util.spec_from_file_location(name, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
new, old = mod("new_hs", here / "host_state.py"), mod("old_hs", here.parent / "host_state.py")
if "--py" in sys.argv: sys.argv.remove("--py"); new._dot = np.dot
inst = json.load(open(here.parent / "instance.json")); ck = str(here.parent / "state.npz")
f, g = new.build(ck, inst), old.build(ck, inst)
start, T, rng = sys.argv[1], int(sys.argv[2]), np.random.default_rng(int(sys.argv[3]))
nc = int(sys.argv[4]) if len(sys.argv) > 4 else 64; cap = float(sys.argv[5]) if len(sys.argv) > 5 else 50
ref = lambda y: np.concatenate([g(y[i:i + 63]) for i in range(0, len(y), 63)])        # its uncached path
# The orbitals' symmetry makes some proposals exact zeros of the wave function. There log|psi| is rounding noise (about
# -35 below its neighbours) in any evaluation, so proposals are compared as amplitudes, in units of the current one.
def amp(l, l0): return np.exp(l.real - l0.real) * np.cos(l.imag - l0.imag)
def dist(a, b): return max(np.abs(a.real - b.real).max(), (np.abs((a.imag - b.imag + np.pi) % (2 * np.pi) - np.pi)).max())
nn = np.array([(i, j) for i, j, s in old._square_bonds(8, 48)[0]]); cl = np.concatenate([nn, nn + 384])
if start == "rand":
    x = np.zeros((nc, 768), np.int8)
    for c in range(nc):
        for s in (0, 1): x[c, s * 384 + rng.permutation(384)[:176]] = 1
else: x = np.fromfile(start, np.int8).reshape(-1, 768)[-nc:].copy()
lp = f(x); worst = dist(lp, ref(x)); t0 = time.time(); acc = 0
for t in range(T):
    y = x.copy(); cor = np.zeros(nc)
    for c in range(nc):
        if rng.random() < .25:
            a = rng.integers(384); b = (a + rng.integers(1, 384)) % 384
            for o in (0, 384): y[c, o + a], y[c, o + b] = x[c, o + b], x[c, o + a]
        else:
            m = np.flatnonzero(x[c, cl[:, 0]] != x[c, cl[:, 1]]); a, b = cl[rng.choice(m)]
            y[c, a], y[c, b] = x[c, b], x[c, a]
            cor[c] = np.log(len(m) / (y[c, cl[:, 0]] != y[c, cl[:, 1]]).sum())
    l = f(y); r = ref(y); worst = max(worst, np.abs((amp(l, lp) - amp(r, lp)) / np.maximum(1, np.abs(amp(r, lp)))).max())
    ok = rng.random(nc) < np.exp(np.minimum(0, 2 * (l.real - lp.real) + cor)); acc += ok.sum()
    x[ok] = y[ok]; lp = np.where(ok, l, lp)
    if t % 50 == 0: drift = max(globals().get('drift', 0.0), dist(lp, ref(x)))
    if time.time() - t0 > cap: break
print(f"{start}: {t + 1} calls x {nc} chains, acceptance {acc / nc / (t + 1):.3f}, worst relative amplitude error {worst:.2e}, worst log psi error on the chains {drift:.2e}")
ke, ko = new.make_kernel(None, inst), old.make_kernel(None, inst)
k = min(nc, 8); print(f"local energy, {k} rows: worst |difference| {np.abs(ke(None, x[:k]) - ko(None, x[:k])).max():.2e}")
# the verifier's checks send neighbours of one configuration in rows of 64, between sampler calls
i = np.flatnonzero(x[0, nn[:, 0]] != x[0, nn[:, 1]])[:64]; z = np.repeat(x[:1], len(i), 0)
for r, q in enumerate(i): z[r, nn[q, 0]], z[r, nn[q, 1]] = x[0, nn[q, 1]], x[0, nn[q, 0]]
print(f"neighbour batch: worst |difference| {dist(f(z), ref(z)):.2e}; after it, chains again {dist(f(x), ref(x)):.2e}")
z = []                                    # a generic estimator's batch: every hop of several configurations, one after another
for c in range(min(nc, 3)):
    z.append(x[c])
    for o in (0, 384):
        for a, b in nn:
            if x[c, o + a] != x[c, o + b]: y = x[c].copy(); y[o + a], y[o + b] = x[c, o + b], x[c, o + a]; z.append(y)
z = np.array(z); t0 = time.time(); l = f(z); t1 = time.time(); r = ref(z); s = max(r.real.max(), l.real.max())
print(f"generic batch, {len(z)} rows in {t1 - t0:.2f} s: worst amplitude difference {np.abs(np.exp(l.real - s) * np.cos(l.imag) - np.exp(r.real - s) * np.cos(r.imag)).max():.2e} of the largest")
