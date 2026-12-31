"""Exact checks: against the packaged Python state, finite differences, and brute-force electron swaps."""
import importlib.util, time, sys, numpy as np, fn
sp = importlib.util.spec_from_file_location("ref", fn.PARENT + "/nodes/state.py"); ref = importlib.util.module_from_spec(sp); sp.loader.exec_module(ref)
inst = dict(model="HEG2D", lattice="square", params=dict(N_up=13, N_dn=13, rs=30))
z = np.load(fn.PARENT + "/nodes/params-26_30.npz"); p = {k: z[k] for k in z.files}; f = ref.make(inst)
s17 = fn.load("nodes/params-26_30.npz")
x = s17.vmc(fn.start(8, 5), 3, 600, 1, 1)[0][:, 0]
o, g = s17.ev(x); r = np.array([f(p, 30 * t) for t in x], float)
print("against packaged state: log", np.abs(o[:, 0] - r[:, 1]).max(), "sign", np.all(o[:, 1] == r[:, 0]))
rng = np.random.default_rng(1)
c = s17.with_c({17: .004, 18: .02, 20: .8, 21: -.1, 22: .07, 23: .05, 24: -.03, 25: .02, 26: .3}, 2)
for name, s in (("kind0", s17.copy(kind=0)), ("kind1", s17), ("kind2", c)):
    o, g = s.ev(x); v = s.val(x); print(name, "value path", np.abs(v[:, 0] - o[:, 0]).max(), np.all(v[:, 1] == o[:, 1]), end=" ")
    h = 2e-3; E = np.eye(52) * h; q = lambda t: s.val(x[0] + t * E)[:, 0]
    a, b, a2, b2 = q(1), q(-1), q(2), q(-2); G = (8 * (a - b) - a2 + b2) / (12 * h); lap = (16 * (a + b) - a2 - b2 - 30 * o[0, 0]).sum() / (12 * h * h)
    print("FD grad", np.abs(G - g[0]).max(), "lap", lap, o[0, 2])
# exchange ratios by brute force: a state with one narrow kappa equals the explicit sum over swapped determinants
def detlog(s, X, y=None): return None
import ctypes as ct
s1 = s17.with_c({17: 0, 18: 0})
free = s1.copy(f=np.zeros(41)); free.c[:14] = 0; free.b = free.b.copy(); free.b[16:32] = 0          # no backflow: y = x, swaps are swaps of x
def S(st, X): v = st.val(X)[0]; return v[1] * np.exp(v[0])
free1 = free.copy(kind=1); X = x[1]
J = lambda X: free1.val(X)[0]
det = lambda X: S(free1, X) / np.exp(0)       # includes the smooth factor; divide it out below
def smoothlog(X):   # the smooth factor from kind 0 minus its own determinant
    k = 2 * np.pi / fn.L; q = [(0, 1), (1, 0), (1, -1), (1, 1), (0, 2), (2, 0)]
    def d(R): ph = k * R @ np.array(q, float).T; return np.linalg.slogdet(np.concatenate([np.ones((13, 1)), np.cos(ph), np.sin(ph)], 1))
    R = X.reshape(26, 2); return free.copy(kind=0).val(X)[0, 0] - sum(0 for _ in [0]) - 0 * d(R[:13])[1]
def G(d):
    k = 2 * np.pi / fn.L; q = np.array([(0, 1), (1, 0), (1, -1), (1, 1), (0, 2), (2, 0)], float); t = 1 + 2 * np.cos(k * d @ q.T).sum(-1)
    sh = {5: [(1, 2), (1, -2), (2, 1), (2, -1)], 8: [(2, 2), (2, -2)], 9: [(0, 3), (3, 0)]}
    for a, (m, v) in enumerate(sh.items()): t = t + 2 * free.c[14 + a] * np.cos(k * d @ np.array(v, float).T).sum(-1)
    return t
def dM(R): return np.linalg.det(G(R[:13, None] - R[None, 13:]))
w = 1.35; k = 2 * np.pi / fn.L
def kap(d): v = 1 - np.cos(k * d); return .2 * np.exp(-(v + v * v / 6 + 2 * v**3 / 45).sum(-1) / k**2 / w**2)
for X in x[:3]:
    R = X.reshape(26, 2); d0 = dM(R); tot = 1.; qs = 0
    for i in range(13):
        for j in range(13, 26):
            T = R.copy(); T[[i, j]] = T[[j, i]]; q = dM(T) / d0; qs += q; tot += kap(R[i] - R[j]) * (q - .3)
    a = free.with_c({23: .2, 26: .3}, 2).val(X)[0]; b = free1.val(X)[0]
    print("exchange operator: brute", tot, "engine", a[1] * b[1] * np.exp(a[0] - b[0]), "sum of ratios (singlet: 13)", qs)
X = np.repeat(x, 200, 0)
for s in (s17.copy(kind=0), s17, c):
    t = time.time(); s.ev(X); t1 = time.time(); s.val(X); print("kind", s.kind, "us per call (all cores): energy", (t1 - t) / len(X) * 1e6, "value", (time.time() - t1) / len(X) * 1e6)
