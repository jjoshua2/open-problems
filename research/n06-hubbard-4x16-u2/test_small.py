import numpy as np, sys, time
sys.path.insert(0, '.')
from hub import bonds, adjacency
import engine as E
from ed_small import build_H

def pad_adj(adj):
    m = max(len(a) for a in adj); A = np.full((len(adj), m), 0, np.int64); N = np.zeros(len(adj), np.int64)
    for i, a in enumerate(adj):
        N[i] = len(a); A[i, :len(a)] = a
    return A, N

lx, ly, bc, nf, U = 4, 3, "PO", 2, 2.0
n = lx * ly
H, states = build_H(lx, ly, bc, nf, U)
print("sym", np.abs(H - H.T).max())
w, v = np.linalg.eigh(H); print("exact E0", w[0], "per site", w[0] / n)
adj = adjacency(n, bonds(lx, ly, bc)); A, N = pad_adj(adj)
rng = np.random.default_rng(0)
# random host: random orbitals + jastrow
Mu = rng.normal(size=(n, nf)); Md = rng.normal(size=(n, nf))
Vc = rng.normal(size=(n, n)) * 0.05; Vc = (Vc + Vc.T) / 2; Vs = rng.normal(size=(n, n)) * 0.05; Vs = (Vs + Vs.T) / 2; g = -0.3
psi = np.zeros(len(states))
for k, (u, d) in enumerate(states):
    lp, s = E.logpsi(np.uint64(u), np.uint64(d), Mu, Md, Vc, Vs, g); psi[k] = s * np.exp(lp)
Z = psi @ psi
mom = [1.0]
Hp = psi.copy()
for kk in range(1, 6):
    Hp = H @ Hp; mom.append(psi @ Hp / Z)
print("exact moments", mom)
acc = np.zeros(6); t0 = time.time()
for k, (u, d) in enumerate(states):
    r, nc, err = E.krylov(np.uint64(u), np.uint64(d), A, N, Mu, Md, Vc, Vs, g, U, 200000)
    acc += psi[k] ** 2 / Z * r
print("sampled-form moments", acc, "nconf", nc, "time", time.time() - t0)
# Ritz
def ritz(m, p):
    S = np.array([[m[a + b] for b in range(p + 1)] for a in range(p + 1)])
    Hm = np.array([[m[a + b + 1] for b in range(p + 1)] for a in range(p + 1)])
    ev = np.linalg.eigvals(np.linalg.solve(S + 1e-14 * np.eye(p + 1), Hm))
    return np.min(ev.real)
for p in range(3): print("lanczos", p, ritz(mom, p))
