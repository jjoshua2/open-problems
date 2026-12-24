import numpy as np, sys
from hub import bonds, adjacency
import engine as E, host, jastrow as J
from ed_small import build_H
from est_n06 import pick, ritz_all, moments
lx, ly, bc, nf, U = 4, 3, "PO", 2, 2.0
n = lx*ly
H, states = build_H(lx, ly, bc, nf, U)
A, N = host.pad_adj(adjacency(n, bonds(lx, ly, bc)))
Mu, Md, *_ = host.uhf(lx, ly, nf, U, bc=bc)
C, nc = J.classes(lx, ly)
rng = np.random.default_rng(1)
theta = rng.normal(size=1+2*nc)*0.2
g, Vc, Vs = J.mats(theta, C, nc)
rows = []; w = []
psi = np.array([(lambda t: t[1]*np.exp(t[0]))(E.logpsi(np.uint64(u), np.uint64(d), Mu, Md, Vc, Vs, g)) for u,d in states])
Z = psi@psi
for k,(u,d) in enumerate(states):
    r, ncf, err = E.krylov(np.uint64(u), np.uint64(d), A, N, Mu, Md, Vc, Vs, g, U, 200000)
    rows.append([r[1], r[2], r[3], r[4], r[5]]); w.append(psi[k]**2/Z)
rows = np.array(rows); w = np.array(w); w/=w.sum()
np.savez("small_rows.npz", rows=rows, w=w)
print("dim", len(states), "exact", np.linalg.eigvalsh(H)[0], "host", np.sum(w*rows[:,0]), flush=True)
def wm(v):
    e,b2,b3 = rows[:, :3].T
    M = lambda x: np.sum(w*x)
    mu=np.zeros(6); mu[0]=1; mu[1]=M(e)
    if v=="low": mu[2]=M(e*e); mu[3]=M(e*b2); mu[4]=M(b2*b2); mu[5]=M(b2*b3)
    if v=="b": mu[2]=M(b2); mu[3]=M(b3); mu[4]=M(e*b3); mu[5]=M(b2*b3)
    if v=="avg": mu[2]=0.5*(M(e*e)+M(b2)); mu[3]=0.5*(M(e*b2)+M(b3)); mu[4]=0.5*(M(b2*b2)+M(e*b3)); mu[5]=M(b2*b3)
    return mu
for v in ("low","b","avg"):
    for p in (1,2):
        rr,sw = ritz_all(wm(v),p); print("exact-weighted",v,"L",p,["%.4f(%.4f)"%t for t in rr], np.array2string(sw,precision=3), flush=True)
rg = np.random.default_rng(3)
for ns in (60, 300, 1000):
    res = {(v,p):[] for v in ("low","b","avg") for p in (1,2)}
    for rep in range(200):
        idx = rg.choice(len(rows), ns, p=w)
        R = rows[idx]
        for v in ("low","b","avg"):
            for p in (1,2):
                res[(v,p)].append(pick(R,p,v))
    for k,val in res.items():
        val=np.array(val)
        print("ns",ns,k,"median %.4f mean %.4f std %.4f q10 %.3f q90 %.3f"%(np.median(val),val.mean(),val.std(),*np.percentile(val,[10,90])), flush=True)
