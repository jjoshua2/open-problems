
import numpy as np, sys, os, json, time
from tjvmc import *
from opt import *

Lx, Ly, nh = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
mode = int(sys.argv[4])       # 0 FS, 1 BCS
maf = float(sys.argv[5]); mu = float(sys.argv[6])
steps = int(sys.argv[7]); seed = int(sys.argv[8])
tag = sys.argv[9]
nwalk, burn, nsweep = 96, 60, 40
xy, bonds = geometry(Lx, Ly); N = Lx * Ly; nu = nd = (N - nh) // 2
setup_nbr(N, bonds); sample.N = N; sample.NU = nu; sample.ND = nd
cls, keys = pair_classes(N, xy); ncls = len(keys)
OU, OD = af_orbitals(N, xy, bonds, maf, nu, nd)
F = bdg_F(N, xy, bonds, mu=mu) if mode == 1 else None
ck = f"runs/{tag}.npz"
if os.path.exists(ck):
    d = np.load(ck); vhh, vss, vhs = d["vhh"], d["vss"], d["vhs"]; start = int(d["step"])
else:
    vhh = np.zeros(ncls); vss = np.zeros(ncls); vhs = np.zeros(ncls); start = 0

def mats(vhh, vss, vhs):
    A = np.zeros((N, N)); B = np.zeros((N, N)); C = np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            c = cls[i, j]
            A[i, j] = A[j, i] = vhh[c]
            B[i, j] = B[j, i] = vss[c]
            C[i, j] = vhs[c]   # hole at i, spin at j
            C[j, i] = vhs[c]
    return A, B, C

def write(path):
    A, B, C = mats(vhh, vss, vhs)
    write_params(path, N, nu, nd, mode, bonds, OU=OU, OD=OD, F=F, VHH=A, VSS=B, VHS=C)

for st in range(start, steps):
    t0 = time.time()
    p = f"runs/{tag}.bin"; write(p); init(p)
    S = sample(nwalk, burn if st == 0 else 20, nsweep, 1, seed * 1000 + st)
    EL = np.array([eloc(s) for s in S])
    good = np.isfinite(EL)
    S, EL = S[good], EL[good]
    hh, ss, hs = features(S, cls, ncls)
    O = np.concatenate([hh, ss, hs], axis=1)
    n = len(EL)
    E = EL.mean()
    Oc = O - O.mean(0); Ec = EL - E
    Sm = Oc.T @ Oc / n
    f = -(Oc * Ec[:, None]).sum(0) / n     # gradient of energy / 2 ... sign: dE/dp = 2(<O E> - <O><E>)
    g = 2 * (Oc * Ec[:, None]).sum(0) / n
    diag = 1e-3 * np.trace(Sm) / Sm.shape[0] + 1e-6
    dp = -np.linalg.solve(Sm + diag * np.eye(Sm.shape[0]) + 1e-4 * np.diag(np.diag(Sm) + 1e-12), g)
    # limit step size
    mx = np.max(np.abs(dp))
    if mx > 0.15: dp *= 0.15 / mx
    vhh = vhh + dp[:ncls]; vss = vss + dp[ncls:2*ncls]; vhs = vhs + dp[2*ncls:]
    np.savez(ck, vhh=vhh, vss=vss, vhs=vhs, step=st + 1)
    err = EL.std(ddof=1) / np.sqrt(n / 4)
    print(f"step {st} n {n} E {E:.5f} +- {err:.5f} maxdp {np.max(np.abs(dp)):.4f} t {time.time()-t0:.1f}s", flush=True)
write(f"runs/{tag}.bin")
