"""SR optimization of Jastrow on top of UHF orbitals, checkpointed per iteration."""
import numpy as np, sys, json, os, time, argparse
import host, sampler as S, jastrow as J
from hub import bonds, adjacency

ap = argparse.ArgumentParser()
ap.add_argument("--nf", type=int); ap.add_argument("--U", type=float, default=2.0)
ap.add_argument("--iters", type=int, default=40); ap.add_argument("--ns", type=int, default=3000)
ap.add_argument("--chains", type=int, default=4); ap.add_argument("--tag", default="uhf")
ap.add_argument("--orb", default="uhf"); ap.add_argument("--lr", type=float, default=0.3)
a = ap.parse_args()
n = 64; nf = a.nf
A, N = host.pad_adj(adjacency(n, bonds(4, 16)))
if a.orb == "uhf":
    Mu, Md, nu, nd, Ehf, it, diff = host.uhf(4, 16, nf, a.U)
else:
    Mu, Md, e = host.free_orbitals(4, 16, nf); Ehf = 2 * e[:nf].sum()
np.savez(f"orb_{a.tag}_{nf}.npz", Mu=Mu, Md=Md, Ehf=Ehf)
C, nc = J.classes()
nvar = 1 + 2 * nc
ck = f"ckpt_opt_{a.tag}_{nf}.npz"
rng0 = np.random.default_rng(100 + nf)
if os.path.exists(ck):
    d = np.load(ck); theta = d["theta"]; it0 = int(d["it"]); ups = d["ups"].copy(); dns = d["dns"].copy(); hist = list(d["hist"])
    print("resume at", it0, flush=True)
else:
    theta = np.zeros(nvar); theta[0] = -0.5 * np.log(1 + a.U / 4)
    ups = np.array([sum(1 << int(s) for s in rng0.permutation(n)[:nf]) for _ in range(a.chains)], np.uint64)
    dns = np.array([sum(1 << int(s) for s in rng0.permutation(n)[:nf]) for _ in range(a.chains)], np.uint64)
    it0 = 0; hist = []
t0 = time.time()
for it in range(it0, a.iters):
    g, Vc, Vs = J.mats(theta, C, nc)
    OU = []; OD = []; OE = []
    for c in range(a.chains):
        ou, od, oe, acc, ups[c], dns[c] = S.mc(ups[c], dns[c], Mu, Md, A, N, a.U, g, Vc, Vs, 30 if it == 0 else 10, a.ns // a.chains, 2, 1000 * it + 7 * c + nf, 0.2)
        OU.append(ou); OD.append(od); OE.append(oe)
    ou = np.concatenate(OU); od = np.concatenate(OD); oe = np.concatenate(OE)
    O = J.features(ou, od, C, nc)
    em = oe.mean(); cm = np.array([e.mean() for e in OE]); err = cm.std(ddof=1) / np.sqrt(len(cm))
    Oc = O - O.mean(0); dE = oe - em
    f = -(Oc.T @ dE) / len(oe)
    Sm = (Oc.T @ Oc) / len(oe)
    # regularize
    dg = np.diag(Sm).mean()
    Sm[np.diag_indices_from(Sm)] += 1e-3 * dg + 1e-8
    step = np.linalg.solve(Sm, f)
    sn = np.linalg.norm(step)
    if sn > 0.3: step *= 0.3 / sn
    hist.append([it, em, err, oe.var()])
    print(f"it {it} E {em:.5f} +- {err:.5f} var {oe.var():.4f} |step| {sn:.4f} t {time.time()-t0:.0f}s", flush=True)
    theta = theta + a.lr * step
    np.savez(ck, theta=theta, it=it + 1, ups=ups, dns=dns, hist=np.array(hist))
np.savez(f"jastrow_{a.tag}_{nf}.npz", theta=theta, C=C, nc=nc, hist=np.array(hist))
