"""python collect.py folder     energies of the sample files: first quarter of each run left out, error from blocks, stored against random starts, tails"""
import glob, os, sys, numpy as np
F = sorted(glob.glob(sys.argv[1] + "/**/*_*_*.npz", recursive=True)); se = lambda y: y.std(ddof=1) / len(y)**.5
for g in sorted({os.path.basename(f).rsplit("_", 1)[0] for f in F}):
    N = int(g.split("_")[0]); A = []; print(g)
    for f in F:
        if os.path.basename(f).rsplit("_", 1)[0] != g: continue
        e = np.load(f)["o"][..., 4] / N; q = e[:, e.shape[1] // 4:]; A.append(q); print("  %s %s all %.6f after cut %.6f stored %.6f random %.6f" % (os.path.basename(f), e.shape, e.mean(), q.mean(), q[:16].mean(), q[16:].mean()))
    n = min(a.shape[1] for a in A); B = np.concatenate([a[:, -n:] for a in A]); e = np.concatenate([a.ravel() for a in A]); M = np.concatenate([a.mean(1) for a in A]); st = np.concatenate([np.arange(32) < 16] * len(A)); d = np.sort(abs(e - np.median(e)))[::-1]; hill = lambda k: k / np.log(d[:k] / d[k]).sum()
    s = max([se(M)] + [se(B[:, :n // b * b].reshape(len(B), -1, b).mean(2).ravel()) for b in (1, 3, 10, 30, 100) if n // b > 3]); print("  ALL %.6f(%.6f) from %d samples | stored %.6f(%.6f) random %.6f(%.6f) | tail index %.2f %.2f, largest share %.3f, var/N %.4f" % (e.mean(), s, e.size, M[st].mean(), se(M[st]), M[~st].mean(), se(M[~st]), hill(max(5, e.size // 1000)), hill(max(20, e.size // 100)), d[0]**2 / (d**2).sum(), e.var() * N))
