"""dress.py fit STATE LAM.npy [PREV.npy]  : fit all factors on every stored sample of $OUT/STATE (added to PREV)
   dress.py run BASE LAM.npy TAG BATCHES : sample BASE times the factors directly from fresh random starts, files in $OUT/TAG, resumable
   dress.py test                         : exact check on a tiny cell"""
from ext import *; import glob, time
dl = ct.CDLL(os.path.join(h, "libdress.so")); OUT = os.environ.get("OUT", "/home/claude/n10/big")
def sample(lat, st, g, xs, lam, x, r, seeded, ns, thin):
    nc = len(x); K1 = len(g["names"]); l1, l2 = np.ascontiguousarray(lam[:K1]), np.ascontiguousarray(lam[K1:]); oc = np.empty((ns, nc, lat.L), np.int8); rt = np.empty((ns, nc, 8 * lat.L), np.float32); e = np.zeros((ns, nc)); info = np.zeros(3)
    dl.dress(*st._a(True), P(g["dg"]), C(g["pl"].shape[1]), P(g["pl"]), P(g["psh"]), C(g["nsh"]), P(l1), C(xs["nf"]), C(xs["R"]), P(xs["src"]), P(xs["cnt"]), P(xs["nb"]), P(xs["ce"]), P(xs["wt"]), P(xs["stag"]), C(len(xs["term"])), P(xs["term"]), C(len(xs["names"])), P(l2), C(nc), P(x), P(r), C(int(seeded)), C(ns), C(thin), P(oc), P(rt), P(e), P(info)); return oc, rt, e, info
if __name__ == "__main__":
    if sys.argv[1] == "test":   # 4x4, 2+2 electrons: sampled energy of a strongly dressed state against the sum over all 14400 configurations
        import itertools; lat = H.Lattice(4, 4); L = 16; rng = np.random.default_rng(3); W = rng.normal(size=(2, L, lat.E, L)) * np.where(np.arange(lat.E) < 4, 1, .2)[None, None, :, None]; st = H.State(lat, W, np.zeros((L, L)), np.zeros((L, L))); g = geom(lat); xs = spec(lat); K = len(g["names"]) + len(xs["names"]); K1 = len(g["names"]); lam = rng.normal(size=K) * .004
        oc = list(itertools.combinations(range(L), 2)); conf = np.zeros((len(oc) ** 2, L), np.int8)
        for a, (i, j) in enumerate(oc):
            for b, (k, l) in enumerate(oc): z = conf[a * len(oc) + b]; z[[i, j]] += 1; z[[k, l]] += 2
        rt, ol = ratios(st, conf, False); e, O, D_ = dvec(lat, g, 8., conf, rt); ptr = hopptr(lat, conf); O2, _, J = xcall(lat, xs, conf, rt, lam[None, K1:], ptr); J = J + hopj(lat, g, 8., conf, lam[None, :K1], ptr); hv = hopterms(lat, conf, rt); el = 8. * (conf == 3).sum(1) + np.add.reduceat(hv * np.exp(J[:, 0].astype(float)), ptr[:-1]); lj = O @ lam[:K1] + O2 @ lam[K1:]; w = 2 * (ol + lj); w = np.exp(w - w.max()); E = (w * el).sum() / w.sum(); w0 = np.exp(2 * (ol - ol.max())); print("exact dressed %.5f  bare %.5f  spread of log factor %.2f" % (E, (w0 * e).sum() / w0.sum(), lj.std()))
        x = H.random_conf(lat, 256, 2, 2, 1); r = H.seeds(256, 2); sample(lat, st, g, xs, lam, x, r, False, 1, 100); c, rt, e, info = sample(lat, st, g, xs, lam, x, r, True, 1500, 2); m, s, _ = H.blockerr(e); print("sampled %.5f +- %.5f" % (m, s), "z %.2f" % ((m - E) / s), info)
    elif sys.argv[1] == "fit":
        name, fn = sys.argv[2:4]; prev = np.load(sys.argv[4]) if len(sys.argv) > 4 else 0; shift = float(os.environ.get("SHIFT", 3)); base = os.environ.get("BASE", name); lat, st, nup = load(base); g = geom(lat); xs = spec(lat); fs = sorted(glob.glob(f"{OUT}/{name}/[0-9]*.npz"), key=lambda f: int(os.path.basename(f)[:-4])); d = [np.load(f) for f in fs]; e, O, D_ = [np.concatenate([x[k] for x in d]) for k in "eOD"]; c = f"{OUT}/{name}/ext{len(fs)}.npy"
        if os.path.exists(c): O2, D2 = np.load(c)
        else: O2, D2, _ = xcall(lat, xs, np.concatenate([x["conf"] for x in d]), np.concatenate([x["rt"] for x in d])); np.save(c, np.array([O2, D2]))
        O = np.hstack([O, O2]); D_ = np.hstack([D_, D2]); nm = g["names"] + xs["names"]; tie = np.eye(len(nm)); a, b = [[i for i, n in enumerate(g["names"]) if n[:2] == p] for p in ("Ex", "Ey")]; tie[a, :] += tie[b, :]; B = np.delete(tie, b, 0).T; o = O @ B; dv = D_ @ B; E = e.mean(); o -= o.mean(0); el = e - E; sc = o.std(0) + 1e-12; o /= sc; dv /= sc; n = len(e); S = o.T @ o / n; gr = (o * el[:, None]).mean(0); Hm = o.T @ (dv + o * e[:, None]) / n; Hm = (Hm + Hm.T) / 2; w, V = np.linalg.eigh(S); k = w > 1e-4 * w[-1]; T = V[:, k] / np.sqrt(w[k]); M = T.T @ (Hm - E * S) @ T; b_ = T.T @ gr; x = -np.linalg.solve(M + shift * np.eye(len(b_)), b_); print(name, n, "samples, predicted change per site %.2fe-5" % (1e5 * (2 * b_ @ x + x @ M @ x) / lat.L)); np.save(fn, prev + B @ (T @ x / sc))
    else:
        base, fn, tag, nb = sys.argv[2:6]; lat, st, nup = load(base); g = geom(lat); xs = spec(lat); lam = np.load(fn); out = f"{OUT}/{tag}"; os.makedirs(out, exist_ok=True); nc = 64; sd = int(os.environ.get("SEED", 501)); x = H.random_conf(lat, nc, nup, nup, sd); r = H.seeds(nc, sd + 1); b0 = 0; t0 = time.time()
        while os.path.exists(f"{out}/{b0}.npz"): b0 += 1
        if b0: d = np.load(f"{out}/{b0 - 1}.npz"); x, r = d["x"].copy(), d["r"].copy()
        elif os.path.exists(f"{out}/burn.npz"): d = np.load(f"{out}/burn.npz"); x, r = d["x"].copy(), d["r"].copy()
        else: info = sample(lat, st, g, xs, lam, x, r, False, 1, 300)[3]; np.savez(f"{out}/burn.npz", x=x, r=r); print("burn", info, "%.0fs" % (time.time() - t0), flush=True)
        for b in range(b0, int(nb)):
            oc, rt, e, info = sample(lat, st, g, xs, lam, x, r, True, 8, 3); conf = oc.reshape(-1, lat.L).copy(); rt = rt.reshape(-1, 8 * lat.L); e1, O, D_ = dvec(lat, g, st.U, conf, rt); assert np.allclose(e1, e.ravel(), rtol=1e-5)
            np.savez(f"{out}/tmp.npz", x=x, r=r, conf=conf, rt=rt, e=e1, O=O, D=D_); os.replace(f"{out}/tmp.npz", f"{out}/{b}.npz")
            if b % 5 == 0: print(b, "E/site %.5f" % (e.mean() / lat.L), info, "%.0fs" % (time.time() - t0), flush=True)
