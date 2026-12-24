"""N-06 final bootstrap table: 4x16 PO Hubbard cylinder, U = 2, Nf = 26, 28, 30, 32 per spin.
Input rows krylov_uhf_<nf>_seed11.npy: columns [b1 = local energy e, b2, b3, b2^2, b2*b3, e].
L = 0  host Slater-Jastrow VMC (independent 8 x 2000 check in logs/hostcheck_<nf>.log).
L = 1  span{psi, H psi};  L = 2  span{psi, H psi, H^2 psi}.
Centred/scaled Gram-matrix Lanczos (est_n06.ritz_all), Gram directions with eigenvalue <= 1e-4 of the largest dropped.
Moments: primary 'b' = unbiased local-power moments (mu2=<b2>, mu3=<b3>, mu4=<e b3>, mu5=<b2 b3>);
         cross-check 'low' (mu2=<e^2>, mu3=<e b2>, mu4=<b2^2>) and 'avg'.
Physical root ('robust'): among roots with host weight >= 0.05 and energy > host - 3, take the lowest;
         if none qualifies, take the largest-weight root. Spurious near-singular roots carry ~0 weight and/or lie
         far below the host, so they are rejected; unlike 'lowest root' this has no blow-ups.
Alternatives reported: largest host weight ('maxw'), lowest root, and the old pick_phys.
Energy quoted = hostcheck + paired gain (Ritz - host mean on the same Krylov samples).
Errors: nonparametric bootstrap over samples (NB replicates, seed 1); 'sd' = bootstrap std, 'rob' = half the
16-84 percentile width (insensitive to the root-switching tail), 95% percentile interval."""
import numpy as np, json, sys, os
# run from this folder or from the data folder: data files are found in ./ or ./data, logs in ./logs or ../logs
_here = os.path.dirname(os.path.abspath(__file__))
if os.path.isdir(os.path.join(_here, "data")) and not os.path.exists("krylov_uhf_26_seed11.npy"):
    os.chdir(os.path.join(_here, "data"))
    LOGD = os.path.join(_here, "logs")
else:
    LOGD = "logs" if os.path.isdir("logs") else os.path.join(_here, "logs")
from est_n06 import ritz_all, moments

LISTED = {26: -82.257, 28: -80.716, 30: -78.074, 32: -74.949}
CUT = 1e-4
NB = int(sys.argv[1]) if len(sys.argv) > 1 else 2000

def roots(R, p, v="b"):
    return sorted(ritz_all(moments(R, v), p, cutoff=CUT)[0])
def robust(R, p, v="b", wmin=0.05, sep=3.0):
    rr = roots(R, p, v); host = R[:, 0].mean()
    adm = [t for t in rr if t[1] >= wmin and t[0] > host - sep]
    return min(adm)[0] if adm else max(rr, key=lambda t: t[1])[0]
def maxw(R, p, v="b"): return max(roots(R, p, v), key=lambda t: t[1])[0]
def lowest(R, p, v="b"): return min(roots(R, p, v))[0]
def pick_phys_old(R, p, v="b"):
    rr = roots(R, p, v); host = R[:, 0].mean(); best = max(rr, key=lambda t: t[1]); lo = min(rr)
    if lo[0] < best[0] and lo[0] > host - 3.0 and lo[1] > 0.05: return lo[0]
    return best[0]

def boot_stats(R, f, boots):
    full = f(R); h = R[:, 0].mean()
    bE = np.array([f(b) for b in boots]); bG = bE - np.array([b[:, 0].mean() for b in boots])
    qE = np.percentile(bE, [2.5, 16, 50, 84, 97.5]); qG = np.percentile(bG, [2.5, 16, 50, 84, 97.5])
    return dict(E=float(full), gain=float(full - h), sd=float(bE.std()), rob=float((qE[3] - qE[1]) / 2),
                ci95=[float(qE[0]), float(qE[4])], median=float(qE[2]), boot_bias=float(bE.mean() - full),
                gain_sd=float(bG.std()), gain_rob=float((qG[3] - qG[1]) / 2), gain_ci95=[float(qG[0]), float(qG[4])],
                tail_low=int(np.sum(bE < np.median(bE) - 1.0)), min=float(bE.min()), max=float(bE.max()))

def main():
    hc = {}
    for nf in LISTED:
        t = open(os.path.join(LOGD, f"hostcheck_{nf}.log")).read().split(); hc[nf] = (float(t[3]), float(t[5]))
    res = {}; L = []
    for nf in LISTED:
        R = np.load(f"krylov_uhf_{nf}_seed11.npy")[:, :5]; n = len(R)
        assert np.isfinite(R).all()
        rng = np.random.default_rng(1); boots = [R[rng.integers(0, n, n)] for _ in range(NB)]
        h, he = hc[nf]; hs = float(R[:, 0].mean()); hse = float(R[:, 0].std(ddof=1) / np.sqrt(n))
        o = dict(n=n, host_samples=hs, host_samples_se=hse, hostcheck=h, hostcheck_err=he, listed=LISTED[nf], var_local=float(R[:, 0].var()), levels={})
        L.append(f"Nf={nf}: n={n} samples, all finite. L0 host samples {hs:.4f} +- {hse:.4f}; hostcheck {h:.4f} +- {he:.4f}; hostcheck - listed {h - LISTED[nf]:+.4f}; local-energy variance {R[:,0].var():.3f}")
        o["levels"][0] = dict(E=h, err=he, vs_listed=h - LISTED[nf])
        for p in (1, 2):
            d = {}
            for nm, f in (("robust", robust), ("maxw", maxw), ("lowest", lowest), ("pick_phys_old", pick_phys_old)):
                s = boot_stats(R, lambda X, f=f: f(X, p), boots)
                s["corrected"] = h + s["gain"]; s["corrected_err"] = float(np.hypot(he, s["gain_sd"]))
                s["corrected_err_rob"] = float(np.hypot(he, s["gain_rob"]))
                s["vs_listed"] = s["corrected"] - LISTED[nf]; s["vs_host"] = s["corrected"] - h
                d[nm] = s
            for v in ("low", "avg"):
                s = boot_stats(R, lambda X, v=v: robust(X, p, v), boots)
                s["corrected"] = h + s["gain"]; s["corrected_err"] = float(np.hypot(he, s["gain_sd"])); s["vs_listed"] = s["corrected"] - LISTED[nf]
                d["robust_" + v] = s
            d["roots_b"] = [(round(e, 4), round(w, 5)) for e, w in roots(R, p, "b")]
            d["roots_low"] = [(round(e, 4), round(w, 5)) for e, w in roots(R, p, "low")]
            d["gram_rel_eigs"] = [float(x) for x in ritz_all(moments(R, "b"), p, cutoff=0.0)[1]]
            o["levels"][p] = d
            r = d["robust"]
            L.append(f"   L{p} robust(b): Ritz {r['E']:.4f}, boot sd {r['sd']:.4f}, rob {r['rob']:.4f}, median {r['median']:.4f}, bias {r['boot_bias']:+.4f} | gain {r['gain']:+.4f} +- {r['gain_sd']:.4f} (rob {r['gain_rob']:.4f}) 95% [{r['gain_ci95'][0]:+.4f},{r['gain_ci95'][1]:+.4f}] | E = hostcheck+gain {r['corrected']:.4f} +- {r['corrected_err']:.4f} (rob {r['corrected_err_rob']:.4f}) | vs host {r['vs_host']:+.4f} | vs listed {LISTED[nf]}: {r['vs_listed']:+.4f}")
            for nm in ("maxw", "lowest", "pick_phys_old", "robust_low", "robust_avg"):
                s = d[nm]
                L.append(f"        {nm}: Ritz {s['E']:.4f} sd {s['sd']:.3f} rob {s['rob']:.3f} | gain {s['gain']:+.4f} +- {s['gain_sd']:.3f} | E {s['corrected']:.4f} +- {s['corrected_err']:.3f} | vs listed {s['vs_listed']:+.4f} | tail<-1 {s['tail_low']}/{NB} min {s['min']:.2f}")
            L.append(f"        robust tail<-1 {r['tail_low']}/{NB}; roots(b) {d['roots_b']}; roots(low) {d['roots_low']}; gram rel eig {['%.1e' % x for x in d['gram_rel_eigs']]}")
        r1, r2 = o["levels"][1]["robust"], o["levels"][2]["robust"]
        bd = np.array([robust(b, 2) - robust(b, 1) for b in boots])
        o["L2_minus_L1"] = dict(val=r2["E"] - r1["E"], sd=float(bd.std()))
        L.append(f"   L2 - L1 = {r2['E'] - r1['E']:+.4f} +- {bd.std():.4f}")
        res[nf] = o
    txt = "\n".join(L); print(txt)
    open(os.path.join(_here, "final_table_n06.txt"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(_here, "final_table_n06.json"), "w"), indent=1, default=float)

if __name__ == "__main__":
    main()
