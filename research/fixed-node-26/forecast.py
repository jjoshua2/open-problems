"""Forecast of the factor's gain on a plain state, from that state's own samples only.

    python forecast.py plain.npz dressed.npz seed draws [report.json]        env NE, RS, CHAINS

Every setting comes from the samples by formula (newton.dressing): T = d N / (8 t), t = kinetic energy per electron.  The energy of the
dressed state is a reweighted average over the plain state's samples; T is also scanned, only to see how close the formula is to the best.
"""

import json
import sys

import numpy as np

import cheap
import fn
import newton as nw
import smooth

FACTORS = (0.5, 0.75, 1.0, 1.25, 1.5)


def reweighted(l0, e0, l, e, chains):
    """energy of the dressed state minus energy of the plain one, jackknife error over chains, effective share of the samples"""
    chi = l - l0
    w = np.exp(2 * (chi - chi.mean()))
    gain = lambda i: (w[i] * e[i]).sum() / w[i].sum() - e0[i].mean()
    keep = np.arange(chains)
    parts = np.array([gain(np.delete(keep, i)) for i in keep])
    se = np.sqrt((chains - 1) / chains * ((parts - parts.mean()) ** 2).sum())
    return float(gain(keep)), float(se), float(w.sum() ** 2 / (w**2).sum() / w.size)


def main(plain, dressed, seed, draws, report=None):
    chains = int(nw.env("CHAINS", 256))
    Pt, _, _, _, x = nw.load(plain)
    x = x[np.random.default_rng(seed).choice(len(x), chains, replace=chains > len(x))]
    xs, o, _ = nw.sample(Pt, None, None, 0, x, seed, 60, draws, thin=4)
    D, T0 = nw.dressing(o[..., 4], o[..., 3])
    Pr = {k: Pt[k].copy() for k in nw.OWN}

    forms = [nw.form(D, f * T0, f * D[0]) for f in FACTORS]
    q = fn.mover_action(smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr), D[2], forms, xs)
    e, se = fn.mean_se(o[..., 4])
    print(
        f"N {nw.N} rs {nw.RS:g}: plain state {e:.1f} +- {se:.1f}, R-hat {fn.rhat(o[..., 4]):.3f}, kinetic {nw.K * o[..., 3].mean():.0f}"
    )
    print(f"T {1e3 * D[0]:.3f}e-3, T0 {1e3 * T0:.3f}e-3, w {-D[1]:.0f}, m {D[2]:.0f}, c {D[3]:.0f}, c2 {D[4]:.0f}")

    scan = []
    for k, f in enumerate(FACTORS):
        gain, err, ess = reweighted(q[..., 0], q[..., 2], q[..., 3 + 3 * k], q[..., 5 + 3 * k], chains)
        scan.append(dict(T=f * D[0], gain=round(gain, 2), se=round(err, 2), effective=round(ess, 3)))
        print(f"  T x {f:4.2f}: gain {gain:7.1f} +- {err:.1f}, effective sample {ess:.2f}", flush=True)

    nw.save(dressed, Pt, Pr, D, T0, xs[:, -1])
    if report:
        out = dict(electrons=nw.N, rs=nw.RS, samples=int(e.size * chains * draws), plain=[round(e, 2), round(se, 2)])
        out |= dict(
            settings=dict(T=D[0], T0=T0, w=-D[1], m=D[2], c=D[3], c2=D[4]), forecast=scan[FACTORS.index(1.0)], scan=scan
        )
        json.dump(out, open(report, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), *sys.argv[5:])
