"""Forecast of the factor's gain on a plain state from that state's own samples, and the test of the forecast.

    python forecast.py forecast plain.npz dressed.npz seed draws report.json        env NE, RS, CHAINS
    python forecast.py test dressed.npz seed draws report.json

Every setting comes from the samples by formula (newton.dressing): T = d N / (20 t), t = kinetic energy per electron.  The forecast is a reweighted
average over the plain state's samples.  T is also scanned, only to see how close the formula is to the best.  The test samples the dressed state
itself; its gain is paired, the plain state's energy being reweighted back from the same samples.
"""

import json
import sys

import numpy as np

import cheap
import fn
import newton as nw
import smooth

FACTORS = (0.5, 0.75, 1.0, 1.5, 2.0)


def jackknife(f, chains):
    keep = np.arange(chains)
    parts = np.array([f(np.delete(keep, i)) for i in keep])
    return float(f(keep)), float(np.sqrt((chains - 1) / chains * ((parts - parts.mean()) ** 2).sum()))


def difference(chi, own, other, base=1.0):
    """energy `other` averaged with the weights base exp(2 chi) minus `own` averaged with base, its error, and the effective share of the samples"""
    v = np.broadcast_to(base, own.shape)
    w = v * np.exp(2 * (chi - chi.mean()))
    mean = lambda w, e: (w * e).sum() / w.sum()
    gain, se = jackknife(lambda i: mean(w[i], other[i]) - mean(v[i], own[i]), len(chi))
    return round(gain, 2), round(se, 2), round(float(w.sum() ** 2 / (w**2).sum() / w.size), 3)


def actions(Pt, Pr, D, forms, xs):
    """log psi and E_L of the front, then log psi' and E_L + K |grad chi|^2 for every form"""
    q = fn.mover_action(smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr), D[2], forms, xs)
    return q[..., 0], q[..., 2], [(q[..., 3 + 3 * k], q[..., 5 + 3 * k]) for k in range(len(forms))]


def start(f, seed):
    chains = int(nw.env("CHAINS", 256))
    Pt, Pr, D, T0, x = nw.load(f)
    return Pt, Pr, D, T0, x[np.random.default_rng(seed).choice(len(x), chains, replace=chains > len(x))]


def forecast(plain, dressed, seed, draws, report):
    Pt, _, _, _, x = start(plain, seed)
    xs, o, _ = nw.sample(Pt, None, None, 0, x, seed, 60, draws, thin=4)
    D, T0 = nw.dressing(*nw.plain_statistics(Pt, xs))
    Pr = {k: Pt[k].copy() for k in nw.OWN}
    l0, e0, forms = actions(Pt, Pr, D, [nw.form(D, f * T0, f * D[0]) for f in FACTORS], xs)
    energy, flux = fn.mean_se(e0), fn.mean_se(nw.K * (-o[..., 2] - 2 * o[..., 3]))
    kinetic = nw.K * o[..., 3].mean()
    print("N %d rs %g: plain state %.1f +- %.1f," % (nw.N, nw.RS, *energy), end=" ")
    print("R-hat %.3f, kinetic %.0f, flux %.0f +- %.0f" % (fn.rhat(e0), kinetic, *flux))
    print("T %.3fe-3, T0 %.3fe-3, w %.0f, m %.0f, c %.0f, h %.0f" % (1e3 * D[0], 1e3 * T0, *D[1:]))
    scan = []
    for f, (l, e) in zip(FACTORS, forms):
        gain, se, share = difference(l - l0, e0, e)
        scan.append(dict(T=f * D[0], gain=gain, se=se, effective=share))
        print(f"  T x {f:4.2f}: gain {gain:7.1f} +- {se:.1f}, effective sample {share:.2f}", flush=True)
    nw.save(dressed, Pt, Pr, D, T0, xs[:, -1])
    out = dict(
        electrons=nw.N, rs=nw.RS, samples=int(e0.size), plain=[round(v, 2) for v in energy], kinetic=round(kinetic, 1)
    )
    out["settings"] = dict(T=D[0], T0=T0, w=D[1], m=D[2], c=D[3], h=D[4])
    json.dump(out | dict(forecast=scan[FACTORS.index(1.0)], scan=scan), open(report, "w"), indent=1)


def test(dressed, seed, draws, report):
    Pt, Pr, D, T0, x = start(dressed, seed)
    xs, _, _ = nw.sample(Pt, Pr, D, T0, x, seed, 60, draws, guided=True)
    v = nw.weights(Pt, Pr, D, T0, xs)
    l0, e0, [(l, e)] = actions(Pt, Pr, D, [nw.form(D, T0)], xs)
    gain, se, share = difference(l0 - l, e, e0, v)
    energy = fn.weighted(e, v)
    out = json.load(open(report))
    out["sampled"] = dict(
        gain=-gain,
        se=se,
        effective=share,
        energy=[round(v, 2) for v in energy],
        samples=int(e.size),
        rhat=round(float(fn.rhat(e)), 3),
    )
    json.dump(out, open(report, "w"), indent=1)
    print(
        "sampled gain %.1f +- %.1f, forecast %.1f +- %.1f,"
        % (-gain, se, out["forecast"]["gain"], out["forecast"]["se"]),
        end=" ",
    )
    print("energy %.1f +- %.1f, sd %.0f, R-hat %.3f" % (*energy, e.std(), fn.rhat(e)), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "forecast":
        forecast(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
    else:
        test(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
