"""Effective samples per CPU second of the sampler for different shares of neighbour swaps (whole-site exchange) and long swaps. usage: state [sweeps]"""
import sys, time, numpy as np, hubbf as H, pbf
st, d = pbf.load(sys.argv[1]); g = st.geo; L = g.L; l = g.lat; nc = 16; ns = int(sys.argv[2]); sgn = (-1.0) ** (l.x + l.y); q = 2 * np.pi / (2 * g.lam); wave = sgn * np.sin(q * (l.y + .5)); cw = np.cos(2 * q * (l.y + .5))
def iat(a):                       # a (steps, chains): integrated autocorrelation time in steps, initial positive sequence
    a = a - a.mean(); n = len(a); f = np.fft.rfft(a, 2 * n, axis=0); c = np.fft.irfft(abs(f) ** 2, axis=0)[:n].mean(1) / np.arange(n, 0, -1); c /= c[0]; t = 1.0
    for k in range(1, n // 3):
        if c[k] < 0.05: break
        t += 2 * c[k]
    return t
for pnn, pany in ((0, 0), (0, .25), (.35, .1), (.6, .05), (.8, .05), (.35, 0)):
    x = d["x"][np.arange(nc) % len(d["x"])].copy(); r = H.seeds(nc, 4); st.run(x, r, seeded=False, burn=20, single=True, eloc=False, pnn=pnn, pany=pany); t0 = time.process_time(); oc, _, ol, i = st.run(x, r, ns=ns, thin=1, single=True, eloc=False, pnn=pnn, pany=pany); t = time.process_time() - t0; oe = np.array([st.evaluate(c)[0] for c in oc[::1]]) if len(sys.argv) > 3 else None
    sz = (oc & 1) - (oc >> 1) * 1.0; qn = (oc & 1) + (oc >> 1) * 1.0; obs = dict(stripe_spin=sz @ wave, stripe_charge=qn @ cw, doublons=(oc == 3).sum(2) * 1.0, logpsi=ol, spin_pi_pi=(sz @ sgn) ** 2)
    if oe is not None: obs["energy"] = oe
    print(f"swaps {pnn:.2f} long {pany:.2f} acc {i[0]:.3f} ms/sweep {1e3 * t / ns / nc:.2f}  " + "  ".join(f"{k}: tau {iat(v):.1f} ESS/s {ns * nc / iat(v) / t:.0f}" for k, v in obs.items()), flush=True)
