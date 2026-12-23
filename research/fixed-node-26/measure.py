"""Energy of a state from my own sampling: python measure.py weights.npz seed chains draws [random]      env NE, RS, STEP
E_L of the front + K |grad chi|^2 over psi'^2 (same mean as the true local energy; gradient of the factor from 13 random directions).  Chains start from stored positions, or from uniform random ones.
"""

import sys, time, json
import newton as nw, numpy as np, fn, cheap, smooth

if __name__ == "__main__":
    seed, ch, dr = map(int, sys.argv[2:5])
    Pt, Pr, D, T0, x = nw.load(sys.argv[1])
    t = time.time()
    rand = len(sys.argv) > 5
    x = fn.start(ch, seed) if rand else x[np.random.default_rng(seed).choice(len(x), ch, replace=ch > len(x))]
    xs, o, acc = nw.sample(Pt, Pr, D, T0, x, seed, 150 if rand else 30, dr)
    ts = time.time() - t
    l, e = o[..., 0], o[..., 4]
    if D is not None:
        q = fn.mover_action(smooth.engine(Pt, nw.RS), cheap.pack(nw.C, Pt, Pr), D[2], [nw.form(D, T0)], xs)
        l, e = q[..., 3], q[..., 5]
    m, se = fn.mean_se(e)
    b = e.reshape(ch, -1)
    r = dict(
        E=round(m, 2),
        se=round(se, 2),
        sd=round(float(b.std()), 1),
        rhat=[round(float(fn.rhat(b)), 4), round(float(fn.rhat(l)), 4)],
        samples=b.size,
        acceptance=[round(float(a), 2) for a in acc],
        start="random" if rand else "stored",
        halves=[round(float(b[:, : dr // 2].mean()), 1), round(float(b[:, dr // 2 :].mean()), 1)],
        largest=round(float(b.max()), 0),
        seconds=[round(ts), round(time.time() - t)],
    )
    print(json.dumps(r), flush=True)
    np.savez(sys.argv[1].replace(".npz", f"_e{seed}.npz"), e=e, x=xs[:, -1], l=l)
