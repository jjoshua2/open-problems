"""Direct sampling and chain diagnostics. No reuse of fitting chains."""

import resource
import sys
import time

from common import BCC, bank, np, old, put
from run import gap, stats


def run(s, key, seed, burn, count, thin, step):
    start = time.monotonic()
    x, acc = s.draw(seed, 16, burn, count, thin, step)
    draw = time.monotonic() - start
    print(key, "draw", draw, acc, flush=True)
    rows = s.project(x, seed + 11)
    sec = time.monotonic() - start
    out = stats(rows, sec, s.m)
    if s.n == 54:
        out["reference"] = gap(out["E"])
    out.update(
        n=s.n,
        p=s.p,
        seed=seed,
        burn=burn,
        count=count,
        thin=thin,
        step=step,
        accept=acc,
        seconds=sec,
        draw=draw,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    np.savez("work/" + key, x=x, rows=rows)
    print(key, out["E"], out["balance"], out["energy"], sec, flush=True)
    return out


def longer():
    keys = ["longA", "longB", "longC"]
    data = [old(k) for k in keys]
    assert all(d["p"] == old("fits1")["p"] for d in data)
    y = [bank(k)[1] for k in keys]
    assert all(r.shape == (16, 1152, 8) for r in y)
    a = stats(np.concatenate([y[0], y[2]]), data[0]["seconds"] + data[2]["seconds"], 27)
    a["reference"] = gap(a["E"])
    v, s = a["E"]
    b, t = data[1]["E"]
    a["singletMinusFixed"] = [v - b, np.hypot(s, t)]
    put("long3", a)
    print("long3", a["E"], a["singletMinusFixed"], a["reference"])


def direct(key, seed, count, fit, short):
    s = BCC(fit if fit != "bare" else None, short == "short")
    z = run(s, key, int(seed), 1350, int(count), 6, 0.136)
    z.update(fit=fit, short=short == "short")
    put(key, z)


if __name__ == "__main__":
    if sys.argv[1] == "long3":
        longer()
    else:
        direct(*sys.argv[1:])
