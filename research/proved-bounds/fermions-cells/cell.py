"""Searches the certificate of one cell.

    python3 cell.py name '{"side": [4, 8], "U": 8, "density": 0.875}' '[[rho, steps, rescale], ...]' [start]

start: an earlier search with the same operators; its matrices and its basis are taken over. Otherwise a short run gives the basis.
The matrices of the solver go to build/name.npz after every stage, the best certificate so far to certificates/name.npz."""
import fcntl
import json
import os
import sys
import time
import relax
import certify
import balance
import solve
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = dict(U=8.0, tp=0.0, density=0.875, grid=9, odd=[99] * 5, even=[99] * 5, cubic=3, quartic=2, pairs=8, bond=1, still=3, wide=certify.WIDE,
            only=["h", "h+"], numbers=True)
SCHEDULE = [[1.0, 80], [1.0, 120, 1], [1.0, 300, 1], [0.3, 100]]
DRESS = os.environ.get("DRESS", "0") == "1"
MEMORY = int(os.environ.get("MEMORY", 16))


def search(name, q, steps, start=None):
    t0 = time.time()
    say = lambda *a, **k: print(*a, f"[{time.time() - t0:.0f}s]", flush=True)
    lock = open(os.environ.get("LOCK", "/tmp/build.lock"), "w")
    fcntl.flock(lock, fcntl.LOCK_EX)                   # one build at a time: it needs the most memory
    P = relax.build(q, log=say)
    B = P.blocks
    for b in B if not DRESS else ():                   # the search needs only the compact tables
        b.arrays()
        b.place = b.gather = b.sign = None
    P.words.lib.words_free()
    lock.close()
    if start:
        d = np.load(os.path.join(HERE, "build", start + ".npz"))
        m, state = list(d["m"]), d["state"].astype(float)
        if DRESS:
            P.dress(coef=m)
        P.rescale(scales=np.split(d["scale"], np.cumsum([b.n for b in B])[:-1]))
        S = solve.Solver(P, steps[0][0])
        w = S.start_from(state)
    else:
        S = solve.Solver(P, 3e-2)
        S.run(80, every=80, log=say, memory=MEMORY)
        S.change(1e-2)
        S.run(40, every=40, w=S.w, log=say, memory=MEMORY)
        v = [x / b.size for b, x in zip(B, P.collect(S.view(S.s)))]
        if DRESS:
            m = P.dress(forms=v)
            S = solve.Solver(P, steps[0][0])
            w = S.start_at(P.matrices([T @ x for T, x in zip(P.turned, v)]), [np.zeros(len(b.count)) for b in B])
        else:
            m = []
            S.rho = steps[0][0]
            w = S.start_at(P.matrices(v), [np.zeros(len(b.count)) for b in B])
    say(f"solver: {S.lu.nnz / 1e6:.0f}M factor entries, {S.m} moments, {S.e} equalities, {len(S.weight)} matrix entries")
    best = -np.inf
    for i, (rho, n, *again) in enumerate(steps):
        if again and again[0]:                         # bring the matrices and their weights to like size
            f = balance.factors(P, S, rho)
            state = S.state()
            P.rescale(scales=[b.scale * x for b, x in zip(B, f)])
            del S
            S = solve.Solver(P, rho)
            w = S.start_from(state, f)
        elif i:
            S.change(rho); w = S.w
        z, lam = S.run(n, every=100, w=w, log=say, memory=MEMORY)
        np.savez(os.path.join(HERE, "build", name + ".npz"), m=np.array(m), scale=np.concatenate([b.scale for b in B]), state=S.state().astype(np.float32))
        z, lam = S.polish(z, lam, 60, 1e-9)
        low = S.lift(z, lam)[0]
        say(f"POLISHED {low:.6f} energy {P.c @ S.y:.6f} rho {rho}")
        if low > best:
            best = low
            np.savez_compressed(os.path.join(HERE, "certificates", name + ".npz"), q=json.dumps(q), z=np.concatenate(P.plain(z) if DRESS else z), lam=lam, rows=P.rows,
                                scale=np.concatenate([b.scale for b in B]))
    say(f"BEST {name} {best:.6f}")


if __name__ == "__main__":
    q = dict(BASE, **json.loads(sys.argv[2]))
    if q["wide"] == "narrow":
        q["wide"] = certify.NARROW
    search(sys.argv[1], q, json.loads(sys.argv[3]) if sys.argv[3:] and sys.argv[3] else SCHEDULE, *sys.argv[4:5])
