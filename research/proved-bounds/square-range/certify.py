"""Certificates for the square lattice with nearest-neighbour coupling 1 and diagonal coupling J2.

    python3 certify.py 1/2                 search from nothing: first on a 14 x 14 grid of momenta, then on all cells
    python3 certify.py 11/20 from 1/2      search from the state that the search at another coupling left in build/
    python3 certify.py 1/2 extend          from the finished certificate to one for all momenta (infinite lattice)

A certificate is a file certificates/J2_<value>.npz (every_<value>.npz for all momenta) with integers for the classes of
Gram entries and the equalities; proof.py says what it proves and replay.py checks it. The search takes about half an hour of one core from nothing, less otherwise.
"""
import os
import pickle
import sys
from decimal import ROUND_FLOOR, Decimal
from fractions import Fraction
import numpy as np
import relax
import solve
from proof import GRID, exact_floor, lifts, positive, real_space, reserve, valley
from reduce import reduce

HERE = os.path.dirname(os.path.abspath(__file__))
REACH, GAP, PAIRS = 6, 5, 25                             # see relax.Block.classes and relax.operators
SMALL, CELLS = {14: 1.0}, {14: 0.25, 16: 0.25, 18: 0.25, 20: 0.25}
COLD = (2e-2, 150), (6e-3, 200), (2e-3, 250), (7e-4, 200)      # penalty and number of steps on the small grid
JOIN = (7e-4, 140), (2e-4, 50), (4e-4, 40), (1e-4, 30)   # from the small grid to all cells
WARM = (2e-3, 30), (5e-4, 40), (1e-4, 30)                # from another coupling


def tables(log=print):
    """The integer tables, kept in build/ after the first time."""
    path = os.path.join(HERE, "build", f"tables_{REACH}_{GAP}_{PAIRS}.pkl")
    if os.path.exists(path):
        with open(path, "rb") as f:
            return pickle.load(f)
    T = relax.Tables(relax.operators(pairs=PAIRS, local=PAIRS), relax.stationary(), REACH, GAP, log)
    T.lib = None
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "wb") as f:
        pickle.dump(T, f)
    os.replace(path + ".part", path)
    return T


def factors(P):
    """Scale of the operators behind each row of A."""
    out = []
    for b in P.blocks:
        out.append(b.factor[b.rep[0]] * b.factor[b.rep[1]])
        if b.identity:
            out += [b.factor[b.lone], [1.0]]
    return np.concatenate(out)


def whole(P, z, lam):
    """Integers from the numbers of the solver (z independent of the grid, lam for the original equalities)."""
    unit = P.unit / float(GRID)
    return np.rint(z * factors(P) * unit).astype(np.int64), np.rint(np.asarray(lam) * unit).astype(np.int64)


def down(x, digits=7):
    """Decimal text that is not above the fraction x."""
    return str((Decimal(x.numerator) / Decimal(x.denominator)).quantize(Decimal(1).scaleb(-digits), ROUND_FLOOR))


def path(value):
    v = Fraction(value)
    return os.path.join(HERE, "certificates", f"J2_{v.numerator}-{v.denominator}.npz")


def save(name, x, lam, value, cells):
    at = np.nonzero(x)[0]
    np.savez_compressed(name, at=np.diff(at, prepend=0).astype(np.uint32), x=x[at], lam=lam, J2=str(Fraction(value)), cells=cells,
                        shape=(REACH, GAP, PAIRS), rows=len(x))


def load(name):
    f = np.load(name, allow_pickle=False)
    assert tuple(f["shape"]) == (REACH, GAP, PAIRS)
    x = np.zeros(int(f["rows"]), dtype=np.int64)
    x[np.cumsum(f["at"].astype(np.int64))] = f["x"]
    return x, f["lam"], Fraction(str(f["J2"])), [int(L) for L in f["cells"]]


def wanted(block, kind, sites):
    """Ground-state conditions are kept for neighbours and diagonal pairs only: the others carry no weight, but lifting them is dear."""
    return block < 3 or (kind == 4 and relax.distance(*sites) <= 2)


def room(P, least):
    """Lift per block that makes the matrices positive; more where the identity's own entry is involved."""
    return [2.5 * max(-v, 0) + 3e-10 if b.identity else max(-v, 0) + 2e-11 for v, b in zip(least, P.blocks)]


def search(T, value, start=None):
    """start: coupling whose saved state is used."""
    state = lambda v: os.path.join(HERE, "build", "state_" + os.path.basename(path(v)))
    P = reduce(relax.Relaxation(T, (1, value)))
    solve.keep_only(P, wanted)
    if start is None:
        S0 = solve.Solver(P, SMALL, rho=COLD[0][0])
        for i, (rho, steps) in enumerate(COLD):
            if i:
                S0.change(rho)
            z, _ = S0.run(steps, memory=15, w=S0.w if i else None)
        S = solve.Solver(P, CELLS, rho=JOIN[0][0])
        w, plan = S.warm(S.take(S0.out(z)), SMALL, S0.s), JOIN
        del S0
    else:
        f = np.load(state(start))
        S, w, plan = solve.Solver(P, CELLS, rho=float(f["rho"])), f["w"].astype(float), WARM
    S.s = S.positive(w, True)
    S.u = w - S.s
    for rho, steps in plan:
        S.change(rho)
        z, lam = S.run(steps, memory=10, every=max(steps // 2, 1), w=S.w)
    np.savez(state(value), w=S.w.astype(np.float32), rho=S.rho)
    _, z, lam, least = S.finish(z, lam)
    x, lam = whole(P, S.out(z), lam @ P.combine)
    save(path(value), x, lam, value, sorted(CELLS))
    d = lifts(P, x, room(P, least))
    print(f"J2 = {value}: floor {down(exact_floor(P, x, lam, d))} on the cells",
          [L for L in CELLS if positive(P, x, d, L)], flush=True)


def extend(T, value, points=400, turns=5):
    """Changes the certificate for CELLS into one for all momenta: the reserve that proof.everywhere asks for goes onto the
    diagonals and the identity is restored by small changes of all entries, which costs much less than a lift at the end."""
    P = reduce(relax.Relaxation(T, (1, value)))
    solve.keep_only(P, wanted)
    S, unit = solve.Solver(P, CELLS), P.unit / float(GRID)
    x, lam, _, _ = load(path(value))
    z = S.take(x / (factors(P) * unit))
    lam, need = np.linalg.lstsq(P.combine.T, lam / unit, rcond=None)[0], None
    for turn in range(turns):
        x = whole(P, S.out(z), lam @ P.combine)[0]
        space = [full for full, _ in real_space(P, x, [np.zeros(b.n, dtype=np.int64) for b in P.blocks])]
        if turn == 0:
            need = [1.05 * reserve(B, full, points)[0] for B, full in zip(P.blocks, space)]
        lows = []
        for B, s, full, rows, r in zip(P.blocks, P.start, space, S.diagonals(), need):
            here = r if turn else 0 * r
            lows.append(min(valley(B, full, here, L) for L in ((26, 34) if B.n > 100 else (60, 140))))
            z[rows] += (r - here)[B.rep[0][rows - s]] + 1.2 * max(-lows[-1], 0)
        z, lam = S.tidy(z, lam)
        z = S.corner(z)
        print(f"J2 = {value} turn {turn}: value {S.value(z, lam)[0]:.7f}, least eigenvalues before", [f"{v:.1e}" for v in lows], flush=True)
    x, lam = whole(P, S.out(z), lam @ P.combine)
    save(path(value).replace("J2_", "every_"), x, lam, value, [])


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    if sys.argv[2:] == ["extend"]:
        extend(tables(), sys.argv[1])
    else:
        search(tables(), sys.argv[1], sys.argv[3] if len(sys.argv) > 3 else None)
