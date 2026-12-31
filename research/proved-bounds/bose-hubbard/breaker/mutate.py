"""Do the tests notice errors? Each line changes one thing in a copy of the certificate of L = 8, U = 16.8 and reports what own.py and states.py say."""
import numpy as np
import own, states

CELL = "L8_U16.8"
quiet = lambda *a, **k: None
code, rest, *_ = own.rest_of(CELL)
S = states.random_cluster(8, (2, 2), 5, top=5)
print("untouched: identity off by", states.sides(CELL, S, code, rest, log=quiet)[0], flush=True)


def one(block, i, j, x, y, by):
    """Adds `by` to one entry and to its transpose, so that Z stays Hermitian."""
    def change(a, Z):
        if a == block:
            Z[i, j, x, y] += by
            if (i, j, x, y) != (j, i, -x % 8, -y % 8): Z[j, i, -x % 8, -y % 8] += by
    return change


rng = np.random.default_rng(1)
for block, n in ((0, 68), (1, 68), (2, 28), (3, 10)):
    i, j, x, y = rng.integers(n), rng.integers(n), rng.integers(8), rng.integers(8)
    c = one(block, i, j, x, y, 1e-6)
    print(f"block {block} entry {(i, j, x, y)} + 1e-6, coefficients kept: identity off by {states.sides(CELL, S, code, rest, change=c, log=quiet)[0]:.1e}", flush=True)
for by in (-1e-6, -1e-3):
    out = own.floor(CELL, change=one(0, 5, 5, 0, 0, by), log=quiet)
    print(f"diagonal entry of one operator {by}: floor becomes {out[0]}", flush=True)
# wrong algebra: forget Q in B B' = 4 E_33 + R + Q; forget E_11 = 1 - ... - Q; wrong size of hopping
keep = dict(own.PAIR)
bd = own.CODE["Bd"]
own.PAIR[bd, bd] = {"E33": 4.0, "R": 1.0}
c2, r2, *_ = own.rest_of(CELL)
print("B B' without Q: identity off by", states.sides(CELL, S, c2, r2, log=quiet)[0], flush=True)
own.PAIR.update(keep)
old = own.energy
own.energy = lambda rest, U, sign=1: (old(rest, U, sign), own.add_product(rest, own.LD(1e-6), {(0, 0): own.matrix("E01"), (1, 0): own.matrix("E10")}))
c3, r3, *_ = own.rest_of(CELL)
print("hopping wrong by 1e-6: identity off by", states.sides(CELL, S, c3, r3, log=quiet)[0], flush=True)
