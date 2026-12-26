"""Count distinct balanced strings with a sector path within one sampler move."""

import sys
import tempfile
from collections import defaultdict
from itertools import product
from math import comb
from pathlib import Path

# Symbols denote empty, up, down, both. The labels are charge and twice Sz.
P, Z = (0, 1, 1, 2), (0, 1, -1, 0)
S = range(4)


def moves(a, b):
    yield b, a
    for bit in (1, 2):
        if (a ^ b) & bit:
            yield a ^ bit, b ^ bit


def count(layers):
    # An open edit stores the required second input b and substitute d.
    # Its current label offset is completely determined by b minus d.
    n = len(layers)
    dp = {(0, 0, True, False, frozenset()): 1}
    for layer in layers:
        nxt = defaultdict(int)
        for (N, z, clean, done, open_edits), multiplicity in dp.items():

            def has(a, N=N, z=z, layer=layer):
                return (N, z, P[a], Z[a]) in layer

            for a in S:
                ok = clean and has(a)
                end = done and has(a)
                edits = set()
                for b, d in open_edits:
                    shifted = N + P[b] - P[d], z + Z[b] - Z[d]
                    if (*shifted, P[a], Z[a]) in layer:
                        edits.add((b, d))
                    if a == b and (*shifted, P[d], Z[d]) in layer:
                        end = True
                if clean:
                    for b in S:
                        for c, d in moves(a, b):
                            if c != a and has(c):
                                edits.add((b, d))
                if ok or end or edits:
                    nxt[N + P[a], z + Z[a], ok, end, frozenset(edits)] += multiplicity
        dp = nxt
    return tuple(
        sum(
            v
            for (N, z, u, f, _), v in dp.items()
            if (N, z) == (n, 0) and (u or (allow and f))
        )
        for allow in (False, True)
    )


def test_small():
    # Exhaust all 400 balanced six-site strings for several sparse families.
    import random

    rng = random.Random(42)
    strings = [
        x
        for x in product(S, repeat=6)
        if sum(P[a] for a in x) == 6 and sum(Z[a] for a in x) == 0
    ]
    assert len(strings) == 400

    def path(x):
        n = z = 0
        for a in x:
            yield (n, z, P[a], Z[a])
            n += P[a]
            z += Z[a]

    for num in (1, 4, 7, 16, 400):
        layers = [set(row) for row in zip(*(path(x) for x in rng.sample(strings, num)))]
        possible = {
            x for x in strings if all(e in layer for e, layer in zip(path(x), layers))
        }
        broad = set(possible)
        for x in possible:
            for i in range(6):
                for j in range(i):
                    for a, b in moves(x[i], x[j]):
                        v = list(x)
                        v[i], v[j] = a, b
                        broad.add(tuple(v))
        assert count(layers) == (len(possible), len(broad))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_small()
    from spin_check import blocks, load_sz

    with tempfile.TemporaryDirectory() as tmp:
        _, state = load_sz(Path(sys.argv[1]), sys.argv[2], Path(tmp))
        layers = [set(blocks(t, i, 102)) for i, t in enumerate(state.tensors)]
        assert len(layers) == 102
        total = comb(102, 51) ** 2
        print("balanced", total)
        for label, value in zip(("path", "path_or_one_move"), count(layers)):
            print(label, value, value / total)
