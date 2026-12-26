"""Exact Taylor test of pair rotations, with a four-state atom. Standard library."""
from fractions import Fraction as F
from itertools import combinations


J = (1, 1, -2)
COST = F(1, 2)  # one dipole, ground energy zero


def apply(state, pairs, *, rotation):
    """Apply S or W, where H = A + t W and |psi> = exp(t S)|G>."""
    out = {}
    for x, amp in state.items():
        for i, j in pairs:
            for a, weight in enumerate(J, 1):
                # The real dipole D_a interchanges 0 and a only.
                if x[i] not in (0, a) or x[j] not in (0, a):
                    continue
                y = list(x)
                y[i], y[j] = a - x[i], a - x[j]
                y = tuple(y)
                term = amp * F(weight, (j - i)**3)
                if rotation:
                    # S acts on 00 and aa only. W also has 0a <-> a0.
                    if x[i] != x[j]:
                        continue
                    term *= (1 if x[i] else -1) / (2 * COST)
                out[y] = out.get(y, 0) + term
    return out


def dot(left, right, *, atomic=False):
    def energy(x):
        return COST * (len(x) - x.count(0)) if atomic else 1
    return sum(v * right.get(x, 0) * energy(x) for x, v in left.items())


def check(n):
    pairs = list(combinations(range(n), 2))
    state = [{(0,) * n: F(1)}]
    # Powers S^k G/k!, including all products on disjoint pairs.
    for k in range(1, 5):
        step = apply(state[-1], pairs, rotation=True)
        state.append({x: v/k for x, v in step.items()})
    norm2 = [sum(dot(state[i], state[k-i]) for i in range(k+1)) for k in range(5)]
    assert norm2 == [1, 0, 0, 0, 0]
    if n >= 4:
        assert any(x.count(0) == n-4 and v for x, v in state[2].items())

    acted = [apply(s, pairs, rotation=False) for s in state[:3]]
    energy = []
    for k in range(4):
        value = sum(dot(state[i], state[k-i], atomic=True) for i in range(k+1))
        value += sum(dot(state[i], acted[k-1-i]) for i in range(k))
        energy.append(value)
    # Compare with separation sums obtained by counting positions at each gap.
    s6 = sum(F(n-h, h**6) for h in range(1, n))
    triple = sum(F(n-h-k, (h*k*(h+k))**3)
                 for h in range(1, n) for k in range(1, n-h))
    assert energy == [0, 0, -6*s6, -36*triple]
    print(f"N={n} norm²=1+O(t^5) E2={energy[2]} E3={energy[3]}")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for sites in (2, 4, 6):
        check(sites)
