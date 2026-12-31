"""Normal ordering of fermion operators with symbolic orbitals, and means in a state averaged over spin rotations.

An operator is a list of (1 for c' or 0 for c, orbital symbol, spin). `anticommutator` gives <{X', Y}> for sums of three-operator strings as a
list of terms (coefficient, equal orbitals, moment); the terms with three c' and three c cancel, so only one- and two-body moments remain:
a moment is () for 1, (i, j) for gamma_ij = <E_ij>, (i, j, k, l) for Gamma(ij|kl) = <sum_st c'_is c'_kt c_lt c_js>."""
from fractions import Fraction


def normal(ops):
    """The string as a sum of (sign, pairs of equal orbitals, string with all c' on the left)."""
    todo, out = [(1, (), tuple(ops))], []
    while todo:
        a, same, w = todo.pop()
        for i in range(len(w) - 1):
            x, y = w[i], w[i + 1]
            if x[0] == 0 and y[0] == 1:
                todo.append((-a, same, w[:i] + (y, x) + w[i + 2:]))
                if x[2] == y[2]: todo.append((a, same + ((x[1], y[1]),), w[:i] + w[i + 2:]))
                break
        else:
            out.append((a, same, w))
    return out


def mean(w):
    """Mean of a normal ordered string of at most four operators: list of (coefficient, moment)."""
    if not w: return [(Fraction(1), ())]
    if len(w) == 2:
        return [(Fraction(1, 2), (w[0][1], w[1][1]))] if w[0][2] == w[1][2] else []
    (_, x, s1), (_, y, s2), (_, z, s3), (_, v, s4) = w                    # A d(s1, s4) d(s2, s3) + B d(s1, s3) d(s2, s4)
    A, B = s1 == s4 and s2 == s3, s1 == s3 and s2 == s4
    return [(Fraction(2 * A - B, 6), (x, v, y, z)), (Fraction(A - 2 * B, 6), (x, z, y, v))]


def dagger(ops):
    return [(1 - k, x, s) for k, x, s in reversed(ops)]


def anticommutator(X, Y):
    """X, Y: lists of (coefficient, string). Orbitals of Y are replaced by those of X where they are equal."""
    total, three = {}, {}
    for a, x in X:
        for b, y in Y:
            for w in (dagger(x) + list(y), list(y) + dagger(x)):
                for f, same, v in normal(w):
                    if len(v) == 6:                                       # sorted with its sign, to see that these terms cancel
                        c, d, sign = list(v[:3]), list(v[3:]), 1
                        for part in (c, d):
                            for i in range(2):
                                for j in range(2 - i):
                                    if part[j] > part[j + 1]: part[j], part[j + 1] = part[j + 1], part[j]; sign = -sign
                        three[tuple(c + d)] = three.get(tuple(c + d), 0) + a * b * f * sign
                        continue
                    name = {}
                    for i, j in same: name[max(i, j)] = min(i, j)
                    for g, m in mean(v):
                        key = (tuple(sorted((min(p), max(p)) for p in same)), tuple(name.get(i, i) for i in m))
                        total[key] = total.get(key, 0) + a * b * f * g
    assert not any(three.values())
    return [(float(f), same, m) for (same, m), f in sorted(total.items()) if f]


UP, DN = 0, 1
# spin 1/2: a single c, or sum_s c'_as c_bs c_c,up for any three orbitals; spin 3/2: c'_a,dn c_b,up c_c,up, b < c
one = lambda c: [(1, [(0, c, UP)])]
half = lambda a, b, c: [(1, [(1, a, s), (0, b, s), (0, c, UP)]) for s in (UP, DN)]
three_halves = lambda a, b, c: [(1, [(1, a, DN), (0, b, UP), (0, c, UP)])]
TERMS = {("c", "c"): anticommutator(one("a"), one("d")), ("c", "T"): anticommutator(one("a"), half("d", "e", "f")),
         ("T", "T"): anticommutator(half("a", "b", "c"), half("d", "e", "f")), ("W", "W"): anticommutator(three_halves("a", "b", "c"), three_halves("d", "e", "f"))}

if __name__ == "__main__":
    for k, t in TERMS.items():
        print(k, len(t))
        for x in t[:60]: print("   ", x)
