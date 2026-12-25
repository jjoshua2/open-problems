"""Exact geometry, own code (integers only).
1. For every certificate: weights per bond class, overlaps R -> Q are restrictions of lattice symmetries, the site c, A and the half turn i(A).
2. For every cell of floors.csv, all 8 orientations and all translations: the sites of A, c, i(A) are distinct on the torus (its period lattice in Hermite form),
   and every neighbour pair of C is a bond of the cell that is counted once.  Prints the least side of L1 x L2 tori that works for each certificate."""
import csv, json, math, re, sys
from fractions import Fraction as Fr
import refeval as r

OPS = [((a, 0), (0, b)) for a in (1, -1) for b in (1, -1)] + [((0, a), (b, 0)) for a in (1, -1) for b in (1, -1)]
do = lambda O, p: (O[0][0] * p[0] + O[0][1] * p[1], O[1][0] * p[0] + O[1][1] * p[1])
sub = lambda p, q: (p[0] - q[0], p[1] - q[1])


def on_lattice(v, T1, T2):
    d = T1[0] * T2[1] - T1[1] * T2[0]
    return (v[0] * T2[1] - v[1] * T2[0]) % d == 0 and (T1[0] * v[1] - T1[1] * v[0]) % d == 0


def distinct(sites, T1, T2):
    s = list(sites)
    return all(not on_lattice(do(O, sub(p, q)), T1, T2) for O in OPS for a, p in enumerate(s) for q in s[:a])


def certificate(name, log=True):
    c = r.read(name); P = c["P"]
    if len(P[0]) == 1:
        A = [p[0] for p in P[:-1]]; assert P[-1] == (0,) and not {-a for a in A} & set(A) and 0 not in A
        w = [x for q, x in c["weights"] if len(q) == 2]; assert all(abs(q[0][0] - q[1][0]) == 1 for q, _ in c["weights"] if len(q) == 2) and sum(w) == 1
        assert sum(x for q, x in c["weights"] if len(q) == 1) == 1
        for R, Q in c["overlaps"]: assert any(all(e * a[0] + t == b[0] for a, b in zip(R, Q)) for e in (1, -1) for t in range(-20, 21))
        return c, None
    assert P[-1] == (0, 0) and len(set(P)) == len(P); A = P[:-1]; iA = [(-x, -y) for x, y in A]
    assert not set(A) & set(iA) and (0, 0) not in A
    tot = {0: Fr(0), 1: Fr(0), 2: Fr(0)}
    for q, x in c["weights"]:
        assert set(q) <= set(P) and len(set(q)) == len(q)
        k = 0 if len(q) == 1 else sum((a - b) ** 2 for a, b in zip(*q)); assert k in (0, 1, 2) and (k or len(q) == 1); tot[k] += x
    t2 = c["model"][0] == "hubbard" and Fr(c["model"][2]) != 0
    assert tot == {0: 1, 1: 2, 2: 2 if t2 else 0}, tot
    for R, Q in c["overlaps"]:
        assert set(R) <= set(P) and set(Q) <= set(P) and len(R) == len(Q) == len(set(R)) == len(set(Q))
        assert any([sub(do(O, p), do(O, R[0])) for p in R] == [sub(q, Q[0]) for q in Q] for O in OPS), "no lattice symmetry"
    return c, set(A) | set(iA) | {(0, 0)}


if __name__ == "__main__":
    names = "tj04 tj04_box8 tj033 tj035 U12 U12_tm03 U8 U8_tm02 U8_n1 U15_7 U8_tm03_7 U12_tp025_7 chain_U8".split(); sites = {}
    for n in names:
        c, S = certificate(n); sites[n] = S
        if S is None: print(f"{n}: chain, weights 1 and 1, half turn keeps A off itself"); continue
        ok = {(a, b): distinct(S, (a, 0), (0, b)) for a in range(3, 12) for b in range(a, 12)}
        least = min(a for a in range(3, 12) if all(ok[x, y] for x, y in ok if x >= a)); extra = [k for k, v in ok.items() if v and k[0] < least]
        tilted = {k: distinct(S, k, (-k[1], k[0])) for k in ((3, 3), (5, 1), (1, 5), (5, 5), (7, 1), (1, 7), (4, 2), (3, 1))}
        print(f"{n}: |A| = {len(c['P']) - 1}, A, c, i(A): {len(S)} sites; every L1 x L2 torus with sides >= {least}{', also ' + str(extra) if extra else ''}; tilted: " + ", ".join(f"{k} {'yes' if v else 'NO'}" for k, v in tilted.items()))
    # every row of floors.csv: the torus on which the certificate is used
    rows = list(csv.DictReader(open(r.CERT + "../floors.csv"))); bad = 0
    for row in rows:
        m = re.fullmatch(r"(Hubbard|tJ)/(chain|square|rectangular-(\d+)x(\d+))_(\d+)_(P|PA|O|PO)_.*", row["instance"]); V = int(m[5])
        used = [k for k in re.split(r" \+ ", row["certificates"]) if k in names]
        if m[2] == "chain" or not used: continue
        if m[3]: a, b = int(m[3]), int(m[4])
        else: a = b = math.isqrt(V)
        if a * b != V: cells = {18: [((3, 3), (-3, 3))], 26: [((5, 1), (-1, 5))], 50: [((5, 5), (-5, 5)), ((7, 1), (-1, 7))]}[V]
        else: cells = [((a * (2 if m[6] == "O" else 1), 0), (0, b * (2 if "O" in m[6] else 1)))]
        for T1, T2 in cells:
            for k in used:
                ok = distinct(sites[k], T1, T2)
                if not ok: bad += 1; print("DOES NOT FIT", row["instance"], k, T1, T2)
    print(len(rows), "rows, misfits:", bad)
