"""Smallest tori (all period lattices in Hermite form) on which the clusters fit in all eight orientations."""
import refeval as r, geometry as g
for n in ("small/tj5", "small/U8_5", "small/tj6", "U15_7", "tj04_box8", "tj04"):
    P = r.read(n)["P"]; S = set(P) | {(-x, -y) for x, y in P}; out = []
    for det in range(len(S), 40):
        for a in range(1, det + 1):
            if det % a: continue
            d = det // a
            for b in range(d):
                T1, T2 = (a, b), (0, d)
                if g.distinct(S, T1, T2):
                    # shortest vectors of the lattice
                    v = sorted(((x * a) ** 2 + (x * b + y * d) ** 2, (x * a, x * b + y * d)) for x in range(-9, 10) for y in range(-40, 41) if (x, y) != (0, 0))[:1]
                    out.append((det, T1, T2, v[0][0]))
        if len(out) > 6: break
    print(n, len(S), "sites:", out[:8])
