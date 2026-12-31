"""Sensitivity of test 4a: for every overlap of a certificate, Q with two sites exchanged (each exchange with Q[0], or six at random), one singlet state of the real cell.
Prints the largest |average of X(R) - X(wrong Q)| per overlap; the right Q gives zero to rounding.  usage: python3 wrongmaps.py NAME CASE"""
import sys
import numpy as np
import cells, evaluate as ev, states
name, case = sys.argv[1:3]
cert = ev.read(name); nm, _, kind, ext, J = [c for c in cells.CASES if c[0] == case][0]
S, seen, bonds, canon, G, d, conv = cells.benchmark(kind, ext); Gam = cells.group(S, seen, bonds, canon, G, d)
at = lambda p: seen[tuple(canon([conv(p)])[0].tolist())]; rng = np.random.default_rng(100); partner = states.matching(rng, S, canon, G, len(S)); out = []
for X, (R, Q) in zip(cert["X"], cert["overlaps"]):
    op = states.Op(len(R), ev.Cached(X, len(R))); R, Q = np.array([at(p) for p in R]), np.array([at(p) for p in Q])
    mean = lambda s: np.mean([states.singlet_value(op, partner, g[s]) for g in Gam])
    r = mean(R); right = abs(r - mean(Q)); worst = []
    pairs = [(a, b) for a in range(len(Q)) for b in range(a)]
    for a, b in [pairs[k] for k in rng.permutation(len(pairs))[:6]]: w = Q.copy(); w[[a, b]] = w[[b, a]]; worst.append(abs(r - mean(w)))
    out.append(f"{len(R)} sites: right {right:.0e}, wrong {min(worst):.0e} to {max(worst):.0e}")
print(name, "on", case, "|", "; ".join(out), flush=True)
