"""The author's exact cells (exact.txt, small.txt) against the referee's own: energies, and his floor against my proved floor.   python3 compare.py"""
import json, os
from fractions import Fraction as F

UP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
mine = {}
for l in open("/tmp/ising_ref/mine/ed24.json"):
    r = json.loads(l)
    a, b = (r["W"], r["ringW"]), (r["P"], r["ringP"])
    for k in ((a, b), (b, a)):
        mine[k, F(r["h"])] = r
worst, seen, bad = 0, 0, 0
for name in ("exact.txt", "small.txt"):
    for l in open(f"{UP}/{name}"):
        w, p, ow, op, h, low, E = l.split()[:7]
        r = mine.get((((int(w), int(ow == "0")), (int(p), int(op == "0"))), F(h)))
        if r is None:
            if int(w) * int(p) > 16: print(f"{w}x{p} open {ow} {op} h {h}: not recomputed")
            continue
        seen += 1
        worst = max(worst, abs(float(E) - r["E"]))
        bad += float(low) > r["floor"]
        if int(w) * int(p) > 16:
            print(f"{w}x{p} open {ow} {op} h {h:4s} his E {float(E):.9f}  my E {r['E']:.9f}  his floor {low}  my floor {r['floor']:.9f}  bonds {r['bonds']}  {'ok' if float(low) <= r['floor'] else 'HIS FLOOR IS HIGHER'}")
print("lines compared", seen, "; largest difference of an energy", f"{worst:.1e}", "; floors of his above mine", bad)
