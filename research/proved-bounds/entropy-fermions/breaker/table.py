"""Every row of ../floors.csv again, own parser and own few lines; writes verdict.csv.
Points of a cell (U, t2, floor): the certificates that fit (value + mu n), the exact energy at U = 0 (own matrix of the finite cell), and the floors of
../fermions for the same cell and electrons (as printed there; confirmed by its referee).  E0 at fixed electron numbers is concave in (U, t2) and does not decrease with U,
so the optimum of a small linear program is a floor.  Open cells: torus of mirrored copies, for t-J plus the least seam term (own water filling).
A printed floor is accepted if it does not exceed the optimum.  The floor to register is the same optimum with every certificate of ../certificates lowered by SLACK, rounded down to 6 decimals.
It is left empty on rows that are not to be registered (there the optimum may come from ../fermions alone)."""
import csv, json, math, os, re, sys
from decimal import Decimal, ROUND_FLOOR
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
import refeval as r, geometry as g

ROOT = "/home/user/open-problems/research/proved-bounds/"; HERE = ROOT + "entropy-fermions/"; SLACK = 1e-5
names = "tj04 tj04_box8 tj033 tj035 U12 U12_tm03 U8 U8_tm02 U8_n1 U15_7 U8_tm03_7 U12_tp025_7 chain_U8".split()
value = json.load(open(HERE + "certificates/floors.json")); C = {}
for n in names:
    c, S = g.certificate(n); C[n] = dict(v=value[n], mu=Fr(str(c["mu"])), S=S, kind=c["model"][0], par=tuple(Fr(x) for x in c["model"][1:]))
known = {row["instance"]: float(row["printed_floor"]) for row in csv.DictReader(open(ROOT + "fermions/breaker/verdict.csv"))}
BOX4 = json.load(open("po_values.json")) if os.path.exists("po_values.json") else {}      # own floors of the box4 certificates on 4 x 32 and 4 x 16 tori
down = lambda x: str(Decimal(repr(float(x))).quantize(Decimal("0.000001"), ROUND_FLOOR))


def parse(name):
    m = re.fullmatch(r"(Hubbard|tJ)/(chain|square|rectangular-(\d+)x(\d+))_(\d+)_(PA|PO|P|O)_(.*)", name); V = int(m[5]); a, b = (int(m[3]), int(m[4])) if m[3] else (V, 1) if m[2] == "chain" else (math.isqrt(V),) * 2
    if m[1] == "tJ": h, J = re.fullmatch(r"h(\d+)_J([\d.]+)", m[7]).groups(); return "tj", (Fr(1, 3) if J.startswith("0.33333") else Fr(J),), V - int(h), None, m[6], (a, b), V
    q = re.fullmatch(r"(\d+)_(-?[\d.]+)(?:_t12_(-?[\d.]+))?", m[7]); return "chain" if m[2] == "chain" else "hubbard", (Fr(q[2]), Fr(q[3] or 0)), 2 * int(q[1]), int(q[1]), m[6], (a, b), V


def free(a, b, bc, nf, t2):
    h = np.zeros((a * b,) * 2); at = lambda x, y: (x % a) * b + y % b
    for x in range(a):
        for y in range(b):
            for dx, dy, t in ((1, 0, 1.), (0, 1, 1.), (1, 1, t2), (1, -1, t2)):
                s = -1. if bc == "PA" and not 0 <= y + dy < b else 1.; i, j = at(x, y), at(x + dx, y + dy); h[i, j] -= t * s; h[j, i] -= t * s
    return 2 * np.linalg.eigvalsh(h)[:nf].sum() / (a * b) - 1e-10


def seam(a, b, bc, N, J):
    """(J / 8) min sum m_i n_i^2 / V: raise all n_i m_i together (n_i <= 1), by exact arithmetic."""
    m = [(x in (0, a - 1)) * (bc == "O") + (y in (0, b - 1)) for x in range(a) for y in range(b)]; n0, n1, n2 = m.count(0), m.count(1), m.count(2); assert n0 + n1 + n2 == a * b
    rest = Fr(max(N - n0, 0)); lam = rest / (n1 + Fr(n2, 2))                                    # n_i = lam / m_i while lam <= 1
    if lam <= 1: s = n1 * lam ** 2 + 2 * n2 * (lam / 2) ** 2
    else: s = n1 + 2 * n2 * ((rest - n1) / n2) ** 2                                             # edges are full, corners take the rest
    return J / 8 * s / (a * b)


def optimum(pts, U, t2):
    x = linprog([-p[2] for p in pts], A_eq=[[1] * len(pts), [p[1] for p in pts]], b_eq=[1, t2], A_ub=[[p[0] for p in pts]], b_ub=[U], bounds=(0, None), method="highs")
    return (-x.fun, " + ".join(f"{w:.3f} {p[3]}" for w, p in zip(x.x, pts) if w > 1e-9)) if x.status == 0 else (None, "")


def floor(name, slack=0., only_known=False):
    kind, par, N, nf, bc, (a, b), V = parse(name); dens = Fr(N, V)
    if kind == "chain": c = C["chain_U8"]; assert par == (8, 0); return c["v"] - slack + float(c["mu"] * dens), "chain_U8"
    if a * b != V: cells = {18: [((3, 3), (-3, 3))], 26: [((5, 1), (-1, 5))], 50: [((5, 5), (-5, 5)), ((7, 1), (-1, 7))]}[V]
    else: cells = [((a * (2 if bc == "O" else 1), 0), (0, b * (2 if "O" in bc else 1)))]
    fit = lambda c: all(g.distinct(c["S"], *t) for t in cells); own = [(n, c) for n, c in C.items() if c["kind"] == kind and fit(c)]
    if kind == "tj":
        s = float(seam(a, b, bc, N, par[0])) if "O" in bc else 0.; best = [(c["v"] - slack + float(c["mu"] * dens) + s, n) for n, c in own if c["par"] == par]; return max(best) if best else (None, "")
    pts = [] if only_known else [(float(c["par"][0]), float(c["par"][1]), c["v"] - slack + float(c["mu"] * dens), n) for n, c in own]
    if "O" in bc:                                                           # the torus of copies: box4 certificates of ../fermions, exact energy at U = 0 of that torus
        k = f"{a}x{b * 2}"
        if bc == "PO" and k in BOX4:
            for n, (val, mu, n0) in BOX4[k].items(): pts.append((8., 0., val + mu * (float(dens) - n0), n))
            pts.append((0., 0., free(a, 2 * b, "P", 2 * nf, 0.), "free"))
        if not pts: return None, ""
        return optimum(pts, float(par[0]), float(par[1]))
    if a * b == V:
        for t2 in sorted({float(par[1])} | {p[1] for p in pts}): pts.append((0., t2, free(a, b, bc, nf, t2), "free"))
        for k, f in known.items():
            q = parse(k)
            if q[0] == kind and q[2:] == (N, nf, bc, (a, b), V): pts.append((float(q[1][0]), float(q[1][1]), f, "../fermions at U=%s t2=%s" % q[1]))
    return optimum(pts, float(par[0]), float(par[1]))


if __name__ == "__main__":
    reg = {}
    for row in csv.DictReader(open("/tmp/ri2/BEST_CERTIFIED_LOWER_BOUNDS.csv")): reg[row["instance"]] = (float(row["physical_lower_decimal"]), row["proof_key"])
    for line in open("/tmp/ri2/CERTIFIED_LOWER_BOUNDS.md"):                  # newer rows of the ledger itself
        m = re.match(r"\|\s*`?((?:Hubbard|tJ)/[^\s|`]+)`?\s*\|([^|]*)\|(?:[^|]*)\|([^|]*)\|", line)
        if m:
            x = re.findall(r"-?\d+\.\d+|-?\d+(?=\s*t)", m[2].split("=")[-1])
            if x and float(x[0]) > reg.get(m[1], (-1e9,))[0] + 1e-9: reg[m[1]] = (float(x[0]), m[3].strip()[:60]); print("ledger newer than the index:", m[1], x[0], m[3].strip()[:60])
    rows = list(csv.DictReader(open(HERE + "floors.csv"))); out, bad, margin = [], 0, []
    for row in rows:
        name, printed = row["instance"], float(row["floor"]); best = float(row["best_energy"]) if row["best_energy"] else None
        v, how = floor(name); w, _ = floor(name, SLACK); safe = float(down(w)); flags = []
        if printed > v + 1e-9: flags.append("PRINTED ABOVE MY VALUE"); bad += 1
        if best is not None and printed >= best: flags.append("ABOVE BEST ENERGY"); bad += 1
        margin.append(v - printed); old, key = reg.get(name, (None, "")); fer = known.get(name)
        held = "hold back" in row["note"]
        if held: verdict = f"do not register (trial cell; floor with slack {down(w)})"
        elif old is not None and safe <= old: verdict = f"do not register (registry has {old:.7f})"
        elif fer is not None and safe <= fer: verdict = f"do not register (../fermions has {fer:.6f})"
        else: verdict = "register"
        out.append(dict(instance=name, printed_floor=row["floor"], referee_value=f"{v:.8f}", floor_to_register=down(w) if verdict == "register" else "", registered_now="" if old is None else f"{old:.7f}", registered_method=key, best_energy=row["best_energy"], certificates=how, verdict=verdict))
        print(f"{name:52s} printed {printed:.6f} mine {v:.8f} (+{v - printed:.1e}) register {down(w)} old {old} | {how} | {verdict} {' '.join(flags)}")
    with open("verdict.csv", "w", newline="") as f: w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
    print(len(rows), "rows;", bad, "flags; printed below mine by", min(margin), "to", max(margin), ";", sum(o["verdict"] == "register" for o in out), "to register;", sum(row["better"] == "yes" for row in rows), "marked better by the author")
