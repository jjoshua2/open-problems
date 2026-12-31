"""Positivity of Z(k) at ALL momenta of each cell (no stars for cell certificates), own operator norms, own lifts, compared with ../floors/*.json.
    python3 positive_cells.py NAME ..."""
import sys, os, json, pickle, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../../fermions-wide/breaker")
from positive import norm, periods
def star(k):
    x, y = (min(v % 1, -v % 1) for v in k); return min(x, y), max(x, y)
for name in sys.argv[1:]:
    D = pickle.load(open(f"{HERE}/work/{name}.pkl", "rb")); js = json.load(open(f"{HERE}/../floors/{name}.json"))
    assert js["value"] == D["value"] and js["mu"] == D["lam"][0]
    cost = [sum((s * norm(p, 0))**2 for s, p in zip(b["scale"], b["polys"])) for b in D["blocks"]]
    print(name, "cost per site", cost, "his", [float(x) for x in D["cost"]])
    def Z(b, k):
        M = b["full"] @ np.exp(2j * np.pi * ((b["shifts"] @ np.array(k)) % 1))
        assert abs(M - M.conj().T).max() < 1e-13
        return (M + M.conj().T) / 2
    cache = {}
    def least(ib, k):
        if (ib, k) not in cache:
            M = Z(D["blocks"][ib], k)
            try: np.linalg.cholesky(M - 1e-9 * np.eye(len(M))); cache[ib, k] = 1e-9
            except np.linalg.LinAlgError: cache[ib, k] = np.linalg.eigvalsh(M)[0]
        return cache[ib, k]
    if D["L"]:
        L = D["L"]; ks = [(x / L[0], y / L[1]) for x in range(L[0]) for y in range(L[1])]
        low = [min(np.linalg.eigvalsh(Z(b, k))[0] for k in ks) for b in D["blocks"]]
        lost = sum(max(0, -l + 1e-11) * c for l, c in zip(low, cost))
        got = {tuple(np.round(np.array(k) * L).astype(int)) for k in D["blocks"][0]["k"]}
        ops = 8 if L[0] == L[1] else 4
        orbit = {(x % L[0], y % L[1]) for a, b_ in got for sx in (1, -1) for sy in (1, -1) for x, y in [(sx * a, sy * b_)] + ([(sx * b_, sy * a)] if ops == 8 else [])}
        print(f"  all {len(ks)} momenta: least eigenvalue {low}, my loss {lost:.2e}, his {js['lost']}; his {len(got)} stars cover {len(orbit)}")
        continue
    rng = np.random.default_rng(3); err = 0
    for b in D["blocks"]:
        k = rng.random(2); e = np.linalg.eigvalsh(Z(b, k))
        for g in ((-k[0], k[1]), (k[0], -k[1]), (k[1], k[0]), (-k[1], k[0])): err = max(err, abs(np.linalg.eigvalsh(Z(b, g)) - e).max())
    print("  spectra at images of random momenta differ by", err)
    shapes = {periods(r["instance"])[:3] for r in csv.DictReader(open(HERE + "/../cells.csv")) if periods(r["instance"])}
    worst = 9
    for (a, _), (_, b), anti in sorted(s for s in shapes if s[0][1] == 0 and min(s[0][0], s[1][1]) >= D["box"]):
        ks = {star((x / a, (y + anti / 2) / b)) for x in range(a) for y in range(b)}
        low = [min(least(ib, k) for k in ks) for ib in (0, 1)]
        lost = sum(max(0, -l + 1e-11) * c for l, c in zip(low, cost)); key = f"{a}x{b}{'A' if anti else ''}"
        flag = "" if key in js["lost"] and lost <= js["lost"][key] else "   <-- NOT COVERED"
        print(f"  {key:8s} stars {len(ks):4d} least {low[0]:+.2e} {low[1]:+.2e} my loss {lost:.3e} his {js['lost'].get(key)}{flag}")
