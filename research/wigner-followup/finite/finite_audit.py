"""Independent rational check after running the signed interval certificates.

Use Python 3.10+ with assertions. The optional argument is the finite package.
This checks input identity, constants, source mapping and endpoint arithmetic.
The interval proof still requires the C++ checker and its documented build.
"""
import csv
import hashlib
import json
import re
import sys
from fractions import Fraction as Q
from functools import cache
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent).resolve()
if not (ROOT / "baseline.csv").exists():
    ROOT = ROOT / "finite"


# pi/4 = atan(1/2) + atan(1/3). Use even/odd partial sums.
def series(k, count):
    return sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(count))


def floor(x, digits):
    n = 10**digits
    return Q((x*n)//1, n)


pi_lo = floor(4*(series(2, 82) + series(3, 58)), 45)
pi_hi = pi_lo + Q(1, 10**45)
assert pi_hi > 4*(series(2, 83) + series(3, 59))


def sqrt_pair(x):
    scale = 10**46
    m = isqrt((x.numerator * scale**2)//x.denominator)
    bounds = Q(m, scale), Q(m+1, scale)
    assert bounds[0]**2 <= x < bounds[1]**2
    return bounds


s3_lo, s3_hi = sqrt_pair(3)


def witness(path):
    w = json.loads(path.read_bytes(), parse_int=Q, parse_float=Q)
    p = w["p"]
    i = p.index(max(p, key=abs))
    p[i] += 1-sum(p)
    assert sum(p) == 1
    cols = "abcdpolt"
    assert all(len(w[a]) == len(w[b]) for a, b in zip(cols[:4], cols[4:]))
    assert min(w["a"]+w["b"]+w["c"]+w["d"]) > 0 and min(w["t"]) >= 0
    assert 6*sum(t*d for t, d in zip(w["t"], w["d"])) <= 5*sum(w["t"])
    data = list(map(int, path.with_suffix(".in").read_text().split()))
    assert data[:4] == [len(w[key]) for key in cols[:4]] and len(data)%2 == 0
    assert all(abs(a).bit_length() <= 128 for a in data)
    args = sum((w[key] for key in cols), []) + [w[k] for k in ("eps","tau","pw","eta","mu")]
    assert args == [Q(a, b) for a, b in zip(data[4::2], data[5::2])]
    log = path.with_suffix(".out").read_text()
    assert log.endswith("ALL RADII AND MOMENTA PASS\n") and "FAIL" not in log
    assert "mesh mode 1 to 14 cells" in log and "mesh mode 2 to 45 cells" in log
    assert all(f"ALL MODE {m} PASS" in log for m in range(3))

    def interval(label):
        m = re.search(r"^"+re.escape(label)+r" \[([^,]+),([^\]]+)\]", log, re.M)
        return [Q.from_float(float(v)) for v in m.groups()]

    lo = hi = Q(0)
    for a, u in zip(w["a"], p):
        z1 = sqrt_pair(a/pi_hi)[0] + sqrt_pair(1/(a*pi_hi))[0]
        z2 = sqrt_pair(a/pi_lo)[1] + sqrt_pair(1/(a*pi_lo))[1]
        lo += min(-u*z1, -u*z2)
        hi += max(-u*z1, -u*z2)
    cl, ch = interval("cl")
    assert cl <= lo <= hi <= ch and floor(lo, 14) == floor(hi, 14)
    tl, th = interval("T0")
    assert tl <= sum(w["t"]) <= th
    kl, kh = interval("K0")
    terms = list(zip(w["b"], w["o"]))
    k = sum(v*u*x*y/(x+y) for x, v in terms for y, u in terms)
    assert kl <= k/pi_hi <= k/pi_lo <= kh <= 1
    assert w["eps"] > 0
    return floor(lo, 14), w


@cache
def shell_sum(tri, left):
    # Count each exact shell using an integer discriminant, filling until done.
    energy = 0
    s = 0
    while left:
        lim = isqrt((4*s)//3 if tri else s)
        for h in range(-lim, lim+1):
            rem = 4*s-3*h*h if tri else s-h*h
            k = isqrt(rem)
            if k*k != rem or (tri and (k+h)%2):
                continue
            used = min(left, 1 if k == 0 else 2)
            left -= used
            energy += s*used
        s += 1
    return energy


@cache
def image(tri, n, d):
    # Upper bound on exp(-x) from degree 230 positive Taylor denominator.
    x = floor(min(100, d*pi_lo*n/(s3_hi if tri else 1)), 18)
    e = Q(1)
    for i in reversed(range(1, 231)):
        e = 1+e*x/i
    y = -floor(-1/e, 35)
    assert 0 < y < 1 and y*e >= 1
    # From k=4 onward the steps between successive k^2 are at least 9.
    return (1+2*(y+y**4+y**9+y**16/(1-y**9)))**2


def read_sources():
    csv_path = ROOT / "baseline.csv"
    assert hashlib.sha256(csv_path.read_bytes()).hexdigest() == (
        "2810ed84d44f0fd5f57a4569ba88383cf0427b7575a655b4f81480b3f1c608c3")
    with csv_path.open() as f:
        rows = {r["instance"]: r for r in csv.DictReader(f)}
    folder = ROOT.parents[1] / "certified-heg2d-smear"
    meta = json.loads((folder / "metadata.json").read_bytes(), parse_float=Q)
    reg = json.loads((folder / "registry.json").read_bytes())
    assert meta["commit"] == reg["metadata_commit"] == "8f93cdc52874c5da118c520485f6ce9b5d2eda16"
    old = {r["id"]: r for r in reg["certificates"]}
    assert len(rows) == len(meta["instances"]) == 73
    assert {v["instance_id"] for v in meta["instances"]} == set(rows) == set(old)
    for v in meta["instances"]:
        key = v["instance_id"]
        g, n, bc, up, dn, r = key.split("/")[1].split("_")
        a = v["params"]
        assert v["lattice"] == g and g in ("square", "triangular")
        assert v["n_sites"] == int(n) == int(up)+int(dn)
        assert int(up) == a["N_up"] and int(dn) == a["N_dn"]
        assert Q(r) == Q(a["rs"]) == Q(old[key]["rs"])
        assert v["boundary"] == bc == "P" and a["twist"] == "Gamma"
        assert v["sha"] == old[key]["official_metadata_blob_sha"]
        tri = g == "triangular"
        total = shell_sum(tri, int(up)) + shell_sum(tri, int(dn))
        assert total == old[key]["kinetic_integer_sum"]
        assert int(n)*Q(rows[key]["physical_lower_exact"]) == Q(rows[key]["storage_total_lower_exact"])
    return {key: Q(row["physical_lower_exact"]) for key, row in rows.items()}


def endpoints(group, witnesses):
    shape, n, _, u, d = group.split("/")[1].split("_")
    n = int(n)
    tri = shape == "triangular"
    k = shell_sum(tri, int(u)) + shell_sum(tri, int(d))
    free = pi_lo*(Q(4, 3)*s3_lo if tri else 2)*k/n**2
    yield "free", (Q(0), floor(free, 12))
    for name, (cl, w) in witnesses.items():
        t = sum(w["t"])/pi_hi
        cost = sum(m*x*image(tri, n, x)/pi_lo for m, x in zip(w["t"], w["d"]) if m)
        eps = w["eps"]
        r = 1/eps**2
        yield name, (r, floor(r*(cl+eps*(t-cost)/2), 12))


def main():
    prior = read_sources()
    witnesses = {f.stem: witness(f) for f in sorted(ROOT.glob("*.json"))
                 if f.stem.startswith(("fit", "trial"))}
    assert len(witnesses) == 11
    by_group = {}
    for key, value in prior.items():
        group, r = key.rsplit("_", 1)
        if group not in by_group:
            by_group[group] = dict(endpoints(group, witnesses))
        by_group[group][key] = (Q(r), value*Q(r)**2)
    with (ROOT / "comparison.csv").open() as f:
        output = list(csv.DictReader(f))
    assert len(output) == len(prior) and {row["instance"] for row in output} == set(prior)
    wins = []
    for row in output:
        key = row["instance"]
        group, radius = key.rsplit("_", 1)
        r = Q(radius)
        n = int(key.split("_")[1])
        cloud = by_group[group]
        vals = {}
        for left, (a, u) in cloud.items():
            if a > r or left == key:
                continue
            for right, (b, v) in cloud.items():
                if b < r or b == a or right == key:
                    continue
                if left in witnesses or right in witnesses:
                    vals[left, right] = (u + (r-a)*(v-u)/(b-a))/r**2
        best = max(vals.values())
        assert vals[row["left"], row["right"]] == best, key
        candidate = floor(best, 9)
        assert candidate == Q(row["candidate"]) and n*candidate == Q(row["total"]), key
        assert prior[key] == Q(row["prior"]) and candidate-prior[key] == Q(row["gain"]), key
        assert row["status"] == ("win" if candidate > prior[key] else "keep")
        if candidate > prior[key]:
            wins.append((candidate-prior[key], key))
    print(len(witnesses), "witnesses,", len(output), "matching rows,", len(wins), "strict gains")
    print("Smallest", min(wins))
    print("Largest", max(wins))


if __name__ == "__main__":
    main()
