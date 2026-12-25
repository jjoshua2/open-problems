"""Pure-stdlib replay of exact TDL TFIsing lower and Jastrow upper witnesses.

Verifies archived bytes and does not import or execute archived Python code.
The GKS/variational/thermodynamic arguments are in audit.md.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import hashlib
import json
from pathlib import Path
import sys
import tarfile

ARCHIVE_SHA = "8f72edc80dbac6d9022e14bd26c06ee869b28b515661f8541decd6272ceff374"
BLOB_SHA = "6f0f8a5aefd1d48ae2565491f455cd3354c4127a"
H = F(152219, 50000)


def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ARCHIVE_SHA
    with tarfile.open(path) as tar:
        names = tar.getnames()
        assert len(set(names)) == len(names)
        summed = dict((f, h) for h, f in (
            line.split() for line in tar.extractfile("SHA256SUMS").read().decode().splitlines()))
        assert set(summed) == set(names) - {"SHA256SUMS"}
        for name, sha in summed.items():
            assert hashlib.sha256(tar.extractfile(name).read()).hexdigest() == sha, name
        raw = tar.extractfile("official.json").read()
        assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == BLOB_SHA
        instance = json.loads(raw, parse_float=F)
        assert instance["params"]["h"] == H and instance["n_sites"] == "inf" and instance["boundary"] == "TDL"
        assert instance["instance_id"] == "TFIsing/square_inf_3.04438"
        return (
            json.load(tar.extractfile("lower.json")),
            json.load(tar.extractfile("jastrow.json"))["selected"],
            json.load(tar.extractfile("registered.json")),
            instance,
        )


def lower_bound(witness):
    assert F(witness["h"]) == H
    # Reconstruct the witness semantics: D4 orbits on the 4x4 sites;
    # integer vector indexes into the documented sorted descriptor lists.
    pts = tuple(product(range(4), repeat=2))
    perms = []
    for reverse_x, reverse_y, exchange in product((False, True), repeat=3):
        image = []
        for x, y in pts:
            if exchange:
                x, y = y, x
            image.append(4 * (3 - x if reverse_x else x) + (3 - y if reverse_y else y))
        perms.append(tuple(image))

    def orbit(s):
        return {tuple(sorted(p[i] for i in s)) for p in perms}

    def anchor(s):
        x0, y0 = (min(pts[i][d] for i in s) for d in (0, 1))
        return tuple(sorted((pts[i][0] - x0, pts[i][1] - y0) for i in s))

    groups = defaultdict(set)
    for s in combinations(range(16), 2):
        a, b = (pts[i] for i in s)
        groups[tuple(sorted(abs(x-y) for x, y in zip(a, b))), min(orbit(s))].add(s)
    terms = [{("Z", s): -1 for s in groups[k]} for k in sorted(groups)]
    terms += [{("X", s): -1 for s in orbit(rep)}
              for rep in sorted({min(orbit((i,))) for i in range(16)})]
    groups = defaultdict(dict)
    for s in combinations(range(16), 4):
        if any(max(pts[i][d] for i in s) - min(pts[i][d] for i in s) > 2 for d in (0, 1)):
            continue
        o = orbit(s)
        groups[min(map(anchor, o))][min(o)] = o
    for group in sorted(groups):
        v = [groups[group][k] for k in sorted(groups[group])]
        for other in v[1:]:
            t = {("Z", s): -len(other) for s in v[0]}
            t.update({("Z", s): len(v[0]) for s in other})
            terms.append(t)
    total = Counter()
    for p, t in zip(witness["p"], terms, strict=True):
        for k, w in t.items():
            total[k] += p * w
    scale = 65536
    q = witness["q"]
    assert isinstance(q, int) and q > 0
    # Check on oriented shapes in Z^2, not just finite-torus equality with
    # potential aliases. Terms with the same anchor give the same sum on
    # every periodic torus where the cluster sites embed injectively.
    summed = Counter()
    for (op, s), w in total.items():
        summed[op, anchor(s)] += w
    assert {k: w for k, w in summed.items() if w} == {
        ("X", ((0, 0),)): -12 * q * H,
        ("Z", ((0, 0), (0, 1))): -12 * q,
        ("Z", ((0, 0), (1, 0))): -12 * q,
    }
    n = 1 << 16
    diag = [0] * n
    flip = [total["X", (i,)] for i in range(16)]
    assert max(flip) <= 0
    for (op, s), w in total.items():
        if op == "Z":
            diag[sum(1 << i for i in s)] += w
        else:
            assert op == "X" and len(s) == 1
    # Walsh-Hadamard character transform evaluates every diagonal state
    # from Pauli support coefficients with unbounded Python integers.
    span = 1
    while span < n:
        for j in range(0, n, 2 * span):
            for k in range(j, j + span):
                x, y = diag[k], diag[k + span]
                diag[k], diag[k + span] = x + y, x - y
        span *= 2
    leader = [-1] * n
    for s in range(n):
        if leader[s] == -1:
            for perm in perms:
                t = sum(1 << perm[i] for i in range(16) if s >> i & 1)
                assert leader[t] in (-1, s)
                assert leader[t ^ (n - 1)] in (-1, s)
                leader[t] = leader[t ^ (n - 1)] = s
    r = witness["clips"]["4x4"]
    pos = dict(zip(sorted(set(leader)), r["v"], strict=True))
    assert all(isinstance(x, int) and x > 0 for x in pos.values())
    vector = [pos[i] for i in leader]
    c = r["C"]
    margins = []
    for s, v in enumerate(vector):
        av = diag[s] * v + sum(w * vector[s ^ (1 << i)] for i, w in enumerate(flip))
        assert scale * av >= c * v, s
        margins.append(scale * av // v)
    assert min(margins) == c
    return F(c, 12 * q * scale)


def transfer(w, a, b, *, plus=False, hole=False, vertical_insert=False):
    """Fwd row transfer with sign inserted in one inter-row kernel."""
    assert not (hole and vertical_insert)
    m = w // 2
    P, Q = a*a, b*b
    n = 1 << w
    mask = n - 1
    C = mask >> 1
    allp = [P**i for i in range(2*w+2)]
    allq = [Q**i for i in range(2*w+2)]
    v = [1] * n
    for y in range(w):
        if y:
            for x in range(w):
                u = 1 << x
                p,q = P,Q
                if hole and x == m and y in (m,m+1):
                    p,q = 1,1
                if vertical_insert and x == m and y == m+1:
                    q = -q
                v = [p*t+q*v[s^u] for s,t in enumerate(v)]
        bonds = C
        if hole and y == m:
            bonds ^= (1 << m) | (1 << (m-1))
        for s in range(n):
            nbad = ((s^(s>>1)) & bonds).bit_count()
            edge_count = bonds.bit_count()
            if plus:
                nbad += (s & 1) + ((s >> (w-1))&1)
                edge_count += 2
                if y in (0,w-1):
                    nbad += s.bit_count()
                    edge_count += w
            v[s] *= allp[edge_count-nbad]*allq[nbad]
    return sum(v)


def brute3(a,b,plus,hole,insert):
    w=3
    c=4
    edge = [(3*y+x, 3*(y+dy)+x+dx) for y in range(w) for x in range(w)
            for dy,dx in ((0,1),(1,0)) if y+dy<w and x+dx<w]
    if hole:
        edge = [(i,j) for i,j in edge if c not in (i,j)]
    if plus:
        pins = [3*y+x for y in range(w) for x in range(w)
                for k in range(int(x in (0,2))+int(y in (0,2)))]
        edge += [(i,9) for i in pins]  # bit 9 is always zero, + spin
    res=0
    for s in range(1<<9):
        diff = sum(((s>>i)^(s>>j))&1 for i,j in edge)
        sign = -1 if insert and (((s>>4)^(s>>7))&1) else 1
        res += sign * a**(2*(len(edge)-diff))*b**(2*diff)
    return res


def upper_bound(row):
    a,b = F(row["p"],row["q"]).as_integer_ratio()
    w=row["W"]
    for plus,hole,insert in product((False,True),repeat=3):
        if hole and insert:
            continue
        assert brute3(a,b,plus,hole,insert) == transfer(3,a,b,plus=plus,hole=hole,vertical_insert=insert)
    zz=F(transfer(w,a,b,vertical_insert=True),transfer(w,a,b))
    x=F((a*b)**4*transfer(w,a,b,plus=True,hole=True),transfer(w,a,b,plus=True))
    assert 0 < x <= 1 and 0 <= zz <= 1
    assert zz==F(row["ZZ"]) and x==F(row["X"])
    e=-2*zz-H*x
    assert e==F(row["E"])
    print("Jastrow", "W", w, "a/b", F(a,b), "ZZ lower", float(zz), "X lower", float(x))
    return e


def main():
    lower, upper, advertised, official = load(Path(sys.argv[1]))
    L = lower_bound(lower)
    U = upper_bound(upper)
    print("Lower exact", L, float(L))
    print("Upper exact rational length", len(str(U)), float(U))
    print("Certified width", float(U-L))
    a,b = F(advertised["lower"]), F(advertised["upper"])
    assert a <= L < U <= b
    for label, value in advertised["comparators"].items():
        v = F(value)
        assert a < v < b
        assert any(v == r["energy"] for r in official["rows"]), label
        print("Comparator", label, float(v), "upper gap", float(U-v), "relative", float((U-v)/abs(v)))
    print("PASS independently reconstructed exact integer lower and Jastrow upper proof.")


if __name__ == "__main__":
    main()

