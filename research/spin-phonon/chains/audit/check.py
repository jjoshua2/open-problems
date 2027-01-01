#!/usr/bin/env python3
"""Independent direct-row certificate replay. Usage: check.py INDEX WITNESSES FULL_ROWS [--control]"""
import argparse
import csv
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha1, sha256
from io import BytesIO
import json
from math import comb
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

SMALL = [(8, "P"), (12, "P"), (16, "P"), (20, "O"), (20, "P"), (24, "P")]
LARGE = [(200, "O"), (200, "P")]
D = 1 << 80


def check(ok, label):
    if not ok:
        raise ValueError(label)


def pinned(data, expected):
    check(sha256(data).hexdigest() == expected, "source digest")
    return data


def edges(n, b):
    return [(i, (i+1) % n) for i in range(n-1+(b == "P"))]


def read_sources(index):
    spin = index / "research/certified-Spin114-fixed-product-dimer-uppers"
    p8 = index / "research/certified-Heisenberg-P8-blind-binary64"
    archives = b"".join((spin / f"proof.tar.gz.part-{i:02}").read_bytes() for i in range(13))
    pinned(archives, "932a305871024055bb6658bdfc5b00c2fbe5d5943e259706b76d35d08e8d0cf7")
    p8_bytes = pinned((p8 / "evidence.tar.gz").read_bytes(),
                      "e7ae9f03fd7cf5c5f576cb232c2e3f488374232367efcfeb7606f90611c73527")
    prior = json.loads(pinned((p8 / "POSTCOMPARE.json").read_bytes(),
                          "f594ea72a2cffdfcf599cc0a8594f925e9cdf8085ffa085c5c081cc8e5d0ee97"))
    baseline = pinned((spin / "ROWS.csv").read_bytes(),
                      "3aa4f13f9ea81a60346a97bb9cbdef858bc5dc8d617e883107133c78bea1b540")
    rows = {r["instance"]: r for r in csv.DictReader(baseline.decode().splitlines())}
    refs = {}
    with tarfile.open(fileobj=BytesIO(archives)) as f, tarfile.open(fileobj=BytesIO(p8_bytes)) as p:
        root = "Spin114-600-pinclosure-actual-20270101"
        raw_a = f.extractfile(f"{root}/A/inputs/GRAPH-A.jsonl")
        raw_b = f.extractfile(f"{root}/B/inputs/GRAPH-B.jsonl")
        a_rows = [json.loads(x) for x in raw_a if b"Heisenberg/chain_" in x]
        b_rows = [json.loads(x) for x in raw_b if b"Heisenberg/chain_" in x]
        for n, b in SMALL + LARGE:
            iid = f"Heisenberg/chain_{n}_{b}"
            a, = [r for r in a_rows if r.get("id") == iid]
            br, = [r for r in b_rows if r.get("spec", {}).get("id") == iid]
            payloads = []
            for src in ["main", "pin"]:
                if n == 8:
                    raw = p.extractfile(f"P8-blind-precision-20270101/A/inputs/OFFICIAL-{src}.json").read()
                else:
                    raw = f.extractfile(f"{root}/A/inputs/official-{src}/{iid}.json").read()
                payloads.append(raw)
            check(payloads[0] == payloads[1], iid + " source disagreement")
            metadata = json.loads(raw)
            metadata.pop("rows")  # published numerical estimates are not inputs
            metadata.pop("coverage", None)
            metadata.pop("qmbl_ed_cost", None)
            check(metadata == dict(instance_id=iid, model="Heisenberg", n_sites=n,
                                   lattice="chain", boundary=b, params={}), iid + " metadata")
            blob = sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
            check(a["source_sha"] == br["spec"]["source_git_blob"] == blob and
                  br["spec"]["source_content_sha"] == sha256(raw).hexdigest(), iid + " blob")
            canonical = sorted(sorted(pair) for pair in edges(n, b))
            keys = [[i] for i in range(n)]
            check(a["J"] == br["spec"]["literal_J"] == {"NN": "1"} and
                  a["graph"]["edges"] == {"NN": canonical} and br["proof"]["edges"] == [canonical] and
                  a["graph"]["keys"] == br["proof"]["site_keys"] == keys, iid + " graph")
            if n == 8:
                continue
            r = rows[iid]
            payload = dict(keys=keys, edges=[["NN", u, v, 1, 1] for u, v in canonical])
            encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
            check(blob == r["official_git_blob"] and sha256(encoded).hexdigest() == r["graph_sha256"],
                  iid + " canonical weighted graph digest")
            lo, hi = Q(r["lower_raw_Pauli_total"]), Q(r["upper_raw_Pauli_total"])
            check(lo == Q(r["lower_SS_site"])*4*n == Q(a["lower_total"]) and
                  hi == Q(r["upper_SS_site"])*4*n == Q(-3*n, 2), iid + " prior scales")
            refs[n, b] = lo, hi
    return prior, refs


def ieee(lo, hi, t, ebits):
    """Find normal nearest word by integer operations and verify strict midpoint inequalities."""
    if lo == hi == 0:
        return "0"*((1+t+ebits)//4)  # exact zero, canonical positive sign
    check(lo <= hi and lo*hi > 0, "sign or inverted interval")
    sign = lo < 0
    if sign:
        lo, hi = -hi, -lo
    bias = (1 << (ebits-1)) - 1
    exponent = lo.numerator.bit_length() - lo.denominator.bit_length()
    if lo < Q(2)**exponent:
        exponent -= 1
    significand = int(lo * Q(2)**(t-exponent) + Q(1, 2))
    word = ((bias + exponent - 1) << t) + significand

    def decode(w):
        e, m = divmod(w, 1 << t)
        check(0 < e < 2*bias+1, "non-normal")
        return ((1 << t)+m) * Q(2)**(e-bias-t)

    a, x, c = map(decode, [word-1, word, word+1])
    check(a+x < 2*lo <= 2*hi < x+c, "rounding cell not isolated")
    return f"{word + (sign << (t+ebits)):0{(1+t+ebits)//4}x}"


def wordset(n, lo, hi, prior=None):
    result = []
    for scale, q in [("pauli_total", 1), ("physical_total", 4), ("physical_per_site", 4*n)]:
        for bits, t, e in [(32, 23, 8), (64, 52, 11)]:
            word = ieee(lo/q, hi/q, t, e)
            if prior:
                old_l, old_u = map(Q, prior["interval"][scale])
                check(lo/q <= old_l < old_u <= hi/q, "P8 prior not contained")
                check(word == prior["precision"][scale][f"binary{bits}"]["word"], "P8 rounding")
            result.append(word)
    return result


def replay(binary, w, n, b, mutation="", bad_edges=False):
    edges_in = edges(n, b)
    if bad_edges:
        edges_in[-1] = edges_in[0]
    raw = "".join(f"{i} {j}\n" for i, j in edges_in)
    p = subprocess.run([binary, w, str(n), b], input=raw, capture_output=True, text=True)
    if mutation:
        check(p.returncode == 1 and mutation in p.stderr, f"mutation {mutation} escaped: {p.stderr}")
        return
    check(p.returncode == 0, p.stderr)
    return [list(map(int, s.split())) for s in p.stdout.splitlines()]


def negative_controls(binary, w):
    replay(binary, w, 8, "P", "unexpected edge", True)
    mutations = [
        ("txt", lambda s: s.split("\n", 1)[1], "uncovered"),
        ("txt", lambda s: s+s, "overlapping orbits"),
        ("txt", lambda s: s.replace("15 ", "240 ", 1), "not orbit minimum"),
        ("txt", lambda s: "15 0\n"+s.split("\n", 1)[1], "bad mask or weight"),
        ("txt", lambda s: "15 1\n"+s.split("\n", 1)[1], "row outside bounds"),
        ("bounds", lambda s: f"{int(s.split()[0])-1} {s.split()[1]}\n", "dyadic endpoint not tight"),
        ("bounds", lambda s: f"{s.split()[1]} {s.split()[1]}\n", "row outside bounds"),
    ]
    for suffix, change, reason in mutations:
        with tempfile.TemporaryDirectory() as tmp:
            for path in w.glob("8P-*"):
                shutil.copy(path, tmp)
            p = Path(tmp) / ("8P-4."+suffix)
            p.write_text(change(p.read_text()))
            replay(binary, tmp, 8, "P", reason)
    print("rejected_controls", 1+len(mutations))


def tilings(results, refs):
    l20, u20 = results[20, "O"]
    l10, _ = results[10, "O"]
    for n, b in LARGE:
        block = edges(20, "O")
        whole = Counter(edges(n, b))
        if b == "P":
            cover = Counter(((u+j) % n, (v+j) % n) for u, v in block for j in range(n))
            check(cover == Counter({e: 19 for e in whole}), "periodic edge multiplicities")
            lo = n*l20/19
        else:
            cover = Counter((u+19*j, v+19*j) for u, v in block for j in range(10))
            cover.update((u+190, v+190) for u, v in edges(10, "O"))
            check(cover == whole, "open edge partition")
            lo = 10*l20+l10
        internal = Counter((u+20*j, v+20*j) for u, v in block for j in range(10))
        cross = Counter((i, (i+1) % n) for i in range(19, n-1+(b == "P"), 20))
        check(internal+cross == whole and all(i//20 != j//20 for i, j in cross), "product seam")
        hi = 10*u20
        old_l, old_u = refs[n, b]
        check(old_l < lo < hi < old_u, "200-site gain")
        print("large", f"{n}{b}", lo, hi, lo/(4*n), hi/(4*n))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("index", type=Path)
    parser.add_argument("witnesses", type=Path)
    parser.add_argument("full_rows", type=Path)
    parser.add_argument("--control", action="store_true")
    args = parser.parse_args()
    w, binary = args.witnesses, args.full_rows.resolve()
    prior, refs = read_sources(args.index)
    print("literal_graphs", len(refs)+1)
    results = {}
    totals = Counter()
    digest = sha256()
    graphs = SMALL[:1] if args.control else SMALL + [(10, "O")]
    for n, b in graphs:
        label = f"{n}{b}"
        rows = replay(binary, w, n, b)
        expected = [n//2] if n == 10 else list(range(n//2+1))
        check([row[0] for row in rows] == expected, label + " sector coverage")
        energy = {}
        for row in rows:
            k, reps, count, swaps, lower_mask, upper_mask, l, u = row
            multiplicity = 1 if 2*k == n else 2
            check(count == multiplicity*comb(n, k) and
                  swaps == (multiplicity*2*len(edges(n, b))*comb(n-2, k-1) if k else 0),
                  label + " row or swap counts")
            for suffix in ["txt", "bounds"]:
                path = w / f"{label}-{k}.{suffix}"
                digest.update(path.name.encode()+b"\0"+sha256(path.read_bytes()).digest())
            energy[n//2-k] = Q(l, D), Q(u, D)
            totals.update(sectors=1, rows=count, swaps=swaps, reps=reps)
            totals["max_units"] = max(totals["max_units"], u-l)
            print("sector", label, *row)
            print("words", label, k, *wordset(n, *energy[n//2-k]))
        lo, hi = results[n, b] = energy[0]
        if n == 10:
            continue
        if n != 8:
            old_l, old_u = refs[n, b]
            check(old_l < lo < hi < old_u, label + " endpoint gains")
        print("ground", label, *wordset(n, lo, hi, prior if n == 8 else None))
        last = Q(0)
        for m in range(n//2):
            low = (energy[m+1][0]-energy[m][1])/4
            high = (energy[m+1][1]-energy[m][0])/4
            check(last < low <= high, label + " strict convexity")
            print("field", label, m, low, high, ieee(low, high, 52, 11))
            last = high
        check(energy[n//2] == (len(edges(n, b)),)*2, "polarized endpoint")
        if b == "P":
            check(low == high == 2, label + " saturation")
        if n == 8:
            negative_controls(binary, w)
    if not args.control:
        tilings(results, refs)
    print("totals", *[f"{k}={v}" for k, v in sorted(totals.items())])
    print("witness_digest", digest.hexdigest())
    print("PASS", "control" if args.control else "full")


if __name__ == "__main__":
    main()
