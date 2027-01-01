#!/usr/bin/env python3
"""Reconstruct the eligible Heisenberg graphs, checking both independent archives."""
from collections import Counter
from fractions import Fraction
from hashlib import sha1, sha256
from io import BytesIO
from pathlib import Path
import csv
import json
import sys
import tarfile


def require(ok, context):
    if not ok:
        raise ValueError(context)


def digest(x):
    return sha256(x).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":")).encode()


def read_archive(raw, expected, root):
    require(digest(raw) == expected, root)
    blobs = {}
    with tarfile.open(mode="r|gz", fileobj=BytesIO(raw)) as t:
        for member in t:
            key = member.name.removeprefix("./")
            if (member.isfile() or member.islnk()) and key.startswith(root):
                key = key[len(root):]
                if key.startswith(("A/", "B/")) and (key.endswith("jsonl") or "Heisenberg/" in key):
                    require(key not in blobs, key)
                    if member.islnk():
                        referent = member.linkname.removeprefix("./").removeprefix(root)
                        blobs[key] = blobs[referent]
                    else:
                        blobs[key] = t.extractfile(member).read()
    return blobs


def split(stream, lane):
    rows = {}
    for line in stream.splitlines():
        obj = json.loads(line)
        if obj.get("event") != "row":
            continue
        iid = obj["spec"]["id"] if lane == "raw B" else obj["id"]
        require(iid not in rows, iid)
        rows[iid] = obj
    return rows


def geometric(iid, n, lattice, b, source_a, source_b):
    """Return canonical site keys, all undirected edges, a perfect matching and field."""
    edge = lambda a, b: tuple(sorted((a, b)))
    if lattice == "chain":
        require(n % 2 == 0 and b in ("P", "O"), iid)
        keys = [(i,) for i in range(n)]
        e = {edge(i, (i+1) % n) for i in range(n if b == "P" else n-1)}
        matching = {(i, i+1) for i in range(0, n, 2)}
        h = "2" if b == "P" else f"1+cos(pi/{n})"
    elif lattice.startswith("rectangular-"):
        w, length = map(int, lattice.split("-")[1].split("x"))
        require(w*length == n and w % 2 == length % 2 == 0 and b in ("P", "PO"), iid)
        keys = [(i, j) for i in range(w) for j in range(length)]
        e = set()
        matching = set()
        for v, (i, j) in enumerate(keys):
            e.add(edge(v, (v+length) % n))
            if j+1 < length or b == "P":
                e.add(edge(v, i*length+(j+1) % length))
            if j % 2 == 0:
                matching.add((v, v+1))
        h = "4" if b == "P" else f"3+cos(pi/{length})"
    else:
        require(lattice == "square" and b == "P", iid)
        periods = {38: [[1, 7], [-5, 3]], 40: [[6, 2], [-2, 6]]}[n]
        require(periods == source_a["graph"]["geometry"]["periods"] == source_b["spec"]["P"], iid)
        (a, c), (d, f) = periods
        require(a*f-c*d == n and (a+c) % 2 == (d+f) % 2 == 0, iid)

        def key(x, y):
            return ((f*x-d*y) % n, (a*y-c*x) % n)

        # The adjugate residue key is constant precisely on period-lattice cosets.
        reps = {key(i, j): (i, j) for i in range(n) for j in range(n)}
        keys = sorted(reps)
        require(len(keys) == n, iid)
        ids = {k: i for i, k in enumerate(keys)}
        e = set()
        matching = set()
        for k, (x, y) in reps.items():
            u, v = ids[k], ids[key(x+1, y)]
            e.update([edge(u, v), edge(u, ids[key(x, y+1)])])
            if (x+y) % 2 == 0:
                matching.add(edge(u, v))
        h = "4"
    require(matching <= e and sorted(v for uv in matching for v in uv) == list(range(n)), iid)
    return [list(k) for k in keys], sorted(e), sorted(matching), h


def classify(graph, iid):
    n = len(graph["keys"])
    adjacency = [set() for _ in range(n)]
    for family, u, v, num, den in graph["edges"]:
        require((family, num, den) == ("NN", 1, 1) and 0 <= u < v < n and v not in adjacency[u], iid)
        adjacency[u].add(v)
        adjacency[v].add(u)
    queue = [0]
    color = {0: 0}
    bipartite = True
    for u in queue:
        for v in adjacency[u]:
            if v not in color:
                color[v] = 1-color[u]
                queue.append(v)
            if color[v] == color[u]:
                bipartite = False
    require(len(color) == n, iid)
    if bipartite:
        require(sum(color.values())*2 == n, iid)
    else:
        # Independent, short odd-cycle witness for every excluded Spin114 row.
        require(any(adjacency[u] & adjacency[v] for u in range(n) for v in adjacency[u]), iid)
    return bipartite


def transfer(index):
    receipt = (index / "research/spin-phonon/chains/audit/strong.txt").read_bytes()
    require(digest(receipt) == "1dfa3b8d384bc6a317eb464f6fdec1cfa9b3607c0318c167b6d23b6ac17a9f6f",
            "weighted witness receipt")
    bounds = {}
    for line in receipt.decode().splitlines():
        if line.startswith("strong "):
            _, label, raw, _, site, _ = line.split()
            require(Fraction(raw) == 800*Fraction(site), label)
            bounds[label] = Fraction(raw)
    require(bounds["200O"]+1 == bounds["200P"] == Fraction(-1532695281031, 4294967296),
            "one raw unit transfer")
    require(bounds["200P"]/800 == Fraction(-1532695281031, 3435973836800), "physical per-site")


def charge_controls():
    # Check all nontrivial cuts and nonsaturated extreme charges through 40 sites.
    for n in range(2, 41):
        for a in range(1, n):
            for k in range(1, n):
                rows = [r for r in range(a+1) if 0 <= k-r <= n-a]
                require(len(rows) == 1+min(a, n-a, k, n-k), "triangular minor size")
                require(all(r + (k-s) < k for i, r in enumerate(rows) for s in rows[i+1:]),
                        "zero side of minor")
    # After fixing the spectators, symbols 1,2,3 represent 01,10,11.
    # A one-down projection at both sites across two copies keeps exactly
    # the two complementary input pairs. Verify all four output monomials.
    survivors = [(x, y) for x in (1, 2, 3) for y in (1, 2, 3) if (x ^ y) == 3]
    require(survivors == [(1, 2), (2, 1)], "two-copy support")
    for ket in survivors:
        for bra in survivors:
            require(sorted(ket) == sorted(bra) == [1, 2], "Bell block")


def main(index, override=None):
    transfer(index)
    charge_controls()
    spin = index / "research/certified-Spin114-fixed-product-dimer-uppers"
    source = override or index / "research/certified-Spin118-native-ingress/evidence.tar.gz"
    x = read_archive(b"".join((spin / f"proof.tar.gz.part-{i:02d}").read_bytes() for i in range(13)),
                     "932a305871024055bb6658bdfc5b00c2fbe5d5943e259706b76d35d08e8d0cf7",
                     "Spin114-600-pinclosure-actual-20270101/")
    y = read_archive(source.read_bytes(),
                     "5bf4f90fc8ad79053ba459add18b9a6f6cde813f86ffca5e5f49fbab0e6cbc67", "")
    rows = {}
    graphs = {}
    for side in "AB":
        stream = y[side+"/TARGET.jsonl"]
        require(x[f"{side}/inputs/GRAPH-{side}.jsonl"] == stream, side)
        rows[side] = split(x[side+"/TARGET.jsonl"], side)
        graphs[side] = split(stream, "raw "+side)
        require(len(rows[side]) == 114 and len(graphs[side]) == 118, side)
    require(rows["A"].keys() == rows["B"].keys() and graphs["A"].keys() == graphs["B"].keys(), "roster")
    heis = {k for k in rows["A"] if k.startswith("Heisenberg/")}
    require(len(heis) == 44, "Heisenberg census")
    p8 = "Heisenberg/chain_8_P"
    require(p8 in graphs["A"] and p8 not in heis, "control")
    require(graphs["A"]["Heisenberg/square_50_P"]["graph"] is None, "ambiguous square")
    eligible = []
    for iid in sorted(heis | {p8}):
        ar, br = graphs["A"][iid], graphs["B"][iid]
        n = ar["N"]
        if iid in heis:
            target = rows["A"][iid]["graph"]
            require(target == rows["B"][iid]["graph"] and len(target["keys"]) == n, iid)
            ok = classify(target, iid)
            require(ok == iid.startswith(("Heisenberg/chain_", "Heisenberg/rectangular-", "Heisenberg/square_")), iid)
            if not ok:
                continue
        payloads = [y[f"{lane}/inputs/official/{iid}.json"] for lane in "AB"]
        if iid != p8:
            payloads += [x[f"{lane}/inputs/official-{version}/{iid}.json"]
                         for lane in "AB" for version in ("main", "pin")]
        require(len(set(payloads)) == 1, iid)
        raw = payloads[0]
        blob = sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
        require(ar["source_sha"] == br["spec"]["source_git_blob"] == blob and
                br["spec"]["source_content_sha"] == digest(raw), iid)
        d = json.loads(raw)
        lat, bc = d["lattice"], d["boundary"]
        require(d["model"] == "Heisenberg" and d["n_sites"] == n and d["params"] == {} and
                iid == d["instance_id"] == f"Heisenberg/{lat}_{n}_{bc}", iid)
        keys, edges, pairs, h = geometric(iid, n, lat, bc, ar, br)
        literal = [list(e) for e in edges]
        # Spin118 B retains a second family with coefficient exactly zero
        # on the rectangular torus and both tilted square graphs.
        coefficients = br["spec"]["J"]
        groups = br["proof"]["edges"]
        require(len(coefficients) == len(groups) and coefficients in (["1"], ["1", "0"]), iid)
        active_groups = [g for g, j in zip(groups, coefficients) if j != "0"]
        require(ar["J"] == br["spec"]["literal_J"] == {"NN": "1"} and
                ar["graph"]["edges"] == {"NN": literal} and active_groups == [literal] and
                ar["graph"]["keys"] == br["proof"]["site_keys"] == keys, iid)
        generated = {"keys": keys, "edges": [["NN", u, v, 1, 1] for u, v in edges]}
        require(classify(generated, iid), iid)
        graph_hash = digest(canonical(generated))
        if iid != p8:
            for lane in "AB":
                r = rows[lane][iid]
                require(r["graph"] == generated and r["graph_sha256"] == graph_hash and
                        r["source_git_blob"] == blob and r["source_content_sha256"] == digest(raw), iid)
        eligible.append([iid, "Spin114" if iid != p8 else "control", n, len(edges), len(pairs),
                         n//2+1, h, graph_hash, digest(canonical(pairs))])
    active = [r for r in eligible if r[1] == "Spin114"]
    counts = Counter(row[0].split("/")[1].split("_")[0].split("-")[0] for row in active)
    require(counts == {"chain": 7, "rectangular": 12, "square": 2}, "eligible census")
    require(sum(row[2] for row in active) == 19586 and sum(row[3] for row in active) == 38412,
            "active site and bond counts")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["instance", "scope", "sites", "edges", "matching_size", "zero_field_rank_floor_balanced",
                  "saturation_field", "graph_sha256", "matching_sha256"])
    out.writerows(eligible)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
