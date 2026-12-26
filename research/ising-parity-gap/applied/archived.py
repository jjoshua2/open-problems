"""Exact residual diagnostics on ten frozen TFIS-FIN vectors. Python >=3.10."""
import argparse
import csv
import hashlib
import io
import json
import sys
import tarfile
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent
DIGEST = "7d80c7d0d033ca47d80be01425716d4f77a74598a9f36098ddf983f5ae85793b"


def archive(folder):
    raw = b"".join((folder / f"proofs.tar.gz.part{i:02}").read_bytes() for i in range(10))
    assert hashlib.sha256(raw).hexdigest() == DIGEST
    return tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz")


@lru_cache(None)
def layout(L):
    # In the old archive a 3x3 is a top-left clip of a 4x4. Only identity
    # and transpose preserve it. Both use complement, so every state is even.
    n = L**2
    mask = 2**n-1
    full = list(product(range(L), repeat=2))
    maps = []
    for swap, flip, flop in product((0, 1), repeat=3):
        if L == 3 and (flip or flop):
            continue
        mapping = []
        for x,y in full:
            if swap:
                x,y = y,x
            i = L-1-x if flip else x
            j = L-1-y if flop else y
            mapping.append(1 << (i*L+j))
        maps.append(mapping)
    ids = [-1]*(mask+1)
    count = 0
    for w in range(mask+1):
        if ids[w] >= 0:
            continue
        for perm in maps:
            t = sum(b for j,b in enumerate(perm) if w & (1 << j))
            ids[t] = ids[mask ^ t] = count
        count += 1
    assert count == {3:144, 4:4324}[L]
    bonds = [(1 << i) | (1 << j) for i in range(n) for j in range(i+1,n)
             if j-i == L or (j-i == 1 and j % L)]
    diag = [sum(2 if (x & b).bit_count() == 1 else -2 for b in bonds)
            for x in range(mask+1)]
    return ids, diag


def moments(row):
    L = row["L"]
    k = 2*F(row["h"])
    assert k.denominator == 1
    ids, diag = layout(L)
    assert len(row["v"]) == max(ids)+1
    v = [row["v"][j] for j in ids]
    assert v == v[::-1] and all(type(x) is int and x > 0 for x in v)
    norm = first = second = 0
    flips = [1 << j for j in range(L**2)]
    for i,x in enumerate(v):
        y = diag[i]*x - int(k)*sum(v[i ^ j] for j in flips)  # 2H
        norm += x*x
        first += x*y
        second += y*y
    mu = F(first,2*norm)
    assert mu == F(row["up"])/row["q"]
    return mu, F(second,4*norm)-mu**2


def key(r):
    return int(r["L"]), F(r["h"])


def read(name):
    with (HERE.parent / name).open() as f:
        return {key(r):r for r in csv.DictReader(f)}


def one_sided(variance, separation):
    assert variance > 0 and separation > 0
    return variance/(variance+separation**2)


def main(folder, best):
    full = read("intervals.csv")
    even = read("even_gap.csv")
    assert len(full) == 5 and full.keys() == even.keys()
    out = csv.writer(sys.stdout, lineterminator="\n")
    if best:
        out.writerow(["instance","version","total_lo","total_hi","site_lo","site_hi","width_total"])
    else:
        out.writerow(["instance","version","rayleigh_total","variance","energy_only_miss_hi",
                      "residual_full_miss_hi","residual_even_miss_hi","temple_total_lo"])
    comparisons = {}
    with archive(folder) as package:
        for version, suffix in [("coarse","_coarse"),("final","")]:
            rows = json.load(package.extractfile(f"direct_witnesses{suffix}.json"))
            assert len(rows) == 5 and set(map(key,rows)) == full.keys()
            with io.TextIOWrapper(package.extractfile(f"square_bounds{suffix}.csv")) as f:
                published = {r["id"]:F(r["pauli_total_upper"]) for r in csv.DictReader(f)
                             if r["pauli_total_upper"]}
            for r in sorted(rows, key=key):
                s = full[key(r)]
                mu, var = moments(r)
                assert mu == published[r["id"]]
                floor = F(int(s["even_lo"]),10**18)
                gap = F(int(s["gap_lo"]),10**18)
                plus = F(int(even[key(r)]["even_gap_lo"]),10**6)
                excess = mu-floor
                assert plus > gap > excess > 0
                bound = mu-var/(plus-excess)
                assert floor < bound < mu < F(int(s["even_hi"]),10**18)
                assert one_sided(var, plus-excess) < F(1387,10**25)
                if version == "coarse":
                    comparisons[key(r)] = mu, bound
                else:
                    old_mu, old_bound = comparisons[key(r)]
                    if key(r)[0] == 3:
                        assert mu == old_mu and bound == old_bound
                    elif key(r)[1] <= 2:
                        assert mu < old_mu and bound > old_bound
                    else:
                        assert old_mu < mu and old_bound > bound
                    if best:
                        who = "tie" if old_mu == mu else ("final" if mu < old_mu else "coarse")
                        a, b = max(bound, old_bound), min(mu, old_mu)
                        n = r["L"]**2
                        out.writerow([r["id"],who,a,b,a/n,b/n,b-a])
                if not best:
                    out.writerow([r["id"],version,mu,var,excess/gap,
                                  one_sided(var,gap-excess),one_sided(var,plus-excess),bound])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be active")
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?",
                        default=HERE.parent.parent / "certified-tfising-finite")
    parser.add_argument("--best", action="store_true")
    args = parser.parse_args()
    main(args.folder, args.best)
