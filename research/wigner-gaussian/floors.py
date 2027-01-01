"""Compare the unrounded analytic Pauli + triangular floor with the frozen CSV."""
import csv
import hashlib
import io
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FROZEN = "53851ebe0a3db6cea64dd7c7506e91b0f9748ea6"


def read_inputs():
    raw = (ROOT / "BEST_CERTIFIED_LOWER_BOUNDS.csv").read_bytes()
    git_blob = b"blob %d\0" % len(raw) + raw
    if hashlib.sha1(git_blob).hexdigest() != "ec0a73c1bf4349ba2e0a517f56465337e74f8018":
        raise ValueError("Replay against the registry at " + FROZEN)
    rows = [r for r in csv.DictReader(io.StringIO(raw.decode())) if r["instance"].startswith("HEG2D/")]
    smear = HERE.parent / "certified-heg2d-smear"
    metadata = json.loads((smear / "metadata.json").read_bytes())
    old = json.loads((smear / "registry.json").read_bytes())
    assert metadata["commit"] == old["metadata_commit"]
    ids = {r["instance_id"]: r for r in metadata["instances"]}
    ref = {r["id"]: r for r in old["certificates"]}
    assert set(ids) == set(ref) == {r["instance"] for r in rows} and len(rows) == len(ids) == 73
    return rows, ids, ref


def sqrt_bounds(x):
    scale = 10**35
    a = isqrt((Q(x) * scale**2).__floor__())
    assert Q(a, scale)**2 <= x < Q(a+1, scale)**2
    return Q(a, scale), Q(a+1, scale)


def atan_inv(n):
    terms = [Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(31)]
    return sum(terms[:-1]), sum(terms)


def free_sum(n, tri):
    if n == 0:
        return 0
    R = isqrt(n) + 2
    shell = sorted(i*i + j*j - (i*j if tri else 0)
                   for i in range(-R,R+1) for j in range(-R,R+1))
    # Either metric is >= (i^2+j^2)/2, including outside this square.
    assert 2*shell[n-1] < (R+1)**2
    return sum(shell[:n])


def main():
    assert __debug__
    rows, ids, ref = read_inputs()
    a,b = atan_inv(5)
    c,d = atan_inv(239)
    p,q = 16*a - 4*d, 16*b - 4*c
    lo,hi = sqrt_bounds(3)
    path = HERE.parent / "certified-Wigner-corrected-scalar-calibration" / "CROSSCOMPARE.json"
    w = json.loads(path.read_bytes())["intervals"]["w"]
    u,v = map(Q, w["intersection"])
    assert Q("-1.960515789320") <= u < v <= Q("-1.960515789319")
    # Negative w, so w/sqrt(pi) increases in both arguments.
    cl, ch = u/sqrt_bounds(p)[0], v/sqrt_bounds(q)[1]
    out, gaps = [], []
    for row in rows:
        name = row["instance"]
        data, old = ids[name], ref[name]
        info, n = data["params"], data["n_sites"]
        assert info["twist"] == "Gamma" and data["boundary"] == "P"
        assert data["sha"] == old["official_metadata_blob_sha"] and n == int(row["storage_per_physical_factor"])
        assert info["N_up"] + info["N_dn"] == n
        r = Q(str(info["rs"]))
        assert r == Q(old["rs"]) and data["lattice"] in ("square", "triangular")
        tri = data["lattice"] == "triangular"
        k = sum(free_sum(info[s],tri) for s in ("N_up","N_dn"))
        assert k == old["kinetic_integer_sum"]
        fac = k/(n*r)**2
        x = fac * (4*p/hi if tri else 2*p) + cl/r
        y = fac * (4*q/lo if tri else 2*q) + ch/r
        incumbent = Q(row["physical_lower_exact"])
        assert n*incumbent == Q(row["storage_total_lower_exact"])
        assert x <= y and (y < incumbent or x > incumbent), "unresolved sign"
        assert x > Q(old["lower_rational"])
        gaps.append((incumbent-y, name))
        scale = 10**14
        out.append([name,k,(x*scale).__floor__(),(y*scale).__ceil__(),str(incumbent),
                    row["proof_key"],"improves" if x > incumbent else "weaker"])
    print("Triangular coefficient in Ha/e times rs: %.14f to %.14f (display)" % (float(cl),float(ch)))
    print("Recomputed Pauli shell sums and surpassed historic SMEAR:", len(out))
    print("Strict wins over registered best:", sum(g < 0 for g,_ in gaps))
    g,name = min(gaps)
    print("Smallest registered minus candidate (Ha/e, display): %.12g %s" % (float(g), name))
    with (HERE/"floors.csv").open("w", newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["instance","shell_sum","lower_in_1e-14_Ha_per_e","upper_in_1e-14_Ha_per_e",
                    "registered_Ha_per_e","registered_key","vs_registered"])
        w.writerows(out)


if __name__ == "__main__":
    main()
