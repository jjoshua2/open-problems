"""The 33 molecules with N_up - N_dn = 2 borrow the floor of the N_up = N_dn atom through total-spin symmetry.
This checks that they do not need that step: the same one-body proof, filled directly with the unequal spins,
gives a floor at least as high. (Two sorted fillings: moving an electron from the shorter to the longer one
cannot lower the sum.)

Usage: direct_triplets.py PACKAGE_DIR ATOMIC_BUNDLE_DIR
"""
import copy, json, sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from audit_atoms import atomic_floor, witnesses

package, bundle = map(Path, sys.argv[1:3])
used = Counter((r["Z"], r["N"], r["spins"][0] - r["spins"][1]) for r in json.load(open(package / "united_registered.json")))
total = 0
for a, best in witnesses(package, bundle):
    if a["spin"] == a["atomic_spin"]:
        continue
    b = copy.deepcopy(best)
    b["spin"] = [(a["N"] + a["spin"]) // 2, (a["N"] - a["spin"]) // 2]
    value, _ = atomic_floor(b)
    assert value >= Q(a["bound"])
    n = used[a["Z"], a["N"], a["spin"]]
    total += n
    print(f"PASS Z={a['Z']} N={a['N']} spins {b['spin']}: direct floor {float(value):.6f}, borrowed floor {float(Q(a['bound'])):.6f}, {n} molecules")
print("molecules covered:", total)
