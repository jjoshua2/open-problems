"""Proves the floors from the stored certificates and writes floors.csv. No optimiser is used.

    python3 replay.py [NAME ...]

A floor holds for every Hamiltonian whose integrals differ by at most TOLERANCE hartree from those that pyscf gives here (model.integrals)."""
import csv
import glob
import os
import sys
import time
import certify
import model
import proof
from decimal import ROUND_FLOOR, Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
TOLERANCE = 1e-11
BEST = os.path.join(HERE, "best.csv")                                     # best energies per atom, for the gaps only


def check(name):
    N, e0, h, eri, (image, _) = model.integrals(name)
    Z, triples = certify.load(name, len(h), image)
    return N, proof.floor(N, e0, h, eri, *Z, **triples) - proof.allowance(N, len(h), TOLERANCE)


if __name__ == "__main__":
    names = sys.argv[1:] or sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(HERE, "certificates", "*.npz")))
    best = {r["instance"]: float(r["energy"]) for r in csv.DictReader(open(BEST))} if os.path.exists(BEST) else {}
    out = []
    for name in names:
        t = time.time()
        N, total = check(name)
        low = Decimal(total / N - 1e-15).quantize(Decimal("1e-7"), ROUND_FLOOR)
        e = best.get("Hchain/" + name)
        gap = f"{100 * (e - float(low)) / abs(e):.3f}" if e else ""
        out.append(dict(instance="Hchain/" + name, floor_per_atom=low, floor_total=Decimal(total).quantize(Decimal("1e-7"), ROUND_FLOOR), best_per_atom=e or "", gap_percent=gap))
        print(f"{name}: E >= {total:.7f} in total, {low} per atom, best {e}, gap {gap}%  ({time.time() - t:.0f} s)", flush=True)
        assert e is None or float(low) < e
    if not sys.argv[1:]:
        with open(os.path.join(HERE, "floors.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
