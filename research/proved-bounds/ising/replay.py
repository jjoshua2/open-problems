"""Proves everything again: exact cells, certificates, table.

    python3 replay.py            everything (about 15 minutes, 2 GB)
    python3 replay.py exact 16   only the exact cells with at most 16 sites (seconds)
    python3 replay.py certificates
    python3 replay.py table
"""
import os
import subprocess
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))


def exact(most):
    os.makedirs(os.path.join(HERE, "build"), exist_ok=True)
    subprocess.run(["g++", "-O3", "-march=native", "-o", "build/exact", "exact.cpp"], cwd=HERE, check=True)
    for line in open(os.path.join(HERE, "exact.txt")):
        key, stored = line.split()[:5], line.split()[5]
        if int(key[0]) * int(key[1]) > most:
            continue
        new = subprocess.run([os.path.join(HERE, "build", "exact"), *key], capture_output=True, text=True, check=True).stdout.split()[5]
        ok = F(new) >= F(stored) - F(1, 10**6)
        print(*key, "stored", stored, "now", new, "ok" if ok else "BELOW", flush=True)
        if not ok:
            sys.exit(1)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "exact"):
        exact(int(sys.argv[2]) if len(sys.argv) > 2 else 24)
    if what in ("all", "certificates"):
        subprocess.run([sys.executable, "certify.py", "replay"], cwd=HERE, check=True)
    if what in ("all", "table"):
        subprocess.run([sys.executable, "table.py"], cwd=HERE, check=True)
