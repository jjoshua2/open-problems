"""Normalize a private one-site MPS copy for block2 spin-sector export."""

from pathlib import Path
import sys

from spin_check import load_sz


if __name__ == "__main__":
    work = Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=False)
    dim, _ = load_sz(Path(sys.argv[1]), sys.argv[2], work)
    print("Multiplets", dim)
