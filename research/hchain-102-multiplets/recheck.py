"""Independent operator build with a tenfold smaller integral and MPO cutoff."""

import sys

from tight import contract
from train import build

if __name__ == "__main__":
    op = build(1e-18)
    for tag in sys.argv[1:]:
        contract(tag, op)
