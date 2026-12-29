"""Fresh trial-distributed chains. No fit data or measured positions are loaded."""

import hashlib
from pathlib import Path

import numpy as np
from bank import sample


def main():
    path = Path("fourth.npz")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "f4d7134bcd7d4e448fd8356d7ba6a77ec58dce7d50e103230312ab6bc58ad56d"
    )
    with np.load(path, allow_pickle=False) as f:
        sample("confirm", dict(f), 8064202, 64, 256)


if __name__ == "__main__":
    main()
