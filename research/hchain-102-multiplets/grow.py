"""Grow an existing spin-adapted MPS while keeping expensive scoring separate."""

import sys

from train import build, from_tag, optimize

if __name__ == "__main__":
    op = build(1e-9)
    state = from_tag(sys.argv[1])
    for step in sys.argv[2:]:
        D, sweeps = map(int, step.split(":"))
        optimize(state, op, "L" + str(D), [D] * sweeps, [0], [1e-10] * sweeps, 1e-7)
