"""Replay the published 12-chain run with its own seed and report the energy and the flagged kinetic check."""
from native import *
lib, p, c = load()
y = draw(lib, p, 248007400, 12, 464, 2750, 6)
w = 1 / (c + y[:, :, 3])
for name, v in (("energy", y[:, :, 5]), ("local - gradient kinetic", y[:, :, 2] - y[:, :, 3])):
    print(name, jack(w * v, w))
d = y[:, :, 2] - y[:, :, 3]
print("per chain", np.round((w * d).sum(1) / w.sum(1), 1))
