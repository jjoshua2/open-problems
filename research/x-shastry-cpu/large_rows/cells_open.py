"""Open L x L Shastry-Sutherland cell, setup B (verifier v1.9): sites x*L + y; J on square bonds inside the square,
Jd = 1 on dimers of plaquettes with x + y odd: diagonal (x,y)-(x+1,y+1) for x even, anti-diagonal (x+1,y)-(x,y+1) for x odd."""
import numpy as np
def cell_open(L, c):
    ix = lambda x, y: x * L + y
    b = []
    for x in range(L):
        for y in range(L):
            if x + 1 < L: b.append((ix(x, y), ix(x + 1, y), c))
            if y + 1 < L: b.append((ix(x, y), ix(x, y + 1), c))
    for x in range(L - 1):
        for y in range(L - 1):
            if (x + y) % 2:
                if x % 2 == 0: b.append((ix(x, y), ix(x + 1, y + 1), 1.))
                else: b.append((ix(x + 1, y), ix(x, y + 1), 1.))
    return [q[:2] for q in b], np.array([q[2] for q in b])
