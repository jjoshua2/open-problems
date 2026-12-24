import numpy as np, itertools
from read_dump import read
from expand import group
K, occ, V = read('d6.bin'); c = V[10.0]
idx = {tuple(k): i for i, k in enumerate(K.tolist())}
I = np.argmax(np.abs(c)); o = occ[I]; print('rep', o, K[o].tolist(), c[I])
seen = {}
for p, s in group():
    img = [idx[tuple(int(K[a][p[d]] * s[d]) for d in range(3))] for a in o]
    sg = 1
    for i in range(7):
        for j in range(i+1,7):
            if img[i] > img[j]: sg = -sg
    key = tuple(sorted(img))
    seen.setdefault(key, []).append(sg)
print(len(seen)); print(list(seen.items())[:10])
# how many orbits share? check collisions between reps
