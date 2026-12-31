"""Closed form of <S_0 . S_r> in the Haldane-Shastry state on a ring of N sites, checked by enumeration for N = 8, 10, 12."""
import itertools, json
import numpy as np

def corr(N, r):
    m = np.arange(1, N // 2 + 1)
    return 3 * (-1) ** r / (2 * N * np.sin(np.pi * r / N)) * np.sum(np.sin(2 * np.pi * (m - .5) * r / N) / (2 * m - 1))

def enum(N, r):
    amp = {}
    for up in itertools.combinations(range(N), N // 2):
        a = (-1.0) ** sum(up)
        for i, j in itertools.combinations(up, 2):
            a *= np.sin(np.pi * (j - i) / N) ** 2
        amp[up] = a
    nrm, e = sum(a * a for a in amp.values()), 0.0
    for up, a in amp.items():
        x, y = 0 in up, r in up
        e += a * a * (0.25 if x == y else -0.25)
        if x != y:
            new = tuple(sorted((set(up) ^ {0, r})))
            e += 0.5 * a * amp[new]
    return e / nrm

if __name__ == "__main__":
    for N in (8, 10, 12):
        print(N, max(abs(corr(N, r) - enum(N, r)) for r in range(1, N // 2 + 1)))
    for J2 in (0.1, 0.2, 0.3, 0.4, 0.6):
        print(J2, corr(100, 1) + J2 * corr(100, 2))
