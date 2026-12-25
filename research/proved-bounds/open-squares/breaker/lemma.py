"""The reflection lemma on random small systems: E(A|B) >= [E(A|A) + E(B|B)] / 2 if the matrix K across the cut is positive.

    python3 lemma.py

A and B: random numbers of sites, random Heisenberg couplings of either sign inside, different sizes, odd and even. Across the cut
sum K_ij S_i.S'_j between k sites of each side, K random positive semidefinite (entries of either sign, some of rank 1), or the
physical K = J1 + J2 (shift + shift back) for open and closed columns; sites of the two cuts of a ring count as one long column.
Control: K with one negative eigenvalue; there violations must show up. Energies: full Hilbert space by sector S^z = 0 or 1/2.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def low(n, bonds):
    """Lowest energy in the full space (every multiplet has a state with S^z = 0 or 1/2)."""
    st = np.array([s for s in range(1 << n) if bin(s).count("1") == n // 2])
    H = np.zeros((len(st),) * 2)
    i = np.arange(len(st))
    for a, b, J in bonds:
        d = ((st >> a) ^ (st >> b)) & 1 == 1
        H[i, i] += np.where(d, -J / 4, J / 4)
        H[np.searchsorted(st, st[d] ^ (1 << a | 1 << b)), i[d]] += J / 2
    return np.linalg.eigvalsh(H)[0]


def glue(nA, HA, nB, HB, K):
    k = len(K)
    return HA + [(a + nA, b + nA, J) for a, b, J in HB] + [(i, nA + j, K[i, j]) for i in range(k) for j in range(k) if K[i, j]]


rng = np.random.default_rng(5)
inside = lambda n: [(a, b, rng.normal()) for a in range(n) for b in range(a) if rng.random() < 0.8]
out = {}
for trial in range(700):
    kind = ["random K >= 0", "rank one K", "J1-J2 column, J2 <= J1/2", "two cuts, J1-J2, J2 <= J1/2", "control: K not positive", "control: J2 = 2 J1"][trial % 6]
    k = int(rng.integers(1, 4)) if trial % 6 < 2 else int(rng.integers(2, 4))
    if trial % 6 == 3: k = 4
    nA, nB = int(rng.integers(k, 6)), int(rng.integers(k, 6))
    if kind == "random K >= 0": g = rng.normal(size=(k, k)); K = g @ g.T
    elif kind == "rank one K": g = rng.normal(size=(k, 1)); K = 2 * g @ g.T
    elif "column" in kind or "2 J1" in kind:
        J2 = 2.0 if "2 J1" in kind else rng.uniform(0, 0.5)
        K = np.eye(k) + J2 * (np.eye(k, k=1) + np.eye(k, k=-1))
        if k == 3 and rng.random() < 0.5 and "2 J1" not in kind: K = np.eye(3) + J2 * (np.ones((3, 3)) - np.eye(3))      # column closed to a ring of 3
    elif "two cuts" in kind:
        J2 = rng.uniform(0, 0.5); K = np.kron(np.eye(2), np.array([[1, J2], [J2, 1]]))      # 2 sites per column, first and last column of the part
    else: g = rng.normal(size=(k, k)); w, v = np.linalg.eigh(g + g.T); w[0] = -abs(w[0]) - 1; K = v @ np.diag(w) @ v.T
    HA, HB = inside(nA), inside(nB)
    e = low(nA + nB, glue(nA, HA, nB, HB, K)), low(2 * nA, glue(nA, HA, nA, HA, K)), low(2 * nB, glue(nB, HB, nB, HB, K))
    out.setdefault(kind, []).append(e[0] - (e[1] + e[2]) / 2)
for k, v in out.items():
    print(f"{k:32s} {len(v)} systems, least slack {min(v):+.6f}, violated {sum(x < -1e-9 for x in v)}")
