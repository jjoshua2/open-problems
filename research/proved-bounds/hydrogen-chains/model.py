"""Hydrogen chains in a Gaussian basis, and the pair, hole and particle-hole matrices as linear functions of the two-body moments.

The Hamiltonian is the benchmark's (qrec_verify/chem.py): H = E_nuc + sum h_pq E_pq + 1/2 sum (pq|rs) e_pqrs in the orthogonalised atomic
orbitals, E_pq = sum_s c'_ps c_qs, e_pqrs = sum_st c'_ps c'_rt c_st c_qs. A state averaged over spin rotations has the moments
gamma_pq = <E_pq> and Gamma(pq|rs) = <e_pqrs>, and N electrons give sum_r Gamma(pq|rr) = (N - 1) gamma_pq.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import re
import numpy as np
import scipy.sparse as sp
from algebra import TERMS

DISTANCE = {"1.51178": 1.5117808996520496}           # the name rounds the distance of the instance file (0.8 Angstrom); all other names are exact
BASIS = {"sto3g": "STO-3G", "sto6g": "STO-6G", "631g": "6-31G", "ccpvdz": "cc-pVDZ"}


def integrals(name):
    """N, E_nuc, h and (pq|rs) of an instance such as Hchain/chain_22_O_R1.4_sto6g, as the benchmark's verifier makes them."""
    from pyscf import ao2mo, gto
    m = re.fullmatch(r"(?:Hchain/)?chain_(\d+)_O_R([\d.]+)_(\w+)", name)
    n, R = int(m[1]), DISTANCE.get(m[2], float(m[2]))
    mol = gto.M(atom=[("H", (0.0, 0.0, i * R)) for i in range(n)], unit="Bohr", basis=BASIS[m[3]], spin=n % 2, charge=0, cart=False, verbose=0)
    w, U = np.linalg.eigh(mol.intor("int1e_ovlp"))
    X = (U / np.sqrt(w)) @ U.T
    h = X.T @ (mol.intor("int1e_kin") + mol.intor("int1e_nuc")) @ X
    eri = ao2mo.restore(1, ao2mo.kernel(mol, X, compact=True), mol.nao)
    eri = eri + eri.transpose(1, 0, 2, 3)
    eri = eri + eri.transpose(0, 1, 3, 2)
    eri = (eri + eri.transpose(2, 3, 0, 1)) / 8
    return n, float(mol.energy_nuc()), (h + h.T) / 2, eri, mirror(mol)


def mirror(mol):
    """The reflection that exchanges the ends of the chain: image and sign of every orbital."""
    labels = mol.ao_labels(fmt=False)
    n = mol.natm
    at = {(a, shell, m): i for i, (a, _, shell, m) in enumerate(labels)}
    image = np.array([at[n - 1 - a, shell, m] for a, _, shell, m in labels])
    odd = np.array([-1 if m == "z" or m in ("xz", "yz") else 1 for _, _, _, m in labels])
    return image, odd


class Moments:
    """Numbers for the distinct moments: 0 is the constant 1, then gamma, then Gamma (up to its symmetries and the mirror)."""

    def __init__(self, r, image, odd):
        self.r = r
        k = np.arange(r)
        p, q = np.meshgrid(k, k, indexing="ij")
        code = lambda a, b: a * r + b
        both = np.stack([code(p, q), code(q, p), code(image[p], image[q]), code(image[q], image[p])])
        _, two = np.unique(both.min(axis=0), return_inverse=True)
        self.two = two.reshape(r, r) + 1
        n2 = int(self.two.max())
        full = np.arange(r**4, dtype=np.int64).reshape((r,) * 4)
        least = full.copy()
        flipped = full[np.ix_(image, image, image, image)]                # code of the image
        for c in (full, flipped):
            for t in ((0, 1, 2, 3), (2, 3, 0, 1), (1, 0, 3, 2), (3, 2, 1, 0)):
                np.minimum(least, c.transpose(t), out=least)
        _, four = np.unique(least, return_inverse=True)
        self.four = four.reshape((r,) * 4) + n2 + 1
        self.count = int(self.four.max()) + 1
        assert (odd == 1).all(), "orbitals that change sign under the mirror are not done yet"


def near(r, window):
    """Orbital triples (a, b, c) for c'_a c_b c_c: all that fit into window[0] neighbouring orbitals, and those with b = a or c = a (one electron
    removed, dressed by the density or the spin at a) in window[1] orbitals."""
    k = np.arange(r)
    t = np.stack(np.meshgrid(k, k, k, indexing="ij"), axis=-1).reshape(-1, 3)
    span = np.ptp(t, axis=1)
    return t[(span < window[0]) | (span < window[1]) & ((t[:, 0] == t[:, 1]) | (t[:, 0] == t[:, 2]))]


class Block:
    """Operators of one kind: orbitals (p, q), (p, q, r) or a single one, their mirror images with sign, even and odd combinations.

    Ds, Dt pairs c c (singlet p <= q, triplet p < q); Qs, Qt the same for holes; G, Gt one electron moved, c' c (singlet, triplet);
    H spin 1/2: every c_a, then sum_s c'_as c_bs c_c for near triples; W spin 3/2: c' c c for near triples with b < c."""

    def __init__(self, kind, r, image, window):
        self.kind = kind
        k = np.arange(r)
        if kind[0] in "DQ": self.op = np.stack(np.triu_indices(r, 0 if kind[1] == "s" else 1), axis=1)
        elif kind[0] == "G": self.op = np.stack(np.meshgrid(k, k, indexing="ij"), axis=-1).reshape(-1, 2)
        else: self.op = near(r, window)
        if kind == "W": self.op = self.op[self.op[:, 1] < self.op[:, 2]]
        if kind == "H": self.op = np.concatenate([np.stack([k, k * 0 - 1, k * 0 - 1], axis=1), self.op])
        self.singles = r if kind == "H" else 0
        self.norm = np.where(self.op[:, 0] == self.op[:, 1], .5**.5, 1.0) if kind[1:] == "s" else np.ones(len(self.op))
        at = {tuple(x): i for i, x in enumerate(self.op)}
        self.to, self.sign = np.empty(len(self.op), int), np.ones(len(self.op))
        for i, x in enumerate(np.where(self.op < 0, -1, image[self.op])):
            if tuple(x) not in at:                                        # only the order of two annihilators differs
                x = x[[1, 0]] if len(x) == 2 else x[[0, 2, 1]]
                self.sign[i] = 1 if kind[1:] == "s" else -1
            self.to[i] = at[tuple(x)]

    def half(self, parity):
        """Even or odd combinations: numbers a, b and factors x, y of x O_a + y O_b."""
        i = np.arange(len(self.op))
        own = self.to == i
        a = np.nonzero(np.where(own, self.sign == parity, i < self.to))[0]
        own = own[a]
        return a, self.to[a], np.where(own, 1.0, .5**.5), np.where(own, 0.0, parity * self.sign[a] * .5**.5)

    def whole(self, even, odd):
        """The matrix on all operators from the two halves."""
        out = 0
        for z, parity in ((even, 1), (odd, -1)):
            a, b, x, y = self.half(parity)
            V = np.zeros((len(self.op), len(a)))
            V[b, np.arange(len(a))] = y
            V[a, np.arange(len(a))] = x
            out = out + V @ z @ V.T
        return out


KINDS = ("Ds", "Dt", "Qs", "Qt", "G", "Gt")


class Relaxation:
    """Gram matrices A y (flattened, one after the other), equalities B y = 0, energy c.y; y_0 = 1. window: see near(), None for pair
    conditions only."""

    def __init__(self, N, e0, h, eri, image, odd, window=None, log=print):
        r = len(h)
        self.N, self.r, self.window = N, r, window
        self.moments = m = Moments(r, image, odd)
        self.blocks = [Block(k, r, image, window) for k in KINDS + (("H", "W") if window else ())]
        rows, cols, vals, self.size, self.labels, start = [], [], [], [], [], 0
        for block in self.blocks:
            for parity in (1, -1):
                a, b, x, y = block.half(parity)                           # O = x O_a + y O_b; the state is even: <O' O2> = 2 x <O_a' O2> or <O_a' O2>
                n = len(a)
                i, j = (t.ravel() for t in np.meshgrid(np.arange(n), np.arange(n), indexing="ij"))
                left = np.where(y == 0, x, 2 * x) * block.norm[a]
                for f, second in ((x, a), (y, b)):
                    right = f * block.norm[second]
                    for coef, on, col in entry(block.kind, m, block.op[a], block.op[second], i, j, block.singles, a, second):
                        on = np.broadcast_to(on, i.shape) & (right[j] != 0)
                        rows.append((start + i * n + j)[on]); cols.append(np.broadcast_to(col, i.shape)[on]); vals.append((coef * left[i] * right[j])[on])
                self.size.append(n); self.labels.append(block.kind + "+-"[parity < 0]); start += n * n
        self.A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(start, m.count))
        self.A.sum_duplicates()
        self.c = np.bincount(m.two.ravel(), h.ravel(), m.count) + np.bincount(m.four.ravel(), eri.ravel() / 2, m.count)
        self.c[0] = e0
        two = np.unique(m.two)
        B = sp.lil_matrix((len(two) + 1, m.count))
        for t in two:                                                     # sum_r Gamma(pq|rr) = (N - 1) gamma_pq
            i, j = np.argwhere(m.two == t)[0]
            for k in range(r): B[t - 1, m.four[i, j, k, k]] += 1
            B[t - 1, t] -= N - 1
        for i in range(r): B[len(two), m.two[i, i]] += 1
        B[len(two), 0] = -N
        self.B = sp.csr_matrix(B)
        log(f"{r} orbitals, {N} electrons, {m.count} moments, {self.B.shape[0]} equalities, blocks {dict(zip(self.labels, self.size))}", flush=True)

    def whole(self, Z):
        """The matrices of all kinds but the pairs, on all operators."""
        return [b.whole(Z[2 * i], Z[2 * i + 1]) for i, b in enumerate(self.blocks) if b.kind[0] != "D"]


def entry(kind, m, X, Y, i, j, singles, a, b):
    """Terms (coefficient, where, moment) of <X_i' Y_j>, and of <X_i' Y_j + Y_j X_i'> for the operators with three c."""
    four, two = m.four, m.two
    yes = np.bool_(True)
    if kind in "HW":
        out = []
        single = (a[i] < singles, b[j] < singles)
        for x, y in ([("c", "c"), ("c", "T"), ("T", "c"), ("T", "T")] if kind == "H" else [("W", "W")]):
            here = (single[0] == (x == "c")) & (single[1] == (y == "c")) if kind == "H" else np.ones(len(i), bool)
            swap = (x, y) == ("T", "c")
            name = dict(zip("abcdef", [*(Y[j].T if swap else X[i].T), *(X[i].T if swap else Y[j].T)]))
            for f, same, mom in TERMS[(y, x) if swap else (x, y)]:
                on = here.copy()
                for s, t in same: on &= name[s] == name[t]
                index = [np.where(on, name[s], 0) for s in mom]
                out.append((f, on, 0 if not mom else two[tuple(index)] if len(mom) == 2 else four[tuple(index)]))
        return out
    p, q, r, s = X[i, 0], X[i, 1], Y[j, 0], Y[j, 1]
    if kind[0] == "D":
        return [(.5, yes, four[p, r, q, s]), (.5 if kind == "Ds" else -.5, yes, four[p, s, q, r])]
    if kind[0] == "Q":
        out = []
        for f, (r, s) in ((.5, (r, s)), (.5 if kind == "Qs" else -.5, (s, r))):
            pr, qs, ps, qr = p == r, q == s, p == s, q == r
            out += [(4 * f, pr & qs, 0), (-2 * f, ps & qr, 0), (-2 * f, qs, two[r, p]), (-2 * f, pr, two[s, q]), (f, ps, two[r, q]), (f, qr, two[s, p]),
                    (f, yes, four[s, q, r, p])]
        return out
    if kind == "G":                         # singlet: <E_pq' E_rs> / 2
        return [(.5, yes, four[q, p, r, s]), (.5, p == r, two[q, s])]
    return [(1.5, p == r, two[q, s]), (-.5, yes, four[q, p, r, s]), (-1.0, yes, four[q, s, r, p])]          # sum over the triplet, / 2
