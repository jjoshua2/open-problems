"""Referee's check that Z(k) is positive at EVERY momentum of every listed cell (no lattice symmetry of Z used; the cell turned by 90 degrees is included).

Z(k) = sum_r Z_ij(r) e^{ikr}; k_x = 2 pi m / Lx, k_y = 2 pi m / Ly, or 2 pi (m + 1/2) / Ly for operators that change the particle number by
an odd amount on an antiperiodic cell. At k = 0 the identity row (alpha, beta) is added for the block that has one."""
import sys, pickle, csv, re, itertools
import numpy as np
from fractions import Fraction

def parse(name):
    m = re.fullmatch(r"Hubbard/(?:square|rectangular-(\d+)x(\d+))_(\d+)_(PA|P)_(\d+)_(-?[\d.]+)(?:_t12_(-?[\d.]+))?", name)
    V = int(m[3]); L = (int(m[1]), int(m[2])) if m[1] else (int(round(V**.5)),) * 2
    assert L[0] * L[1] == V, name
    return L, m[4], int(m[5]), float(m[6]), float(m[7] or 0)

if __name__ == "__main__":
    cells = sorted({parse(r["instance"])[:2] for r in csv.DictReader(open("/tmp/brk_c/cells.csv"))})
    print(len(cells), "cells", cells)
    for name in sys.argv[1:]:
        D = pickle.load(open(f"/tmp/brk_c/{name}.pkl", "rb"))
        box = D["q"]["odd"][0]
        use = [c for c in cells if min(c[0]) >= box]
        low = {}
        for a, b in enumerate(D["blocks"]):
            sh = b["shifts"]
            assert abs(b["full"] - 0).max() < 1e3
            # hermitian: Z_ij(r) = Z_ji(-r)
            back = np.array([np.nonzero((sh == -r).all(axis=1))[0][0] for r in sh])
            herm = abs(b["full"] - b["full"][:, :, back].transpose(1, 0, 2)).max()
            ks = {}
            for L, bc in use:
                half = Fraction(1, 2) if (bc == "PA" and b["odd"]) else Fraction(0)
                S = [(Fraction(x, L[0]), (y + half) / L[1]) for x in range(L[0]) for y in range(L[1])]
                S += [(b_, a_) for a_, b_ in S]                      # also the cell turned by 90 degrees
                ks[L, bc] = sorted({min(k, ((-k[0]) % 1, (-k[1]) % 1)) for k in S})     # Z real: Z(-k) = conj Z(k)
            every = sorted(set(itertools.chain(*ks.values())))
            eig = {}
            for k in every:
                ph = np.exp(2j * np.pi * (sh[:, 0] * float(k[0]) + sh[:, 1] * float(k[1])))
                M = b["full"] @ ph
                if b["one"] and k == (0, 0):
                    n = len(M)
                    R = np.zeros((n + 1, n + 1), complex); R[1:, 1:] = M; R[0, 0] = b["alpha"]; R[0, 1:] = R[1:, 0] = b["beta"]; M = R
                assert abs(M - M.conj().T).max() < 1e-9
                eig[k] = np.linalg.eigvalsh(M)[0]
            for c in use:
                low.setdefault(c, {})[b["name"]] = min(eig[k] for k in ks[c])
            print(name, b["name"], "momenta", len(every), "hermitian to", f"{herm:.1e}", "least eigenvalue over all cells", f"{min(eig.values()):.3e}", flush=True)
        D2 = dict(value=D["value"], cost=dict(zip([b["name"] for b in D["blocks"]], D["cost"])), low=low)
        pickle.dump(D2, open(f"/tmp/brk_c/{name}.low", "wb"))
        bad = {c: {k: v for k, v in l.items() if v < 0} for c, l in low.items() if min(l.values()) < 0}
        print(name, "cells with a negative eigenvalue:", len(bad), "of", len(use), bad if len(bad) < 5 else "", flush=True)
