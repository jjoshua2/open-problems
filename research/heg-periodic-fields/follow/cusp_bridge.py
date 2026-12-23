"""Reuse draws where the two states coincide exactly. Reintegrate affected positions."""

import resource
import time

from bridge import endpoints, solve
from common import BCC, bank, np, put


def run(tag="A"):
    assert tag in ("A", "B")
    keys = ["charge" + tag, "short" + tag]
    t = time.monotonic()
    rows = []
    counts = []
    seed = 562000 if tag == "A" else 563000
    A = BCC("charge")
    B = BCC("charge", True)
    for idx, k in enumerate(keys):
        bankx, y = bank(k)
        x = bankx.reshape(-1, 54, 3)
        i, j = np.tril_indices(54, -1)
        L = A.L[0, 0]
        mask = []
        for z in np.array_split(x, 64):
            v = z[:, i] - z[:, j]
            v -= L * np.rint(v / L)
            mask.extend((v * v).sum(2).min(1) < 0.85**2)
        mask = np.array(mask)
        counts.append(mask.sum())
        zero = np.zeros(len(x))
        one = zero + 1
        # All endpoints share the same pair distances. Where no patch is active,
        # log d1 - log d0 = 0. The two kernels then use the very same shifts.
        un = np.c_[zero, y[:, :, 0].ravel(), y[:, :, 2].ravel(), one, one]
        M = np.c_[un, un]
        M[mask] = endpoints(A, B, x[mask], seed + idx)
        rows.append(np.c_[M, (y[:, :, 1] - y[:, :, 2]).ravel()].reshape(16, -1, 11))
    f = solve(rows)
    cov = 0
    for i, b in enumerate(rows):
        h = [
            solve([np.delete(c, j, 0) if i == l else c for l, c in enumerate(rows)])
            for j in range(16)
        ]
        cov += np.cov(np.array(h).T, ddof=0) * 15
    out = dict(
        seed=seed,
        banks=keys,
        active=counts,
        fields="charge short gain overlap ess0 ess1",
        result=np.c_[f, np.sqrt(cov.diagonal())],
        changes=[(b[:, :, 3:5] != b[:, :, 8:10]).sum() for b in rows],
        weightTail=[
            np.quantile(np.abs(b[:, :, 1] / b[:, :, 1].mean()), [0.99, 1.0])
            for b in rows
        ],
        seconds=time.monotonic() - t,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )
    print(out)
    put("shortBridge" if tag == "A" else "shortBridgeB", out)


if __name__ == "__main__":
    import sys

    run(*sys.argv[1:])
