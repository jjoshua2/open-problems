"""One held-out correction. Keep the first state frozen as an independent result."""

import time

from common import Fields, bank, get, np, put
from fit_charge import estimate


def refine():
    F = Fields()
    base = get("charge")
    assert F.names == base["names"]
    x, y = bank("chargeA")
    x = x.reshape(-1, 162)
    e = y[:, :, 4].ravel()
    n = len(F.names)
    G = np.zeros((n, n))
    V = []
    start = time.monotonic()
    for i in range(0, len(x), 96):
        r = F.ev(x[i : i + 96])
        g = r[:, :, 2:]
        G += (g @ g.transpose(0, 2, 1)).sum(0)
        V.append(r[:, :, 0].copy())
    G *= 5e5 / (54 * 90**2 * len(x))
    V = np.vstack(V)
    b = V.T @ (e - e.mean()) / len(e)
    dw = -np.linalg.solve(G + 0.08 * np.diag(G.diagonal()), b)
    dw *= min(0.75, 0.25 / np.std(V @ dw))
    out = dict(
        names=F.names,
        weights=dw + base["weights"],
        train="chargeA",
        test="chargeB",
        prediction=-2 * dw @ b - dw @ G @ dw,
        sd=np.std(V @ dw),
        seconds=time.monotonic() - start,
    )
    print("refine predicted", out["prediction"], out["sd"], flush=True)
    put("refine", out)


def score():
    F = Fields()
    x, y = bank("chargeB")
    d = get("refine")
    dw = np.array(d["weights"]) - get("charge")["weights"]
    d["held"] = estimate(y, F.ev(x, dw))
    print("refine observed", d["held"])
    put("refine", d)


if __name__ == "__main__":
    import sys

    if "score" in sys.argv:
        score()
    else:
        refine()
