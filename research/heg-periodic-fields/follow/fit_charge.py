"""Frozen-configuration linear kinetic metric and exact common-amplitude reweighting."""

import time

from common import Fields, bank, np, put


def estimate(y, features, K=5e5 / (54 * 90**2)):
    y = y.reshape(-1, 8)
    e = y[:, 4]
    E = y[:, 1]
    w = y[:, 0]
    t = features[:, 0]
    a = np.exp(2 * (t - t.max()))
    cost = K * (features[:, 2:] ** 2).sum(1)

    def gain(e, w):
        def sums(v):
            return v.reshape(16, -1).sum(1)

        def avg(v):
            h = sums(v)
            return np.r_[h.sum(), h.sum() - h]

        v = avg(e * w) / avg(w) - avg((e + cost) * a * w) / avg(a * w)
        return [v[0], v[1:].std() * np.sqrt(15)]

    return dict(
        pin=gain(e, np.ones_like(w)),
        gain=gain(E, w),
        ess=a.mean() ** 2 / (a * a).mean(),
        peak=a.max() / a.mean(),
        std=t.std(),
        kin=np.average(cost, weights=a),
    )


def train():
    start = time.monotonic()
    x, y = bank("s2")
    x = x.reshape(-1, 162)
    e = y[:, :, 4].ravel()
    F = Fields()
    n = len(F.names)
    K = 5e5 / 54 / 90**2
    G = np.zeros((n, n))
    V = []
    for i in range(0, len(x), 96):
        z = F.ev(x[i : i + 96])
        g = z[:, :, 2:]
        G += (g @ g.transpose(0, 2, 1)).sum(0)
        V.append(z[:, :, 0].copy())
    G *= K / len(e)
    V = np.vstack(V)
    b = V.T @ (e - e.mean()) / len(e)
    print("metric", time.monotonic() - start, n, flush=True)
    x, y = bank("confirm")
    experiments = {}
    save = None
    for label, include, ridge in [
        ("pair", np.array([k.startswith("pair") for k in F.names]), 0.04),
        ("tri", np.ones(n, bool), 0.04),
        ("ridge", np.ones(n, bool), 0.20),
    ]:
        w = np.zeros(n)
        H = G + ridge * np.diag(G.diagonal())
        w[include] = -np.linalg.solve(H[include][:, include], b[include])
        w *= min(0.90, 0.40 / np.std(V @ w))
        pred = -2 * b @ w - w @ G @ w
        out = estimate(y, F.ev(x, w))
        out.update(pred=pred, ridge=ridge)
        experiments[label] = out
        print(label, out, flush=True)
        if label == "tri":
            save = w
    put(
        "charge",
        dict(
            names=F.names,
            weights=save,
            results=experiments,
            train="s2",
            holdout="confirm",
            seconds=time.monotonic() - start,
        ),
    )


if __name__ == "__main__":
    train()
