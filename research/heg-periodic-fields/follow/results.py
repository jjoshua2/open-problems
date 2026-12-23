"""Pool a signed ratio with unequal chain lengths. Keep repeat variability visible."""

from common import bank, get, np, put
from run import gap


def combine(keys):
    data = [bank(k)[1] for k in keys]
    vals = []
    for y in data:
        w = y[:, :, 0]
        vals.append(np.stack([w] + [w * y[:, :, j] for j in [1, 2, 3]], 2).sum(1))
    a = np.vstack(vals)
    s = a.sum(0)

    def ratio(a):
        return a[..., 1:] / a[..., 0:1]

    # Independent-chain (unstratified) jackknife includes repeat-to-repeat fluctuations.
    err = ratio(s - a).std(0) * np.sqrt(len(a) - 1)
    v = sum(
        (len(g) - 1)
        * ratio(s - g.sum(0) + (g.sum(0) - g) * len(g) / (len(g) - 1)).var(0)
        for g in vals
    )
    z = np.c_[ratio(s), err]
    return dict(
        keys=keys,
        E=z[0],
        T=z[1],
        balance=z[2],
        stratifiedSE=np.sqrt(v),
        chains=len(a),
        saves=sum(y.shape[0] * y.shape[1] for y in data),
        reference=gap(z[0]),
    )


def diff(a, b):
    return [a[0] - b[0], np.hypot(a[1], b[1])]


def summarize():
    main = combine(["chargeA", "chargeB", "chargeC"])
    assert all(get(k)["fit"] == "charge" and not get(k)["short"] for k in main["keys"])
    main["vsLong"] = diff(get("long3")["E"], main["E"])
    main["splitAB"] = diff(get("chargeA")["E"], get("chargeB")["E"])
    main["time"] = sum(get(k)["seconds"] for k in main["keys"])
    main["peakKiB"] = max(get(k)["peakKiB"] for k in main["keys"])
    put("summary", main)
    print(main)


if __name__ == "__main__":
    summarize()
