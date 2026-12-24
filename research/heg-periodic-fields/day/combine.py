"""Combine only identically parameterized runs, stratifying by independent job."""

from plane import data, np, out
from run import read


def diff(a, b):
    return np.r_[a[0] - b[0], np.hypot(a[1], b[1])]


def equal(a, b):
    return np.r_[a[0] + b[0], np.hypot(a[1], b[1])] / 2


def ref(d):
    name = "small" if d["n"] == 64 else "t1" + str(d["tw"])
    assert d["rs"] == 32
    return read("competition/data/race")["32"][name]["WCfm"]


def pool(keys):
    d = [data(k) for k in keys]
    assert all(a["valid"] for a in d) and len(set(a["seed"] for a in d)) == len(keys)
    for field in ["n", "rs", "tw", "p", "spin", "fit"]:
        assert all(a[field] == d[0][field] for a in d)
    values = []
    for key in keys:
        with np.load(f"work/day/{key}.npz") as f:
            y = f["rows"]
            w = y[:, :, 0]
            values.append(
                np.stack(
                    [
                        w,
                        w * y[:, :, 1],
                        w * y[:, :, 2],
                        w * y[:, :, 3],
                        np.ones_like(w),
                        y[:, :, 4],
                        y[:, :, 5],
                        f["bound"],
                    ],
                    2,
                ).sum(1)
            )

    def calc(z):
        return np.concatenate(
            [z[..., 1:4] / z[..., :1], z[..., 5:] / z[..., 4:5]], axis=-1
        )

    a = np.vstack(values)
    z = a.sum(0)
    var = sum(
        (len(v) - 1)
        * calc(z - v.sum(0) + (v.sum(0) - v) * len(v) / (len(v) - 1)).var(0)
        for v in values
    )
    tab = np.c_[calc(z), np.sqrt(var)]
    summary = dict(zip(["E", "T", "balance", "pin", "pinBalance", "regular"], tab))
    summary.update(
        keys=keys,
        n=d[0]["n"],
        tw=d[0]["tw"],
        fit=d[0]["fit"],
        chains=len(a),
        count=z[4],
        peakKiB=max(k["peakKiB"] for k in d),
        seconds=sum(k["seconds"] for k in d),
        **(dict(vsPriorPolar=diff(tab[0], ref(d[0]))) if d[0]["rs"] == 32 else {}),
    )
    return summary


def compare():
    tab = {}
    for j in ["10", "11"]:
        r = pool(["base" + j, "step" + j])
        s = pool(["mala" + j])
        v = pool(["base" + j, "step" + j, "mala" + j])
        r["stepDiff"] = diff(data("base" + j)["E"], data("step" + j)["E"])
        tab[j] = dict(HMC=r, MALA=s, difference=diff(r["E"], s["E"]), all=v)
        print(j, v["E"], r["balance"], s["balance"], tab[j]["difference"])
    out("equilibrium", tab)


if __name__ == "__main__":
    compare()
