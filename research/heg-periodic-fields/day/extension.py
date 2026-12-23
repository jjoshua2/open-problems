"""Fixed-parameter pooling with signed spatial ratios and paired winding covariance."""

from combine import pool, diff, equal
from plane import data, out, np
from results import audit
from run import read


def locked(keys):
    a = pool(keys)
    v = []
    costs = []
    for key in keys:
        u = data("locked_" + key)
        assert u["source"] == key and len(u["costDeleted"]) == data(key)["chainCount"]
        costs.append(u)
        with np.load("work/day/" + key + ".npz") as z:
            y = z["rows"]
            v.append(np.stack([y[:, :, 0], y[:, :, 0] * y[:, :, 1]], 2).sum(1))
    z = np.vstack(v).sum(0)
    E = z[1] / z[0]
    C = np.mean([x["cost"][0] for x in costs])
    var = 0.0
    for j, b in enumerate(v):
        m = len(b)
        r = z - b.sum(0) + (b.sum(0) - b) * m / (m - 1)
        c = costs[j]
        d = C + (np.array(c["costDeleted"]) - c["cost"][0]) / len(costs)
        t = r[:, 1] / r[:, 0]
        var += (m - 1) * np.cov(np.array([t, d, t + d]), ddof=0)
    ans = np.c_[[E, C, E + C], np.sqrt(var.diagonal())]
    np.testing.assert_allclose(ans[0], a["E"], atol=1.0e-7)
    a.update(cost=ans[1], winding=ans[2], cov=var)
    return a


def reference(groups, archive):
    levels = {}
    for t, o in [("10", "11"), ("11", "10")]:
        s = groups["S" + t]["E"]
        p = groups["P" + t]["E"]
        w = groups["P" + o]["winding"]
        levels[t] = dict(
            P=p,
            S=s,
            W=w,
            C=groups["P" + o]["cost"],
            SminusP=diff(s, p),
            WminusP=diff(w, p),
            WminusS=diff(w, s),
        )
    m = {
        k: equal(levels["10"][k], levels["11"][k])
        for k in ["S", "P", "W", "C", "SminusP", "WminusS"]
    }
    m["WminusP"] = m["C"]
    levels["mean"] = m
    for k, v in levels.items():
        old = archive[k if k == "mean" else "t" + k]["WCfm"]
        v.update(
            old=old,
            SminusOld=diff(v["S"], old),
            PminusOld=diff(v["P"], old),
            WminusOld=diff(v["W"], old),
        )
    return levels


def main():
    a = read("competition/data/race")["32"]
    tab = {}
    for i in ["10", "11"]:
        tab["S" + i] = pool(["twinS" + i, "againS" + i])
        tab["P" + i] = locked(["twinP" + i, "againP" + i])
    base = reference(tab, a)
    hmc = tab["P11"]
    mala = pool(["langevinP11"])
    extension = tab.copy()
    for i in ["10", "11"]:
        ks = tab["P" + i]["keys"] + ["auditP" + i]
        if i == "11":
            ks.append("langevinP11")
        extension["P" + i] = locked(ks)
    full = reference(extension, a)
    test = pool(["auditP11", "langevinP11"])
    compare = {k: diff(hmc[k], test[k]) for k in ["balance", "regular", "E"]}
    diagnostics = {key: audit(key) for g in extension.values() for key in g["keys"]}
    warn = {k: v["warnings"] for k, v in diagnostics.items() if v["warnings"]}
    out(
        "twinSummary",
        dict(
            initial=tab,
            initialTable=base,
            extension11=test,
            mala=mala,
            initialMinusExtension=compare,
            all=extension,
            table=full,
            warnings=warn,
        ),
    )
    for k, v in extension.items():
        print(k, v["E"], v["balance"], v["regular"], v["count"], flush=True)
    print("P11 extension", test["E"], test["balance"], test["regular"])
    print("equal", full["mean"], flush=True)


if __name__ == "__main__":
    main()
