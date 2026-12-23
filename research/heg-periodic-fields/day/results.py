"""Extract matched contrasts and flag large diagnostic discrepancies."""

from combine import pool, diff, equal
from plane import data, out, np
from run import gap, read


def audit(k):
    a = data(k)
    assert a["valid"]
    v = {
        j: a[j]
        for j in (
            "E",
            "T",
            "balance",
            "bound",
            "wTail",
            "weightESS",
            "pinVariance",
            "influenceVariance",
            "seconds",
            "peakKiB",
            "seed",
            "fit",
            "chainCount",
            "count",
        )
    }
    v.update(a["energy"])
    v["warnings"] = [
        j for j in ["balance", "bound", "time", "starts"] if abs(v[j][0]) > 2 * v[j][1]
    ]
    return v


def group(singlet, polar, lock=None):
    # Dictionaries are indexed by *final* twists.
    def stats(ks):
        out = {k: data(v)["E"] for k, v in ks.items()}
        if len(ks) == 2:
            out["mean"] = equal(out["10"], out["11"])
        return out

    a, b = stats(singlet), stats(polar)
    n = data(singlet["10"])["n"]
    ref = read("competition/data/race")["32"]

    def delta(u, v):
        return {k: diff(u[k], v[k]) for k in u}

    z = {
        k: ref["small" if n == 64 else "mean" if k == "mean" else "t" + k]["WCfm"]
        for k in a
    }
    r = dict(
        n=n,
        singlet=singlet,
        polar=polar,
        S=a,
        P=b,
        archive=z,
        SminusP=delta(a, b),
        SminusOld=delta(a, z),
        PminusOld=delta(b, z),
    )
    if lock:
        d = {k: data("locked_" + v) for k, v in lock.items()}
        for k, v in d.items():
            assert k == "".join(map(str, v["final"])) and v["source"] != polar[k]
        E = {k: v["energy"] for k, v in d.items()}
        C = {k: v["cost"] for k, v in d.items()}
        change = delta(E, b)
        if len(d) == 2:
            assert set(lock.values()) == set(polar.values())
            C["mean"] = equal(C["10"], C["11"])
            E["mean"] = equal(E["10"], E["11"])
            change["mean"] = C["mean"]
        r.update(lock=lock, W=E, cost=C, WminusP=change, WminusOld=delta(E, z))
    return r


def both(prefix):
    return {t: prefix + t for t in ["10", "11"]}


def main():
    runs = {}
    groups = {}

    def register(name, s, p, w=None):
        for k in list(s.values()) + list(p.values()) + list((w or {}).values()):
            runs[k] = audit(k)
        groups[name] = group(s, p, w)

    def large(name, s, p):
        register(name, both(s), both(p), {"10": p + "11", "11": p + "10"})

    register("refit64", {"10": "refit64"}, {"10": "refitP64"}, {"10": "refitP6411"})
    large("refit128", "refit", "refitP")
    register("joint64", {"10": "stackS"}, {"10": "stackP"})
    register("amplitude64", {"10": "stackSamp"}, {"10": "stackPamp"})
    large("joint128", "stackS", "stackP")
    for k in ["confirm64", "base64", "transfer64", "transfer10", "transfer11"]:
        runs[k] = audit(k)
    v = pool(["refit64", "confirm64"])
    v["repeatMinusFirst"] = diff(runs["confirm64"]["E"], runs["refit64"]["E"])
    v["SminusP"] = diff(v["E"], runs["refitP64"]["E"])
    r3 = gap(data("oraclehold-repeat")["controlled"]["value"])
    out("comparison", dict(oracleVsOld=r3, refit64Pooled=v, groups=groups, runs=runs))
    print("64 pooled", v["E"], v["balance"], v["regular"])
    for k, g in groups.items():
        t = "10" if g["n"] == 64 else "mean"
        print(
            k,
            *[
                np.round(g[j][t], 3)
                for j in ["S", "P", "SminusP", "W", "WminusP", "WminusOld"]
                if j in g
            ],
        )
    for k, r in runs.items():
        if r["warnings"]:
            print(k, [(j, round(r[j][0] / r[j][1], 2)) for j in r["warnings"]])


if __name__ == "__main__":
    main()
