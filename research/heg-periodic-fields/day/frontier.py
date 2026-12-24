"""Final-twist comparisons and chain / time-block errors on the 30 trials."""

import sys
from plane import data, np, out
from combine import equal, diff
from diagnose import batches
from results import audit


def checks(key):
    d = data(key)
    assert d["valid"] and d["rs"] == 30
    with np.load("work/day/" + key + ".npz") as a:
        y = a["rows"]
        b = a["bound"]
    w = y[:, :, 0]
    result = audit(key)
    for k, v in (("E", y[:, :, 1]), ("balance", y[:, :, 3]), ("bound", b)):
        u = b if k == "bound" else (v - d[k][0]) * (w / w.mean())
        result[k + "Checks"] = batches(u)
    return result


def stage(gas, solid, full=True):
    obs, keys, meta = {}, {}, {}
    for t, other in [("10", "11"), ("11", "10")]:
        g, s = gas + t, solid + t
        keys[t] = [g, s]
        for i, k in enumerate((g, s)):
            d = data(k)
            assert d["tw"] == int(t[1]) and d["spin"] == ["gasP", "polar"][i]
            assert d["n"] == data(g)["n"]
            meta[k] = checks(k)
        r = dict(g=data(g)["E"], c=data(s)["E"])
        if full:
            for name, k in (("gw", gas + other), ("cw", solid + other)):
                w = data("locked_" + k)
                assert w["source"] == k and w["final"] == [1, int(t[1])]
                r[name] = w["energy"]
                r[name + "Cost"] = w["cost"]
        obs[t] = r
    obs["mean"] = {k: equal(obs["10"][k], obs["11"][k]) for k in obs["10"]}
    for t, r in obs.items():
        r["gMinusC"] = diff(r["g"], r["c"])
        if full:
            r["gwMinusCw"] = diff(r["gw"], r["cw"])
    print(gas, [v["gMinusC"].round(3) for v in obs.values()],
          {k: d["warnings"] for k, d in meta.items() if d["warnings"]})
    return dict(rows=obs, keys=keys, diagnostics=meta)


def main(tags):
    jobs = {
        "mesh64": ("mesh64t", "c64P30t", False),
        "mesh128": ("dense128t", "c128P30t"),
        "fixed64": ("fixedGas", "fixedWC"),
    }
    for tag in tags:
        n = tag.lstrip("abcdefghijklmnopqrstuvwxyz")
        stem = tag[:-len(n)]
        assert stem in ("new", "echo")
        jobs[tag] = (stem + "Gas" + n + "t", stem + "WC" + n + "t")
    out("frontier", {name: stage(*a) for name, a in jobs.items()})


if __name__ == "__main__":
    main(sys.argv[1:])
