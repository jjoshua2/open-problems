"""Independent comparisons. Equal chain counts, equal save counts within each repeat."""

from run import gap, np, read, save, stats


def get(k):
    return read("release/data/" + k)


def diff(a, b):
    return [a[0] - b[0], np.hypot(a[1], b[1])]


def report():
    keys = ["s2", "confirm"]
    banks = [np.load("work/" + k + ".npz")["rows"] for k in keys]
    meta = list(map(get, keys))
    assert meta[0]["p"] == meta[1]["p"] == get("frozen")["p"]
    assert meta[0]["spec"]["seed"] != meta[1]["spec"]["seed"]
    # Pooled signed ratio, delete one whole chain at a time.
    out = stats(np.concatenate(banks), sum(a["seconds"] for a in meta), 27)
    E = out["E"]
    out["reference"] = gap(E)
    comp = {}
    for a, b in [
        ("spin", "raw"),
        ("s1", "u1"),
        ("s2", "u2"),
        ("alternate", "s1"),
        ("frozen", "audit"),
    ]:
        comp[a + "Minus" + b] = diff(get(a)["E"], get(b)["E"])
    for k in ["frozen", "u2", "audit"]:
        comp["pooledMinus" + k] = diff(E, get(k)["E"])
    out["comparisons"] = comp
    z = np.array([get("L1" + t)["E"] for t in "01"])
    out["twoTwists"] = [z[:, 0].mean(), np.linalg.norm(z[:, 1]) / 2]
    out["transferMinusLocked"] = diff(
        out["twoTwists"], read("winding/data/summary")["32"]["E"]
    )
    out["costs"] = {}
    for k in ["s2", "confirm", "vtest", "T32", "L10", "L11"]:
        z = get(k)
        a = z["spec"]
        out["costs"][k] = dict(
            seconds=z["seconds"],
            rss=z["peakKiB"],
            secondsPer16Steps=z["draw"] / (a["burn"] + a["count"] * a["thin"]),
            secondsPer16Measurements=(z["seconds"] - z["draw"]) / a["count"],
        )
    print(E, out["reference"], comp, out["twoTwists"])
    save("summary", out)


if __name__ == "__main__":
    report()
