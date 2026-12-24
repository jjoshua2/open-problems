"""Compare endpoint predictions to direct structure factors, in S rather than S/N."""

from plane import data, out, np
from combine import diff


def test(prefix, t, k):
    d = data("smooth_" + prefix + "31t" + t)
    a = data("order_" + k)
    assert a["rs"] == 32 and d["labels"] == a["labels"]
    n = data(k)["n"]
    results = {}
    for j, name in enumerate(d["labels"]):
        y = n * np.array(a["values"][j])
        p = np.array(d["endpointPrediction"][1][j])
        z = diff(y, p)
        results[name] = dict(
            direct=y, interpolation=p, conditionalDifference=z, z=z[0] / z[1],
            path=d["path"][j], curvature=d["curvature"][j]
        )
    maxdev = max(abs(v["z"]) for v in results.values())
    print(k, maxdev, results["band12Sz"]["conditionalDifference"])
    return dict(
        source=d["source"],
        target=k,
        targetUsedToFitResponse=not k.startswith("verify"),
        maxAbsZ=maxdev,
        results=results,
    )


if __name__ == "__main__":
    keys = {
        "nextS": ("c64S", "10"),
        "gasSB64": ("g64S", "10"),
        **{"gasSB" + t: ("g128S", t) for t in ("10", "11")},
        **{"verifyS" + t: ("c128S", t) for t in ("10", "11")},
    }
    out("smoothCheck", {k: test(*args, k) for k, args in keys.items()})
