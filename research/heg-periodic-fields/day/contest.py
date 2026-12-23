"""Private matched historical comparisons. No submission operations."""

import numpy as np
from plane import data, out
from combine import equal, diff
from run import read
from extension import reference


def paired(a, b):
    d = data("bridge_" + a + "_" + b)
    v = data("locked_" + b)
    assert a == d["a"] and b == d["b"] == v["source"]
    # Subtract paired winding cost on stratum B. At an individual twist
    # the winding ends at the opposite twist, so use the pair only at equal weight.
    x, y = map(np.array, d["gainDeleted"])
    z = np.array(v["costDeleted"])
    A = (len(x) - 1) * x.var()
    B = (len(y) - 1) * y.var()
    C = (len(z) - 1) * z.var()
    assert abs(A + B - d["result"][2][1] ** 2) < 1.0e-8
    assert abs(C - v["cost"][1] ** 2) < 1.0e-8
    D = (len(y) - 1) * np.cov(y, z, ddof=0)[0, 1]
    return dict(
        gain=d["result"][2],
        cost=v["cost"],
        net=np.r_[d["result"][2][0] - v["cost"][0], np.sqrt(A + B + C - 2 * D)],
        covariance=D,
    )


def main():
    tests = {}
    for name, p, s in [("first", "testP", "testS"), ("repeat", "verifyP", "verifyS")]:
        groups = {}
        for t in ["10", "11"]:
            k, l = p + t, s + t
            assert data(k)["fit"] == "thirdP" and data(l)["fit"] == "thirdS"
            groups["P" + t] = dict(
                E=data(k)["E"],
                cost=data("locked_" + k)["cost"],
                winding=data("locked_" + k)["energy"],
            )
            groups["S" + t] = dict(E=data(l)["E"])
        tests[name] = reference(groups, read("competition/data/race")["32"])
        print(name, tests[name]["mean"])
    direct = {}
    pairs = {}
    for t in ["10", "11"]:
        h = data("historyP" + t)["E"]
        v = tests["repeat"][t]
        direct[t] = dict(
            history=h,
            historyMinusW=diff(h, v["W"]),
            historyMinusP=diff(h, v["P"]),
            historyMinusS=diff(h, v["S"]),
        )
        pairs[t] = paired("historyP" + t, "verifyP" + t)
    direct["mean"] = {k: equal(direct["10"][k], direct["11"][k]) for k in direct["10"]}
    pairs["mean"] = {
        k: equal(pairs["10"][k], pairs["11"][k]) for k in ["gain", "cost", "net"]
    }
    print("Matched direct", direct["mean"])
    print("With paired bridge", pairs["mean"])
    out("comparison3", dict(stages=tests, direct=direct, paired=pairs))


if __name__ == "__main__":
    main()
