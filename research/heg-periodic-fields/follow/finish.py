"""Compare independent reverse estimates and pool the two same-length repeats."""

from common import Fields, bank, get, np, put
from fit_charge import estimate
from results import combine, diff


def finish():
    charge = get("charge")
    fields = Fields()
    d = get("refine")
    assert fields.names == charge["names"] == d["names"]
    w = np.array(charge["weights"]) - d["weights"]
    both = combine(["refined", "refined2"])
    result = {}
    for k in both["keys"]:
        a = get(k)
        assert a["fit"] == "refine" and not a["short"]
        x, y = bank(k)
        result[k] = estimate(y, fields.ev(x, w))
    both["reverse"] = result
    both["vsLong"] = diff(get("long3")["E"], both["E"])
    # Equal-weight two independent strata, gain of adding the cusp to charge.
    a, b = (get(k)["result"][2] for k in ["shortBridge", "shortBridgeB"])
    both["cuspGainOnCharge"] = [(a[0] + b[0]) / 2, np.hypot(a[1], b[1]) / 2]
    put("final", both)
    print(both)


if __name__ == "__main__":
    finish()
