"""IBP transfers of a frozen envelope, including the older spin-dependent reference."""

from common import Fields, bank, get, np, put
from fit_charge import estimate
from plasmon import basis, feats
from run import State


def controls():
    F = Fields()
    d = get("charge")
    w = np.array(d["weights"])
    out = {}
    for k in ["longA", "longC", "longB", "audit", "chargeA", "chargeB", "chargeC"]:
        x, y = bank(k)
        # Every other time point in long banks. Each chain contributes.
        stride = 2 if k.startswith("long") else 1
        x = x[:, ::stride]
        y = y[:, ::stride]
        sign = -1 if k.startswith("charge") else 1
        v = F.ev(x, w)
        a = estimate(y, sign * v)
        q = basis(State())
        vals = feats(x.reshape(-1, 54, 3), q)
        S = vals[:, 0].reshape(16, -1).mean(1) / (54 * len(q))
        out[k] = dict(full=a, S=[S.mean(), S.std(ddof=1) / 4], stride=stride)
        if k in ("chargeC", "longC", "audit"):
            j = d["names"].index("pair100")
            out[k]["without100"] = estimate(y, sign * (v - w[j] * vals))
            out[k]["only100"] = estimate(y, sign * w[j] * vals)
        if k == "chargeC":
            step = np.array(get("refine")["weights"]) - w
            out[k]["refine"] = estimate(y, F.ev(x, step))
        print(k, out[k], flush=True)
        put("controls", out)


if __name__ == "__main__":
    controls()
