"""Fast consistency checks on existing banks, without a native rerun."""

from common import bank, get, np, old, put
from hungarian import Stripe, audit
from phase import report
from radial import values
from results import combine


def summary():
    a = get("confirmed")
    out = {}
    fresh = combine(a["keys"])
    for k in ("E", "balance", "T", "reference"):
        if k == "reference":
            np.testing.assert_allclose(a[k]["cov"], fresh[k]["cov"], rtol=1.0e-10)
        else:
            np.testing.assert_allclose(a[k], fresh[k], rtol=1.0e-10)
    # Original phase mode must reproduce the old values after adding the ablation option.
    z = report("Trepeat")
    r = old("observables")["Trepeat"]
    out["orderError"] = abs(z["estimate"] - r["estimate"]).max()
    # A replay can have a different Monte Carlo trajectory. Only compare
    # against archived observables as a hard test on the original chains.
    original = np.allclose(z["estimate"][:6], r["estimate"][:6], rtol=0, atol=1e-12)
    out["original"] = bool(original)
    if original:
        assert out["orderError"] < 1e-10
    out["relabel"] = [audit(Stripe(j)) for j in range(2)]
    c = get("radial")["coef"]
    rng = np.random.default_rng(57833)
    for k in ("Trepeat", "hung10", "extended224_11"):
        x = bank(k)[0][:, :1]
        v = rng.normal(size=x.shape)
        v /= np.linalg.norm(v.reshape(len(x), -1), axis=1)[:, None, None, None]
        h = 1.0e-5
        u = values(x, c)[:, 0]
        fd = (values(x + h * v, c) - values(x - h * v, c))[:, 0, 0] / (2 * h)
        err = abs(fd - (u[:, 2:] * v.reshape(len(x), -1)).sum(1)).max()
        shift = abs(u - values(x + [0.123, 0.218], c)[:, 0]).max()
        assert max(err, shift) < 1.0e-7
        out[k] = dict(radialGradient=err, shift=shift)
    print(out)
    put("validation", out)


if __name__ == "__main__":
    summary()
