"""Test the single-star prediction on unused chains, compare with all-mode updates."""

from common import State, bank, get, np, put
from fit_charge import estimate
from plasmon import basis, feats
from run import meanerr


def test(n, k, training, tw=0):
    x, y = bank(k)
    s = State(n, tw=tw)
    q = basis(s)
    v = feats(x.reshape(-1, n, s.d), q)
    F = v[:, 0].reshape(y.shape[:2])
    a = get("modes")[training]
    assert len(q) == a["num"] and abs(np.linalg.norm(q[0]) - a["k"]) < 1e-10

    def value(b):
        z = estimate(y, v * b, s.K)
        w = np.exp(2 * b * (F - F.mean()))
        z["pinS"] = np.average(F, weights=w) / (n * len(q))
        return z

    return dict(
        source=training,
        S=meanerr(F.mean(1) / (n * len(q))),
        target=a["Sp"],
        prediction=value(a["gaussian"]),
        kinetic=value(a["tangent"]),
    )


if __name__ == "__main__":
    out = {k: test(54, k, "s2") for k in ["longA", "longC", "longB"]}
    out["Trepeat"] = test(64, "Trepeat", "T32")
    for k, v in out.items():
        print(k, v["S"], v["prediction"])
    put("waves", out)
