"""Check the capped gate by a separate scalar subtraction and by trace tests."""

from plane import np, data, bank, out
from joint2 import trial
from combine import equal, diff
from results import audit
from movement import check
from bankcheck import check as pinned
from diagnose import batches


def test(t):
    k = "capped" + t
    d = data(k)
    states = [trial(d, name) for name in ("last128", "cap128", "last128")]
    states[2].p[42:73] = 0
    x = bank("day/recover" + t)[0][:, ::256].reshape(-1, 128, 2)
    u, v, w = [s.ev(x, 1) for s in states]
    z = u - w
    B = z[:, 0]
    h = np.exp(-np.logaddexp(0, 2*(B+7.5)))
    log = u[:, 0] - .5 * np.logaddexp(0, 2*(B+7.5))
    g = w[:, 5:] + h[:, None] * z[:, 5:]
    lap = w[:, 2] + h*z[:, 2] - 2*h*(1-h)*(z[:, 5:]**2).sum(1)
    errs = [abs(log-v[:, 0]).max(), abs(g-v[:, 5:]).max(),
            abs(lap-v[:, 2]).max() * states[0].K]
    assert max(errs)<1e-6 and np.array_equal(u[:, 1],v[:, 1])
    cases = {}
    for prefix in ["recover", "prior", "capped"]:
        a = prefix + t
        with np.load("work/day/" + a + ".npz") as f:
            y = f["rows"][:, :, 1]
        cases[prefix] = dict(
            metrics=audit(a), motion=check(a), pinnedErr=pinned(a),
            firstGroup=batches(y[::2]), secondGroup=batches(y[1::2]),
            allChains=batches(y),
        )
        print(a, data(a)["E"], data(a)["energy"]["starts"], cases[prefix]["motion"]["minFrequency"], flush=True)
    return dict(error=errs, range=[B.min(),B.max()], cases=cases)


if __name__ == "__main__":
    result = {t: test(t) for t in ("10", "11")}
    mean = equal(*[data("capped"+t)["E"] for t in ("10", "11")])
    c = data("report30")["large"]["levels"]["mean"]["WC"]
    print(mean, diff(mean, c))
    out("capTest", dict(twists=result, diagnosticMean=mean, matchedWC=c,
                        diagnosticMinusWC=diff(mean,c)))
