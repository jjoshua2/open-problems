"""Report the held-out capped fluid and matched crystal at the same physical twists."""

from results import audit
from plane import data, out, np
from combine import equal, diff
from bankcheck import check as pinned
from movement import check
from diagnose import batches


def report(t):
    a = "capped" + t
    b = "freshCap" + t
    r = audit(b)
    r.update(motion=check(b), pinnedError=pinned(b))
    assert r["motion"]["minFrequency"] > .2
    with np.load("work/day/" + b + ".npz") as f:
        y = f["rows"]
        r["blocked"] = dict(E=batches(y[:, :, 1]), balance=batches(y[:, :, 3]),
                            bound=batches(f["bound"]))
    crystal = data("report30")["large"]["levels"][t]["WC"]
    w = data("locked_freshCap1" + str(1-int(t[-1])))
    assert w["final"] == [1, int(t[-1])]
    old = data("report30")["large"]["levels"][t]
    e = data(b)["E"]
    v = dict(crystal=crystal, fresh=e, restart=data(a)["E"],
             freshMinusWC=diff(e,crystal), freshMinusRestart=diff(e,data(a)["E"]),
             winding=w["energy"], windingMinusWC=diff(w["energy"],crystal),
             windingMinusWCW=diff(w["energy"],old["WCW"]),
             bragg=data("order_"+b)["values"][6])
    return r,v


if __name__ == "__main__":
    direct, rows = {}, {}
    for t in ("10","11"):
        direct[t],rows[t] = report(t)
    rows["mean"] = {k: equal(rows["10"][k],rows["11"][k]) for k in rows["10"]}
    print(rows, flush=True)
    print([v["warnings"] for v in direct.values()])
    out("capFinal",dict(runs=direct, rows=rows))
