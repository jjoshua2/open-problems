"""Preselected second-fit 11 case. The new test is disjoint from the discovery set."""

from combine import diff, pool
from results import audit
from plane import data, np, out
from movement import check


def main():
    old = data("flux11")["keys"]
    new = data("fluxIndependent")["keys"]
    assert not set(old).intersection(new)
    jobs = {k: dict(diagnostics=audit(k), motion=check(k)) for k in new}
    assert all(v["motion"]["validNow"] for v in jobs.values())
    a, b, c = (pool(k) for k in (old, new, old + new))
    test = {k: diff(b[k], a[k]) for k in ["E", "balance", "regular", "pin"]}
    for d, tag in zip([a, b, c], ["flux11", "fluxIndependent", "fluxAll"]):
        f = data(tag)
        d["pair"] = np.array(f["meanSEz"][f["fields"].index("pair")][:2])
        print(tag, d["pair"], d["balance"], d["regular"], d["E"])
    test["pair"] = diff(b["pair"], a["pair"])
    out("late", dict(discovery=a, fresh=b, pooled=c, freshMinusDiscovery=test, jobs=jobs))


if __name__ == "__main__":
    main()
