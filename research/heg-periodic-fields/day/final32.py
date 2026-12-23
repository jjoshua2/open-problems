"""Summarize direct and paired 32 measurements without selecting the best seed."""

from plane import data, out
from combine import pool, diff, equal
from extension import locked, reference
from results import audit
from run import read


def wide():
    d = {}
    for t, u in [("10", "11"), ("11", "10")]:
        p, s, h = [data("wide_" + a + t) for a in ["verifyP", "verifyS", "historyP"]]
        w = data("locked_wide_verifyP" + u)
        d[t] = dict(
            P=p["E"],
            S=s["E"],
            history=h["E"],
            W=w["energy"],
            cost=w["cost"],
            SminusP=diff(s["E"], p["E"]),
            historyMinusW=diff(h["E"], w["energy"]),
            historyMinusS=diff(h["E"], s["E"]),
        )
    d["mean"] = {k: equal(d["10"][k], d["11"][k]) for k in d["10"]}
    return d


def main():
    groups = {}
    specs = {}
    for k in ["P", "S"]:
        for t in ["10", "11"]:
            keys = [a + k + t for a in ("test", "verify")]
            groups[k + t] = (locked if k == "P" else pool)(keys)
            for key in keys:
                specs[key] = audit(key)
    table = reference(groups, read("competition/data/race")["32"])
    p = read("competition/data/race")["32"]["small"]["WCfm"]
    s = data("nextS")["E"]
    u = data("nextP")["E"]
    w = data("locked_nextP11")["energy"]
    small = dict(archive=p, S=s, P=u, W=w, WminusP=diff(w, u), SminusP=diff(s, u))
    for k in ["nextP", "nextP11", "nextS", "historyP10", "historyP11"]:
        specs[k] = audit(k)
    walls = {}
    for kind in ["Q", "L"]:
        d = [data("paired_domain" + kind + t) for t in ["64", "10", "11"]]
        k = equal(d[1]["E"], d[2]["E"])
        walls[kind] = dict(
            small=d[0]["E"],
            t10=d[1]["E"],
            t11=d[2]["E"],
            mean=k,
            vsMatchedStripe=diff(k, data("twinSummary")["table"]["mean"]["S"]),
            vsMatchedSmall=diff(d[0]["E"], data("comparison")["refit64Pooled"]["E"]),
            ess=[a["weightESS"] for a in d],
            old=[a["oldESS"] for a in d],
        )
    for k in groups:
        q = groups[k]
        print(
            k,
            "E T balance regular",
            *(q[j].round(3) for j in ["E", "T", "balance", "regular"]),
        )
    print("table", table["mean"])
    print("wide", wide()["mean"])
    print("warnings", [(k, v["warnings"]) for k, v in specs.items() if v["warnings"]])
    out(
        "final32",
        dict(
            small=small,
            groups=groups,
            table=table,
            wide=wide(),
            runs=specs,
            domains=walls,
        ),
    )


if __name__ == "__main__":
    main()
