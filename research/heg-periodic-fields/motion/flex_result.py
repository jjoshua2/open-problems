# SPDX-License-Identifier: Apache-2.0
"""Digest of polarized 128/31 Flex trials. Research only. No sampling."""
from hashlib import sha256
import json
from math import hypot, isclose
from pathlib import Path

OUT = Path("motion/data")
DAY = Path("day/data")
MODEL = {"G": "guide31GCross", "C": "guide31CCross"}
GUIDES = {"G": "guide13_14", "C": "crystalGuide0_1"}
PAIRS = [(i, t) for i in range(2) for t in range(2)]
A = ["A0", "A1"]
X = [f"X{i}" for i in range(6)]
GAINS = ["gain", "ampGain", "overAmp"]


def digest(k):
    return sha256((DAY/(k+".json")).read_bytes()).hexdigest()


def read(k, root=OUT):
    return json.loads((root/(k+".json")).read_bytes())


def key(p, stage, t):
    return f"mx{p}128r31{stage}1{t}"


def mix(terms):
    """Independent strata with matching block labels."""
    blocks = set(terms[0][1]["blocks"])
    assert all(set(v["blocks"]) == blocks for _, v in terms)
    point = sum(a*v["value"][0] for a, v in terms)
    se = hypot(*(a*v["value"][1] for a, v in terms))
    return dict(value=[point, se], blocks={
        k: hypot(*(a*v["blocks"][k] for a, v in terms)) for k in sorted(blocks, key=int)})


def arm(jobs, field):
    return mix([(1/len(jobs), v["stats"][field]) for v in jobs])


def pack(z):
    return [*z["value"], max(z["blocks"].values())]


def panel(g, c):
    return dict(G=pack(g), C=pack(c), gap=pack(mix([(1., g), (-1., c)])))


def indirect(base, gain):
    # Bridge and baseline have different thinning and block grids.
    return {k: [a[0]-b[0], hypot(a[1], b[1]), hypot(a[2], b[2])]
            for k, a in base.items() for b in [gain[k]]}


def match(a, b):
    assert len(a) == len(b) and all(isclose(x, y, abs_tol=1.e-7, rel_tol=0)
                                  for x, y in zip(a, b)), (a, b)


def audit(*, include_mala=False):
    """Register original paths once. Verify every intentional bridge alias."""
    flex_stages = A + (["A2"] if include_mala else [])
    test_pairs = [(i, t) for i in range(len(flex_stages)) for t in (0, 1)]
    direct, guide, bridge, warnings, checks = {}, {}, {}, {}, {}
    streams, ids = set(), set()

    def register(seeds, paths):
        assert len(set(seeds)) == len(seeds) and streams.isdisjoint(seeds)
        assert len(set(paths)) == len(paths) and ids.isdisjoint(paths)
        streams.update(seeds)
        ids.update(paths)

    def job(z, k, n, seeds):
        assert z["key"] == k and z["count"] == n
        assert len(z["motion"]["chainIDs"]) == z["chains"] == 12
        register(seeds, z["motion"]["chainIDs"])

    for p in "GC":
        cross = MODEL[p]
        for suffix, kind in (("flex", "joint"), ("amp", "amplitude")):
            m = read("mx"+p+suffix, DAY)
            assert m["kind"] == kind and m["parent"] == cross and m["parentSHA256"] == digest(cross)
            assert sorted(m["train"]) == sorted(key(p, s, t) for s in X[:3] for t in range(2))
        for s in X+flex_stages:
            for t in range(2):
                k = key(p, s, t)
                z, d = read("stats_"+k), read(k, DAY)
                fit = cross if s in X else "mx"+p+"flex"
                assert z["model"] == d["fit"] == fit and z["modelSHA256"] == digest(fit)
                assert (d["n"], d["rs"], d["tw"]) == (128, 31, t)
                assert bool(d.get("mala")) == (s in ("X2", "X5", "A2"))
                seeds = [d["seed"]+i for i in ((0, 5000000, 7100000) if p == "C" else (0,))]
                assert z["streams"] == seeds
                job(z, k, 8192 if s in X else 2048, seeds)
                direct[k] = z
        g = read(GUIDES[p])
        for i, t in PAIRS:
            if p == "G":
                k = f"umbrellaguide31GCrosst1{t}s{13+i}"
                z = read("stats_"+k)
                assert z["sha"] == digest(cross)
                seeds = [z["seed"]]
            else:
                k = f"cgCross{i}t1{t}"
                z = read(k)
                cfg = z["cfg"]
                assert z["status"] == "complete" and cfg["fit"] == cross
                assert (cfg["rep"], cfg["tw"], cfg["sha"]) == (i, t, digest(cross))
                seeds = [cfg[f] for f in ("seed", "shiftSeed", "auditSeed")]
            job(z, k, 8192, seeds)
            guide[p, i, t] = z
        assert sorted(g["jobs"]) == sorted(guide[p, i, t]["key"] for i, t in PAIRS)
        warnings[GUIDES[p]] = g.get("flags", {})
        for i, t in test_pairs:
            label = f"three{p}{i}t1{t}p1024"
            z = read(label)
            c = z["cfg"]
            assert z["label"] == label and z["gains"] == GAINS
            assert (c["phase"], c["rep"], c["tw"], c["per"]) == (p, i, t, 1024)
            keys = [key(p, s, t) for s in (X[i+3], flex_stages[i])]
            assert len(z["sources"]) == 2 and c["keys"] == keys
            assert c["streams"] == [s for k in keys for s in direct[k]["streams"]]
            assert c["hashes"] == {k: digest(k) for k in [cross, "mx"+p+"flex", "mx"+p+"amp", *keys]}
            register(list(range(c["seed"], c["seed"]+6)), [])
            for k, source in zip(keys, z["sources"]):
                old = direct[k]
                assert source["key"] == k and source["modelSHA256"] == old["modelSHA256"]
                assert source["chainIDs"] == old["motion"]["chainIDs"]
                assert source["selected"] == 1024 and source["seed"] == old["streams"][0]
                match(source["bankE"], old["stats"]["E"]["value"])
            bridge[p, i, t] = z
            d = z["diagnostics"]
            checks[label] = {k: d[k] for k in ("overlap", "essFraction", "meanSign", "maxRelative",
                                                "ampESS", "ampMeanSign", "ampMaxRelative")}
            checks[label]["endpointFlips"] = [q["endpointFlips"] for q in d["source"]]
            if z["flags"]:
                warnings[label] = z["flags"]
    # HMC runs predate the MALA addition and explicit bridge digest.
    assert len({z["cfg"]["code"] for (_, i, _), z in bridge.items() if i < 2}) == 1
    if include_mala:
        group = [z["cfg"] for (_, i, _), z in bridge.items() if i == 2]
        for artifact, field in (("three.py", "code"), ("bridge.py", "bridgeSHA256")):
            expected = sha256(Path(__file__).with_name(artifact).read_bytes()).hexdigest()
            assert all(c[field] == expected for c in group)
    return direct, guide, bridge, dict(uniqueStreams=len(streams), uniqueChains=len(ids),
                                      bridgeChecks=checks, warnings=warnings)


def digest_results():
    direct, guide, bridge, info = audit()
    x, a = read("gap128r31"+"".join(X)), read("gap128r31A0A1")
    assert sorted(x["jobs"]+a["jobs"]) == sorted(direct)
    for k, v in (("Cross", x), ("Flex", a)):
        info["warnings"][k] = {"flags": v["flags"], "weights": v["weights"]}
    pools = {p: read(f"threePool{p}r01t01p1024") for p in "GC"}
    guides = {p: read(GUIDES[p]) for p in "GC"}
    groups = {"all": PAIRS}
    for i in range(2):
        groups[f"rep{i}"] = [(i, t) for t in range(2)]
        groups[f"twist1{i}"] = [(r, i) for r in range(2)]
    groups.update({f"rep{i}twist1{t}": [(i, t)] for i, t in PAIRS})
    rows, post = {}, {}
    for label, pairs in groups.items():
        def direct_arm(p, field):
            return arm([direct[key(p, A[i], t)] for i, t in pairs], field)

        def bridge_arm(p, field):
            return arm([bridge[p, i, t] for i, t in pairs], field)

        row = rows[label] = {}
        for k in ("E", "bounded", "B", "boundedB"):
            row[k] = panel(*(direct_arm(p, k) for p in "GC"))
        for k in GAINS:
            row[k] = panel(*(bridge_arm(p, k) for p in "GC"))
        if len(pairs) == 1:
            continue
        tw = label.startswith("twist")
        ref = a["all"] if label == "all" else (
            a["twists"][label[-2:]] if tw else a["batches"]["A"+label[-1]])
        for k in ("E", "bounded", "B", "boundedB"):
            for p in ("G", "C", "gap"):
                match(row[k][p], pack(ref[k][p]))
        for p in "GC":
            pool = pools[p]
            group = pool["pooled"] if label == "all" else pool["byTwist" if tw else "byRep"][label[-1]]
            assert sorted(group["jobs"]) == sorted(bridge[p, i, t]["label"] for i, t in pairs)
            for k in GAINS:
                match(row[k][p], pack(group["stats"][k]))
        if label.startswith("rep"):
            continue
        twists = sorted({t for _, t in pairs})
        baselines = {}
        for design in ("X5", "X5bounded", "guided"):
            base, balance = {}, {}
            for p in "GC":
                if design == "guided":
                    jobs = [guide[p, i, t] for i, t in pairs]
                    book = guides[p]["all"] if not tw else guides[p]["twists"][label[-2:]]
                    base[p], balance[p] = arm(jobs, "E"), arm(jobs, "B")
                    match(pack(base[p]), pack(book["E"]))
                    match(pack(balance[p]), pack(book["B"]))
                else:
                    jobs = [direct[key(p, "X5", t)] for t in twists]
                    field, bal = ("E", "B") if design == "X5" else ("bounded", "boundedB")
                    base[p], balance[p] = arm(jobs, field), arm(jobs, bal)
                    if not tw:
                        match(pack(base[p]), pack(x["batches"]["X5"][field][p]))
            v = panel(base["G"], base["C"])
            baselines[design] = dict(Cross=v, balance={p: pack(balance[p]) for p in "GC"},
                                     Flex=indirect(v, row["gain"]))
        post[label] = baselines
    return dict(
        warning="Post-hoc, conditional on fitted trials. Indirect estimates share gains and "
                "reuse direct Flex chains. Never average these as independent estimates.",
        convention="microHa/e, [estimate,chainSE,maxBlockSE], gap=G-C, gain=Cross-Flex, "
                   "ampGain=Cross-Amp, overAmp=Amp-Flex. Indirect blocks use an envelope.",
        selection="Flex and Amp train on X0-X2. Bridge uses X3+A0 and X4+A1 subsets. "
                  "Separate Cross baselines X5 and guide13_14 with crystalGuide0_1.",
        directAndBridge=rows, indirect=post, audit=info)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    result = digest_results()
    path = OUT/"flex_result.json"
    text = json.dumps(result, indent=1, allow_nan=False)+"\n"
    with path.open("x") as f:
        f.write(text)
    print(result["warning"])
    print("Rows give G, C and G-C in microHa/e with chain SE and max block SE")
    def show(label, k, row):
        print(label, k, *(f"{v:+.4f} ± {s:.4f}/{b:.4f}" for v, s, b in row.values()))
    for label, row in result["directAndBridge"].items():
        for k in ("E", *GAINS):
            show(label, k, row[k])
        for k, z in result["indirect"].get(label, {}).items():
            show(label, "Flex_from_"+k, z["Flex"])
    print("Flags", result["audit"]["warnings"])
    print("Saved", path)


if __name__ == "__main__":
    main()
