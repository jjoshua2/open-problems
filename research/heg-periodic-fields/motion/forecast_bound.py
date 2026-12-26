"""Post-hoc R0/R1 sensitivity. Bounded shifts in every crystal, paired with the primary."""
import argparse
import json
from pathlib import Path

import numpy as np

import forecast as fc
import stats31
import uncertainty

FROZEN = fc.OUT/"forecastBoundFrozenR0R1.json"
SCORED = fc.OUT/"forecastBoundScoreR0R1.json"


def read(path, hashes):
    raw = path.read_bytes()
    hashes[str(path)] = fc.sha(raw)
    return json.loads(raw)


def check_stats(a, b):
    for k in ("value", "start", "time"):
        fc.check(a[k], b[k])
    assert a["blocks"].keys() == b["blocks"].keys()
    for k in a["blocks"]:
        fc.check(a["blocks"][k], b["blocks"][k])


def rows(stem, s, hashes):
    path = Path("work", stem+".npz")
    with np.load(path, allow_pickle=False) as bank:
        y = bank["rows"]
    assert y.shape == (s["chains"], s["count"], 8) and y.dtype == np.float64
    assert np.isfinite(y).all()
    hashes[str(path)+"/rows"] = fc.sha(np.ascontiguousarray(y).data)
    return y


def paired_change(z):
    # Keep both signed denominators in each deletion. The fluid cancels exactly.
    cols = [z["names"].index(k) for k in ("E", "T", "oldE", "oldT")]
    sums = z["sums"][:, cols]
    total = sums.sum(0)
    delete = total-sums
    assert delete[:, :, 1].min() > 0
    a = delete[:, :, 0]/delete[:, :, 1]
    delta = a[:, :2]-a[:, 2:]
    jack = (len(delta)-1)*np.cov(delta.T, bias=True)
    stats = [z["stats"]["shift"+k] for k in "ETV"]
    v = np.array([s["value"][0] for s in stats])
    fc.check(v[0]-v[1], v[2])
    fc.check(np.sqrt(jack.diagonal()), [s["value"][1] for s in stats[:2]])
    c = {"chain": jack}
    for b in stats[0]["blocks"]:
        e, t, u = (s["blocks"][b]**2 for s in stats)
        h = (e+t-u)/2
        c[b] = np.array([[e, h], [h, t]])
        assert np.linalg.eigvalsh(c[b]).min() >= -1.e-9*max(1., e, t)
    return v[:2], c


def crystal(key, s, hashes):
    alt = read(Path("grid/data", "shift"+key+".json"), hashes)
    assert alt["key"] == key and alt["seed"] == s["streams"][-1] == s["streams"][0]+7100000
    y = rows("day/"+key, s, hashes)
    a = rows("grid/shift"+key, s, hashes)
    np.testing.assert_array_equal(y[:, :, 4:], a[:, :, 4:])
    assert np.max(abs(a[:, :, 0])) <= 1/.35 + 1.e-9
    items = {}
    for prefix, bank in (("", a), ("old", y)):
        w, e, t, b = bank[:, :, :4].transpose(2, 0, 1)
        for k, val in zip("ETVB", (e, t, e-t, b)):
            items[prefix+k] = stats31.ratio_rows(val, w)
    forms = {k: {k: 1} for k in items}
    forms.update({"shift"+k: {k: 1, "old"+k: -1} for k in "ETV"})
    z = stats31.summarize(items, forms)
    for k in "ETVB":
        check_stats(z["stats"]["old"+k], s["stats"][k])
    for k, j in (("E", "bounded"), ("B", "boundedB"), ("shiftE", "shift")):
        check_stats(z["stats"][k], s["stats"][j])
    for k, j in (("E", "new"), ("T", "newT"), ("B", "newBalance"), ("shiftT", "shiftT")):
        fc.check(z["stats"][k]["value"], alt[j]["value"])
    for k, j in (("E", "bounded"), ("B", "boundedB"), ("oldE", "E"), ("oldT", "T")):
        fc.check(z["sums"][:, z["names"].index(k)],
                 np.array(s["sums"])[:, s["names"].index(j)])
    report = dict(weights=z["weights"]["E"], primaryWeights=z["weights"]["oldE"],
                  values={k: z["stats"][k]["value"] for k in ("E","T","V","B","shiftE","shiftT")},
                  maxBlockSE={k: max(z["stats"][k]["blocks"].values()) for k in "ETVB"})
    return fc.arm(z), paired_change(z), report


def pool(entries):
    # Signs affect the estimates. All terms below are independent jobs.
    values = sum(sign*v for sign, (v, _) in entries)/len(fc.STAGE)
    common = set.intersection(*(set(c) for _, (_, c) in entries))
    cov = {b: sum(c[b] for _, (_, c) in entries)/len(fc.STAGE)**2 for b in common}
    return values, cov


def check_gap(x, stat, sign=1):
    v, c = x
    fc.check([sign*v[0], np.sqrt(c["chain"][0, 0])], stat["value"])
    for k, b in stat["blocks"].items():
        fc.check(np.sqrt(c[k][0, 0]), b)


def run(score=False):
    densities = fc.END+fc.MID if score else fc.END
    # This also checks every job identity, model, stream and coordinate-path digest
    # across the full requested rectangle, including the bounded-shift seeds.
    primary, conventional, audit = fc.cells(densities)
    hashes = {}
    bounded = {t: [] for t in fc.TWIST}
    change = {t: [] for t in fc.TWIST}
    details = {}
    for n in fc.SIZE:
        for r in densities:
            tag = f"gap{n}r{r}R0R1"
            gap = read(fc.OUT/(tag+".json"), hashes)
            assert hashes[str(fc.OUT/(tag+".json"))] == conventional[tag]
            for t in fc.TWIST:
                levels, shifts = [], []
                for i in fc.STAGE:
                    for p in "GC":
                        key = f"mx{p}{n}r{r}{i}{t}"
                        stem = "stats_"+key
                        path = fc.OUT/(stem+".json")
                        s = read(path, hashes)
                        assert hashes[str(path)] == conventional[stem]
                        if p == "G":
                            levels.append((1, fc.arm(s)))
                        else:
                            value, shift, details[key] = crystal(key, s, hashes)
                            levels.append((-1, value))
                            shifts.append((-1, shift))
                bounded[t].append(pool(levels))
                change[t].append(pool(shifts))
                check_gap(bounded[t][-1], gap["twists"][t]["bounded"]["gap"])
                idx = len(change[t])-1
                fc.check(bounded[t][idx][0]-primary[t][idx][0], change[t][idx][0])
            # Two twists and two batches have the same averaging denominator.
            assert len(fc.TWIST) == len(fc.STAGE)
            level = pool([(1, bounded[t][-1]) for t in fc.TWIST])
            diff = pool([(1, change[t][-1]) for t in fc.TWIST])
            check_gap(level, gap["all"]["bounded"]["gap"])
            check_gap(diff, gap["projection"]["shift"], -1)
            audit[tag].update(primary=gap["all"]["E"]["gap"]["value"],
                              gapShift=[diff[0][0], np.sqrt(diff[1]["chain"][0, 0])],
                              boundedGapET=level[0], boundedGapETcov=level[1]["chain"],
                              boundedBalance=gap["all"]["boundedB"]["gap"]["value"])
    result = dict(design="post-hoc all-cell bounded shift sensitivity",
                  sourceSHA256={p.name: fc.sha(p.read_bytes()) for p in
                                map(Path, (__file__, fc.__file__, stats31.__file__, uncertainty.__file__))},
                  inputs=hashes, audit=audit, crystal=details, primary={}, boundedMinusPrimary={})
    for key, tw in (("all", fc.TWIST), ("10", ("10",)), ("11", ("11",))):
        joint = key == "all"
        result[key] = fc.Forecast(bounded, densities, tw).report(score, joint)
        result["primary"][key] = fc.Forecast(primary, densities, tw).report(score, joint)
        paired = fc.Forecast(change, densities, tw).report(score, joint)
        paired.pop("crossings")  # The zero of a difference between estimators is uninformative.
        for field in ("observed", "prediction", "observedMinusPred"):
            for k, row in paired.get(field, {}).items():
                fc.check(row["value"][0], result[key][field][k]["value"][0] -
                         result["primary"][key][field][k]["value"][0])
        result["boundedMinusPrimary"][key] = paired
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("freeze", "score"))
    score = ap.parse_args().action == "score"
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    path = SCORED if score else FROZEN
    if path.exists():
        raise FileExistsError(path)
    result = run()
    if score:
        raw = FROZEN.read_bytes()
        frozen = json.loads(raw)
        if frozen != json.loads(json.dumps(result, default=lambda a: a.tolist())):
            raise ValueError("Bounded freeze no longer reproducible. Check source and endpoint inputs.")
        result = run(True)
        for k, h in frozen["inputs"].items():
            assert result["inputs"][k] == h
        for section in (None, "primary", "boundedMinusPrimary"):
            a, b = (frozen, result) if section is None else (frozen[section], result[section])
            for t in ("all", *fc.TWIST):
                for k, v in a[t]["prediction"].items():
                    x = b[t]["prediction"][k]
                    fc.check([*v["value"], v["maxBlockSE"]], [*x["value"], x["maxBlockSE"]])
        result["frozenSHA256"] = fc.sha(raw)
    fc.save(path, result)
    field = "observedMinusPred" if score else "prediction"
    for k, v in result["all"][field].items():
        print(field, k, "primary", np.round(result["primary"]["all"][field][k]["value"], 4),
              "bounded", np.round(v["value"], 4),
              "paired change", np.round(result["boundedMinusPrimary"]["all"][field][k]["value"], 4))


if __name__ == "__main__":
    main()
