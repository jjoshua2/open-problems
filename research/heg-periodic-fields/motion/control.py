"""Frozen Cross fluid control and nodal partition diagnostic. Never launches sampling."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from stats31 import combine, ratio_rows, summarize

ROOT = Path("motion/data")
FIT = ROOT / "controlFit.json"
MODEL_SHA = "6a3bfc9ae782429a1fd053e47da61adc4c4cbaab0edab1279dc500975cbf10b5"
K = 5.e5/(128*31**2)
C = 3.*128
REFERENCE = -30956.5
TRAIN = {"direct": (0, 1, 2), "guide": (11, 12)}
TEST = {"direct": (3, 4, 5), "guide": (13, 14)}
FIELDS = ("E", "B", "control", "Ecv", "change", "coreE", "tailE", "coreB", "tailB")
JOINT = ("directE", "guideE", "directEcv", "guideEcv", "partitionE",
         "directB", "guideB", "partitionB")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check(a, b, atol=2.e-8):
    np.testing.assert_allclose(a, b, atol=atol, rtol=2.e-12, equal_nan=False)


def save(path, obj):
    raw = json.dumps(obj, default=lambda z: z.tolist(), allow_nan=False, indent=1) + "\n"
    temp = path.with_suffix(".tmp")
    temp.write_text(raw)
    temp.replace(path)


def inputs(split):
    result = {}
    for arm, reps in split.items():
        for i in reps:
            for t in (0, 1):
                direct = arm == "direct"
                key = f"mxG128r31X{i}1{t}" if direct else f"umbrellaguide31GCrosst1{t}s{i}"
                payload = (ROOT / ("stats_" + key + ".json")).read_bytes()
                d = json.loads(payload)
                require(d["key"] == key and d["count"] == 8192 and d["chains"] == 12
                        and d["motion"]["minFrequency"] > .3, key)
                if direct:
                    require(d["modelSHA256"] == MODEL_SHA and d["streams"] == [30001100 + 10000*i+t],
                            "direct state/seed " + key)
                else:
                    require(d["sha"] == MODEL_SHA and d["seed"] == 1652200+10000*i+100*t,
                            "guide state/seed " + key)
                d["inputSHA"] = hashlib.sha256(payload).hexdigest()
                result[arm, i, t] = d
    return result


def disjoint(records):
    rows = list(records.values())
    ids = [h for r in rows for h in r["motion"]["chainIDs"]]
    seeds = [r["seed"] if "seed" in r else r["streams"][0] for r in rows]
    require(len(set(ids)) == 12*len(rows) and len(set(seeds)) == len(rows), "reused chains")


def jack(sums):
    z = sums.sum(axis=0)

    def ratio(a):
        require(np.isfinite(a).all() and (a[...,1] > 0).all(), "invalid mass")
        return a[...,0]/a[...,1]

    loo = ratio(z - sums)
    residual = (loo - loo.mean(0))*np.sqrt((len(loo)-1)/len(loo))
    return ratio(z), residual


def source_sums(d, direct):
    fields = ["E", "pinReg" if direct else "B"]
    sums = np.asarray(d["sums"])[:, [d["names"].index(k) for k in fields]]
    mu, z = jack(sums)
    check(np.stack([mu, np.linalg.norm(z, axis=0)], axis=1),
          [d["stats"][f]["value"] for f in fields])
    return sums


def calibration(records, arm):
    # Regress centered delete-chain fluctuations, separately centered in each job.
    # Inter-job mean offsets (including the physical twist dependence) never enter.
    names, pieces = [], []
    for (a, _, _), d in records.items():
        if a == arm:
            _, z = jack(source_sums(d, arm == "direct"))
            pieces.append(z)
            names.append(d["key"])
    z = np.stack(pieces)
    s = sum(q.T @ q for q in z)
    require(s[1,1] > 0 and s[0,0] > 0, "degenerate pilot")
    beta = s[0,1]/s[1,1]
    terms = z[:,:,1]**2/s[1,1]
    j, i = np.unravel_index(np.argmax(terms), terms.shape)
    deletion = {}
    for name, q in zip(names, z):
        m = s - q.T @ q
        deletion[name] = m[0,1]/m[1,1]
    return dict(beta=beta, chainCovariance=s/len(z)**2,
                correlation=s[0,1]/np.sqrt(s[0,0]*s[1,1]),
                maxControlLeverage=[names[j], int(i), terms[j,i]],
                maxJobShare=terms.sum(axis=1).max(), betaWithoutJob=deletion,
                sameSignDeletes=sum(int(x*beta > 0) for x in deletion.values()))


def fit():
    jobs = inputs(TRAIN)
    disjoint(jobs)
    return dict(modelSHA=MODEL_SHA, reference=REFERENCE, scale=10*C,
                inputSHA={d["key"]:d["inputSHA"] for d in jobs.values()},
                **{a:calibration(jobs, a) for a in TRAIN})


def measurements(record, direct, beta):
    key = record["key"]
    with np.load(Path("work/day" if direct else "work/grid", key+".npz"),
                 allow_pickle=False) as bank:
        y = bank["rows"]
        control = bank["bound"] if direct else y[:,:,3]
    require(y.shape == (12,8192,8 if direct else 7) and control.shape == (12,8192)
            and all(a.dtype == np.float64 and np.isfinite(a).all() for a in (y, control)), key)
    w, e, kinetic, b = y[:,:,:4].transpose(2, 0, 1)
    q = (kinetic-b)/K
    require(q.min() >= 0, "negative score norm")
    if direct:
        require((w == 1).all() and np.array_equal(y[:,:,4], e) and np.array_equal(y[:,:,5], b), key)
    else:
        check(q/C, y[:,:,4])
        check(w, 1/(1+q/C), 1.e-13)
        check(w*b, w*(kinetic+K*C)-K*C)
        np.testing.assert_array_equal((y[:,:,4] > 10).sum(1), record["tailCounts"])
    s = 10*C/(10*C+q)
    dE = e - REFERENCE
    values = dict(E=e, B=b, control=control, Ecv=e-beta*control, change=-beta*control,
                  coreE=s*dE, tailE=(1-s)*dE, coreB=s*b, tailB=(1-s)*b)
    summary = summarize({k:ratio_rows(v, w) for k, v in values.items()})
    require(summary["names"] == list(FIELDS), "field order")
    totals = summary["sums"]
    check(totals[:, [0,2]], source_sums(record, direct))
    for f in ("E", "B"):
        check(summary["stats"][f]["value"], record["stats"][f]["value"])
    mu, z = jack(totals)
    cov = z.T @ z
    check(mu[3], mu[0]+mu[4])
    check(mu[5]+mu[6]+REFERENCE, mu[0])
    check(mu[7]+mu[8], mu[1])
    check(np.sqrt(cov.diagonal()), [summary["stats"][k]["value"][1] for k in FIELDS])
    leverage = {}
    for j, k in enumerate(FIELDS[:5]):
        v = w*(values[k]-mu[j])/w.mean()
        a = np.unravel_index(np.argmax(abs(v)), v.shape)
        square = (v*v).sum()
        require(square > 0, "constant " + k)
        leverage[k] = dict(peak=[int(a[0]), int(a[1]), v[a]], peakFraction=v[a]**2/square,
                           highQFraction=(v[q > 10*C]**2).sum()/square,
                           maxChainShare=(z[:,j]**2).max()/cov[j,j])
    info = dict(key=key, inputSHA=record["inputSHA"], seconds=record["seconds"],
                peakKiB=record["peakKiB"], weights=summary["weights"]["E"],
                minMotion=record["motion"]["minFrequency"], leverage=leverage,
                highQCount=int((q > 10*C).sum()), maxQoverC=(q/C).max(),
                corrEC=cov[0,2]/np.sqrt(cov[0,0]*cov[2,2]),
                values={k:summary["stats"][k]["value"] for k in FIELDS},
                tau={k:v["tau"] for k,v in summary["stats"].items()},
                lagLimit=[k for k,v in summary["stats"].items() if v["lagLimit"]])
    return dict(stats=summary["stats"], cov=cov, info=info)


def pool_jobs(rows):
    m = len(rows)
    means = {f:combine([(1/m, r["stats"][f]) for r in rows]) for f in FIELDS}
    cov = sum(r["cov"] for r in rows)/m**2
    check(np.sqrt(cov.diagonal()), [means[f]["value"][1] for f in FIELDS])
    return means, cov


def condensed(row, complete):
    return row if complete else row["value"]


def comparison(rows, complete):
    d, a = pool_jobs([r for (arm, _, _), r in rows.items() if arm == "direct"])
    g, b = pool_jobs([r for (arm, _, _), r in rows.items() if arm == "guide"])
    # The two laws have independent paths. The split estimator reuses these
    # paths, so its covariance with either parent is needed for comparisons.
    delta = {k:combine([(1, d[k]), (-1, g[k])]) for k in FIELDS if k != "control"}
    split = {}
    for k in ("E", "B"):
        z = combine([(1, d["core"+k]), (1, g["tail"+k])])
        if k == "E":
            z["value"][0] += REFERENCE
        split[k] = z
        check(z["value"][0]-g[k]["value"][0], delta["core"+k]["value"][0])
        check(d[k]["value"][0]-z["value"][0], delta["tail"+k]["value"][0])
    transform = np.zeros((len(JOINT), len(FIELDS)*2))
    for i, (arm, name) in enumerate(((0,"E"), (1,"E"), (0,"Ecv"), (1,"Ecv"),
                                      (0,"coreE"), (0,"B"), (1,"B"), (0,"coreB"))):
        transform[i,arm*len(FIELDS)+FIELDS.index(name)] = 1
    transform[4,len(FIELDS)+FIELDS.index("tailE")] = 1
    transform[7,len(FIELDS)+FIELDS.index("tailB")] = 1
    zero = np.zeros_like(a)
    covariance = transform @ np.block([[a, zero], [zero, b]]) @ transform.T
    check(np.sqrt(covariance.diagonal()), [r[f]["value"][1] for r, f in
          ((d,"E"), (g,"E"), (d,"Ecv"), (g,"Ecv"), (split,"E"),
           (d,"B"), (g,"B"), (split,"B"))])
    report = dict(partition={k:condensed(r, complete) for k,r in split.items()},
                  directMinusGuide={k:condensed(r, complete) for k,r in delta.items()})
    for arm, m, cov in [("direct", d, a), ("guide", g, b)]:
        report[arm] = {k:condensed(r, complete and k in FIELDS[:5]) for k,r in m.items()}
        report[arm].update(corrEC=cov[0,2]/np.sqrt(cov[0,0]*cov[2,2]),
                covEC=cov[0,2], seRatio=np.sqrt(cov[3,3]/cov[0,0]))
    if complete:
        report.update(jointCovariance=covariance, deltaCovariance=a+b)
    return report


def score(frozen):
    old, new = inputs(TRAIN), inputs(TEST)
    disjoint({**old, **new})
    require(frozen["modelSHA"] == MODEL_SHA and frozen["reference"] == REFERENCE
            and frozen["scale"] == 10*C and frozen["inputSHA"] ==
            {v["key"]:v["inputSHA"] for v in old.values()}, "calibration has changed")
    for arm in TRAIN:
        check(frozen[arm]["beta"], calibration(old, arm)["beta"], 1.e-14)
    records = {idx:measurements(d, idx[0] == "direct", frozen[idx[0]]["beta"])
               for idx, d in {**old, **new}.items()}
    result = dict(fields=FIELDS, jointOrder=JOINT,
                  beta={a:frozen[a]["beta"] for a in TRAIN},
                  jobs=[r["info"] for r in records.values()])
    for name, subset in (("pilot", old), ("holdout", new)):
        part = {idx:records[idx] for idx in subset}
        result[name] = {"all":comparison(part, True)}
        for t in (0,1):
            result[name][str(10+t)] = comparison({k:r for k,r in part.items() if k[2] == t}, False)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["fit", "score"])
    args = parser.parse_args()
    if args.action == "fit":
        result = fit()
        save(FIT, result)
        for arm in TRAIN:
            print(arm, "beta", result[arm]["beta"], "pilot corr", result[arm]["correlation"])
    else:
        result = score(json.loads(FIT.read_text()))
        save(ROOT / "control.json", result)
        for part in ("pilot", "holdout"):
            z = result[part]["all"]
            print(part, "direct minus guide",
                  *(f"{k} {np.round(z['directMinusGuide'][k]['value'], 5)}"
                    for k in ("E", "Ecv", "B", "coreE", "tailE")))
            print(part, "partition", *(z["partition"][k]["value"] for k in ("E", "B")))


if __name__ == "__main__":
    main()
