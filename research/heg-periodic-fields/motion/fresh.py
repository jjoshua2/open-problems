# SPDX-License-Identifier: Apache-2.0
"""Audit locked Flex 128/31 direct summaries with the standard library only."""
import argparse
import hashlib
import json
import math
from pathlib import Path

DATA = Path("motion/data")
DAY = Path("day/data")
MODELS = dict(G="c60e6efc2fe122abed3408cec0ed17082be7c6d1c8287c344064925f8bb3f190",
              C="9cf46049e2d5055e5707039996cb73ed953d46fb69976fddfff1d755705a75ac")
ENERGY = ("E", "bounded")
BALANCE = ("B", "boundedB", "pinReg")
FS = math.fsum


def read(name, root=DATA):
    return json.loads((root/(name+".json")).read_bytes())


def digest(name):
    return hashlib.sha256((DAY/(name+".json")).read_bytes()).hexdigest()


def close(a, b):
    if isinstance(a, (list, tuple)):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            close(x, y)
    else:
        assert math.isfinite(a) and abs(a-b) < 2.e-8, (a, b)


def key(s, p, t):
    return f"mx{p}128r31{s}1{t}"


def audit(stages):
    """Register the old training/test jobs and new jobs in one namespace."""
    ids, seeds, jobs = set(), set(), {}
    for p in "GC":
        fit = f"mx{p}flex"
        m = read(fit, DAY)
        assert digest(fit) == MODELS[p] and m["kind"] == "joint"
        assert m["parent"] == f"guide31{p}Cross" and m["parentSHA256"] == digest(m["parent"])
        assert sorted(m["train"]) == [key(f"X{i}", p, t) for i in range(3) for t in range(2)]
    for s in [f"X{i}" for i in range(6)] + [f"A{i}" for i in range(int(stages[-1][1])+1)]:
        i = int(s[1])
        flex = s[0] == "A"
        count = 2048 if flex and i < 3 else 8192
        mala = i in (2, 5, 8)
        for p in "GC":
            fit = f"mx{p}flex" if flex else f"guide31{p}Cross"
            steps = (.082,.079,.083,.085,.081,.082) if p == "G" else (.094,.091,.094,.096,.092,.094)
            for t in range(2):
                k = key(s, p, t)
                z, d, meta = read("stats_"+k), read(k, DAY), read(k)
                c = meta["cfg"]
                seed = 30001100 + 100000*flex + 10000*i + 10*(p == "C") + t
                streams = [seed] if p == "G" else [seed, seed+5000000, seed+7100000]
                assert meta["status"] == "complete" and z["key"] == c["name"] == k
                assert z["model"] == c["fit"] == fit and z["modelSHA256"] == c["sha"] == digest(fit)
                assert c["seed"] == seed and z["streams"] == streams
                assert p == "G" or meta["shiftSeed"] == streams[-1]
                assert (c["n"], c["rs"], c["tw"], c["spin"]) == (128, 31, t, "gasP" if p == "G" else "polar")
                assert c["step"] == ([.112,.143] if mala else steps[i%6])
                assert (c["burn"], c["jitter"], c["leaps"]) == ((4096,0.,7) if mala else (1920,.19,6+i%2))
                for name, v in c.items():
                    if name != "sha":
                        assert d["chainCount" if name == "chains" else name] == v, (k, name)
                assert d["valid"] and bool(d.get("mala")) == mala
                if mala:
                    assert d["rev"] is None and d["thin"] == 7 and d["logRamp"]
                else:
                    assert d["rev"] < 1.e-6
                assert z["reversal"] == d["rev"] and z["accept"] == d["accept"]
                assert z["count"] == c["count"] == count and z["motion"]["minFrequency"] > .30
                paths = z["motion"]["chainIDs"]
                assert len(paths) == z["chains"] == c["chains"] == len(z["sums"]) == 12
                assert all(len(h) == 32 for h in paths)
                assert len(set(paths)) == 12 and ids.isdisjoint(paths) and seeds.isdisjoint(streams)
                ids.update(paths)
                seeds.update(streams)
                if s in stages:
                    close(z["stats"]["E"]["value"], d["E"])
                    assert all(z[a] == meta[a] > 0 for a in ("seconds","peakKiB"))
                    jobs[s,p,t] = z
    return jobs, dict(chains=len(ids), streams=len(seeds), modelSHA256=MODELS)


def jack(z, field, subset):
    """Signed ratios of chain totals. A shift uses the same deletion on both laws."""
    gas = z["key"][2] == "G"
    column = {"bounded":"E", "boundedB":"B"}.get(field, field) if gas else field
    form = {"bounded":1, "E":-1} if field == "shift" else {column:1}
    assert z["forms"][field] == form
    def estimate(skip):
        terms = []
        for name, factor in form.items():
            j = z["names"].index(name)
            num, den = map(FS, zip(*(z["sums"][i][j] for i in subset if i != skip)))
            assert den > 0 and math.isfinite(den)
            terms.append(factor*num/den)
        return FS(terms)
    leave = [estimate(i) for i in subset]
    n = len(leave)
    avg = FS(leave)/n
    return [estimate(None), math.sqrt((1-1/n)*FS((v-avg)**2 for v in leave))]


def rebuild(z, p, mala):
    fields = (*ENERGY, *BALANCE, "Bragg")
    for field in fields + (("shift",) if p == "C" else ()):
        a = z["stats"][field]
        assert ("steps" in a) == mala
        result = {"value":jack(z, field, range(12))}
        for label, divisor in (("start",1), ("steps",2)):
            if label == "steps" and not mala:
                continue
            (x,sx),(y,sy) = [jack(z, field, [i for i in range(12) if (i//divisor)%2 == j])
                             for j in range(2)]
            result[label] = [x-y, math.hypot(sx,sy)]
        for label, pair in result.items():
            close(pair, a[label])
        a.update(result)
        widths = {str(b) for b in (8,32,128,512,1024,2048) if 2*b <= z["count"]}
        assert a["blocks"].keys() == widths and all(math.isfinite(v) and v >= 0 for v in a["blocks"].values())


def combine(rows):
    """Rows contain (signed coefficient, job statistics) for independent strata."""
    def se(f):
        return math.hypot(*(c*f(a) for c,a in rows))
    def pair(label):
        return [FS(c*a[label][0] for c,a in rows), se(lambda a:a[label][1])]
    blocks = {k:se(lambda a:a["blocks"][k]) for k in rows[0][1]["blocks"]}
    out = dict(value=pair("value"), maxBlockSE=max(blocks.values()), blocks=blocks,
               lagSE=se(lambda a:a["lagSE"]), start=pair("start"), time=pair("time"))
    if all("steps" in z for _,z in rows):
        out["steps"] = pair("steps")
    return out


def pool(group, field, arm="gap"):
    mass = 2/len(group)
    return combine([(mass*(-1 if arm == "gap" and p == "C" else 1), z["stats"][field])
                    for (_,p,_),z in group.items() if arm in (p,"gap")])


def compare(group, primary):
    for field in ("E","bounded","B"):
        for arm in ("G","C","gap"):
            actual, saved = pool(group, field, arm), primary[field][arm]
            for name in ("value","lagSE","maxBlockSE","start","time"):
                close(actual[name], saved[name])
            assert actual["blocks"].keys() == saved["blocks"].keys()
            for k, v in actual["blocks"].items():
                close(v, saved["blocks"][k])


def where(jobs, stages, twists=(0,1)):
    return {k:v for k,v in jobs.items() if k[0] in stages and k[2] in twists}


def check_primary(jobs, stages):
    group = where(jobs, stages)
    name = "gap128r31"+"".join(stages)
    report = read(name)
    assert report["jobs"] == [v["key"] for v in group.values()]
    compare(group, report["all"])
    for t in range(2):
        compare(where(group, stages, [t]), report["twists"][str(10+t)])
    for s in stages:
        compare(where(group,[s]), report["batches"][s])
    if len(stages)%2 == 0:
        for i in range(2):
            half = stages[i*len(stages)//2:(i+1)*len(stages)//2]
            compare(where(group,half), report["halves"][i])
    shift = pool(group,"shift","C")
    for label in ("value","maxBlockSE","lagSE","start","time"):
        close(shift[label], report["projection"]["shift"][label])
    for k in ("B","boundedB"):
        close(pool(group,k,"C")["value"], report["all"][k]["C"]["value"])
    for k in ("draws","seconds","peakKiB"):
        close(resources(group)[k], report["resources"][k])
    return dict(card=name, flags=report["flags"], weights=report["weights"])


def resources(group):
    jobs = list(group.values())
    return dict(jobs=len(jobs), draws=sum(z["chains"]*z["count"] for z in jobs),
                chains=sum(z["chains"] for z in jobs), count=jobs[0]["count"],
                seconds=FS(z["seconds"] for z in jobs), peakKiB=max(z["peakKiB"] for z in jobs),
                postSeconds=FS(z["postSeconds"] for z in jobs),
                postPeakKiB=max(z["postPeakKiB"] for z in jobs))


def details(z, p, warnings):
    out = dict(streams=z["streams"], minMove=z["motion"]["minFrequency"],
               maxHold=max(z["motion"]["longestHolds"]), acceptance=z["accept"],
               seconds=z["seconds"], peakKiB=z["peakKiB"])
    for field in (("E","B","Bragg","pinReg") if p == "G" else
                  ("E","bounded","B","boundedB","Bragg","pinReg","shift")):
        a = z["stats"][field]
        if a["lagLimit"]:
            warnings.append([z["key"],field,"lagLimit"])
        for k in ("start","time","steps","value"):
            if k not in a or (k == "value" and field not in BALANCE):
                continue
            x, se = a[k]
            if abs(x) >= 3*se:
                warnings.append([z["key"],field,k,x,se])
        if field in ENERGY:
            w = z["weights"][field]
            j = z["names"].index(field)
            den = [chain[j][1] for chain in z["sums"]]
            close(w["mean"], FS(den)/(12*z["count"]))
            close(w["minDelete"], 1-max(den)/FS(den))
            if field == "bounded":
                assert w["maxAbs"] <= 1/.35+1.e-9
            if w["ESS"] < .25 or w["maxRelative"] > 100:
                warnings.append([z["key"],field,"weight",w["ESS"],w["maxRelative"]])
            out[field] = dict(weights=w, maxBlockSE=max(a["blocks"].values()),
                              **{k:a[k] for k in ("value","lagSE","tau","ESSperSecond",
                                 "influenceVariance","influenceQuantiles","start","time","steps") if k in a})
    return out


def build(smoke):
    stages = [f"A{i}" for i in (range(3) if smoke else range(3,9))]
    # Require the complete primary readout before opening any target statistics.
    cards = [stages[:2], stages[2:]] if smoke else [stages]
    for ss in cards:
        assert read("gap128r31"+"".join(ss))["jobs"] == [
            key(s,p,t) for s in ss for p in "GC" for t in range(2)]
    jobs, registry = audit(stages)
    warnings, diag = [], {}
    for (s,p,t), z in jobs.items():
        rebuild(z, p, s in ("A2","A5","A8"))
        diag[z["key"]] = details(z, p, warnings)
    checked = [check_primary(jobs, ss) for ss in cards]
    groups = {"all":jobs, "10":where(jobs,stages,[0]), "11":where(jobs,stages,[1]),
              "HMC":where(jobs,["A0","A1","A3","A4","A6","A7"]),
              "MALA":where(jobs,["A2","A5","A8"])}
    if not smoke:
        groups.update(first=where(jobs,stages[:3]), second=where(jobs,stages[3:]))
    results = {name:{f:pool(rows,f) for f in ENERGY} for name,rows in groups.items()}
    arms = {f:{p:pool(jobs,f,p) for p in "GC"} for f in (*ENERGY,*BALANCE)}
    shift = pool(jobs,"shift","C")
    close(results["all"]["E"]["value"][0]-results["all"]["bounded"]["value"][0],shift["value"][0])
    for f in BALANCE:
        for p,z in arms[f].items():
            if f == "boundedB" and p == "G":
                continue
            if abs(z["value"][0]) >= 3*z["value"][1]:
                warnings.append(["all",p,f,*z["value"]])
    for name in ("all","HMC","MALA"):
        for f,z in results[name].items():
            for k in ("start","time","steps"):
                if k in z and abs(z[k][0]) >= 3*z[k][1]:
                    warnings.append([name,f,k,*z[k]])
    reference = results["all"]["E"]["value"][0]
    signs = all(reference*z["value"][0] > 0 for row in results.values() for z in row.values())
    precision = {f:abs(z["value"][0]) > 3*max(z["value"][1], z["maxBlockSE"])
                 for f,z in results["all"].items()}
    decision = "smoke only" if smoke else (
        "inconclusive" if not signs or not all(precision.values()) else
        "sign and precision met, diagnostics require review")
    return dict(stages=stages, registry=registry, primary=checked, resources=resources(jobs),
                units="microHa/e", gap="fluid minus crystal", gaps=results, arms=arms,
                boundedMinusOrdinaryCrystal=shift, signAgreement=signs, precision=precision,
                decision=decision, warnings=warnings, jobs=diag)


def markdown(out):
    def fmt(a):
        return "%.4f ± %.4f / %.4f" % (*a["value"],a["maxBlockSE"])
    r = out["resources"]
    text = [f"# Flex 128/31, {', '.join(out['stages'])}", "",
            f"**{out['decision']}**. Fluid minus crystal, µHa/e, chain SE / maximum block SE.",
            "", "| Subset | Ordinary | Bounded |", "|---|---:|---:|"]
    for name,row in out["gaps"].items():
        text.append(f"| {name} | {fmt(row['E'])} | {fmt(row['bounded'])} |")
    text.extend(["", f"Paired bounded minus ordinary crystal {fmt(out['boundedMinusOrdinaryCrystal'])}.",
                 "", "| Quantity | Fluid | Crystal |", "|---|---:|---:|"])
    for field,row in out["arms"].items():
        text.append(f"| {field} | {fmt(row['G'])} | {fmt(row['C'])} |")
    text.extend(["", f"{r['draws']:,} retained draws, {r['chains']} chains in {r['jobs']} jobs. "
                 f"Summed sampling and shifts {r['seconds']:.0f} s, peak {r['peakKiB']/1024:.1f} MiB.",
                 "", "## Diagnostics", ""])
    for field in ENERGY:
        rows = [z[field] for z in out["jobs"].values() if field in z]
        text.append(f"- {field} max τ {max(x['tau'] for x in rows):.2f}, "
                    f"min weight ESS fraction {min(x['weights']['ESS'] for x in rows):.4g}, "
                    f"max relative weight {max(x['weights']['maxRelative'] for x in rows):.2f}.")
    for flag in out["warnings"]:
        text.append("- "+" ".join(f"{x:.5g}" if isinstance(x,float) else str(x) for x in flag))
    text.extend(["", "Check all warnings and [methods](../fresh.md) before interpretation. "
                 "Both proposals share coordinates. The arithmetic gate cannot establish equilibration.", ""])
    return "\n".join(text)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Validation requires Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true", help="archived A0–A2 only")
    parser.add_argument("--out", type=Path, default=DATA, help="existing output directory")
    args = parser.parse_args()
    base = args.out/("freshA0A2" if args.smoke else "freshA3A8")
    paths = [base.with_suffix(ext) for ext in (".json",".md")]
    assert not any(path.exists() for path in paths), paths
    result = build(args.smoke)
    output = [json.dumps(result, allow_nan=False, separators=(",",":"))+"\n", markdown(result)]
    for path, body in zip(paths, output):
        with path.open("x", encoding="utf-8") as handle:
            handle.write(body)
    print(output[1])
