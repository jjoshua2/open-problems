"""Reduce the complete R0/R1 readout and signed transfer panel from JSON only."""
import argparse
from hashlib import sha256
import json
from math import fsum, hypot, isclose
import os
from pathlib import Path
import tempfile

ROOT = Path("motion/data")
CELLS = [(n, r) for n in (64, 128) for r in range(30, 34)]
SOURCE = (128, 31)
BATCHES = ("R0", "R1")
TWISTS = ("10", "11")
ARMS = ("G", "C", "gap")
GAINS = ("RefitGain", "TransferGain", "RefitAdvantage")
LEVELS = ("Refit", "D", "Transfer")
FIELDS = LEVELS + GAINS


def close(x, y):
    assert isclose(x, y, abs_tol=1.e-7, rel_tol=1.e-11), (x, y)


def check(a, b):
    assert a["blocks"].keys() == b["blocks"].keys()
    for k in ("value", "start", "time"):
        for x, y in zip(a[k], b[k], strict=True):
            close(x, y)
    for k in a["blocks"]:
        close(a["blocks"][k], b["blocks"][k])


def compact(x, sign=1):
    v, se = x["value"]
    return [sign*v, se, max(x["blocks"].values())]


def combine(rows):
    """Equal mean of independent estimates, propagating each fixed block length."""
    common = set.intersection(*(set(x["blocks"]) for x in rows))
    m = len(rows)
    assert common and m
    return dict(value=[fsum(x["value"][0] for x in rows)/m,
                       hypot(*(x["value"][1] for x in rows))/m],
                blocks={b: hypot(*(x["blocks"][b] for x in rows))/m for b in common})


def weights(entries):
    # entries are job key, estimator name, stats31 weights
    w = [a for _, _, a in entries]
    return dict(minESS=min(a["ESS"] for a in w), minSign=min(a["sign"] for a in w),
                minDelete=min(a["minDelete"] for a in w),
                maxRelative=max(a["maxRelative"] for a in w),
                flags=[[key, name, a["ESS"], a["maxRelative"]] for key, name, a in entries
                       if a["ESS"] < .25 or a["maxRelative"] > 100])


def tab(d, t):
    return d["all"] if t == "all" else d["twists"][t]


def estimates(g, tr, t):
    a, b = tab(g, t), tab(tr, t)
    for arm in ARMS:
        for k, j in (("E", "Refit"), ("bounded", "boundedRefit")):
            check(a[k][arm], b[j][arm])
        for prefix in ("", "bounded"):
            z = {k: b[prefix+k][arm]["value"][0] for k in FIELDS}
            close(z["RefitGain"], z["D"]-z["Refit"])
            close(z["TransferGain"], z["D"]-z["Transfer"])
            close(z["RefitAdvantage"], z["Transfer"]-z["Refit"])
    out = {k: {arm: compact(b[k][arm]) for arm in ARMS}
           for k in (*FIELDS, *("bounded"+k for k in FIELDS))}
    out.update({k: {arm: compact(a[k][arm]) for arm in "GC"}
                for k in ("T", "V", "B", "boundedB", "Bragg")})
    # No shift for G. Negate the crystal's paired shift to get the gap shift.
    shifts = {}
    for k in FIELDS:
        paired = [job["stats"]["shift"+k] for job in tr["estimates"].values()
                  if job["key"][2] == "C" and (t == "all" or job["key"][-2:] == t)]
        assert len(paired) == (4 if t == "all" else 2)
        shifts[k] = compact(combine(paired), -1)
        close(shifts[k][0], out["bounded"+k]["gap"][0]-out[k]["gap"][0])
    if t == "all":
        for x, y in zip(shifts["Refit"], compact(g["projection"]["shift"], -1), strict=True):
            close(x, y)
    out.update(gapBoundedMinusPrimary=shifts)
    return out


def track(used, entries):
    assert entries and len(entries) == len(set(entries)) and not used.intersection(entries)
    used.update(entries)


class Audit:
    def __init__(self):
        self.hashes = {}
        self.ids = {"TUV": set(), "R": set()}
        self.seeds = {"TUV": set(), "R": set()}

    def read(self, key):
        raw = (ROOT/(key+".json")).read_bytes()
        assert key not in self.hashes
        self.hashes[key] = sha256(raw).hexdigest()
        return json.loads(raw)

    def training(self):
        fits = {}
        for n, r in CELLS:
            for p in "GC":
                base = f"mx{p}{n}r{r}"
                f = self.read(base+"Refit")
                assert f["name"] == base+"Refit" and f["parent"] == f"grid{p}{n}r{r}D"
                assert len(f["inputs"]) == 6 and {v["key"] for v in f["inputs"]} == {
                    f"grid{p}{n}r{r}{stage}{t}" for stage in "TUV" for t in TWISTS}
                for a in f["inputs"]:
                    track(self.ids["TUV"], a["chainDigests"])
                    track(self.seeds["TUV"], a["seeds"])
                fits[n, r, p] = f
        return fits

    def cell(self, n, r, fits):
        k = f"{n}r{r}R0R1"
        g, tr = self.read("gap"+k), self.read("transfer"+k)
        cal = (n, r) == SOURCE
        assert (tr["n"], tr["rs"], tr["calibration"]) == (n, r, cal)
        assert tr["stages"] == list(BATCHES)
        jobs = {f"mx{p}{n}r{r}{i}{t}" for p in "GC" for i in BATCHES for t in TWISTS}
        assert len(g["jobs"]) == 8 and jobs == set(g["jobs"]) == set(tr["estimates"])
        for p in "GC":
            f = fits[n, r, p]
            src = fits[SOURCE + (p,)]
            x = self.read(f"mx{p}{n}r{r}Transfer")
            assert x["source"] == src["name"] and x["targetD"] == f["parent"]
            assert x["inputs"] == {src["name"]: src["modelSHA256"],
                                   src["parent"]: src["parentSHA256"],
                                   f["parent"]: f["parentSHA256"]}
            assert tr["models"][p] == {
                "D": dict(fit=f["parent"], sha256=f["parentSHA256"]),
                "Refit": dict(fit=f["name"], sha256=f["modelSHA256"]),
                "Transfer": dict(fit=x["name"], sha256=x["modelSHA256"])}
        direct, primary, bounded, full = {}, [], [], []
        for key in sorted(jobs):
            p = key[2]
            a = direct[key] = self.read("stats_"+key)
            b = tr["estimates"][key]
            assert a["key"] == b["key"] == key
            assert a["model"] == fits[n, r, p]["name"]
            assert a["modelSHA256"] == fits[n, r, p]["modelSHA256"]
            assert a["streams"] == b["streams"] and a["motion"] == b["motion"]
            assert len(a["streams"]) == (1 if p == "G" else 3)
            assert len(a["motion"]["chainIDs"]) == a["chains"] == b["chains"] == 12
            assert a["count"] == b["count"] == 8192
            track(self.ids["R"], a["motion"]["chainIDs"])
            track(self.seeds["R"], a["streams"])
            check(a["stats"]["E"], b["stats"]["Refit"])
            check(a["stats"]["bounded"], b["stats"]["boundedRefit"])
            primary.append((key, "E", a["weights"]["E"]))
            if p == "C":
                bounded.append((key, "bounded", a["weights"]["bounded"]))
            full.extend((key, name, z) for name, z in b["weights"].items())
        signed = weights(full)
        for key, metric in (("minESS", "minSigned"), ("minDelete", "minDelete"),
                            ("maxRelative", "maxRelative")):
            close(signed[key], tr[metric])
        assert g["resources"]["draws"] == 8*12*8192
        close(g["resources"]["seconds"], fsum(a["seconds"] for a in direct.values()))
        cost = dict(draws=g["resources"]["draws"], directSeconds=g["resources"]["seconds"],
                    readoutSeconds=fsum(a["postSeconds"] for a in direct.values()),
                    refitSeconds=fsum(fits[n, r, p]["seconds"] for p in "GC"),
                    transferSeconds=tr["seconds"],
                    peakKiB=max(g["resources"]["peakKiB"], tr["peakKiB"],
                                *(a["postPeakKiB"] for a in direct.values()),
                                *(fits[n, r, p]["peakKiB"] for p in "GC")))
        diag = {}
        for p in "GC":
            jobs_p = [a for key, a in direct.items() if key[2] == p]
            e = [a["stats"]["E"] for a in jobs_p]
            diag[p] = dict(minMotion=min(a["motion"]["minFrequency"] for a in jobs_p),
                           maxTau=max(x["tau"] for x in e),
                           minESSperSecond=min(x["ESSperSecond"] for x in e),
                           maxVariance=max(x["influenceVariance"] for x in e),
                           maxInfluence=max(x["influenceQuantiles"][-1] for x in e),
                           pinReg=compact(combine([a["stats"]["pinReg"] for a in jobs_p])))
        row = {t: estimates(g, tr, t) for t in ("all", *TWISTS)}
        if cal:
            for p in ARMS:
                for v in row["all"]["RefitAdvantage"][p]:
                    close(v, 0.)
        batches = {}
        for i in BATCHES:
            a, b = g["batches"][i], tr["batches"][i]
            check(a["E"]["gap"], b["Refit"]["gap"])
            batches[i] = {k: {arm: compact(b[k][arm]) for arm in ARMS}
                          for k in ("Refit", "boundedRefit", *GAINS)}
        row.update(n=n, rs=r, calibration=cal, batches=batches, cost=cost, diagnostics=diag,
                   flags=g["flags"], directWeightFlags=g["weights"],
                   primaryWeights=weights(primary), boundedWeights=weights(bounded),
                   allSignedWeights=signed, minOverlap=tr["minOverlap"],
                   start=g["all"]["E"]["gap"]["start"], time=g["all"]["E"]["gap"]["time"])
        return row, tr["all"]

    def summary(self):
        assert self.ids["TUV"].isdisjoint(self.ids["R"])
        assert self.seeds["TUV"].isdisjoint(self.seeds["R"])
        manifest = json.dumps(self.hashes, sort_keys=True, separators=(",", ":")).encode()
        return dict(files=len(self.hashes), manifestSHA256=sha256(manifest).hexdigest(),
                    disjoint=True, trainingChains=len(self.ids["TUV"]), testChains=len(self.ids["R"]),
                    trainingStreams=len(self.seeds["TUV"]), testStreams=len(self.seeds["R"]))


def describe(samples, size):
    """Equal target-cell means conditional on the common prefit source and all D states."""
    group = [v for key, v in samples.items() if key != SOURCE and (not size or key[0] == size)]
    assert len(group) == {64: 4, 128: 3, None: 7}[size]
    summary = {"count": len(group)}
    for k in (*GAINS, *("bounded"+j for j in GAINS)):
        summary[k] = {}
        for arm in ARMS:
            rows = [z[k][arm] for z in group]
            vals = [x["value"][0] for x in rows]
            summary[k][arm] = dict(mean=compact(combine(rows)), positive=sum(y > 0 for y in vals),
                                   range=[min(vals), max(vals)])
    return summary


def reduce_panel():
    audit = Audit()
    fits = audit.training()
    rows, samples = [], {}
    for n, r in CELLS:
        row, samples[n, r] = audit.cell(n, r, fits)
        rows.append(row)
    cost = {k: (max if k == "peakKiB" else sum)(a["cost"][k] for a in rows)
            for k in rows[0]["cost"]}
    return dict(units="microHa/e", gap="G-C", triple=["estimate", "chainSE", "maxBlockSE"],
                audit=audit.summary(), cost=cost, cells=rows,
                targets={str(n or "all"): describe(samples, n) for n in (64, 128, None)})


def fmt(v, digits=3, block=False):
    s = f"{v[0]:.{digits}f} ± {v[1]:.{digits}f}"
    return s + (f" / {v[2]:.{digits}f}" if block else "")


def markdown(d):
    lines = ["# Matched R0/R1 panel", "",
             "Polarized trials in µHa/e. Negative G − C favors fluid. "
             "Errors are chain SE. A slash gives the largest fixed-block SE.", ""]

    def table(title, header):
        lines.extend(["## "+title, "", "| "+header+" |",
                      "|"+"---|"*(header.count("|")+1)])

    def put(*items):
        lines.append("| "+" | ".join(map(str, items))+" |")

    def label(row):
        return f'{row["n"]}/{row["rs"]}'+(" *" if row["calibration"] else "")

    table("Direct Refit", "N/rₛ | G | C | G − C | Twist 10 | Twist 11 | Bounded gap | Paired shift")
    for z in d["cells"]:
        a = z["all"]
        e = a["Refit"]
        put(label(z), fmt(e["G"]), fmt(e["C"]), fmt(e["gap"], block=True),
            *(fmt(z[t]["Refit"]["gap"]) for t in TWISTS),
            fmt(a["boundedRefit"]["gap"], block=True), fmt(a["gapBoundedMinusPrimary"]["Refit"]))
    lines.extend(["", "Equal batch and twist weights. Shift is bounded minus conventional gap. "
                  "Both projections reuse draws. The asterisk marks the transfer source.", ""])
    table("Paired smooth changes",
          "N/rₛ | Arm | D − Refit | D − Transfer | Transfer − Refit | Bounded Transfer − Refit")
    for z in d["cells"]:
        for p in "GC":
            put(label(z), p, *(fmt(z["all"][k][p], 4, True) for k in GAINS),
                fmt(z["all"]["boundedRefitAdvantage"][p], 4))
    lines.extend(["", "D and Transfer use signed reweighting of Refit draws. "
                  "Positive Transfer − Refit favors the local update.", ""])
    table("Seven transfer targets",
          "N | Arm | Cells | Mean D − Refit | Mean D − Transfer | Mean Transfer − Refit | Positive counts in order")
    for n, a in d["targets"].items():
        for p in "GC":
            put(n, p, a["count"], *(fmt(a[k][p]["mean"], 4, True) for k in GAINS),
                ", ".join(str(a[k][p]["positive"]) for k in GAINS))
    lines.extend(["", "Equal cell means conditional on the 128/31 increment and fitted D trials. "
                  "Each target D already used local training. No bulk extrapolation.", ""])
    table("Direct diagnostics", "N/rₛ | R0 gap | R1 gap | G balance | C balance | Bounded C balance | Readout flags")
    for z in d["cells"]:
        put(label(z), *(fmt(z["batches"][i]["Refit"]["gap"]) for i in BATCHES),
            *(fmt(z["all"]["B"][p], 2) for p in "GC"),
            fmt(z["all"]["boundedB"]["C"], 2), len(z["flags"]))
    lines.extend(["", "Kinetic balance can have heavy tails. Flags count original readout alarms, "
                  "including splits and lag limits. No observations were dropped.", ""])
    table("Weights and cost",
          "N/rₛ | Direct ESS | Bounded ESS | Amplitude ESS | All signed ESS | Max relative | Weight flags | Sampling s | Peak MiB")
    for z in d["cells"]:
        c, w = z["cost"], z["allSignedWeights"]
        put(label(z), *(f"{z[k]['minESS']:.3f}" for k in ("primaryWeights", "boundedWeights")),
            f"{z['minOverlap']:.3f}", f"{w['minESS']:.3f}", f"{w['maxRelative']:.1f}",
            len(w["flags"]), f"{c['directSeconds']:.0f}", f"{c['peakKiB']/1024:.0f}")
    a, c = d["audit"], d["cost"]
    lines.extend(["", "ESS fractions are minima before autocorrelation. Weight alarms cover all signed "
                  "ratios with fraction below 0.25 or max relative weight above 100.", "",
                  f"Disjoint {a['testChains']} R chains and {a['trainingChains']} T/U/V chains, "
                  f"{a['testStreams']} and {a['trainingStreams']} streams respectively. "
                  "Direct and paired analyses share R chains.", "",
                  f"{c['draws']:,} retained draws. Summed seconds for direct sampling with shifts "
                  f"{c['directSeconds']:.0f}, readout {c['readoutSeconds']:.0f}, "
                  f"Refit training {c['refitSeconds']:.0f}, transfer scoring {c['transferSeconds']:.0f}. "
                  f"Peak per process {c['peakKiB']/1024:.0f} MiB.", ""])
    return "\n".join(lines)


def publish(path, body):
    with tempfile.NamedTemporaryFile(dir=path.parent) as f:
        f.write(body.encode())
        f.flush()
        os.link(f.name, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT/"panelR0R1", help="Output prefix")
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    targets = [Path(str(args.out)+s) for s in (".json", ".md")]
    for f in targets:
        if f.exists():
            raise FileExistsError(f)
    result = reduce_panel()
    bodies = [json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n", markdown(result)]
    for path, body in zip(targets, bodies):
        publish(path, body)
        print(path)


if __name__ == "__main__":
    main()
