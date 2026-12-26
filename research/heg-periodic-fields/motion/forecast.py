"""Freeze endpoint-only R0/R1 Refit forecasts, then score the same laws at 31 and 32."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np


OUT = Path("motion/data")
SIZE = (64, 128)
END = (30, 33)
MID = (31, 32)
STAGE = ("R0", "R1")
TWIST = ("10", "11")
RULES = ("linearQ", "logDensity", "frozen30", "frozen33")
FROZEN = OUT/"forecastFrozenR0R1.json"
SCORED = OUT/"forecastScoreR0R1.json"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def save(path, result):
    body = json.dumps(result, allow_nan=False, default=lambda v: v.tolist(),
                      separators=(",", ":")) + "\n"
    with tempfile.NamedTemporaryFile(dir=OUT) as tmp:
        tmp.write(body.encode())
        tmp.flush()
        os.link(tmp.name, path)


def check(x, y):
    np.testing.assert_allclose(x, y, atol=1.e-7, rtol=1.e-10)


def remember(used, entries):
    assert len(entries) == len(set(entries)) and not used.intersection(entries)
    used.update(entries)


def arm(s):
    """Point and covariance matrices in E,T coordinates for one signed job."""
    z = np.array(s["sums"], dtype=float)[:, [s["names"].index(k) for k in "ETV"]]
    m = s["chains"]
    assert z.shape == (m, 3, 2) and m >= 6 and np.isfinite(z).all()
    assert np.array_equal(z[:, :, 1], np.repeat(z[:, :1, 1], 3, axis=1))
    total = z.sum(0)
    joint = np.concatenate([total[None], total-z])
    assert joint[:, :, 1].min() > 0
    ratios = joint[:, :, 0]/joint[:, :, 1]
    check(ratios[:, 0]-ratios[:, 1], ratios[:, 2])
    leave = ratios[1:] - ratios[1:].mean(0)
    jack = ((m-1)/m) * (leave.T @ leave)
    stats = [s["stats"][k] for k in "ETV"]
    check(np.array([a["value"] for a in stats]), np.c_[ratios[0], np.sqrt(jack.diagonal())])
    covariance = {"chain": jack[:2, :2]}
    # V = E-T uses the very same denominator and nonoverlapping influence blocks.
    for b in stats[0]["blocks"]:
        ve, vt, vv = (a["blocks"][b]**2 for a in stats)
        c = (ve+vt-vv)/2
        a = np.array([[ve, c], [c, vt]])
        assert np.linalg.eigvalsh(a).min() >= -1.e-10*max(1., ve, vt)
        covariance[b] = a
    return ratios[0, :2], covariance


def cells(densities):
    """Read only the explicitly requested densities. No glob or raw bank access."""
    manifest, summaries = {}, {}
    seen, ids = set(), set()
    parts = {t: [] for t in TWIST}

    def read(stem):
        raw = (OUT/(stem+".json")).read_bytes()
        manifest[stem] = sha(raw)
        return json.loads(raw)

    for n in SIZE:
        for r in densities:
            name = f"gap{n}r{r}R0R1"
            gap = read(name)
            jobs, models = [], {}
            for t in TWIST:
                entries = []
                for i in STAGE:
                    for p in "GC":
                        k = f"mx{p}{n}r{r}{i}{t}"
                        jobs.append(k)
                        s = read("stats_"+k)
                        assert s["key"] == k and s["model"] == f"mx{p}{n}r{r}Refit"
                        assert models.setdefault(p, s["modelSHA256"]) == s["modelSHA256"]
                        assert len(s["motion"]["chainIDs"]) == s["chains"]
                        assert len(s["streams"]) == (1 if p == "G" else 3)
                        remember(seen, s["streams"])
                        remember(ids, s["motion"]["chainIDs"])
                        val, cov = arm(s)
                        entries.append(((1 if p == "G" else -1)*val, cov))
                v = sum(x for x, _ in entries)/len(STAGE)
                common = set.intersection(*(set(c) for _, c in entries))
                c = {b: sum(a[b] for _, a in entries)/len(STAGE)**2 for b in common}
                check(np.c_[v, np.sqrt(c["chain"].diagonal())],
                      [gap["twists"][t][j]["gap"]["value"] for j in "ET"])
                parts[t].append((v, c))
            assert sorted(gap["jobs"]) == sorted(jobs)
            v = sum(parts[t][-1][0] for t in TWIST)/2
            cov = sum(parts[t][-1][1]["chain"] for t in TWIST)/4
            check(np.c_[v, np.sqrt(cov.diagonal())],
                  [gap["all"][j]["gap"]["value"] for j in "ET"])
            check([v[1], v[0]-v[1]], [gap["crossing"][j] for j in "TV"])
            summaries[name] = dict(models=models, flags=len(gap["flags"]),
                                   weightFlags=len(gap["weights"]),
                                   bounded=gap["all"]["bounded"]["gap"]["value"],
                                   kineticBalance=gap["all"]["B"]["gap"]["value"])
    return parts, manifest, summaries


class Forecast:
    """Evaluate linear functionals in a common gap and kinetic-gap basis."""
    def __init__(self, parts, densities, twists):
        self.pos = {(n, r): 2*(i*len(densities)+j)
                    for i, n in enumerate(SIZE) for j, r in enumerate(densities)}
        self.v = sum(np.concatenate([v for v, _ in parts[t]]) for t in twists)/len(twists)
        self.basis = np.eye(len(self.v))
        common = set.intersection(*(set(c) for t in twists for _, c in parts[t]))
        assert "chain" in common and len(common) >= 2
        self.cov = {}
        for b in sorted(common):
            a = np.zeros_like(self.basis)
            for t in twists:
                for i, (_, c) in enumerate(parts[t]):
                    a[2*i:2*i+2, 2*i:2*i+2] += c[b]/len(twists)**2
            self.cov[b] = a

    def measure(self, row, point=None):
        se = {b: math.sqrt(max(0., row @ c @ row)) for b, c in self.cov.items()}
        val = row @ self.v if point is None else point
        return dict(value=[val, se.pop("chain")], maxBlockSE=max(se.values()))

    def D(self, n, r):
        return self.basis[self.pos[n, r]]

    def prediction(self, n, r, rule):
        if rule == "linearQ":
            return ((33-r)/3*(30/r)**2*self.D(n, 30) +
                    (r-30)/3*(33/r)**2*self.D(n, 33))
        if rule == "logDensity":
            t = math.log(r/30)/math.log(33/30)
            return (1-t)*self.D(n, 30)+t*self.D(n, 33)
        assert rule in ("frozen30", "frozen33")
        a = int(rule[-2:])
        d, t = self.D(n, a), self.basis[self.pos[n, a]+1]
        row = (a/r)**2*t + (a/r)*(d-t)
        check(row, (a*a*d + (r-a)*a*(d-t))/r**2)
        return row

    def crossing(self, n, rule):
        """A zero only inside the measured interval. Use a joint ratio derivative."""
        log_rule = rule == "logDensity"
        left, right = (self.prediction(n, r, rule)*(1 if log_rule else r*r) for r in END)
        diff = right-left
        a, b = left @ self.v, diff @ self.v
        den = self.measure(diff)
        out = dict(denominator=den, bracket=bool(a*(right @ self.v) <= 0))
        if not out["bracket"]:
            out.update(status="outside")
        elif abs(b) <= 3*max(den["value"][1], den["maxBlockSE"]):
            out.update(status="weakDenominator")
        else:
            u = -a/b
            grad = -(left+u*diff)/b
            root = 30*math.exp(u*math.log(33/30)) if log_rule else 30+3*u
            grad *= root*math.log(33/30) if log_rule else 3.
            out.update(status="inRange", rs=self.measure(grad, root))
        return out

    def report(self, score, joint):
        observed, prediction, residual = {}, {}, {}
        ranks = {}
        for r in (END+MID if score else END):
            values = {n: self.D(n, r) for n in SIZE}
            values["128minus64"] = values[128]-values[64]
            for n, row in values.items():
                observed[f"{n}r{r}"] = self.measure(row)
        for r in MID:
            for rule in RULES:
                f = {n: self.prediction(n, r, rule) for n in SIZE}
                f["128minus64"] = f[128]-f[64]
                for n, row in f.items():
                    k = f"{n}r{r}_{rule}"
                    prediction[k] = self.measure(row)
                    if score:
                        y = (self.D(n, r) if n in SIZE else self.D(128, r)-self.D(64, r))
                        row = y-row
                        residual[k] = self.measure(row)
                    ranks[k] = row
        roots = {f"{n}_{rule}": self.crossing(n, rule) for n in SIZE for rule in RULES}
        out = dict(observed=observed, prediction=prediction, crossings=roots)
        if score:
            out.update(observedMinusPred=residual)
        if joint:
            mat = np.stack(list(ranks.values()))
            out.update(joint=dict(quantity="observedMinusPred" if score else "prediction",
                                  names=list(ranks), chainCov=mat @ self.cov["chain"] @ mat.T))
        return out


def run(score=False):
    parts, manifest, summaries = cells(END+MID if score else END)
    result = dict(codeSHA256=sha(Path(__file__).read_bytes()), inputs=manifest, audit=summaries)
    for k, twists in (("all", TWIST), ("10", ("10",)), ("11", ("11",))):
        f = Forecast(parts, END+MID if score else END, twists)
        result[k] = f.report(score, k == "all")
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=["freeze", "score"])
    action = ap.parse_args().action
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    path = SCORED if action == "score" else FROZEN
    if path.exists():
        raise FileExistsError(path)
    if action == "freeze":
        result = run()
    else:
        raw = FROZEN.read_bytes()
        frozen = json.loads(raw)
        if frozen != json.loads(json.dumps(run(), default=lambda v: v.tolist())):
            raise ValueError("Forecast, source or endpoint files changed since freeze")
        result = run(True)
        for k, h in frozen["inputs"].items():
            assert result["inputs"][k] == h
        for k in ("all", *TWIST):
            for name, rec in frozen[k]["prediction"].items():
                x = result[k]["prediction"][name]
                check([*x["value"], x["maxBlockSE"]], [*rec["value"], rec["maxBlockSE"]])
        result["frozenSHA256"] = sha(raw)
    save(path, result)
    field = "prediction" if action == "freeze" else "observedMinusPred"
    for k, v in result["all"][field].items():
        print(field, k, "value,chainSE", np.round(v["value"], 4),
              "maxBlockSE", round(v["maxBlockSE"], 4))


if __name__ == "__main__":
    main()
