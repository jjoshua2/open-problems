# SPDX-License-Identifier: Apache-2.0
"""Post-hoc R0/R1 residual summaries of the primary and bounded forecasts."""
import json
import math

import numpy as np

import forecast as fc


CELLS = ("64r31", "64r32", "128r31", "128r32")
NAMES = [f"{cell}_{rule}" for rule in fc.RULES for cell in CELLS]
BAD = "mxC64r30R111"
RTOL = 1.e-10


def inputs(tag):
    paths = [fc.OUT/f"forecast{tag}{k}R0R1.json" for k in ("Frozen", "Score")]
    raw = [p.read_bytes() for p in paths]
    frozen, score = map(json.loads, raw)
    if score["frozenSHA256"] != fc.sha(raw[0]) or any(
            score["inputs"][k] != v for k, v in frozen["inputs"].items()):
        raise ValueError(f"{tag} score refers to a different freeze or endpoints")
    return frozen, score, {p.name: fc.sha(r) for p, r in zip(paths, raw)}


def joint(panel, field):
    j = panel["joint"]
    if j["quantity"] != field or len(set(j["names"])) != len(j["names"]):
        raise ValueError("Unexpected joint forecast labels")
    idx = [j["names"].index(k) for k in NAMES]
    cov = np.asarray(j["chainCov"], dtype=float)[np.ix_(idx, idx)]
    est, err = np.array([panel[field][k]["value"] for k in NAMES]).T
    np.testing.assert_allclose(cov, cov.T, atol=1.e-11)
    np.testing.assert_allclose(cov.diagonal(), err**2, atol=1.e-11)
    return est, (cov+cov.T)/2


def statistic(r, cov):
    eig, axes = np.linalg.eigh(cov)
    keep = eig > RTOL*eig[-1]
    if eig[0] < -RTOL*eig[-1] or not keep.any():
        raise ValueError("Invalid residual covariance")
    z = axes.T @ r
    if np.linalg.norm(z[~keep]) > 1.e-8*max(1., np.linalg.norm(r)):
        raise ValueError("Residual outside retained covariance subspace")
    return dict(chi2=float(np.sum(z[keep]**2/eig[keep])), rank=int(keep.sum()))


def roots(frozen, rule):
    a, b = [frozen["crossings"][f"{n}_{rule}"] for n in fc.SIZE]
    out = {str(n): x.get("rs", {}).get("value", x["status"])
           for n, x in zip(fc.SIZE, (a, b))}
    out["128minus64"] = None
    if a["status"] == b["status"] == "inRange":
        x, s = a["rs"]["value"]
        y, t = b["rs"]["value"]
        out["128minus64"] = [y-x, math.hypot(s, t)]
    return out


def panel(frozen, score, primary):
    f, s = frozen["all"], score["all"]
    p, cp = joint(f, "prediction")
    r, cr = joint(s, "observedMinusPred")
    y, se = np.array([s["observed"][k]["value"] for k in CELLS]).T
    # The same interior observation enters each law, independently of the endpoints.
    np.testing.assert_allclose(p+r, np.tile(y, len(fc.RULES)), atol=1.e-9)
    np.testing.assert_allclose(cr-cp, np.tile(np.diag(se**2), (len(fc.RULES),)*2),
                               atol=1.e-10)
    rows = {}
    for j, rule in enumerate(fc.RULES):
        sl = slice(j*len(CELLS), (j+1)*len(CELLS))
        affected = primary and rule != "frozen33"
        rows[rule] = dict(
            residual=[s["observedMinusPred"][k]["value"] for k in NAMES[sl]],
            maxBlockSE=[s["observedMinusPred"][k]["maxBlockSE"] for k in NAMES[sl]],
            usesFailedEndpoint=affected, crossingRs=roots(f, rule),
            **statistic(r[sl], cr[sl, sl]))
    return dict(laws=rows, chainCov=cr)


def main():
    f, s, hashes = inputs("")
    fb, sb, hb = inputs("Bound")
    for key, val in s["inputs"].items():
        if sb["inputs"][str(fc.OUT/(key+".json"))] != val:
            raise ValueError(f"Different primary and bounded inputs at {key}")
    job = sb["crystal"][BAD]
    warn = (f"FAILED primary overlap at {BAD}, ESS fraction "
            f"{job['primaryWeights']['ESS']:.5g}, max relative weight "
            f"{job['primaryWeights']['maxRelative']:.1f}. "
            "Bounded is post-hoc on shared draws. No law selection.")
    result = dict(warning=warn, inputs={**hashes, **hb}, cells=CELLS, names=NAMES,
                  convention="observed minus predicted fluid-crystal gap in microHa/e",
                  uncertainty="[estimate, chain SE] conditional on the trained states",
                  rankTolerance=RTOL, primary=panel(f, s, True),
                  boundedSensitivity=panel(fb, sb, False))
    print(warn)
    print("Residuals in microHa/e with chain SE", *CELLS)
    for key in ("primary", "boundedSensitivity"):
        print(key)
        for law, v in result[key]["laws"].items():
            delta = v["crossingRs"]["128minus64"]
            shift = "unavailable" if delta is None else "%.4f ± %.4f" % tuple(delta)
            print(law, " ".join(f"{x:+.3f}±{e:.3f}" for x, e in v["residual"]),
                  f"chi2={v['chi2']:.3f} rank={v['rank']} root128-root64={shift}",
                  "FAILED endpoint" if v["usesFailedEndpoint"] else "")
    fc.save(fc.OUT/"residualsR0R1.json", result)


if __name__ == "__main__":
    main()
