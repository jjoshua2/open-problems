"""Post hoc COM diagnostics for signed translation gains. Standard library only."""
import argparse
from hashlib import sha256
import json
from math import exp, fsum, hypot, isclose, pi, sqrt
from pathlib import Path

DATA = Path("motion/data")
DAY = Path("day/data")
D = 2  # release/build.py for the polarized 64 and 128 triangular cells
RADII = range(30, 34)


def check(x, y):
    assert isclose(x, y, abs_tol=1.e-9, rel_tol=1.e-10), (x, y)


def gaussian(n, r, a):
    """Unwrapped ideal only. Integrate the COM wavefunction on a Cartesian axis."""
    assert a > 0 and n in (64, 128)
    beta = n*a
    dc = 1/(8*sqrt(beta))
    axes = [(j*dc, exp(-0.5*beta*(j*dc)**2)) for j in range(-96, 97)]
    norm = dc*fsum(f*f for x, f in axes)
    square = dc*fsum((beta*x*f)**2 for x, f in axes)/norm
    # Total COM mass n, divide energy by n again for a per-electron value.
    gain = 1.e6*D*a/(4*n*r*r)
    check(1.e6*D*square/(2*n*n*r*r), gain)
    area = sqrt(3)/2 * (2*pi/sqrt(3))  # primitive area, not the supercell
    overlap = (4*pi/beta)**(D/2)/area
    check(((dc*fsum(f for x, f in axes))**2/norm)**D/area, overlap)
    check(overlap, 4/beta)
    return gain, overlap


def inspect(panel, stages, streams):
    n, r = panel["n"], panel["rs"]
    prefix = f"mxC{n}r{r}"
    fit = prefix+"Refit" if stages[0] == "R0" else "guide31CCross"
    raw = (DAY/(fit+".json")).read_bytes()
    model = json.loads(raw)
    assert (model["n"], model["rs"], model["spin"]) == (n, r, "polar")
    a = model["params"][0]
    g, z = gaussian(n, r, a)
    assert panel["stages"] == stages and len(panel["jobs"]) == len(stages)*2
    norm = {}
    for i, job in enumerate(panel["jobs"]):
        key = job["key"]
        tw = i % 2
        assert key == prefix+stages[i//2]+"1"+str(tw)
        assert sha256(raw).hexdigest() == job["model"]
        d = json.loads((DAY/(key+".json")).read_bytes())
        assert d["valid"] and d["name"] == key and d["fit"] == fit
        assert (d["n"], d["rs"], d["tw"], d["spin"]) == (n, r, tw, "polar")
        assert d["p"][0] == a and d["p"][99] == n and d["p"][101] == tw
        seed = d["seed"]
        assert seed == job["seed"] and job["shiftSeed"] == seed+7100000
        for stream in (seed, seed+5000000, job["shiftSeed"]):
            assert stream not in streams
            streams.add(stream)
        # The two signed weights differ by a known normalization convention.
        norm[key] = {}
        for p, scale in (("c", 1.), ("b", z)):
            w = job["weights"]["e"+p]
            norm[key][p] = dict(normOverIdeal=w["mean"]/scale, sign=w["sign"],
                                ESS=w["ESS"], maxRelative=w["maxRelative"],
                                gain=job["stats"][p+"E"]["value"])
    return dict(n=n, rs=r, fit=fit, a=a, idealGain=g, idealNorm=z, jobs=norm)


def freeze(stats, p, s):
    """Return mean, chain SE and block SEs after a common r_source/r_target rescaling."""
    e, k, v = (stats[p+l] for l in "EKV")
    check(e["value"][0], k["value"][0]+v["value"][0])
    assert e["blocks"].keys() == k["blocks"].keys() == v["blocks"].keys()

    def error(se, sk, sv):
        cov = (se**2-sk**2-sv**2)/2
        assert abs(cov) <= sk*sv+1.e-10
        return sqrt(s**4*sk**2+s**2*sv**2+2*s**3*cov)

    mean = s*s*k["value"][0]+s*v["value"][0]
    se = error(*(q["value"][1] for q in (e, k, v)))
    blocks = {b: error(*(q["blocks"][b] for q in (e, k, v))) for b in e["blocks"]}
    return mean, se, blocks


def summary(est, offset=0., scale=1.):
    x, se, blocks = est
    return [(x-offset)*scale, se*scale, max(blocks.values())*scale]


def transfer(small, large, factor):
    """Independent N=128 minus factor times N=64. Combine like block sizes."""
    u, su, bu = small
    v, sv, bv = large
    return [v-factor*u, hypot(sv, factor*su),
            max(hypot(bv[b], factor*bu[b]) for b in bv.keys() & bu.keys())]


def diagnose(src):
    data = json.loads(src)
    streams = set()
    panels = {(z["n"], z["rs"]): z for z in data["refit"]}
    assert len(data["refit"]) == len(panels) == 8
    panels["cross"] = data["cross"]
    assert (data["cross"]["n"], data["cross"]["rs"]) == (128, 31)
    cells = {}
    rows = {}
    for key, panel in panels.items():
        stages = [f"X{i}" for i in range(6)] if key == "cross" else ["R0", "R1"]
        cell = inspect(panel, stages, streams)
        cells[cell["fit"]] = cell
        g = cell["idealGain"]
        cell["observed"] = {}
        for twist, z in [("equal", panel["all"]), *panel["twists"].items()]:
            sub = cell["observed"][twist] = {}
            for p in "cb":
                obs = freeze(z, p, 1.)
                rows[key, twist, p] = obs
                sub[p] = dict(gain=summary(obs), minusIdeal=summary(obs, g),
                              overIdeal=summary(obs, scale=1/g),
                              kineticMinusIdeal=z[p+"K"]["value"][0]-g,
                              kineticSE=z[p+"K"]["value"][1], potential=z[p+"V"]["value"])

    size, frozen = {}, {}
    for r in RADII:
        refined = .5*cells[f"mxC128r{r}Refit"]["a"]/cells[f"mxC64r{r}Refit"]["a"]
        size[r] = dict(precisionFactor=refined)
        for twist in ("equal", "10", "11"):
            pair = size[r][twist] = {}
            for p in "cb":
                u, v = (rows[(n, r), twist, p] for n in (64, 128))
                pair[p] = dict(inverseN=transfer(u, v, .5), precision=transfer(u, v, refined))
        # Distinct question. Freeze both fitted 31 states, changing only r_s.
        frozen[r] = {}
        for p in "cb":
            both = []
            for n in (64, 128):
                stats = panels[n, 31]["all"]
                q = freeze(stats, p, 31/r)
                saved = stats[p+"E"]["frozen"][str(r)]["gain"]
                check(q[0], saved[0])
                check(q[1], saved[1])
                both.append(q)
            frozen[r][p] = dict(gain64=summary(both[0]), gain128=summary(both[1]),
                                inverseN=transfer(*both, .5))
    return dict(inputSHA256=sha256(src).hexdigest(), dimension=D, units="microHa/e",
                estimators={"c":"ordinary signed", "b":"bounded signed"},
                triples=["value", "chainSE", "maxBlockSE"], cells=cells,
                refitSizeResiduals=size, frozen31Equal=frozen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DATA/"gainlaw.json")
    args = parser.parse_args()
    result = diagnose((DATA/"translationTransfer.json").read_bytes())
    with args.out.open("x") as f:
        json.dump(result, f, allow_nan=False, separators=(",", ":"))
        f.write("\n")
    print("Refit 128 minus 64/2, equal twists, [gain, chain SE, max block SE]")
    for r, z in result["refitSizeResiduals"].items():
        print(r, "ordinary", z["equal"]["c"]["inverseN"], "bounded", z["equal"]["b"]["inverseN"])
    for fit, cell in result["cells"].items():
        key = max(cell["jobs"], key=lambda k: cell["jobs"][k]["c"]["maxRelative"])
        print(fit, "a", cell["a"], "ideal", cell["idealGain"], "bounded residual",
              cell["observed"]["equal"]["b"]["minusIdeal"], "largest ordinary weight",
              key, cell["jobs"][key]["c"]["maxRelative"])
