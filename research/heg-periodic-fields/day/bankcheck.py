"""Compare saved pinned energies to re-evaluation using every current fitted coefficient."""

from pathlib import Path
from plane import data, np, out
from joint2 import trial


def check(k):
    d = data(k)
    s = trial(d, d["fit"])
    s.original = d.get("original", False)
    np.testing.assert_array_equal(d["p"], s.p)
    if "occupied" in d:
        np.testing.assert_array_equal(d["occupied"], s.site)
    with np.load("work/day/" + k + ".npz") as a:
        x = a["x"]
        y = a["rows"]
    assert x.shape[:2] == (d["chainCount"], d["count"])
    t = np.arange(len(x)), np.linspace(0, x.shape[1]-1, len(x), dtype=int)
    z = s.ev(x[t], 2)
    kin = s.kinetic(z)
    energy = kin + z[:, 4]
    balance = kin - s.K * (z[:, 5:] ** 2).sum(1)
    err = np.array([abs(energy - y[t][:, 4]).max(), abs(balance - y[t][:, 5]).max()])
    assert err.max() < 1.0e-5, (k, err)
    return err


if __name__ == "__main__":
    results = {}
    for f in sorted(Path("work/day").glob("*.npz")):
        p = Path("day/data") / (f.stem + ".json")
        if p.exists() and "changes" in data(f.stem):
            results[f.stem] = check(f.stem)
    maxima = np.max(list(results.values()), axis=0)
    out("bankCheck", dict(columns=["pinnedEnergy", "pinnedBalance"], runs=results, maxima=maxima))
    print(len(results), maxima, flush=True)
