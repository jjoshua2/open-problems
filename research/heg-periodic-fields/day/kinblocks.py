"""Block and lag sensitivity for the selected kinetic tests, stratified by job."""

from plane import data, out, np
from matchflux import groups, evaluate


def summarize(runs, field):
    bins = [data("blocking_" + k)[field] if field == "pair"
            else data("flux_" + k)["bounded"] for k in runs]
    f = np.array([data(k)["count"] * data(k)["chainCount"] for k in runs])
    f = f / f.sum()
    u = f @ [b["mean"] for b in bins]

    def combine(a):
        return np.linalg.norm(f * a)

    return dict(
        mean=u,
        chainSE=combine([b["chainSE"] for b in bins]),
        lagSE=combine([b["lagSE"] for b in bins]),
        blocks={n: combine([dict(b["blockSE"])[n] for b in bins])
                for n in [32, 64, 128, 256, 512]},
    )


if __name__ == "__main__":
    # Use the same local evaluator on the fresh banks. Do not pool them
    # into the first two-sided comparison.
    cases = {"old": "flux11", "fresh": "fluxIndependent", "all": "fluxAll"}
    fresh = data(cases["fresh"])["keys"]
    groups["a11"].extend(fresh)
    for k in fresh:
        evaluate(k)
    table = {}
    for label, tag in cases.items():
        runs = data(tag)["keys"]
        rec = {k: summarize(runs, k) for k in ("pair", "bound")}
        for i, k in [(0, "pair"), (-1, "bound")]:
            np.testing.assert_allclose(
                [rec[k]["mean"], rec[k]["chainSE"]], data(tag)["meanSEz"][i][:2],
                atol=1e-7
            )
        table[label] = rec
        print(label, rec, flush=True)
    out("kinBlocks", table)
