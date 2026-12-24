"""Separate fresh test of the 64 fluid with large regularized kinetic residual."""

from diagnose import batches
from plane import data, np, out
from movement import check
from combine import diff, equal


def main():
    keys = ["g64S30t10", "lateG64b0", "lateG64b1"]
    obs = {}
    for k in keys:
        d = data(k)
        assert d["valid"] and d["fit"] == "g64S30" and d["p"] == data(keys[0])["p"]
        with np.load("work/day/" + k + ".npz") as f:
            a = f["rows"]
            obs[k] = dict(
                motion=check(k),
                E=batches(a[:, :, 1]),
                balance=batches(a[:, :, 3]),
                bound=batches(f["bound"]),
            )
        assert obs[k]["motion"]["validNow"]
    fresh, comparison = {}, {}
    for stat in ["E", "balance", "bound"]:
        a, b, c = [data(k)[stat] for k in keys]
        fresh[stat] = equal(b, c)
        comparison[stat] = diff(fresh[stat], a)
    print(fresh, comparison, flush=True)
    out("gasRepeat", dict(runs=obs, fresh=fresh, freshMinusFirst=comparison))


if __name__ == "__main__":
    main()
