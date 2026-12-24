"""Mobility of the unlabeled spatial configuration in saved chains, including rejects."""

import time
from pathlib import Path
from plane import data, np, out


def check(k):
    d = data(k)
    with np.load("work/day/" + k + ".npz") as f:
        x = f["x"]
    n = d["n"]
    assert x.shape == (d["chainCount"], d["count"], n, 2)
    # Symmetric under every row permutation. Coordinates are saved unwrapped.
    y = np.sort(x[:, :, :, 0], axis=2)
    mobile = np.any(y[:, 1:] != y[:, :-1], axis=2)
    # Also test translation-invariant charge, for rigid motion.
    q = np.array([0.0, 2 * np.pi / (np.sqrt(2 * np.pi / np.sqrt(3)) * np.sqrt(0.75))])
    modes = abs(np.exp(1j * (x @ q)).sum(2) / n) ** 2
    modes = np.sum(abs(np.diff(modes, axis=1)) > 1.0e-12, axis=1)
    moves = mobile.sum(1)
    longest = [np.diff(np.r_[-1, np.flatnonzero(v), len(v)]).max() - 1 for v in mobile]
    ok = bool(moves.min() > 0 and modes.min() > 0)
    return dict(
        spatialMoves=moves,
        chargeMoves=modes,
        maxConsecutiveNoMotion=longest,
        minFrequency=moves.min() / mobile.shape[1],
        validBefore=d["valid"],
        validNow=ok,
        seed=d["seed"],
    )


if __name__ == "__main__":
    start = time.monotonic()
    results = {}
    for f in sorted(Path("work/day").glob("*.npz")):
        p = Path("day/data") / (f.stem + ".json")
        if p.exists() and "changes" in data(f.stem):
            results[f.stem] = check(f.stem)
    invalid = [k for k, d in results.items() if not d["validNow"]]
    changed = [k for k, d in results.items() if d["validBefore"] != d["validNow"]]
    worst = min((d["minFrequency"], k) for k, d in results.items() if d["validNow"])
    out(
        "mobility",
        dict(
            results=results,
            invalid=invalid,
            lowMotion=[k for k, v in results.items() if v["minFrequency"] < 0.2],
            changed=changed,
            worst=worst,
            seconds=time.monotonic() - start,
        ),
    )
    print(len(results), worst, invalid, changed, flush=True)
    assert not changed
