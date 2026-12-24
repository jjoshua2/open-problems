"""Project the 128 fitted amplitudes onto the 64 interpolation mesh at fixed nodes."""

import resource
import time
from plane import data, bank, np, out
from densities import Basis
from joint2 import score
from gram import gram
from combine import equal


def compress(tag, tests):
    start = time.monotonic()
    d = data(tag)
    assert d["n"] == 128 and d["basis"]["mesh"] == 128
    assert not set(d["train"]).intersection(tests)
    label = "thin_" + tag
    spec = dict(d["basis"], mesh=64)
    coarse, dense = Basis(128, **spec), Basis(128, **d["basis"])
    assert d["names"] == dense.names
    p = len(coarse.names)
    A = np.zeros((p + 1, p + 1))
    count = 0
    for k in d["train"]:
        a = data(k)
        assert a["valid"] and a["rs"] == d["rs"] and a["spin"] == d["spin"]
        x, _ = bank("day/" + k)
        t = np.linspace(0, x.shape[1], 256, endpoint=False, dtype=int)
        for z in x[:, t]:
            f = coarse.ev(z)[:, :, 2:]
            g = dense.ev(z, d["w"])[:, None, 2:]
            A += gram(np.concatenate([f, g], axis=1))
            count += len(z)
    A *= 5e5 / (128 * d["rs"] ** 2 * count)
    M, c = A[:-1, :-1], A[:-1, -1]
    w, _, rank, singular = np.linalg.lstsq(M, c, rcond=1e-11)
    v = np.r_[w, -1.0]
    error = np.linalg.norm(M @ w - c) / np.linalg.norm(c)
    assert error < 1.0e-7 and v @ A @ v >= -1e-7
    out(
        label,
        dict(d, parent=tag, names=coarse.names, basis=spec, w=w, rank=int(rank),
             error=error, loss=v @ A @ v, singular=singular, samples=count),
    )
    records = []
    for k in tests:
        assert data(k)["fit"] == tag
        score(k, label)
        records.append(data("jointScore_" + k + "_" + label))
    gain = equal(*(r["gain"] for r in records))
    print(label, rank, error, v @ A @ v, gain, flush=True)
    return dict(
        train=d["train"], tests=tests, fit=label, seconds=time.monotonic() - start,
        denseMinusCoarse=gain, results=records,
        peakKiB=resource.getrusage(0).ru_maxrss,
    )


if __name__ == "__main__":
    jobs = {"thirdP": "verifyP", "thirdS": "verifyS", "mesh128": "dense128t"}
    result = {}
    for tag, stem in jobs.items():
        result[tag] = compress(tag, [stem + t for t in ("10", "11")])
    out("compressed", result)
