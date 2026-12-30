"""Strict BCC evaluations on each complete 32-step block. Restart only from matching inputs."""

import hashlib
import sys
import time
from pathlib import Path

import numpy as np
from draw100 import check
from engine import Engine
from factor import scores
from states30 import load


def run(watch):
    check()
    I, m = load(100)
    names = ["joint", "matched", "motion"]
    sha = [hashlib.sha256(Path(k + ".npz").read_bytes()).hexdigest() for k in names]
    models = [dict(np.load(k + ".npz")) for k in names]
    compiled = [Engine(I, w, "double") for w in models]
    parent = Engine(I, m["parent"], "double")
    for i in range(0, 256, 32):
        while True:
            if Path("fresh.npz").exists():
                with np.load("fresh.npz") as a:
                    assert int(a["seed"]) == 1006404
                    if len(a["rows"]) >= i + 32:
                        x = a["x"][i : i + 32].reshape(-1, 192)
                        base = a["rows"][i : i + 32].reshape(-1, 5)
                        break
            if not watch:
                raise ValueError("incomplete sample")
            time.sleep(10)
        key = hashlib.sha256(x.tobytes()).hexdigest()
        start = time.monotonic()
        part = Path(f"joint-{i:03}.npz")
        if part.exists():
            with np.load(part) as b:
                assert b["sha"].tolist() == sha and str(b["positions"]) == key
                np.testing.assert_array_equal(b["base"].reshape(-1, 5), base)
            continue
        lp, sg, *_ = parent.run(m["parent"], x)
        np.testing.assert_allclose(lp, base[:, 1], atol=1e-8, rtol=0)
        out = []
        phase = []
        times = []
        for E, p, name in zip(compiled, models, names, strict=True):
            t = time.monotonic()
            v, s = scores(E, p, x)
            assert (abs(s) == 1).all() and (abs(sg) == 1).all() and np.isfinite(v).all()
            out.append(v.reshape(32, 48, 4))
            phase.append((s * sg).astype("i1").reshape(32, 48))
            times.append(time.monotonic() - t)
            print(i, name, times[-1], flush=True)
        np.savez_compressed(
            "block.tmp.npz",
            first=i,
            positions=key,
            sha=sha,
            names=names,
            base=base.reshape(32, 48, 5),
            rows=np.array(out),
            signs=np.array(phase),
            seconds=times,
            elapsed=time.monotonic() - start,
        )
        Path("block.tmp.npz").replace(part)
    with np.load("fresh.npz") as a:
        meta = {k: a[k] for k in a.files if k not in ("x", "rows")}
        hashes = []
        for i in range(0, 256, 32):
            with np.load(f"joint-{i:03}.npz") as b:
                hashes.append(hashlib.sha256(a["x"][i : i + 32].tobytes()).hexdigest())
                assert hashes[-1] == str(b["positions"])
                np.testing.assert_array_equal(b["base"], a["rows"][i : i + 32])
        np.savez_compressed("sampler.npz", **meta, hashes=hashes)


if __name__ == "__main__":
    run("--watch" in sys.argv)
