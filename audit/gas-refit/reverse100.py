"""Fixed independent sample from the BCC candidate, plus the original parent."""

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from bank import sample
from draw100 import check
from engine import Engine
from factor import scores
from states30 import load

digest = "27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2"


def run(cmd):
    check()
    assert hashlib.sha256(Path("joint.npz").read_bytes()).hexdigest() == digest
    I, m = load(100)
    p = m["parent"]
    q = dict(np.load("joint.npz"))
    assert all(
        np.shape(row) == (2, 6) and (np.abs(row) < [1e-6, 1e-6, 1e-4, 1e-4, 1e-4, 1e-4]).all()
        for row in json.loads(Path("stress.json").read_text())["errors"].values()
    )
    if cmd == "sample":
        sample("direct", q, 1006405, 64, 320, instance=I)
        return
    assert cmd in ("evaluate", "watch")
    E = Engine(I, p, "double")
    T = Engine(I, q, "double")
    for i in range(0, 320, 64):
        while True:
            if Path("direct.npz").exists():
                with np.load("direct.npz") as a:
                    assert int(a["seed"]) == 1006405
                    if len(a["rows"]) >= i + 64:
                        x = a["x"][i : i + 64].reshape(-1, 192)
                        trial = a["rows"][i : i + 64]
                        break
            if cmd != "watch":
                raise ValueError("incomplete bank")
            time.sleep(10)
        part = Path(f"back-{i:03}.npz")
        key = hashlib.sha256(x.tobytes()).hexdigest()
        if part.exists():
            with np.load(part) as b:
                assert str(b["positions"]) == key and str(b["sha"]) == digest
                np.testing.assert_array_equal(b["trial"], trial)
            continue
        begin = time.monotonic()
        l, s, *_ = T.run(q, x)
        np.testing.assert_allclose(l, trial[:, :, 1].ravel(), atol=1e-8, rtol=0)
        rows, ps = scores(E, p, x)
        assert (abs(s) == 1).all() and (abs(ps) == 1).all() and np.isfinite(rows).all()
        np.savez_compressed(
            "back.tmp.npz",
            first=i,
            sha=digest,
            trial=trial,
            rows=rows.reshape(64, 64, 4),
            signs=(ps * s).astype("i1").reshape(64, 64),
            positions=key,
            seconds=time.monotonic() - begin,
        )
        Path("back.tmp.npz").replace(part)
        print(i + 64, time.monotonic() - begin, flush=True)
    with np.load("direct.npz") as a:
        hashes = [hashlib.sha256(x.tobytes()).hexdigest() for x in np.split(a["x"], 5)]
        np.savez_compressed(
            "direct-sampler.npz",
            hashes=hashes,
            **{k: a[k] for k in a.files if k not in ("x", "rows")},
        )


if __name__ == "__main__":
    run(sys.argv[1])
