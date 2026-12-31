"""Recheck shortlisted, untrimmed positions with both strict builds and packaged JAX."""

import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from read_energy import check_positions, directory, read


def verify(family):
    from engine import Engine
    from frozen import digest
    from states30 import load
    from validate30 import check

    bcc = family == "bcc"
    stride = 4 if family in ("fcc", "reverse") else 8
    rs, names = (100, ["parent", "joint"]) if bcc else (30, ["parent", "robust"])
    events = read("report.json")["extremes"]
    xyz = []
    records = []
    for e in events.values():
        key = e["key"]
        seed = int(key.split("-")[0])
        with np.load(directory(seed) / (key + ".npz")) as a:
            z = check_positions(seed, key, a)
            xyz.append(z[e["local"], e["chain"]].copy())
            records.append(dict(a))
    x = np.stack(xyz)
    np.savez_compressed("extreme.npz", x=x, events=json.dumps(events))
    instance, models = load(rs)
    models[names[1]] = dict(np.load(names[1] + ".npz"))
    gate = read("native.json")
    assert gate["passed"] and digest(names[1] + ".npz") == gate["trial"]
    scores_by_model, signs = {}, {}
    for name in names:
        p = models[name]
        E = Engine(instance, p, "double")
        assert digest(E.lib._name) == gate["binary"]
        if bcc:
            from factor import scores

            scores_by_model[name], signs[name] = scores(E, p, x)
        else:
            from fccfit import score

            scores_by_model[name] = score(E, p, x, chains=1)[:, 0]
    delta = []
    for i, (why, e) in enumerate(events.items()):
        a = records[i]
        k, c = e["local"], e["chain"]
        if bcc:
            name = why.split("_")[0]
            alt = names[1 - names.index(name)]
            delta.append(scores_by_model[name][i] - a["rows"][k, c])
            if k % 4 == 3:
                delta.append(scores_by_model[alt][i] - a["other"][k // 4, c])
                assert signs[name][i] * signs[alt][i] == a["signs"][k // 4, c]
            else:
                assert why.endswith("direct")
        else:
            assert k % stride == stride - 1
            for j, name in enumerate(names):
                index = 1 - j if family == "reverse" else j
                delta.append(scores_by_model[name][i] - a["rows"][index, k // stride, c])
    delta = np.max(np.abs(delta), axis=0)
    print("Native row maximum absolute deviations", delta, flush=True)
    limit = [1e-4, 1e-6, 1e-4, 1e-4] if bcc else [1e-4, 1e-6, 0, 1e-4, 1e-4]
    check(rs, names, positions=x, output="stress.json")
    out = read("stress.json")
    assert out["positions_sha256"] == hashlib.sha256(x.tobytes()).hexdigest()
    assert set(out["errors"]) == set(names)
    ok = bool((delta <= limit).all())
    out.update(
        binary=gate["binary"],
        trial=gate["trial"],
        events=events,
        max_replay_error=delta.tolist(),
        passed=ok,
    )
    Path("stress.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    assert ok


if __name__ == "__main__":
    assert sys.argv[1] in ("bcc", "screen", "fcc", "reverse")
    verify(sys.argv[1])
