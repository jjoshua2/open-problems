# SPDX-License-Identifier: Apache-2.0
"""Matched three-state bridge evaluations plus independent absolute energies."""
from pathlib import Path
import json
import sys
import time
import numpy as np
import learned as m
import grouped
from evaluate_learned import sample, mixture, report

ROOT = Path("grouped-results")
LABELS = ("base","global","box")
RUNS = {310052:(362161,362162,362163,362164),685120:(910851,910852,910853,910854)}


def states(seed,arms=LABELS):
    base = grouped.base(seed)
    offsets = [0.]
    params = [tuple(base.values())]
    hashes = [grouped.START[seed]]
    for arm in arms[1:]:
        path = ROOT/f"{arm}_{seed}"
        info = json.loads(path.with_suffix(".json").read_text())
        check = json.loads(Path(str(path)+"-check.json").read_text())
        path = path.with_suffix(".npz")
        assert info["arm"] == arm and info["seed"] == seed and info["reference_sha256"] == grouped.START[seed]
        assert m.digest(path) == info["sha256"] == check["sha256"]
        assert check["columns"] == 1075 and len(check["checks"]) == 3
        state = m.load(path)
        for name in m.KEYS[:3]:
            np.testing.assert_array_equal(state[name],base[name])
        params.append(tuple(state.values()))
        offsets.append(info["offset"])
        hashes.append(info["sha256"])
    return tuple(params), np.array(offsets), hashes


def run(seed):
    start = time.monotonic()
    arms = LABELS
    train = next(k for k,v in RUNS.items() if seed in v)
    mode = RUNS[train].index(seed)
    states_,offsets,hashes = states(train,arms)
    rng = np.random.default_rng(seed)
    burn,thin = 16000,26
    chains,n = (32,512) if mode<2 else (40,768)
    seeds = rng.integers(1,2**31-1,chains)
    starts = rng.random((chains,26,2))
    out = f"comparison_{seed}"
    if mode < 2:
        for x in starts[:3]:
            log = 2*(np.array([m.wave(x,s)[1] for s in states_])-offsets)
            ref = np.logaddexp.reduce(log)
            q,w = mixture(x,states_,offsets)
            np.testing.assert_allclose(q,ref,atol=1e-10,rtol=0)
            np.testing.assert_allclose(w,np.exp(log-ref),atol=1e-10,rtol=0)
        v,rates = sample(seeds,starts,states_[0],states_[1],states_[2],offsets,burn,n,thin)
        info = report(v,arms)
        np.savez_compressed(out+".npz",values=v,rates=rates)
        arm = "mixture"
    else:
        arm = arms[mode-1]
        e,_,_,_,rates = m.batch(seeds,starts,states_[mode-1],np.full(chains,.0064),burn,n,thin,True)
        assert np.isfinite(e).all()
        info = m.ang.b.stats(e)
        np.savez_compressed(out+".npz",energies=e,rates=rates)
    info.update(arm=arm,training=train,seed=seed,hashes=hashes,chains=chains,n=n,
                offsets=offsets.tolist(),burn=burn,thin=thin,swap_every=8,
                rates=rates.mean(0).tolist(),wall_seconds=time.monotonic()-start)
    output = json.dumps(info,indent=2,allow_nan=False)
    Path(out+".json").write_text(output+"\n")
    print(output)


if __name__ == "__main__":
    run(int(sys.argv[1]))
