# SPDX-License-Identifier: Apache-2.0
"""Re-solve the signed Cross/Flex/Amp bridge at each Langevin step size."""
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np

import three
from stats31 import combine

FIELDS = (*three.GAINS, "balanceA", "balanceB", "energyA", "energyB")
SCALES = ("0.112", "0.143")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def replay(p, t):
    begin = time.monotonic()
    label = f"three{p}2t1{t}p1024"
    original = three.OUT/(label+".json")
    archive = json.loads(original.read_text())
    cfg = archive["cfg"]
    assert cfg["code"] == sha(three.__file__)
    assert cfg["bridgeSHA256"] == sha(three.br.__file__)
    cfgid = dict(source=label, digest=sha(original), program=sha(__file__),
                 sampler=sha("grid/mala.py"))
    keys = [three.key(p,128,31,s,t) for s in ("X5","A2")]
    assert cfg["keys"] == keys and archive["label"] == label
    assert (cfg["rep"],cfg["tw"],cfg["phase"],cfg["per"]) == (2,t,p,1024)
    states,env,tags,train = three.models(three.data(keys[0]),p)
    assert set(train).isdisjoint(keys)
    assert cfg["hashes"] == {k:three.digest(k) for k in tags+keys}
    name = f"step{p}t1{t}"
    prev = three.OUT/(name+".json")
    if prev.exists():
        old = json.loads(prev.read_text())
        assert old["cfg"] == cfgid
        return old

    rows = []
    for i,k in enumerate(keys):
        seed = cfg["seed"] + i
        d = three.data(k)
        assert d["fit"] == tags[i] and d["tw"] == t and d["step"] == list(map(float,SCALES))
        x,y,info = three.br.read_bank(k,d,states[i],1024,seed,True,mala=True)
        assert info["chainIDs"] == archive["sources"][i]["chainIDs"]
        assert x.shape[:2] == (12,1024)
        r,_ = three.collect(states,env,i,x,y,seed,128)
        rows.append(r)
        del x,y
    # A split is meaningful only if we first recover the joint result.
    pooled = three.summarize(rows)
    errors = {}
    for f in FIELDS:
        a, b = pooled["stats"][f], archive["stats"][f]
        diff = [abs(np.asarray(a[k])-b[k]).max() for k in ("value","start","time","maxBlockSE")]
        errors[f] = max(diff)
        assert errors[f] < 1.e-6
    # grid/mala.py assigns step by index modulo 4 and start by parity.
    scales = (np.arange(12)%4)//2
    splits = {}
    for i,k in enumerate(SCALES):
        part = three.summarize([r[scales == i] for r in rows])
        d = part["diagnostics"]
        splits[k] = dict(stats={f:part["stats"][f] for f in FIELDS},
                         flags=part["flags"], overlap=d["overlap"], ESS=d["essFraction"],
                         maxRelative=d["maxRelative"], meanSign=d["meanSign"])
    diff = {f:combine([(1.,splits[SCALES[0]]["stats"][f]),
                       (-1.,splits[SCALES[1]]["stats"][f])]) for f in FIELDS}
    result = dict(cfg=cfgid, replayMaxErrors=errors, splits=splits, difference=diff,
                  seconds=time.monotonic()-begin, peakKiB=resource.getrusage(0).ru_maxrss)
    three.save(name,result)
    print(label, diff["gain"]["value"], result["seconds"], flush=True)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    out = {}
    for p in "GC":
        jobs = [replay(p,t) for t in (0,1)]
        def average(records):
            return {f:combine([(.5,r[f]) for r in records]) for f in FIELDS}
        out[p] = {s: average([j["splits"][s]["stats"] for j in jobs]) for s in SCALES}
        out[p]["difference"] = average([j["difference"] for j in jobs])
        out[p]["sources"] = [j["cfg"] for j in jobs]
    three.save("stepPool",out)


if __name__ == "__main__":
    main()
