# SPDX-License-Identifier: Apache-2.0
"""Disjoint Mobile and gradient-guide chains with matched long warm-up."""
import argparse
import hashlib
import json
from pathlib import Path
import resource

import numpy as np

import mobile
import refitguide as rg

# Separate stream ranges, names and exact models. No historical banks required.
MODELS = {
    "refit64": (0, 64, "mxG64r31Refit", "1a599e522898698cfe41018c15ab4cc71c45a9b010fa6de7478c87cb6a8b161c"),
    "refit128": (1, 128, "mxG128r31Refit", "4757ca9290c9e2bf5af2a81e4d88b7d9ad1b3ae6b3be126814231dfea8d57644"),
    "flex128": (2, 128, "mxGflex", "c60e6efc2fe122abed3408cec0ed17082be7c6d1c8287c344064925f8bb3f190"),
}


def mobile_job(n, model, sha, tw, seed, rep, count, burn, cached):
    cfg = dict(n=n,rs=31,tw=tw,rep=rep,seed=seed,fit=model,sha=sha,chains=12,burn=burn,
               count=count,steps=6,step=.096 if n==64 else .081,c=3*n,
               sigma=.04*np.sqrt(64/n),target="direct",paired=True)
    meta = mobile.mobile(cfg,cached)
    name = meta["key"]
    with np.load(rg.WORK/(name+".npz"), allow_pickle=False) as f:
        saved = json.loads(f["meta"].item())
        assert saved["cfg"] == cfg
        state = rg.Gas(n,tw,"gasP",model,31)
        row = rg.measure(state,name,cfg,f["x"],f["rows"],meta,True)
    for k in mobile.FIELDS:
        rg.check(row["stats"][k]["value"],meta["stats"][k]["value"])
    row["info"].update(residence=meta["residence"],proposalEntries=meta["proposalEntries"],
                       proposalExits=meta["proposalExits"])
    return row


def run(model_id, smoke, cached):
    slot,n,model,sha = MODELS[model_id]
    assert rg.digest(model)==sha
    count,burn,repeats = (64,128,1) if smoke else (4096,4096,4)
    base = (59000000 if smoke else 58000000)+slot*10000
    seeds, paths, jobs = set(), set(), {}
    for i in range(repeats):
        for tw in (0,1):
            for arm in ("direct","guide"):
                seed = base + i*100 + 10*tw + (arm=="guide")
                if arm=="guide":
                    row = rg.guide(n,31,tw,model,sha,i,count,cached,burn=burn,paired_seed=seed)
                else:
                    row = mobile_job(n,model,sha,tw,seed,i,count,burn,cached)
                info = row["info"]
                assert info["cfg"]["seed"] == seed and seed not in seeds
                ids = info["motion"]["chainIDs"]
                assert len(ids) == len(set(ids)) == 12 and paths.isdisjoint(ids)
                seeds.add(seed)
                paths.update(ids)
                info["tailDiagnostics"] = row["stats"]["hardMass"]
                jobs[arm,i,tw] = row
    assert len(paths) == repeats*48 and rg.digest(model)==sha
    report = dict(model=model,modelSHA256=sha,smokeOnly=smoke,drawsPerArm=24*count*repeats,
                  warning="Smoke runs test implementation only. A zero observed tail count "
                          "provides no tail error estimate. Direct B has divergent variance.",
                  seeds=sorted(seeds),jointOrder=rg.JOINT,fields=rg.FIELDS,
                  program={f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
                           for f in ("motion/tailpair.py","motion/mobile.py","motion/refitguide.py",
                                     "grid/umbrella.py","guide31/stats31.py")},
                  jobs=[j["info"] for j in jobs.values()],
                  twists={str(10+tw):rg.compare({k:j for k,j in jobs.items() if k[2]==tw},
                                                rg.REFERENCE[31]) for tw in (0,1)},
                  all=rg.compare(jobs,rg.REFERENCE[31]),
                  seconds=sum(j["info"]["seconds"] for j in jobs.values()),
                  peakKiB=resource.getrusage(0).ru_maxrss)
    path = rg.OUT/("tailpair_"+model_id+("_smoke" if smoke else "")+".json")
    if path.exists():
        old = json.loads(path.read_text())
        assert (old["modelSHA256"],old["seeds"],old["smokeOnly"])==(sha,sorted(seeds),smoke)
        for arm in ("direct","guide","directMinusGuide","partition"):
            for key in report["all"][arm]:
                rg.check(report["all"][arm][key]["value"],old["all"][arm][key]["value"])
        print("Checked",path,flush=True)
    else:
        rg.save(path,report)
        print("Saved",path,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model",choices=tuple(MODELS))
    parser.add_argument("--smoke",action="store_true",help="short implementation check only")
    parser.add_argument("--cached",action="store_true",help="require all matching banks on disk")
    args = parser.parse_args()
    run(args.model,args.smoke,args.cached)
