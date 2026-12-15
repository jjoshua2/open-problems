# SPDX-License-Identifier: Apache-2.0
"""Retrospective comparison to each frozen box baseline on the last samples."""
import json
import sys
import numpy as np
from spin_flow import OUT,refit
from spin_response import ROOT

sys.path.insert(0,str(ROOT.resolve()))
from replay import combine,sem,digest


def run():
    info = json.loads((ROOT/"provenance.json").read_text())
    results = dict(seeds={},bases={})
    for key,row in info["samples"].items():
        b = row["base"]
        d = np.array(json.loads((OUT/f"lowfit_{b}.json").read_text())["models"]["spin"]["d"][8:])
        path = OUT/f"samples_{key}.npz"
        archive = ROOT/f"box_{key}.npz"
        if "--regenerate" in sys.argv:
            assert digest(path)==row["sha256"]
            data = np.load(path)
            x,g = data["positions"],data["gradient"]
            vals = np.stack([np.column_stack(refit(y.reshape(-1,26,2),h,-d)[:2]) for y,h in zip(x,g)])
            np.savez_compressed(archive,box=vals)
            data.close()
        else:
            assert digest(archive)==row["box_sha256"]
        with np.load(archive) as old_data:
            vals = old_data["box"]
            primary = ROOT/f"test_{key}.npz"
            assert digest(primary)==row["series_sha256"]
            with np.load(primary) as z:
                e = z["base"]*1e6
                def estimate(pair):
                    w = np.exp(pair[:,:,0])
                    w /= w.mean()
                    local = e+1e6*pair[:,:,1]
                    m = (w*local).mean()
                    loo = ((w*local).sum()-(w*local).sum(1))/(w.sum()-w.sum(1))
                    return m,w*(local-m),loo,1/np.mean(w**2)
                old,po,loo,ess = estimate(vals)
                new,pn,lon,_ = estimate(z["joint"])
                influence = pn-po
                err = max(sem(influence.mean(1)),23*sem(lon-loo),
                          *(sem(influence.reshape(-1,n).mean(1)) for n in (20,50,100,200)))
                results["seeds"][key] = dict(joint_minus_box=[new-old,err],box_overlap=ess,base=b)
    for b in (310052,685120):
        rows = [dict(delta=r["joint_minus_box"]) for r in results["seeds"].values() if r["base"]==b]
        results["bases"][b] = combine(rows)
    results["mean"] = combine(list(results["bases"].values()))
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=="__main__":
    run()
