# SPDX-License-Identifier: Apache-2.0
"""Offline reproduction of matched SR comparisons from the archived chain arrays."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"review"))
from audit_statistics import custom_rank_split_rhat as rhat

BASE = HERE.parent/"combined-results/combined.npz"
RUNS = {310052:(426601,426602,426603,426604),685120:(593701,593702,593703,593704)}
DAMPED = "--damped" in sys.argv
if DAMPED:
    # The original independent fixed-control direct runs are shared across
    # the two reports. Each paired measurement uses its own fresh seed.
    RUNS = {310052:(708101,708102,426603,708104),685120:(708201,708202,593703,708204)}
ARMS = ["base","fixed","damped" if DAMPED else "learned"]
PAIRS = [(1,0),(2,0),(2,1)]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def interval(x):
    return np.quantile(x,[.025,.975]).tolist()


def sem(x):
    errors = []
    for b in [x.shape[1],10,20,50,100,200,400]:
        k = x.shape[1]//b
        if k >= 2 or b == x.shape[1]:
            chunks = x[:,:k*b].reshape(-1,b).mean(1)
            errors.append(chunks.std(ddof=1)/np.sqrt(len(chunks)))
    return max(errors)


def verify(seed):
    rng = np.random.default_rng(637881)
    original = dict(np.load(BASE,allow_pickle=False))
    original["proj"] = rng.normal(0,.7/np.sqrt(12),(12,8))
    original["bias"] = rng.normal(0,.5,8)
    hashes = [digest(BASE)]
    assert hashes[0] == "a0b1bf33f0b049824dd4ea8e73de718b4044a2156d598925d04bd7fc83a24ac1"
    for arm in ARMS[1:]:
        name = f"{arm}_{seed}"
        state = dict(np.load(HERE/(name+".npz"),allow_pickle=False))
        info = read(name)
        check = read(name+"-check")
        assert info["arm"]==arm and info["seed"]==seed and info["reference_sha256"]==hashes[0]
        assert info["average"]==[15,16,17,18,19,20] and info["updates"]==20
        assert check["columns"]==1075 and check["periodic"] and check["exchange"] and check["original_parity"]
        assert all(r["energy_error"] < 1e-9 and r["log_error"] < 1e-9 for r in check["checks"])
        assert state.keys()==original.keys()
        for key,arr in original.items():
            frozen = key in ("uc","ec","p") or (arm=="fixed" and key in ("proj","bias"))
            assert np.isfinite(state[key]).all() and np.array_equal(state[key],arr)==frozen
        sha = digest(HERE/(name+".npz"))
        assert sha==info["sha256"]==check["sha256"]
        hashes.append(sha)
    h1,h2 = [read(f"{arm}_{seed}")["history"][0] for arm in ARMS[1:]]
    np.testing.assert_allclose(h1["pre_update_energy"],h2["pre_update_energy"],atol=1e-14,rtol=0)
    return hashes


def paired(v,report,rng):
    assert v.shape==(32,512,6) and np.isfinite(v).all()
    e,w = v[:,:,:3],v[:,:,3:]
    np.testing.assert_allclose(w.sum(2),1.,atol=1e-13,rtol=0)
    assert np.min(w)>=0
    mean = (w*e).sum((0,1))/w.sum((0,1))
    influence = (e-mean)*w/w.mean((0,1))
    # Whole chains remain intact. Identical resampling indices maintain pairings.
    idx = rng.integers(0,len(v),(20000,len(v)))
    numer,denom = (w*e).sum(1),w.sum(1)
    boot = numer[idx].sum(1)/denom[idx].sum(1)
    halves = [(z[:,:,:3]*z[:,:,3:]).sum((0,1))/z[:,:,3:].sum((0,1))
              for z in np.split(v,2,axis=1)]
    out,draws = {},{}
    for i,j in PAIRS:
        label = ARMS[i]+"_minus_"+ARMS[j]
        dif = influence[:,:,i]-influence[:,:,j]
        d,err = mean[i]-mean[j],sem(dif)
        np.testing.assert_allclose([d,err],[report[label]["delta"],report[label]["sem"]],
                                   rtol=0,atol=1e-14)
        draws[label] = boot[:,i]-boot[:,j]
        out[label] = dict(delta=d,sem=err,halves=[x[i]-x[j] for x in halves],
                          rhat=rhat(dif),bootstrap95=interval(draws[label]))
    out["fraction_rhat"] = [rhat(f) for f in w.transpose(2,0,1)]
    out["overlap"] = (w.mean((0,1))**2/(w*w).mean((0,1))).tolist()
    return out,draws

def summarize(deltas,errors):
    # The first two evaluations share one trained pair and the last two share the other.
    m = np.array(deltas).reshape(2,-1).mean(1)
    propagated = np.linalg.norm(errors)/len(errors)
    scatter = abs(m[0]-m[1])/2
    return dict(mean=m.mean(),by_training_seed=m.tolist(),propagated_sem=propagated,
                training_scatter_sem=scatter,larger_sem=max(propagated,scatter))


def main():
    rng = np.random.default_rng(933421)
    measurements,draws,direct = {},{},{}
    for seed,runs in RUNS.items():
        hashes = verify(seed)
        for index,s in enumerate(runs):
            name = f"measure_{s}"
            info = read(name)
            assert info["seed"]==s and info["training"]==seed and info["hashes"][:2]==hashes[:2]
            if index!=2:
                assert info["hashes"]==hashes
            with np.load(HERE/(name+".npz"),allow_pickle=False) as data:
                np.testing.assert_allclose(data["rates"].mean(0),info["rates"])
                if index<2:
                    assert info["arm"]=="mixture"
                    measurements[s],draws[s] = paired(data["values"],info,rng)
                else:
                    assert info["arm"]==ARMS[index-1]
                    e = data["energies"]
                    assert e.shape==(40,768) and np.isfinite(e).all()
                    np.testing.assert_allclose([e.mean(),sem(e)],[info["mean"],info["sem"]],atol=1e-14,rtol=0)
                    direct[s] = dict(mean=e.mean(),sem=sem(e),rhat=rhat(e),arm=info["arm"])
    paired_summary = {}
    for i,j in PAIRS:
        key = ARMS[i]+"_minus_"+ARMS[j]
        result = summarize([z[key]["delta"] for z in measurements.values()],
                           [z[key]["sem"] for z in measurements.values()])
        result["conditional_bootstrap95"] = interval(np.mean([d[key] for d in draws.values()],0))
        paired_summary[key] = result
    direct_summary = {}
    for label in ARMS[1:]:
        rows = [r for r in direct.values() if r["arm"]==label]
        direct_summary[label] = summarize([r["mean"] for r in rows],[r["sem"] for r in rows])
    direct_summary[ARMS[2]+"_minus_fixed"] = summarize(
        [direct[v[3]]["mean"]-direct[v[2]]["mean"] for v in RUNS.values()],
        [np.hypot(direct[v[3]]["sem"],direct[v[2]]["sem"]) for v in RUNS.values()])
    return dict(arms=ARMS,units="Ha/electron",training_seeds=list(RUNS),paired=paired_summary,
                direct=direct_summary,measurements=measurements,standalone=direct)


if __name__=="__main__":
    print(json.dumps(main(),indent=2,allow_nan=False))
