# SPDX-License-Identifier: Apache-2.0
"""Measure matched pairs of SR fits on an independent three-state mixture."""
from pathlib import Path
import json
import sys
import time
import learned as m
import numpy as np
from numba import njit, prange

ROOT = Path("learned-results")
LABELS = ("base", "fixed", "learned")
# Training seed, paired evaluation seeds, fixed and learned direct seeds.
RUNS = {310052:(426601,426602,426603,426604), 685120:(593701,593702,593703,593704)}


def states(seed,arms=LABELS):
    base = m.load()
    offsets = [0.]
    params = [tuple(base.values())]
    hashes = [m.SHA]
    for arm in arms[1:]:
        path = ROOT/f"{arm}_{seed}"
        info = json.loads(path.with_suffix(".json").read_text())
        check = json.loads(Path(str(path)+"-check.json").read_text())
        path = path.with_suffix(".npz")
        assert info["arm"] == arm and info["seed"] == seed and info["reference_sha256"] == m.SHA
        assert m.digest(path) == info["sha256"] == check["sha256"]
        assert check["columns"] == 1075 and len(check["checks"]) == 3
        state = m.load(path)
        for name in m.KEYS[:3]:
            np.testing.assert_array_equal(state[name],base[name])
        params.append(tuple(state.values()))
        offsets.append(info["offset"])
        hashes.append(info["sha256"])
    return tuple(params), np.array(offsets), hashes


@njit(cache=True)
def mixture(x,states,offsets):
    y,j = m.nb.original_terms(x,states[0][0],states[0][1],states[0][2])
    q = m.nn.descriptors(x)
    v,_ = m.bf.features_from_q(x,q)
    f = m.angular_features(v)
    logs = np.empty(3)
    for i in range(3):
        logs[i] = 2*(m.value(y,j,q,v,f,states[i])[1]-offsets[i])
    peak = np.max(logs)
    w = np.exp(logs-peak)
    return peak+np.log(w.sum()),w/w.sum()


@njit(cache=True,parallel=True)
def sample(seeds,starts,s0,s1,s2,offsets,burn,n,thin):
    values = np.empty((len(seeds),n,6))
    rates = np.zeros((len(seeds),2))
    for i in prange(len(seeds)):
        states = (s0,s1,s2)
        np.random.seed(seeds[i])
        x = starts[i].copy()
        log,w = mixture(x,states,offsets)
        step,warm = .0064,0
        for k in range(burn+n*thin):
            y = (x+np.random.normal(0.,step,(26,2)))%1.
            q,u = mixture(y,states,offsets)
            if np.log(np.random.random()) < q-log:
                x,log,w = y,q,u
                if k < burn:
                    warm += 1
                else:
                    rates[i,0] += 1
            if k < burn and (k+1)%200 == 0:
                step *= np.exp(.25*(warm/200-.5))
                warm = 0
            if (k+1)%8 == 0:
                z = m.exchange(x)
                q2,u2 = mixture(z,states,offsets)
                if np.log(np.random.random()) < q2-log:
                    x,log,w = z,q2,u2
                    if k >= burn:
                        rates[i,1] += 1
            if k >= burn and (k-burn+1)%thin == 0:
                t = (k-burn)//thin
                for a in range(3):
                    values[i,t,a] = m.observables(x,states[a])[0]
                    values[i,t,3+a] = w[a]
    rates[:,0] /= n*thin
    rates[:,1] /= (burn+n*thin)//8-burn//8
    return values,rates


def report(v,arms=LABELS):
    e,w = v[:,:,:3],v[:,:,3:]
    assert np.isfinite(v).all() and (w>=0).all()
    np.testing.assert_allclose(w.sum(2),1.,atol=1e-13,rtol=0)
    weights = w/w.mean((0,1))
    means = (weights*e).mean((0,1))
    influence = weights*(e-means)
    out = dict(means=means.tolist(),overlap=(1/(weights**2).mean((0,1))).tolist(),
               fractions=w.mean((0,1)).tolist())
    for a,b in [(1,0),(2,0),(2,1)]:
        s = m.ang.b.stats(influence[:,:,a]-influence[:,:,b])
        out[arms[a]+"_minus_"+arms[b]] = dict(delta=float(means[a]-means[b]),
            sem=s["sem"],chains=s["chain_sem"],blocks=s["block_sem"])
    return out


def run(seed):
    start = time.monotonic()
    damped = seed in (708101,708102,708201,708202,708104,708204)
    arms = ("base","fixed","damped") if damped else LABELS
    if damped:
        train = 310052 if seed < 708200 else 685120
        mode = seed%10-1
    else:
        train = next(k for k,v in RUNS.items() if seed in v)
        mode = RUNS[train].index(seed)
    states_,offsets,hashes = states(train,arms)
    rng = np.random.default_rng(seed)
    burn,thin = 16000,26
    chains,n = (32,512) if mode<2 else (40,768)
    seeds = rng.integers(1,2**31-1,chains)
    starts = rng.random((chains,26,2))
    out = f"measure_{seed}"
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
