# SPDX-License-Identifier: Apache-2.0
"""Test the frozen sum of both improvements with fresh spin-exchange chains."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import joint
import angular as ang
import train_backflow as tr
import compare_backflow as bridge
import nodebase as nb
import bf_features as bf
import neural
import numpy as np
from numba import njit, prange


@njit(cache=True)
def mix(x, old, new, offset, theta, direct):
    y, j = nb.original_terms(x, old[0], old[1], old[2])
    q = neural.descriptors(x)
    v, h = bf.features_from_q(x, q)
    l1 = nb.slater(y+bf.displacement(v,h,new[6]), j)[1] + np.sum(np.tanh(q@new[3]+new[4])@new[5]) - offset
    for k in range(ang.P):
        for i in range(26):
            c,d = ang.I[k],ang.J[k]
            l1 += 26*theta[k]*(v[i,c,0]*v[i,d,0]+v[i,c,1]*v[i,d,1])
    if direct:
        return 2*l1, 0.5
    l0 = nb.slater(y+bf.displacement(v,h,old[6]), j)[1] + np.sum(np.tanh(q@old[3]+old[4])@old[5])
    m = max(l0, l1)
    a, b = np.exp(2*(l0-m)), np.exp(2*(l1-m))
    return 2*m+np.log(a+b), a/(a+b)


@njit(cache=True, parallel=True)
def sample(seeds, starts, old, new, offset, burn, ns, thin, theta, direct):
    values = np.empty((len(seeds), ns, 3))
    acc = np.zeros(len(seeds))
    swapped = np.zeros(len(seeds))
    for ch in prange(len(seeds)):
        np.random.seed(seeds[ch])
        x = starts[ch].copy()
        logq, frac = mix(x, old, new, offset, theta, direct)
        step, warm, accepted = .0064, 0, 0
        for k in range(burn+ns*thin):
            y = (x+np.random.normal(0.,step,(26,2))) % 1.
            prop, f = mix(y, old, new, offset, theta, direct)
            if np.log(np.random.random()) < prop-logq:
                x, logq, frac = y, prop, f
                if k < burn:
                    warm += 1
                else:
                    accepted += 1
            if k < burn and (k+1)%200 == 0:
                step *= np.exp(.25*(warm/200-.5))
                warm = 0
            if (k+1)%8 == 0:
                # Extra symmetric proposal on the fixed 13+13 spin sector.
                # Uniform opposite-spin pairs and an involution give q(x,y)=q(y,x).
                i, j = np.random.randint(13), 13+np.random.randint(13)
                z = x.copy()
                z[i] = x[j]
                z[j] = x[i]
                trial, fraction = mix(z, old, new, offset, theta, direct)
                if np.log(np.random.random()) < trial-logq:
                    x, logq, frac = z, trial, fraction
                    if k >= burn:
                        swapped[ch] += 1
            if k >= burn and (k-burn+1)%thin == 0:
                idx = (k-burn)//thin
                E,F,A,K = ang.observables(x,new)
                values[ch,idx,1] = E + A@theta - theta@K@theta
                if not direct:
                    values[ch,idx,0] = tr.energy_obs(x,*old)[0]
                else:
                    values[ch,idx,0] = E
                values[ch,idx,2] = frac
        acc[ch] = accepted/(ns*thin)
    return values, acc, swapped


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed",type=int,choices=(170812,170813,170814,170815,170816,170817,271201,271202,271203,271204))
    seed = parser.parse_args().seed
    start = time.monotonic()
    path = Path("combined-results/combined.npz")
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    assert sha == "a0b1bf33f0b049824dd4ea8e73de718b4044a2156d598925d04bd7fc83a24ac1"
    state = joint.load("joint-results/joint.npz")
    with np.load(path,allow_pickle=False) as z:
        for key in state:
            np.testing.assert_array_equal(z[key],state[key])
        theta = z["theta"]
    with np.load("angular-results/angular.npz",allow_pickle=False) as z:
        np.testing.assert_array_equal(z["theta"],theta)
    matched = seed >= 271201
    if seed in (271201,271202):
        # Control for matched absolute energy runs. Remove only the angular factor.
        theta = np.zeros_like(theta)
        sha = hashlib.sha256(Path("joint-results/joint.npz").read_bytes()).hexdigest()
    new = tuple(state.values())
    old = new
    direct = seed >= 170816
    offset = 0.
    ref = Path("joint-results/joint.npz")
    if seed in (170814,170815):
        ref = Path("../final_state.npz")
        assert hashlib.sha256(ref.read_bytes()).hexdigest()=="e54c86b7f95df5b13ae3a25e98d52cc5d0ab1fdf6552fa5c346527640e19a390"
        with np.load(ref,allow_pickle=False) as z:
            for key in joint.ORDER[:3]:
                np.testing.assert_array_equal(z[key],state[key])
        old = (*new[:5],np.zeros_like(new[5]),np.zeros_like(new[6]))
        offset = 2.2956088534620207  # fixed joint pilot offset (seed 536023)
    for x in np.random.default_rng(18025).random((3,26,2)):
        l0 = 2*tr.logamp(x,*old)
        l1 = 2*(tr.logamp(x,*new)+ang.observables(x,new)[1]@theta-offset)
        logq = np.logaddexp(l0,l1)
        expected = [l1,.5] if direct else [logq,np.exp(l0-logq)]
        np.testing.assert_allclose(mix(x,old,new,offset,theta,direct),expected,rtol=0,atol=1e-9)
    rng = np.random.default_rng(seed)
    chains, ns = (40,768) if direct else (32,512)
    if matched:
        chains, ns = 48, 1024
    burn, thin = 16000, 26
    v,acc,swapped = sample(rng.integers(1,2**31-1,chains),rng.random((chains,26,2)),
                           old,new,offset,burn,ns,thin,theta,direct)
    assert np.isfinite(v).all()
    if direct:
        r = ang.b.stats(v[...,1])
        np.savez_compressed(f"absolute_{seed}.npz",energies=v[...,1],acceptance=acc)
        label = "absolute"
    else:
        r = bridge.report(v)
        r.update(reference_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),offset=offset)
        np.savez_compressed(f"paired_{seed}.npz",values=v,acceptance=acc)
        label = "paired"
    r.update(seed=seed,chains=chains,samples=ns,burn=burn,thin=thin,swap_every=8,
             candidate_sha256=sha,acceptance=float(acc.mean()),swap_acceptance=float(swapped.mean()/(ns*thin//8)),
             wall_seconds=time.monotonic()-start)
    output = json.dumps(r,indent=2,allow_nan=False)
    Path(f"{label}_{seed}.json").write_text(output+"\n")
    print(output)
