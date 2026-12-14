# SPDX-License-Identifier: Apache-2.0
"""Fresh paired measurements against the exact frozen backflow reference."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import joint
import train_backflow as tr
import compare_backflow as bridge
import nodebase as nb
import bf_features as bf
import neural
import numpy as np
from numba import njit, prange


@njit(cache=True)
def mix(x, old, new, offset):
    y, j = nb.original_terms(x, old[0], old[1], old[2])
    q = neural.descriptors(x)
    v, h = bf.features_from_q(x, q)
    l0 = nb.slater(y+bf.displacement(v,h,old[6]), j)[1] + np.sum(np.tanh(q@old[3]+old[4])@old[5])
    l1 = nb.slater(y+bf.displacement(v,h,new[6]), j)[1] + np.sum(np.tanh(q@new[3]+new[4])@new[5]) - offset
    m = max(l0, l1)
    a, b = np.exp(2*(l0-m)), np.exp(2*(l1-m))
    return 2*m+np.log(a+b), a/(a+b)


@njit(cache=True, parallel=True)
def sample(seeds, starts, old, new, offset, burn, ns, thin, swaps=False):
    values = np.empty((len(seeds), ns, 3))
    acc = np.zeros(len(seeds))
    swapped = np.zeros(len(seeds))
    for ch in prange(len(seeds)):
        np.random.seed(seeds[ch])
        x = starts[ch].copy()
        logq, frac = mix(x, old, new, offset)
        step, warm, accepted = .0064, 0, 0
        for k in range(burn+ns*thin):
            y = (x+np.random.normal(0.,step,(26,2))) % 1.
            prop, f = mix(y, old, new, offset)
            if np.log(np.random.random()) < prop-logq:
                x, logq, frac = y, prop, f
                if k < burn:
                    warm += 1
                else:
                    accepted += 1
            if k < burn and (k+1)%200 == 0:
                step *= np.exp(.25*(warm/200-.5))
                warm = 0
            if swaps and (k+1)%8 == 0:
                # Extra symmetric proposal on the fixed 13+13 spin sector.
                # Uniform opposite-spin pairs and an involution give q(x,y)=q(y,x).
                i, j = np.random.randint(13), 13+np.random.randint(13)
                z = x.copy()
                z[i] = x[j]
                z[j] = x[i]
                trial, fraction = mix(z, old, new, offset)
                if np.log(np.random.random()) < trial-logq:
                    x, logq, frac = z, trial, fraction
                    if k >= burn:
                        swapped[ch] += 1
            if k >= burn and (k-burn+1)%thin == 0:
                idx = (k-burn)//thin
                values[ch,idx,0] = tr.energy_obs(x,*old)[0]
                values[ch,idx,1] = tr.energy_obs(x,*new)[0]
                values[ch,idx,2] = frac
        acc[ch] = accepted/(ns*thin)
    return values, acc, swapped


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--issue12", action="store_true")
    parser.add_argument('--swaps', action='store_true')
    args = parser.parse_args()
    start = time.monotonic()
    old = tuple(joint.reference().values())
    new = tuple(joint.load("joint.npz").values())
    info = json.loads(Path("joint_train.json").read_text())
    assert hashlib.sha256(Path("joint.npz").read_bytes()).hexdigest() == info["sha256"]
    for i in range(3):
        np.testing.assert_array_equal(old[i], new[i])
    offset = info["offset"]
    ref_hash = joint.HASH
    if args.issue12:
        original = Path("../final_state.npz")
        ref_hash = hashlib.sha256(original.read_bytes()).hexdigest()
        assert ref_hash == "e54c86b7f95df5b13ae3a25e98d52cc5d0ab1fdf6552fa5c346527640e19a390"
        with np.load(original, allow_pickle=False) as z:
            for i, name in enumerate(joint.ORDER[:3]):
                np.testing.assert_array_equal(old[i], z[name])
        # The two additive neural corrections vanish exactly at zero readout.
        old = (*old[:5], np.zeros_like(old[5]), np.zeros_like(old[6]))
        # Obtain a fixed log normalization from separate pilot chains.
        rng = np.random.default_rng(536023)
        _, _, _, ends, _ = tr.sample(rng.integers(1,2**31-1,8), rng.random((8,26,2)),
                                     *new, 6000, 1, 26, .0064, True)
        offset = float(np.median([tr.logamp(y,*new)-tr.logamp(y,*old) for y in ends]))
    for x in np.random.default_rng(17118).random((3,26,2)):
        a, b = 2*tr.logamp(x,*old), 2*(tr.logamp(x,*new)-offset)
        ref = np.logaddexp(a,b)
        np.testing.assert_allclose(mix(x,old,new,offset), [ref,np.exp(a-ref)], atol=1e-10,rtol=0)
    rng = np.random.default_rng(args.seed)
    chains, ns, burn, thin = 32, 512, 16000, 26
    v, acc, swapped = sample(rng.integers(1,2**31-1,chains), rng.random((chains,26,2)),
                    old, new, offset, burn, ns, thin, args.swaps)
    r = bridge.report(v)
    r.update(seed=args.seed, chains=chains, samples=ns, burn=burn, thin=thin,
             reference_sha256=ref_hash, candidate_sha256=info["sha256"],
             offset=offset, acceptance=float(acc.mean()), wall_seconds=time.monotonic()-start)
    if args.swaps:
        count = (burn+ns*thin)//8-burn//8
        r.update(swap_every=8, swap_acceptance=float(swapped.mean()/count))
    out = f"paired_{args.seed}"
    Path(out+".json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(out+".npz", values=v, acceptance=acc)
    print(json.dumps(r, indent=2))
