# SPDX-License-Identifier: Apache-2.0
"""Independent chains for density-mode fitting and fixed-state evaluation."""
import sys
from pathlib import Path

import numpy as np
from numba import njit, prange
from learned import ang, nn, nb, wave, exchange, load, digest

BASES = {
    310052: "d725c188e651d8e9fa9e26b52ceb5fc0590d873f4d2d471e104f9011e49b6c6a",
    685120: "3ad6a6cd01850578923ddaedd6cfd7c9a8fc3b5796fa25d90ddd271566a149ba",
}
# First two fit density modes, next two measure, then two for low shells and two for the spin follow-up.
SPLITS = {310052: (771201, 771202, 771203, 771204, 771211, 771212, 975401, 975402),
          685120: (771205, 771206, 771207, 771208, 771215, 771216, 975405, 975406)}


@njit(cache=True)
def observables(x,state):
    u,c,p,w,bb,a,bc,theta,proj,bias = state
    kin,_,g,gy,v,h,vj,vl = nb.kinetic_detail(x,u,c,p,bc,proj,bias)
    grad,lap,neural = nn.corr_derivs(x,w,bb,a)
    f,df,lf = ang.basis(v,vj,vl)
    total = grad + theta@df
    energy = kin+nb.potential(x)/(nb.L*26)-(lap+theta@lf+2*g@total+total@total)/ang.DEN
    return energy,g+total


@njit(cache=True,parallel=True)
def batch(seeds,starts,state,widths,burn,n,thin,adapt):
    energy = np.empty((len(seeds),n))
    obs = np.empty((len(seeds),n,104))
    ends = starts.copy()
    rates = np.zeros((len(seeds),2))
    steps = widths.copy()
    for i in prange(len(seeds)):
        np.random.seed(seeds[i])
        x = starts[i].copy()
        log = wave(x,state)[1]
        step = widths[i]
        warm = 0
        for k in range(burn+n*thin):
            y = (x+np.random.normal(0.,step,(26,2)))%1.
            trial = wave(y,state)[1]
            if np.log(np.random.random()) < 2*(trial-log):
                x,log = y,trial
                if k < burn:
                    warm += 1
                else:
                    rates[i,0] += 1
            if adapt and k < burn and (k+1)%200 == 0:
                step *= np.exp(.25*(warm/200-.5))
                warm = 0
            if (k+1)%8 == 0:
                z = exchange(x)
                trial = wave(z,state)[1]
                if np.log(np.random.random()) < 2*(trial-log):
                    x,log = z,trial
                    if k >= burn:
                        rates[i,1] += 1
            if k >= burn and (k+1-burn)%thin == 0:
                t = (k-burn)//thin
                e,o = observables(x,state)
                energy[i,t] = e
                obs[i,t,:52] = x.ravel()
                obs[i,t,52:] = o
        ends[i] = x
        steps[i] = step
    rates[:,0] /= n*thin
    rates[:,1] /= (burn+n*thin)//8-burn//8
    return energy,obs,ends,steps,rates


if __name__ == "__main__":
    seed = int(sys.argv[1])
    base, = [k for k,v in SPLITS.items() if seed in v]
    path = Path(f"grouped-results/box_{base}.npz")
    assert digest(path) == BASES[base]
    state = load(path)
    rng = np.random.default_rng(seed)
    chains = 24
    e,obs,_,_,rates = batch(rng.integers(1,2**31-1,chains),rng.random((chains,26,2)),
                            tuple(state.values()),np.full(chains,.0064),16000,400,26,True)
    assert np.isfinite(e).all() and np.isfinite(obs).all()
    name = f"samples_{seed}.npz"
    np.savez_compressed(name,energy=e,positions=obs[...,:52],gradient=obs[...,52:],
                        rates=rates,base=base,seed=seed,sha256=BASES[base])
    print(name,digest(name),rates.mean(axis=0))
