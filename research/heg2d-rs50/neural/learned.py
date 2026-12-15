# SPDX-License-Identifier: Apache-2.0
"""Matched SR experiments on the archived HEG2D combined state."""
import argparse
import hashlib
import json
from pathlib import Path
import time

import angular as ang
import bf_features as bf
import neural as nn
import nodebase as nb
import numpy as np
from numba import njit, prange

BASE = Path("combined-results/combined.npz")
SHA = "a0b1bf33f0b049824dd4ea8e73de718b4044a2156d598925d04bd7fc83a24ac1"
KEYS = ("uc", "ec", "p", "w", "bb", "a", "bc", "theta", "proj", "bias")
FIT = ("bc", "a", "bb", "w", "theta", "proj", "bias")
SEEDS = (310052, 685120)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path=BASE):
    if path == BASE:
        assert digest(path) == SHA
    with np.load(path, allow_pickle=False) as z:
        state = {k: z[k] for k in KEYS[:8]}
        if path == BASE:
            state.update(proj=bf.W.copy(), bias=bf.B.copy())
        else:
            state.update(proj=z["proj"], bias=z["bias"])
    assert all(np.isfinite(v).all() for v in state.values())
    return state


@njit(cache=True)
def angular_features(v):
    f = np.zeros(21)
    for k in range(21):
        c,d = ang.I[k],ang.J[k]
        for i in range(26):
            f[k] += v[i,c,0]*v[i,d,0] + v[i,c,1]*v[i,d,1]
    return f*26


@njit(cache=True)
def value(y,j,q,v,f,state):
    u,c,p,w,bb,a,bc,theta,proj,bias = state
    h = np.ones((26,9))
    h[:,1:] = np.tanh(q@proj+bias)
    sign,log = nb.slater(y+bf.displacement(v,h,bc),j)
    return sign, log+np.sum(np.tanh(q@w+bb)@a)+f@theta


@njit(cache=True)
def wave(x,state):
    y,j = nb.original_terms(x,state[0],state[1],state[2])
    q = nn.descriptors(x)
    v,_ = bf.features_from_q(x,q)
    return value(y,j,q,v,angular_features(v),state)


@njit(cache=True)
def observables(x,state):
    u,c,p,w,bb,a,bc,theta,proj,bias = state
    kin,_,g,gy,v,h,vj,vl = nb.kinetic_detail(x,u,c,p,bc,proj,bias)
    grad,lap,neural = nn.corr_derivs(x,w,bb,a)
    f,df,lf = ang.basis(v,vj,vl)
    total = grad + theta@df
    energy = kin+nb.potential(x)/(nb.L*26)-(lap+theta@lf+2*g@total+total@total)/ang.DEN
    # Differentiate each electron's determinant displacement before summing.
    # The leading constant feature has no projection parameters.
    slopes = np.empty((26,8))
    for i in range(26):
        for m in range(8):
            s = 0.
            for k in range(6):
                s += bc[k,m+1]*(gy[2*i]*v[i,k,0]+gy[2*i+1]*v[i,k,1])
            slopes[i,m] = s*(1-h[i,m+1]**2)
    dp = nn.descriptors(x).T@slopes
    obs = np.concatenate((bf.parameter_obs(v,h,gy),neural,f,dp.ravel(),slopes.sum(axis=0)))
    return energy,obs


@njit(cache=True)
def exchange(x):
    i,j = np.random.randint(13),13+np.random.randint(13)
    z = x.copy()
    z[i] = x[j]
    z[j] = x[i]
    return z


@njit(cache=True,parallel=True)
def batch(seeds,starts,state,widths,burn,n,thin,adapt):
    energy = np.empty((len(seeds),n))
    obs = np.empty((len(seeds),n,1075))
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
                obs[i,t] = o
        ends[i] = x
        steps[i] = step
    rates[:,0] /= n*thin
    rates[:,1] /= (burn+n*thin)//8-burn//8
    return energy,obs,ends,steps,rates


def update(state,E,O,learned,rate,projection_floor=.012):
    keys = FIT if learned else FIT[:-2]
    size = sum(state[k].size for k in keys)
    x = O.reshape(E.size,-1)[:,:size].copy()
    x -= x.mean(0)
    floors = np.full(size,.015)
    floors[:54] = .06
    floors[950:971] = .04
    floors[971:] = projection_floor
    scales = np.maximum(x.std(0),floors)
    x /= scales
    S = x.T@x/E.size
    force = x.T@(E.ravel()-E.mean())/E.size
    d = -rate*26*np.linalg.solve(S+.08*np.eye(size),force)
    length = np.sqrt(max(0., d@S@d))
    d /= scales
    caps = np.full(size,.10)
    caps[:54] = .035
    caps[950:971] = .03
    caps[971:] = .075
    constraints = {"norm":length/.022, "readout":np.max(abs(d[:54])/caps[:54]),
                   "neural":np.max(abs(d[54:950])/caps[54:950]),
                   "angular":np.max(abs(d[950:971])/caps[950:971]),
                   "projection":np.max(abs(d[971:])/caps[971:]) if learned else 0.,
                   "rate":1.}
    limiting = max(constraints,key=constraints.get)
    factor = 1/constraints[limiting]
    assert np.isfinite(d).all()
    pos = 0
    for k in keys:
        arr = state[k]
        arr += factor*d[pos:pos+arr.size].reshape(arr.shape)
        pos += arr.size
    return float(factor*length), float(factor), limiting


def train(seed,arm):
    start = time.monotonic()
    rng = np.random.default_rng(seed)
    state = load()
    chains,n,thin = 20,144,20
    x = rng.random((chains,26,2))
    widths = np.full(chains,.0064)
    history,tail = [],[]
    floor = .12 if arm=="damped" else .012
    for i in range(20):
        E,O,x,widths,rates = batch(rng.integers(1,2**31-1,chains),x,tuple(state.values()),
                                    widths,10000 if i==0 else 480,n,thin,i==0)
        assert np.isfinite(E).all() and np.isfinite(O).all()
        length,frac,limiting = update(state,E,O,arm!="fixed",85. if i<14 else 45.,floor)
        history.append(dict(update=i+1,pre_update_energy=float(E.mean()),length=length,
                            fraction=frac,limiting=limiting,rates=rates.mean(0).tolist()))
        print(json.dumps(history[-1]),flush=True)
        if i>=14:
            tail.append({k:state[k].copy() for k in FIT})
    for k in (FIT if arm!="fixed" else FIT[:-2]):
        state[k] = np.mean([z[k] for z in tail],0)
    old = load()
    offset = float(np.median([wave(y,tuple(state.values()))[1]-wave(y,tuple(old.values()))[1] for y in x]))
    path = f"{arm}_{seed}"
    np.savez_compressed(path+".npz",**state)
    info = dict(arm=arm,projection_floor=floor,seed=seed,chains=chains,n=n,thin=thin,updates=20,
                average=list(range(15,21)),offset=offset,history=history,
                reference_sha256=SHA,sha256=digest(path+".npz"),wall_seconds=time.monotonic()-start,
                changes={k:float(np.linalg.norm(state[k]-old[k])) for k in FIT})
    Path(path+".json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed",type=int,choices=SEEDS)
    parser.add_argument("arm",choices=("fixed","learned","damped"))
    args = parser.parse_args()
    train(args.seed,args.arm)
