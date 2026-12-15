# SPDX-License-Identifier: Apache-2.0
"""Continue the two regularized models with global scaling or box-constrained SR."""
import argparse
import json
from pathlib import Path
import time
import learned as m
import numpy as np
from scipy.optimize import minimize

# Each repeat keeps its own starting checkpoint. No selection between repeats.
START = {
    310052: "ad6f585fe79e6caaa2f3dd8b5564bf51c456b24276b83a0af162f4ee234312e8",
    685120: "732bda276d505f1f9db4fdb9e29a1dc855b2498c52229feb89f6b22d924a121b",
}
TRAIN = {310052: 817039, 685120: 518006}
GROUPS = (("readout",0,54,.06,.035),("neural",54,950,.015,.10),
          ("angular",950,971,.04,.03),("projection",971,1075,.12,.075))
RADIUS = .022


def base(seed):
    f = Path(f"learned-results/damped_{seed}.npz")
    assert m.digest(f) == START[seed]
    return m.load(f)


def solve(E,O,rate,boxed):
    # Identical covariance, force, ridge, floors and parameter limits in both arms.
    x = O.reshape(E.size,1075).copy()
    x -= x.mean(0)
    floor,caps = np.empty(1075),np.empty(1075)
    for key,lo,hi,f,c in GROUPS:
        floor[lo:hi],caps[lo:hi] = f,c
    scale = np.maximum(x.std(0),floor)
    x /= scale
    S = x.T@x/E.size
    force = x.T@(E.ravel()-E.mean())/E.size
    H = S+.08*np.eye(len(scale))
    rhs = rate*26*force
    d = -rate*26*np.linalg.solve(H,force)
    bounds = caps*scale

    def length(u):
        return np.sqrt(max(0.,u@S@u))

    def objective(u):
        hu = H@u
        return float(.5*u@hu+rhs@u), hu+rhs

    ratios = {key:float(max(abs(d[lo:hi])/bounds[lo:hi])) for key,lo,hi,_,_ in GROUPS}
    ratios.update(norm=length(d)/RADIUS,rate=1.)
    limit = max(ratios,key=ratios.get)
    common = d/ratios[limit]
    u = common
    iterations = 0
    fallback = False
    # Solve all blocks jointly with individual bounds. Rescale only for the
    # collective trust radius and retain the old feasible update as a safeguard.
    if boxed:
        result = minimize(objective,common,jac=True,method="L-BFGS-B",
                          bounds=list(zip(-bounds,bounds)),
                          options=dict(maxiter=220,ftol=1e-13,gtol=1e-9,maxcor=12))
        iterations = int(result.nit)
        assert np.isfinite(result.x).all()
        trial = result.x/max(1.,length(result.x)/RADIUS)
        fallback = objective(trial)[0] > objective(common)[0]
        if not fallback:
            u = trial
    step = u/scale
    assert np.isfinite(step).all() and np.all(abs(step)<=caps+1e-12)
    assert length(u)<=RADIUS+1e-12 and objective(u)[0]<=objective(common)[0]+1e-14
    info = dict(original_limit=limit,common_length=float(length(common)),
                length=float(length(u)),iterations=iterations,fallback=bool(fallback),
                quadratic_gain=-objective(u)[0],common_gain=-objective(common)[0],
                cap_fraction={key:float(max(abs(step[lo:hi]))/c) for key,lo,hi,_,c in GROUPS})
    return step,info


def update(state,E,O,rate,boxed):
    step,info = solve(E,O,rate,boxed)
    offset = 0
    for key in m.FIT:
        arr = state[key]
        arr += step[offset:offset+arr.size].reshape(arr.shape)
        offset += arr.size
    assert offset == len(step)
    return info


def train(seed,arm):
    t = time.monotonic()
    rng = np.random.default_rng(TRAIN[seed])
    initial = base(seed)
    state = {k:v.copy() for k,v in initial.items()}
    chains,n,thin = 20,144,20
    x = rng.random((chains,26,2))
    widths = np.full(chains,.0064)
    history,tail = [],[]
    for i in range(32):
        e,o,x,widths,rates = m.batch(rng.integers(1,2**31-1,chains),x,tuple(state.values()),
                                     widths,10000 if i==0 else 480,n,thin,i==0)
        assert np.isfinite(e).all() and np.isfinite(o).all()
        rate = 85. if i<22 else 45.
        info = update(state,e,o,rate,arm=="box")
        info.update(update=i+1,pre_update_energy=float(e.mean()),rates=rates.mean(0).tolist())
        if i == 0 and arm=="global":
            legacy = {k:v.copy() for k,v in initial.items()}
            m.update(legacy,e,o,True,rate,.12)
            for key in m.FIT:
                np.testing.assert_allclose(legacy[key],state[key],rtol=0,atol=1e-12)
        history.append(info)
        print(json.dumps(info),flush=True)
        if i>=24:
            tail.append({k:state[k].copy() for k in m.FIT})
    for k in m.FIT:
        state[k] = np.mean([s[k] for s in tail],0)
    offset = np.median([m.wave(y,tuple(state.values()))[1]-m.wave(y,tuple(initial.values()))[1] for y in x])
    path = f"{arm}_{seed}"
    np.savez_compressed(path+".npz",**state)
    report = dict(seed=seed,arm=arm,training_seed=TRAIN[seed],reference_sha256=START[seed],
                  sha256=m.digest(path+".npz"),chains=chains,n=n,thin=thin,updates=32,
                  average=list(range(25,33)),history=history,offset=float(offset),
                  wall_seconds=time.monotonic()-t)
    Path(path+".json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed",type=int,choices=tuple(START))
    parser.add_argument("arm",choices=("global","box"))
    args = parser.parse_args()
    train(args.seed,args.arm)
