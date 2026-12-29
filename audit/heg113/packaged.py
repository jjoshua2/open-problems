"""Compare independent JAX kinetics with double on exactly the same points.
Use the archived rounds source and pinned verifier. Provide two completed runs
for the measurement check, or no runs for deterministic preflight and timing.
"""
import json
from pathlib import Path
import sys
import time
from types import SimpleNamespace

import jax
import numpy as np
from train import Engine, load
import state
from qrec_verify import continuum as C


def main(raw, weights, out, *runs):
    jax.config.update("jax_enable_x64", True)
    s, inst, _ = load(raw)
    p = dict(np.load(weights,allow_pickle=False))
    engine = Engine(inst,p,'double')
    assert engine.n == engine.nup == 113 and engine.rs == 75
    if runs:
        assert len(runs)==2
        rows = [np.load(r,allow_pickle=False) for r in runs]
        for seed,r in enumerate(rows,7511301):
            assert r["seed"]==seed and r["rows"].shape==(512,7,128)
        x = np.concatenate([r['checks'] for r in rows])
        assert x.shape==(16,226)
        ids = range(len(x))
    else:
        rng = np.random.default_rng(7511303)
        u = rng.random((8,113,2))*engine.cell.box
        y = s['site']+rng.normal(size=(120,113,2))*0.19
        y[4:8,1]=y[4:8,0]+[0.2,0.]
        x = np.concatenate([y,u]).reshape(128,-1)*engine.rs
        ids = [0,1,2,3,4,120]
    energy,l,sign,lap,g = engine.energy(p,x)
    assert np.isfinite([energy,l,sign,lap,g]).all() and (abs(sign)==1).all()
    np.savez(out+'.npz',x=x,logpsi=l+1j*np.pi*(sign<0))
    cell = C.cell_from_instance(inst)
    ewald = C.Ewald.build(cell.A)
    model = SimpleNamespace(apply=state.build(inst))
    result = dict(jax=jax.__version__,n=len(x),parameters=int(engine.size),production=bool(runs))
    def measure(f,xx):
        t = time.monotonic()
        val = jax.block_until_ready(f(xx))
        return val,time.monotonic()-t
    f = jax.jit(C.logpsi_fn(model,p))
    a,_ = measure(f,x)
    result['log_gap'] = float(abs(a.real-l).max())
    result['sign_errors'] = int(np.sum(np.sign(np.cos(a.imag))!=sign))
    result['log_times'] = [measure(f,x)[1] for _ in range(5)]
    print('log',result,flush=True,file=sys.stderr)
    for method in ('revrev','fdpsi'):
        fn = jax.jit(C.local_energy_parts_fn(model,p,cell,ewald,method))
        result[method] = []
        for j in ids:
            v,seconds = measure(fn,x[j:j+1])
            a,b,c = (np.asarray(z)[0] for z in v)
            scale = 1e6/engine.n
            kinetic = -(lap[j]+g[j])/(2*engine.rs**2)
            grad = g[j]/(2*engine.rs**2)
            result[method].append(dict(i=j,seconds=seconds,
                energy=float(energy[j]*scale),delta=float((a.real-energy[j])*scale),
                kinetic=float((b.real-kinetic)*scale),gradient=float((c.real-grad)*scale),
                potential=float(((a-b).real-(energy[j]-kinetic))*scale),
                imag=float(abs(a.imag)*scale)))
            print(method,j,seconds,result[method][-1]['delta'],flush=True,file=sys.stderr)
    Path(out+'.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main(*sys.argv[1:])
