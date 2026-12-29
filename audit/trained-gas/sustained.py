"""Sustained cost probe on 128 chains. This never scores or writes a checkpoint."""
import json
import os
import resource
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

from draft_bench import HK, INST, ROOT


def probe(k, mode, windows):
    w, n, seed = 128, 184, 301004
    one = mode == 'one'
    draws = HK.make_draws(w,n,3,mode)
    key, init = jax.random.split(jax.random.PRNGKey(seed))
    x = np.asarray(jax.random.uniform(init,(w,n,3)) @ k.cell.A).reshape(w,-1)
    log = k.logpsi(x)[1]
    step = (1. if one else .3)*np.linalg.norm(k.cell.A,axis=1).mean()/n**(1/3)
    real = jnp.zeros(1,bool).mean().dtype.type
    rows = []
    for i in range(windows+8):
        warm = i < windows
        count = 50 if warm else n
        accepted = np.zeros(w)
        t,c = time.perf_counter(),time.process_time()
        key, sub = jax.random.split(key)
        for d in draws(sub,count):
            x,log,a = k.moves(x,log,step,d,one)
            accepted += a
        rate = (accepted.astype(real)*real(1/count)).mean()
        if warm:
            step *= float(np.exp(rate-.5))
        else:
            energy,kin,grad,lp = k.energy(x)
            if not np.isfinite([energy,kin,grad,lp]).all():
                raise ArithmeticError("invalid energy or log amplitude")
            np.testing.assert_allclose(lp,log,rtol=0,atol=1e-7)
        elapsed = time.perf_counter()-t
        rows.append([float(step), float(rate), elapsed, time.process_time()-c])
        if i%8==7 or not warm:
            print(mode,i+1,step,rate,elapsed,file=sys.stderr,flush=True)
    np.testing.assert_allclose(k.logpsi(x)[1],log,rtol=0,atol=1e-7)
    return dict(windows=windows,seed=seed,rows=rows)


if __name__=='__main__':
    k = HK.select(INST,dict(np.load(ROOT/'params/h184b_80.npz')))
    info = dict(threads=int(os.environ['OMP_NUM_THREADS']),columns=['step','rate','wall_s','cpu_s'],
                one=probe(k,'one',128),all=probe(k,'all',32),
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(json.dumps(info,allow_nan=False,separators=(',',':')))
