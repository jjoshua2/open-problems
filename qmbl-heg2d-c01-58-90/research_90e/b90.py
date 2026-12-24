import sys, os, time, resource
sys.path.insert(0, "/workspace/c01_58_90")
import numpy as np, jax, jax.numpy as jnp
from common import *
import energy_defs
n=90
t=time.time()
la, cell, ew, fn, params = baseline(n)
L=float(cell.A[0,0]); print('L',L,'load',time.time()-t, flush=True)
tags=['frozen_half','frozen','stack','stack_half']
Fs={tg: energy_defs.make_F(n, tg) for tg in tags}
lp={tg: jax.jit(jax.vmap(lambda x, F=Fs[tg]: la(x)[0] + F(x))) for tg in tags}
lp['base']=jax.jit(jax.vmap(lambda x: la(x)[0]))
rng=np.random.default_rng(1)
def tri(rng, nch, a=1.0, c=1.0, jit=0.0):
    # triangular lattice, n_side x n_side with 2 spins? just place n points on triangular lattice
    # find grid
    best=None
    for nx in range(1, n+1):
        if n % nx == 0:
            ny = n // nx
            best=(nx,ny)
    # choose nx close to sqrt(n)
    cands=[(nx, n//nx) for nx in range(1,n+1) if n%nx==0]
    nx,ny=min(cands,key=lambda p: abs(p[0]-p[1]*np.sqrt(3)/2*1.0)+abs(p[0]*p[1]-n))
    pts=[]
    for j in range(ny):
        for i in range(nx):
            pts.append([(i + 0.5*(j%2))/nx, j/ny])
    pts=np.array(pts)*L
    X=[]
    for ch in range(nch):
        P=pts.copy()
        # random rotation? skip; random shift
        P = P + rng.uniform(0, L, 2)
        if jit>0: P = P + rng.normal(0, jit, P.shape)
        if c!=1.0:
            ctr=P.mean(0); P = ctr + c*(P-ctr)
        X.append(P.ravel() % L)
    return np.array(X)
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, flush=True)
for name, X in [('uniform', rng.uniform(0,L,(4,n*2))), ('tri', tri(rng,4)), ('tri_jit3', tri(rng,4,jit=3.0)), ('tri_c0.5', tri(rng,4,c=0.5)), ('tri_c0.25', tri(rng,4,c=0.25))]:
    for tg in ['base']+tags:
        t=time.time(); v=np.asarray(lp[tg](jnp.asarray(X))); 
        print(name, tg, np.round(v,1), 'sec', round(time.time()-t,1), 'rss', round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024), flush=True)
