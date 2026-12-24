import sys, time, resource
sys.path.insert(0, "/workspace/c01_58_90")
import numpy as np, jax, jax.numpy as jnp
from common import *
import energy_defs
n=90
la, cell, ew, fn, params = baseline(n)
L=float(cell.A[0,0])
F=energy_defs.make_F(n,'stack')
lp={'base': jax.jit(jax.vmap(lambda x: la(x)[0])), 'stack': jax.jit(jax.vmap(lambda x: la(x)[0] + F(x)))}
S=np.load('walk90_all_base/samples.npz'); X=S['X']; LP=S['lp']
rng=np.random.default_rng(5)
def lat(nx, ny, shear):
    pts=[]
    for j in range(ny):
        for i in range(nx):
            pts.append([(i + 0.5*(j%2))/nx + shear*j/ny, j/ny])
    return np.array(pts)%1.0
cands=[(nx,n//nx) for nx in range(1,n+1) if n%nx==0]
print(cands)
res=[]
for nx,ny in cands:
    for shear in np.linspace(0,1,nx,endpoint=False):
        P=lat(nx,ny,shear)*L
        d=P[:,None]-P[None]; d=d-L*np.round(d/L); r=np.sqrt((d**2).sum(-1)); np.fill_diagonal(r,1e9)
        res.append((r.min(), nx, ny, shear))
res.sort(reverse=True)
for rr in res[:8]:
    _,nx,ny,shear=rr
    P=lat(nx,ny,shear)*L
    v={tg: [round(float(f(jnp.asarray(((P+rng.uniform(0,L,2))%L).ravel()[None]))[0]),1) for _ in range(1)] for tg,f in lp.items()}
    print(nx,ny,round(shear,3),'minnn',round(rr[0],1), v, flush=True)
# random crystal-like: take best chain and see
print('rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
