import os,sys,json
os.environ.setdefault("JAX_PLATFORMS","cpu"); os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE","false")
os.environ.setdefault("JAX_COMPILATION_CACHE_DIR",os.path.expanduser("~/workspace/qmbl-crowd-verify-e32721b/jaxcache"))
sys.path.insert(0,os.path.expanduser("~/workspace/qmbl-crowd-verify-e32721b"))
import numpy as np,jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as jnp
from crowd import make_variant
n=74; rounds=8; nc=32
cfgs=np.load(os.path.expanduser("~/workspace/qmbl-q03-crowding74/crowd74_fresh.npz"))["cfgs"][:rounds*nc]
part=np.load(os.path.expanduser("~/workspace/qmbl-q03-crowding74/crowd74_eloc_partial.npz"))
E=part["fd"][:rounds*nc].real.reshape(rounds,nc)/n*1e6
fs={v:make_variant(n,v,xp=jnp) for v in ('ext','lowq','crowd')}
grads={v:jax.jit(jax.vmap(jax.grad(lambda x,v=v: fs[v](x)[1]))) for v in fs}
vals=jax.jit(jax.vmap(lambda x: jnp.stack([fs[v](x)[1] for v in ('ext','lowq','crowd')]+[fs[v](x)[0] for v in ('ext','lowq','crowd')])))
Lv=[];G={v:[] for v in fs}
for i in range(0,len(cfgs),32):
    xb=jnp.asarray(cfgs[i:i+32].reshape(32,-1)); Lv.append(np.array(vals(xb)))
    for v in fs: G[v].append(np.array(grads[v](xb)))
    print(i+32,flush=True)
Lv=np.concatenate(Lv).reshape(rounds,nc,6)
for v in fs: G[v]=np.concatenate(G[v]).reshape(rounds,nc,-1)
np.savez(os.path.expanduser("~/workspace/qmbl-q03-crowding74/paired_q03.npz"),E=E,L=Lv,**{f"G_{v}":G[v] for v in fs})
def jack(fn):
    full=fn(np.arange(nc)); jk=np.array([fn(np.array([c for c in range(nc) if c!=j])) for j in range(nc)])
    return float(full),float(np.sqrt((nc-1)/nc*np.sum((jk-jk.mean())**2)))
res=dict(n=n,seed=20261298,rounds=rounds,nchains=nc,E_crowd=jack(lambda ch:E[:,ch].mean()),eloc_std=float(E.std()))
K=5e5/n
for j,v in enumerate(('ext','lowq')):
    u=Lv[:,:,j]-Lv[:,:,2]; kin=K*((G[v]-G['crowd'])**2).sum(-1); y=E+kin
    def est(ch,u=u,y=y):
        uu=u[:,ch]; w=np.exp(2*(uu-uu.mean())); return float((w*y[:,ch]).sum()/w.sum())
    gain=jack(lambda ch:est(ch)-E[:,ch].mean())
    w=np.exp(2*(u-u.mean())); ess=float(w.sum()**2/(w*w).sum()/w.size)
    res[v]=dict(gain=gain,ess=ess,sign_agree=float((Lv[:,:,3+j]*Lv[:,:,5]>0).mean()))
# combine with prior estimators vs ext: fresh16 1.525+-2.651, alt 4.144+-2.052, extbank -0.001+-3.389
prior=[(1.525,2.651),(4.144,2.052),(-0.001,3.389)]
allest=prior+[tuple(res['ext']['gain'])]
for name,ests in [('prior',prior),('combined',allest)]:
    w=np.array([1/s**2 for _,s in ests]); m=np.array([a for a,_ in ests])
    res[name]=dict(gain=float((w*m).sum()/w.sum()),se=float(np.sqrt(1/w.sum())))
res['combined']['z']=res['combined']['gain']/res['combined']['se']
print(json.dumps(res,indent=1))
json.dump(res,open(os.path.expanduser("~/workspace/qmbl-q03-crowding74/result_q03.json"),"w"),indent=1)
