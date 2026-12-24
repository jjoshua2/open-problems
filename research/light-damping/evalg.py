"""evalg.py STATE.npz [blocks] [last|avg]: energy per electron on fresh walkers, 2048 a block"""
import sys,json,numpy as np
from vmc import *
z=np.load(sys.argv[1],allow_pickle=True);nb=int(sys.argv[2]) if len(sys.argv)>2 else 32;c=make_cfg(**json.loads(str(z['cfg'])));p={k[2:]:z[k] for k in z.files if k.startswith('p_')};keys=[str(k) for k in z['keys']]
if (sys.argv[3] if len(sys.argv)>3 else 'avg')=='avg': p=unflat(z['avg'],p,keys)
R=Runner(c,keys);key=jax.random.PRNGKey(4242);x=start_walkers(c,2048,77);mc=float(z['mc'])
for i in range(15): key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc if i>4 else mc*.2,20)
b=[];v=[];bad=0
for i in range(nb):
    key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,16);e=R.energy(p,x);m=abs(e-np.median(e))<bad_(c);bad+=(~m).sum();b.append(e[m].mean()/c.n*1e6);v.append(e[m].std())
b=np.array(b);print(sys.argv[1],f'E {b.mean():.1f} +- {b.std(ddof=1)/nb**.5:.1f} uHa/el, sd {np.mean(v):.4f} Ha, bad {bad} of {2048*nb}, acc {ac:.2f}',flush=True)
