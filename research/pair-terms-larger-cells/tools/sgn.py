import sys,json;sys.path[:0]=['/home/user/pm6','/home/user/pm6/train','/home/user/r58/ver']
import numpy as np,jax,jax.numpy as jnp;jax.config.update('jax_enable_x64',True)
import state
for cell in sys.argv[1:]:
    F='/home/user/pw/c/%s/'%cell
    f=state.build(json.load(open('/home/user/pw/i%s.json'%cell)));p=dict(np.load(F+'params.npz'))
    x=np.load(F+'train.npz')['x'][:512].astype(float); q={k:v for k,v in p.items() if k not in('f0','f2','e0','e2','cl','cq')}
    g=jax.jit(lambda v,y:jax.lax.map(lambda z:tuple(a[0] for a in f(v,z[None])),y))
    s,l=g(p,x);t,m=g(q,x); r=np.asarray(s*t*jnp.exp(l-m)); print(cell,'1+x: mean %.2f median %.2f sd %.2f, negative %.1f%%'%(r.mean(),np.median(r),r.std(),100*(r<0).mean()),flush=True)
