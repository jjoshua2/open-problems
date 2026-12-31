"""likeh.py STATE.npz SAMPLES.npz OUT.npz MAX: joint motion W and one electron twice S for pairs of equal spin (4 x 10 radial functions, on the determinants), true H on every one of them by automatic differentiation.
Columns: psi, 40 functions, spin-0 part (1 - S^2/6) psi"""
import os,sys,json,time
LANES=4; os.environ['XLA_FLAGS']=f'--xla_force_host_platform_device_count={LANES} --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'; os.environ['JAX_PLATFORMS']='cpu'
HERE='/home/user/open-problems/qmbl-heg2d-pair-motion'; sys.path[:0]=[HERE+'/train',HERE]
from vmc import *; from engine import Engine,SpinZero
import numpy as np,jax,jax.numpy as jnp
from concurrent.futures import ThreadPoolExecutor
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
n,rs,nu=c.n,c.rs,c.nup; A=np.load(sys.argv[2]); m=int(sys.argv[4]); x=A['x'][:m]; w=A['w'][:m]; E=Engine(c,p,'double'); Z=SpinZero(E,1/6)
t=open('forecast_like_motion.py').read(); new=t[t.index("new = '''")+9:]; new=new[:new.index("'''")]
src=open(HERE+'/state.py').read(); a="            sign, logabs = sign * jnp.sign(q), logabs + jnp.log(jnp.abs(q))\n"; assert src.count(a)==1
src=src.replace(a,"            return jnp.concatenate([jnp.array([logabs, q]), news(x.reshape(n, 2) / rs, X)])\n"); i=src.index("    def spin_zero(p, x):"); src=src[:i]+new+src[i:]
i=src.index("    def apply_fn(params, x):"); src=src[:i]+"    return single\n"; mod={'__name__':'probe'}; exec(compile(src,'probe','exec'),mod); F=mod['build'](dict(params=dict(N_up=nu,N_dn=n-nu,rs=rs))); eye=jnp.eye(2*n).reshape(-1,4,2*n)
def one(q,x):
    G=lambda z:F(q,z); v0=G(x)
    def d(v): return jax.jvp(lambda z:jax.jvp(G,(z,),(v,))[1],(x,),(v,))
    d1,d2=jax.lax.map(jax.vmap(d),eye); d1,d2=d1.reshape(2*n,-1),d2.reshape(2*n,-1); gl,ll=d1[:,0],d2[:,0].sum()
    return v0,d2[:,1:].sum(0)+2*gl@d1[:,1:]+v0[1:]*(ll+gl@gl)
g=jax.jit(jax.vmap(one,(None,0)))
def terms(x):
    parts=np.array_split(np.arange(len(x)),max(1,len(x)//16))
    def lane(k):
        q=jax.device_put({a:jnp.asarray(b) for a,b in p.items()},jax.devices()[k]); return {i:[np.asarray(a) for a in g(q,jax.device_put(jnp.asarray(x[parts[i]]),jax.devices()[k]))] for i in range(k,len(parts),LANES)}
    r={}
    with ThreadPoolExecutor(LANES) as pool:
        for a in pool.map(lane,range(LANES)): r.update(a)
    return [np.concatenate([r[i][j] for i in range(len(parts))]) for j in (0,1)]
FF=[];HH=[];t0=time.time()
for a in range(0,m,512):
    y=x[a:a+512]; l,sg=E.run(p,y,0)[:2]; o=E.energy(p,y); V=o[0]-o[3]-o[4]; v,lap=terms(y); q=v[:,1:2]; f=v[:,1:]/q; h=-.5*lap/q+V[:,None]*f
    l0,s0=Z.run(p,y)[:2]; r=sg*s0*np.exp(l0-l); e0=np.concatenate([Z.energy(p,y[i:i+128])[0] for i in range(0,len(y),128)]); FF.append(np.c_[f,r]); HH.append(np.c_[h,r*e0])
    print(a,round(time.time()-t0),'check',abs(h[:,0]-o[0]).max(),flush=True); np.savez(sys.argv[3],f=np.concatenate(FF),h=np.concatenate(HH),w=w[:a+len(y)],n=n)
