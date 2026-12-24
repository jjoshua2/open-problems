"""screen.py STATE MINUTES OUT : how much energy each kind of extra term could give, from the gradient and the Gauss-Newton curvature at the present state.
Two halves of the samples: the step is chosen on one and judged on the other."""
from vmc import *
from ext import *
f,mins,out=sys.argv[1:4];s=dict(np.load(f,allow_pickle=True));c=make_cfg(**json.loads(str(s['cfg'])));p={k[2:]:np.asarray(v) for k,v in s.items() if k.startswith('p_')};keys=sorted(p);R=Runner(c,keys)
NV,GAP=int(os.environ.get('NV',4)),int(os.environ.get('GAP',16));m4=Ext(c,jnp.float32,nvs=NV,gap=GAP);q0=m4.zero();qk=list(q0);x=s['x'][:2048];mc=float(s['mc']);key=jax.random.PRNGKey(77);rng=np.random.default_rng(7)
def og(p,x,v):
    def gr(y):
        a,b=jax.grad(lambda t:m4.logext({**p,**t[0]},t[1],y))(({k:p[k] for k in keys},{k:jnp.asarray(q0[k],jnp.float32) for k in qk}));return jnp.concatenate([a[k].ravel() for k in keys]+[b[k].ravel() for k in qk])
    return jax.jvp(gr,(x,),(v,))
OG=jax.pmap(lambda p,x,v:jax.lax.map(lambda t:og(p,*t),(x,v)),in_axes=(None,0,0))
P0=sum(p[k].size for k in keys);lab=np.concatenate([np.full(P0,-1)]+[np.full(q0[k].size,i) for i,k in enumerate(qk)]);P=len(lab);acc=[dict(H=np.zeros((P,P)),S=np.zeros((P,P)),g=np.zeros(P),n=0,e=0.) for _ in range(2)];T=time.time();it=0
while time.time()-T<60*float(mins):
    key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,16);e=R.energy(p,x);t=time.time();O,G=[np.asarray(z,dtype=np.float64).reshape(len(x),-1) for z in OG(R.f32(p),R.sh(jnp.asarray(x,jnp.float32)),R.sh(jnp.asarray(rng.normal(size=x.shape),jnp.float32)))]
    if it==0: print('one batch of gradients',time.time()-t,'bad',(~np.isfinite(O).all(1)).sum(),flush=True)
    ok=np.isfinite(O).all(1)&np.isfinite(G).all(1)&(abs(e-np.median(e))<bad_(c));O,G,e=O[ok],G[ok],e[ok];O=O-O.mean(0);w=np.clip(e,np.median(e)-4*e.std(),np.median(e)+4*e.std());qn=(G*G).sum(1);G=G*np.minimum(1,np.sqrt(np.percentile(qn,99.5)/qn))[:,None]
    a=acc[it%2];a['g']+=O.T@(w-w.mean());a['S']+=O.T@O;a['H']+=.5*G.T@G;a['n']+=len(e);a['e']+=e.sum();it+=1
    if it%4==0: np.savez(out,lab=lab,names=np.array(qk),**{f'{k}{i}':a[k] for i,a in enumerate(acc) for k in a});print(it,time.time()-T,[round(a['e']/a['n']/c.n*1e6,1) for a in acc],flush=True)
