"""screen.py TRAIN.npz@avg MINUTES OUT : gradient and Gauss-Newton curvature of all numbers, present and extra, in two halves of the samples; resumes"""
from more import *
f,mins,out=sys.argv[1:4];s,p=load(f);c=make_cfg(**json.loads(str(s['cfg'])));E=Engine(c,p);m4=More(c,jnp.float32);q0=m4.zero();qk=list(q0);keys=sorted(p);x=s['x'][:2048];mc=float(s['mc']);cap2=25*(5/c.rs)**1.55;rng=np.random.default_rng(int(time.time()))
def og(p,x,v):
    def gr(y):
        a,b=jax.grad(lambda t:m4.logext(t[0],t[1],y))((p,{k:jnp.asarray(q0[k],jnp.float32) for k in qk}));return jnp.concatenate([a[k].ravel() for k in keys]+[b[k].ravel() for k in qk])
    return jax.jvp(gr,(x,),(v,))
nd=jax.local_device_count();OG=jax.pmap(lambda p,x,v:jax.lax.map(lambda t:og(p,*t),(x,v)),in_axes=(None,0,0));sh=lambda z:jnp.asarray(z,jnp.float32).reshape(nd,-1,z.shape[1]);p4={k:jnp.asarray(v,jnp.float32) for k,v in p.items()}
P0=sum(p[k].size for k in keys);lab=np.concatenate([np.full(P0,-1)]+[np.full(q0[k].size,i) for i,k in enumerate(qk)]);P=len(lab);acc=[dict(H=np.zeros((P,P)),S=np.zeros((P,P)),g=np.zeros(P),n=0,e=0.) for _ in range(2)];it=0
if os.path.exists(out):
    d=np.load(out);acc=[{k:d[f'{k}{i}'] for k in acc[0]} for i in (0,1)];it=int(d['it']);x=d['x']
T=time.time();x,_=E.sample(p,x,mc,60,cap2,int(T)%10**6)
while time.time()-T<60*float(mins):
    x,ac=E.sample(p,x,mc,24,cap2,int(time.time()*100)%10**8);e=E.energy(p,x)[0];t=time.time();O,G=[np.asarray(z,dtype=np.float64).reshape(len(x),-1) for z in OG(p4,sh(x),sh(rng.normal(size=x.shape)))]
    med=np.median(e);w12=12*np.median(abs(e-med));ok=np.isfinite(O).all(1)&np.isfinite(G).all(1)&(abs(e-med)<w12);O,G,e=O[ok],G[ok],e[ok];O=O-O.mean(0);sd=1.48*np.median(abs(e-med));w=np.clip(e,med-6*sd,med+6*sd);qn=(G*G).sum(1);G=G*np.minimum(1,np.sqrt(np.percentile(qn,99.5)/qn))[:,None]
    a=acc[it%2];a['g']=a['g']+O.T@(w-w.mean());a['S']+=O.T@O;a['H']+=.5*G.T@G/c.rs**0;a['n']=a['n']+len(e);a['e']=a['e']+e.sum();it+=1
    print(it,'%.0f s, gradients %.0f s'%(time.time()-T,time.time()-t),'left out',(~ok).sum(),[round(float(a['e']/max(a['n'],1)/c.n*1e6),1) for a in acc],flush=True)
    if it%4==0: np.savez(out+'.tmp.npz',lab=lab,names=np.array(qk),it=it,x=x,n_el=c.n,**{f'{k}{i}':a[k] for i,a in enumerate(acc) for k in a});os.replace(out+'.tmp.npz',out)
