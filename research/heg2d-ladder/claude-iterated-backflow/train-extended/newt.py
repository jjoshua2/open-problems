"""newt.py OUT INIT ... : averaged Gauss-Newton steps.
g = <dO (E_L-E)>, S = <dO dO>, H = <grad O . grad O>/2 (equals <dO (H-E) dO> for an eigenstate), read from one random direction per sample.
All batches are kept with weight gam^age; the old gradient is carried to the new parameters with H. Step: d = -(H + (S+lam)/dt)^-1 g"""
from vmc import *
ap=argparse.ArgumentParser();ap.add_argument('out');ap.add_argument('--init',default='');ap.add_argument('--nw',type=int,default=2048);ap.add_argument('--iters',type=int,default=40);ap.add_argument('--dt',type=float,default=.3);ap.add_argument('--lam',type=float,default=1e-2)
ap.add_argument('--gam',type=float,default=.9);ap.add_argument('--floor',type=float,default=.1);ap.add_argument('--nst',type=int,default=16);ap.add_argument('--pool',type=int,default=256);ap.add_argument('--seed',type=int,default=5);ap.add_argument('--clip',type=float,default=.25);ap.add_argument('--step',type=float,default=1.);ap.add_argument('--gmax',type=float,default=.9)
a=ap.parse_args();T0=time.time();f=a.out+'.npz';new=not os.path.exists(f);st=dict(np.load(a.init if new else f,allow_pickle=True))
kw=json.loads(str(st['cfg']));c=make_cfg(**kw);p={k[2:]:np.asarray(v) for k,v in st.items() if k.startswith('p_')};
if os.environ.get('EXT'):
    for k,v in Model(c).extra().items(): p.setdefault(k,v)
keys=sorted(p);R=Runner(c,keys);m4=Model(c,jnp.float32);x=st['x'];mc=float(st['mc']);key=jax.random.PRNGKey(a.seed);it0=0
if len(x)<a.nw: x=np.concatenate([x]*int(np.ceil(a.nw/len(x))))[:a.nw]
A=dict(np.load(a.out+'_acc.npz')) if not new and os.path.exists(a.out+'_acc.npz') else None
if not new: it0=int(st['it']);key=jnp.asarray(st['key'])
def og2(p,x,v):
    def gr(y):
        g=jax.grad(lambda q:m4.logpsi({**p,**q},y)[1])({k:p[k] for k in keys});return jnp.concatenate([g[k].ravel() for k in keys])
    return jax.jvp(gr,(x,),(v,))
OG2=jax.pmap(lambda p,x,v:jax.lax.map(lambda t:og2(p,*t),(x,v)),in_axes=(None,0,0));rng=np.random.default_rng(a.seed+it0);pool=Pool(R,a.pool,a.seed+99) if a.pool else None;xb=x[:0];E=esc(c)
P=flat(p,keys).size;tck=time.time();good=None
if A is None: A=dict(H=np.zeros((P,P)),S=np.zeros((P,P)),g=np.zeros(P),W=0.)
W=float(A['W'])
def ck(it):
    save(f,cfg=json.dumps(kw),x=x,it=it,key=np.asarray(key),prev=np.zeros(1),mc=mc,avg=flat(p,keys),keys=np.array(keys),**{'p_'+k:np.asarray(v) for k,v in p.items()});save(a.out+'_acc.npz',H=A['H'],S=A['S'],g=A['g'],W=W)
if new or a.nw>len(st['x']):
    for _ in range(3): key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,20)
for it in range(it0,a.iters):
    if os.path.exists(a.out+".stop"): break
    key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,a.nst);mc*=np.exp(.3*(ac-.65));t1=time.time();e=R.energy(p,x);t2=time.time()
    O,G=[np.asarray(q,dtype=np.float64).reshape(len(x),-1) for q in OG2(R.f32(p),R.sh(jnp.asarray(x,jnp.float32)),R.sh(jnp.asarray(rng.normal(size=x.shape),jnp.float32)))];t3=time.time()
    med=np.median(e);w=5*np.mean(np.clip(abs(e-med),0,.3*E));ok=abs(e-med)<bad_(c);eok=e[ok];ec=np.where(ok,np.clip(e,med-w,med+w),med+E);N=len(e)
    if good is not None and eok.std()>1.5*good[1]:
        p,_=good;A['g']*=0;W=0;A['H']*=0;A['S']*=0;a.dt*=.5;print('revert, dt',a.dt,flush=True);continue
    good=(p,eok.std())
    if pool is not None: xb=pool.step(p,mc,med)
    Om=O.mean(0);O=O-Om
    if len(xb):
        nb=int(np.ceil(len(xb)/ND)*ND);xp=np.concatenate([xb]*ND)[:nb];Ob=np.asarray(R.og(R.f32(p),R.sh(jnp.asarray(xp,jnp.float32))),dtype=np.float64).reshape(nb,-1)[:len(xb)];O=np.concatenate([O,Ob-Om]);ec=np.concatenate([ec,np.full(len(xb),med+E)])
    g1=O.T@(ec-ec[:N][ok].mean())/N;S1=O.T@O/N;q=np.sum(G*G,1);cl=np.minimum(1,np.sqrt(np.percentile(q,99.5)/q));G=G*cl[:,None];H1=G.T@G/(2*N)
    gam=min(a.gmax,a.gam);cos=0 if W==0 else g1@(sl.solve(A['H']/W+(A['S']/W+a.lam*np.eye(P))/a.dt,A['g']/W,assume_a='pos'))   # overlap of old direction with the fresh gradient: should be positive
    A['H']=gam*A['H']+H1;A['S']=gam*A['S']+S1;A['g']=gam*A['g']+g1;W=gam*W+1
    sc=np.sqrt(np.diag(A['S'])/W+a.floor**2);Hs=A['H']/W/sc[:,None]/sc;Ss=A['S']/W/sc[:,None]/sc;gs=A['g']/W/sc
    M=Hs+Ss/a.dt;M[np.diag_indices(P)]+=a.lam/a.dt;d=-sl.solve(M,gs,assume_a='pos');fac=a.step
    pr=np.sqrt(d@Ss@d);fac=min(fac,a.clip/pr);v=flat(p,keys);l0=np.asarray(R.lp(p,R.sh(x))).ravel()
    for tr in range(6):
        q=unflat(v+fac*d/sc,p,keys);l=(np.asarray(R.lp(q,R.sh(x))).ravel()-l0)[ok];l=l-np.median(l);act=float(np.sqrt(np.mean(np.clip(l,-8*np.median(abs(l)),8*np.median(abs(l)))**2)))
        if act<1.4*fac*pr: break
        fac*=.5
    dv=fac*d/sc;gain=2*dv@A['g']/W+dv@A['H']@dv/W;A['g']=A['g']+A['H']@dv;p=q
    print(f'{it} E {eok.mean()/c.n*1e6:.1f} +- {eok.std()/np.sqrt(N)/c.n*1e6:.1f} bad {(~ok).sum()} pool {len(xb)} sd {eok.std():.4f} acc {ac:.2f} W {W:.1f} model gain {gain/c.n*1e6:.0f} step {fac*pr:.3f}/{act:.3f} fac {fac:.2f} old.new {cos/c.n*1e6:.0f} t {time.time()-T0:.0f} ({t2-t1:.0f},{t3-t2:.0f},{time.time()-t3:.0f})',flush=True)
    if time.time()-tck>240: ck(it+1);tck=time.time()
ck(a.iters)
