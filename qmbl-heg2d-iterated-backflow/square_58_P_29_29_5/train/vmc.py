"""usage: vmc.py OUT --layers 1 --keys all|classic --iters N --tau T ... ; resumes from OUT.npz"""
import os
os.environ.setdefault('XLA_FLAGS','--xla_force_host_platform_device_count=%s --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'%os.environ.get('NDEV','4'))
import sys,time,json,argparse,numpy as np,jax,jax.numpy as jnp,scipy.linalg as sl
from model import *
ND=jax.local_device_count()
def flat(p,keys): return np.concatenate([np.asarray(p[k]).ravel() for k in keys])
def unflat(v,p,keys):
    q=dict(p);o=0
    for k in keys: s=np.shape(p[k]);n=int(np.prod(s));q[k]=np.asarray(v[o:o+n]).reshape(s);o+=n
    return q
class Runner:
    def __init__(s,cfg,keys):
        s.c=cfg;s.m=Model(cfg);s.keys=keys;L=cfg.L*cfg.rs;m=s.m
        m4=Model(cfg,jnp.float32);s.f32=lambda t:jax.tree.map(lambda a:jnp.asarray(a,jnp.float32),t);vg=jax.value_and_grad(lambda x,p:m4.logpsi(p,x)[1])
        def lim(v,tau):
            v2=jnp.sum(v*v);return v/jnp.sqrt(1+v2/25)      # cap on the whole vector: near a node every component is large
        def chain(p,x,key,tau,nst):
            la,g=vg(x,p)
            def step(st,k):
                x,la,g=st;k1,k2=jax.random.split(k)
                f=lim(g,tau);y=x+tau*f+jnp.sqrt(tau)*jax.random.normal(k1,x.shape,x.dtype)
                lb,h=vg(y,p);b=lim(h,tau)
                lq=(-jnp.sum((x-y-tau*b)**2)+jnp.sum((y-x-tau*f)**2))/(2*tau)
                a=jnp.log(jax.random.uniform(k2,dtype=x.dtype))<2*(lb-la)+lq
                pick=lambda u,v:jnp.where(a,u,v)
                return (pick(y,x),pick(lb,la),pick(h,g)),a
            (x,la,g),a=jax.lax.scan(step,(x,la,g),jax.random.split(key,nst))
            return x-L*jnp.floor(x/L),jnp.mean(a)
        s.move=jax.pmap(lambda p,x,k,tau,nst:jax.lax.map(lambda t:chain(p,t[0],t[1],tau,nst),(x,k)),in_axes=(None,0,0,None,None),static_broadcasted_argnums=4)
        ef=eloc_fn(m)
        s.el=jax.pmap(lambda p,x:jax.lax.map(lambda y:ef(p,y),x),in_axes=(None,0))
        def og(p,x):
            g=jax.grad(lambda q:m4.logpsi({**p,**q},x)[1])({k:p[k] for k in keys})
            return jnp.concatenate([g[k].ravel() for k in keys])
        s.og=jax.pmap(lambda p,x:jax.lax.map(lambda y:og(p,y),x),in_axes=(None,0))
        s.lp=jax.pmap(lambda p,x:jax.lax.map(lambda y:m.logpsi(p,y)[1],x),in_axes=(None,0))
    def sh(s,x): return x.reshape(ND,-1,*x.shape[1:])
    def sample(s,p,x,key,tau,nst):
        k=jax.random.split(key,len(x));y,a=s.move(s.f32(p),s.sh(jnp.asarray(x,jnp.float32)),s.sh(k),jnp.float32(tau),nst)
        return np.asarray(y,dtype=np.float64).reshape(x.shape),float(np.mean(a))
    def energy(s,p,x): e,l=s.el(p,s.sh(x));return np.asarray(e).ravel()
def start_walkers(c,nw,seed):
    r=np.random.default_rng(seed);k=int(np.ceil(np.sqrt(c.n)));g=np.stack(np.meshgrid(range(k),range(k)),-1).reshape(-1,2)
    out=[]
    for _ in range(nw):
        q=g[r.permutation(len(g))[:c.n]];out.append(((q+.5+.15*r.normal(size=(c.n,2)))*c.L/k%c.L*c.rs).ravel())
    return np.array(out)
def save(f,**k):
    np.savez(f+'.tmp.npz',**k);os.replace(f+'.tmp.npz',f)
def classic_keys(c): return ['u','pw','pwb','eta0']
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('out');ap.add_argument('--cfg',default='{}');ap.add_argument('--keys',default='all')
    ap.add_argument('--init');ap.add_argument('--iters',type=int,default=100);ap.add_argument('--nw',type=int,default=2048);ap.add_argument('--nst',type=int,default=12)
    ap.add_argument('--dtau',type=float,default=1.);ap.add_argument('--lam',type=float,default=1e-3);ap.add_argument('--mu',type=float,default=.9);ap.add_argument('--clip',type=float,default=.3)
    ap.add_argument('--floor',type=float,default=.05);ap.add_argument('--useavg',type=int,default=1);ap.add_argument('--ema',type=float,default=.95);ap.add_argument('--lam0',type=float,default=.1);ap.add_argument('--newscale',type=float,default=.05);ap.add_argument('--mc',type=float,default=.6);ap.add_argument('--seed',type=int,default=0);ap.add_argument('--burn',type=int,default=200);ap.add_argument('--tmax',type=float,default=540);ap.add_argument('--decay',type=float,default=1e9)
    a=ap.parse_args();T0=time.time();f=a.out+'.npz';kw=json.loads(a.cfg)
    st=dict(np.load(f,allow_pickle=True)) if os.path.exists(f) else None
    if st is not None: kw=json.loads(str(st['cfg']))
    c=make_cfg(**kw);p=init_params(c,a.seed)
    if st is not None: p={k[2:]:v for k,v in st.items() if k.startswith('p_')}
    elif a.init:
        q=np.load(a.init,allow_pickle=True)
        for k in p:
            if 'p_'+k in q and q['p_'+k].shape==p[k].shape: p[k]=q['p_'+k]
            else:
                print('new',k,end=' ')
                if k[:2] in ('uh','cv'): p[k]=p[k]*a.newscale
    keys=classic_keys(c) if a.keys=='classic' else sorted(p);R=Runner(c,keys);it0=0;key=jax.random.PRNGKey(a.seed+1);prev=np.zeros(flat(p,keys).size);sc=None;mc=a.mc;avg=flat(p,keys);
    if st is not None and st['prev'].size==prev.size: x=st['x'];it0=int(st['it']);key=jnp.asarray(st['key']);prev=st['prev'];mc=float(st['mc']);avg=st['avg']
    else:
        x=np.load(a.init,allow_pickle=True)['x'] if a.init else start_walkers(c,a.nw,a.seed)
        if len(x)<a.nw: x=np.concatenate([x]*int(np.ceil(a.nw/len(x))))[:a.nw]
        if a.init and a.useavg:
            q=np.load(a.init,allow_pickle=True);kk=[str(k) for k in q['keys']]
            if kk==keys: p=unflat(q['avg'],p,keys);avg=flat(p,keys);print('start from average')
        for i in range(a.burn//20):
            key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,20);mc*=np.exp(ac-.65)
        print('burn acc',ac,'tau',mc,'t',time.time()-T0,flush=True)
    def ck(it): save(f,cfg=json.dumps(kw),x=x,it=it,key=np.asarray(key),prev=prev,mc=mc,avg=avg,keys=np.array(keys),**{'p_'+k:np.asarray(v) for k,v in p.items()})
    tck=time.time();good=None;nrev=0;lam=a.lam0
    for it in range(it0,a.iters):
        key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,a.nst);mc*=np.exp(.3*(ac-.65));t1=time.time()
        e=R.energy(p,x);t2=time.time();O=np.asarray(R.og(R.f32(p),R.sh(jnp.asarray(x,jnp.float32))),dtype=np.float64).reshape(len(x),-1);t3=time.time()
        med=np.median(e);w=5*np.mean(abs(e-med));ec=np.clip(e,med-w,med+w);N=len(e)
        if good is not None and ec.std()>1.6*good[3]:
            p,x,prev,_=good;prev=0*prev;a.dtau*=.7;print('revert, dtau',a.dtau,'sd',ec.std(),flush=True);good=(p,x,prev,ec.std() if nrev>3 else good[3]);nrev+=1;continue
        good=(p,x,prev,ec.std());nrev=0
        O=O-O.mean(0);sd=np.sqrt((O**2).mean(0)+a.floor**2);sc=sd if sc is None else np.maximum(.9*sc+.1*sd,sd);O=O/sc/np.sqrt(N)
        ep=-(ec-ec.mean())/np.sqrt(N);y=a.mu*prev*sc;Tm=O@O.T;v=flat(p,keys);l0=np.asarray(R.lp(p,R.sh(x))).ravel()
        for tr in range(8):           # accept a step only if log psi really moves as the linear model says
            M=Tm.copy();M[np.diag_indices(N)]+=lam;d=O.T@sl.solve(M,ep-O@y,assume_a='pos')+y
            lr=a.dtau/(1+it/a.decay);nm=lr*np.linalg.norm(O@d);lr*=min(1,a.clip/nm);q=unflat(v+lr*d/sc,p,keys)
            l=np.asarray(R.lp(q,R.sh(x))).ravel()-l0;l=l-np.median(l);act=float(np.sqrt(np.mean(np.clip(l,-8*np.median(abs(l)),8*np.median(abs(l)))**2)));pr=lr*np.linalg.norm(O@d)
            if act<1.4*pr and np.percentile(abs(l),99)<5*pr: break
            lam*=3;y=y*.5
        else: q=p;act=0.
        if tr==0: lam=max(a.lam,lam*.8)
        prev=d/sc;p=q;v=flat(p,keys);avg=a.ema*avg+(1-a.ema)*v
        print(f'{it} E {e.mean()/c.n*1e6:.1f} +- {e.std()/np.sqrt(N)/c.n*1e6:.1f} sd {ec.std():.4f} acc {ac:.2f} mc {mc:.3f} nm {pr:.3f}/{act:.3f} lam {lam:.1e} t {time.time()-T0:.0f} ({t2-t1:.1f},{t3-t2:.1f},{time.time()-t3:.1f})',flush=True)
        if time.time()-tck>120: ck(it+1);tck=time.time()
        if time.time()-T0>a.tmax: it+=1;break
    else: it=a.iters
    ck(it)
