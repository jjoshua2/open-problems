"""plain.py TRAIN.npz : 4,096 uniform random starts and 1,024 tight clusters with plain Gaussian moves of all electrons (the kind the verifier uses): does any stay trapped?"""
import sys;f=sys.argv[1];sys.argv=['x']
from shared import *
s,p=load(f+'@avg');c=make_cfg(**json.loads(str(s['cfg'])));E=Engine(c,p);L=c.L*c.rs;r=np.random.default_rng(5)
x=r.uniform(size=(5120,c.n,2))@box(c)*c.rs
for i in range(4096,5120):
    m=r.integers(4,c.n+1);j=r.permutation(c.n)[:m];x[i,j]=r.uniform(size=2)@box(c)*c.rs+r.normal(size=(m,2))*c.rs*r.choice([.15,.3,.6])
x=x.reshape(5120,-1);l=E.value(p,x);st=np.full(5120,.3*c.rs);t0=time.time()
for it in range(1,6001):
    y=x+r.normal(size=x.shape)*st[:,None];k=E.value(p,y);a=(np.log(r.uniform(size=5120))<2*(k-l))&np.isfinite(k)
    x[a]=y[a];l[a]=k[a];st*=np.exp((a-.5)*(.3 if it<1500 else 0));st=np.clip(st,1e-4*c.rs,c.rs)
    if it in (300,1000,2000,3000,4500,6000):
        e=E.energy(p,x)[0]/c.n*1e6;md=np.median(e);b=abs(e-md)>bad_(c)/c.n*1e6;print(it,'far off: uniform',b[:4096].sum(),'clusters',b[4096:].sum(),'logpsi median %.1f max %.1f of those far off %s'%(np.median(l),l.max(),np.sort(l[b])[-3:].round(1)),'median step %.3f rs t %.0f'%(np.median(st)/c.rs,time.time()-t0),flush=True)
