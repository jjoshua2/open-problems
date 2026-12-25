"""factor.py START.npz SOURCE.npz OUT.npz : sets the size of the pair terms of a carried start so that 1 + their sum has the median it has in the trained source.
The sum grows with the number of pairs; carry.py estimates its mean, this measures it (512 walkers, three rounds)"""
import sys; sys.path[:0]=['/home/claude/pm/qmbl-heg2d-pair-motion/train','/home/claude/pm/qmbl-heg2d-pair-motion']
from shared import *
PAIRS=('f0','f2','e0','e2','cl','cq')
def fac(c,p,x):
    m=Model(c);p={k:jnp.asarray(v) for k,v in p.items()};off={**p,**{k:0*p[k] for k in PAIRS if k in p}}
    (s1,a1),(s2,a2)=jax.jit(jax.vmap(lambda y:(m.logpsi(p,y),m.logpsi(off,y))))(jnp.asarray(x));return np.asarray(s1*s2*jnp.exp(a1-a2))
s,p=load(sys.argv[2]+'@avg');c=make_cfg(**json.loads(str(s['cfg'])));F=np.median(f:=fac(c,p,s['x'][:512]));print('source: factor median %.3f, sd %.3f, other sign %.4f'%(F,f.std(),(f<0).mean()),flush=True)
s,p=load(sys.argv[1]);c=make_cfg(**json.loads(str(s['cfg'])));cap2=25*(5/c.rs)**1.55;mc=float(s['mc']) if 'mc' in s else 2.2*(26/c.n)**.89*c.rs/10
x=np.asarray(s['x'],float)[:512]
for i in range(4):
    E=Engine(c,p);x,a=E.sample(p,x,mc,400 if i==0 else 150,cap2,50+i);f=fac(c,p,x);m=np.median(f);e=E.energy(p,x)[0]/c.n*1e6
    print('round %d: factor median %.3f, sd %.3f, other sign %.4f, energy median %.0f, acc %.2f'%(i,m,f.std(),(f<0).mean(),np.median(e),a),flush=True)
    if i==3 or abs(m-F)<.03*abs(F): break
    new=F-(m-1)          # c + X = F with X = m - 1 in units where the constant is 1
    p={**p,**{k:p[k]/new for k in PAIRS if k in p}};print('   pair terms divided by %.3f'%new)
np.savez(sys.argv[3],**{k:v for k,v in s.items() if not k.startswith('p_') and k not in('x','mc','avg','keys','prev')},x=s['x'],mc=mc,**{'p_'+k:v for k,v in p.items()})
