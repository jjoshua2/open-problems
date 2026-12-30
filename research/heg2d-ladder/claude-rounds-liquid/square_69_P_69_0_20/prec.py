"""prec.py TRAINER_STATE ROWS: compiled engine (double) against the packaged JAX state on identical rows: relative log amplitude, sign, drift, kinetic energy; ordinary and crowded rows"""
import sys,os
sys.path.insert(0,'/home/claude/cr57/train');os.chdir('/home/claude/cr57/train');f,N=sys.argv[1],int(sys.argv[2]);sys.argv=['x']
from train import *
import state as ST, jax, jax.numpy as jnp, hashlib, subprocess
s,i,p=load(f);E=Engine(i,p,'double');n=E.n;rs=float(i['params']['rs'])
rng=np.random.default_rng(3);x=rng.uniform(size=(N,n*E.dim))*E.cell.box.max()*rs if 'x' not in s else np.array(s['x'][:N]);x,_,a=E.sample(p,x,float(s['tau']) if 'tau' in s else 1.0,400 if 'x' not in s else 20,5)
y=x[:4].copy().reshape(4,n,-1);
for k in range(4): m=[4,9,17,n][k]; c=y[k,0].copy(); d,_=E.cell.nearest((y[k,:m]-c)/rs,np) if False else ((y[k,:m]-c)/rs,0); y[k,:m]=c+rng.normal(size=(m,E.dim))*rs*0.8
X=np.concatenate([x,y.reshape(4,-1)]);la,sg,g,_=E.run(p,X,1);e=E.energy(p,X)
F=ST.build(i);P={k:jnp.asarray(v) for k,v in p.items()}
L=lambda z:F(P,z[None])[1][0];sj,lj=map(np.asarray,F(P,X));G=jax.jit(jax.grad(L));H=jax.jit(lambda z:sum(jax.jvp(jax.grad(L),(z,),(v,))[1]@v for v in ()) )
def lap(z):
    f=jax.grad(L);return jax.lax.map(lambda v:jax.jvp(f,(z,),(v,))[1]@v,jnp.eye(z.size)).sum()
lap=jax.jit(lap);gj=np.array([G(z) for z in X]);tj=np.array([-(float(lap(z))+float(np.sum(gj[k]**2)))/2 for k,z in enumerate(X)])
d=la-lj;d-=np.median(d);print('rows',len(X),'(last 4 crowded); log spread',abs(d).max(),'signs',(sg==sj).all() or (sg==-sj).all())
scale=np.abs(gj).max();r=min(abs(g*q-gj).max()/scale for q in(1,1/rs,rs));print('drift, relative',r)
te=-(e[3]+e[4])/2/rs**2;print('kinetic, uHa per electron: largest difference',abs(te-tj).max()/n*1e6,'on ordinary rows',abs(te-tj)[:N].max()/n*1e6)
