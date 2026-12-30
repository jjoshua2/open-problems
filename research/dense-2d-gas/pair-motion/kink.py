# kink.py RUN SCORE.json : repeat the derivative check of a run on the same recorded samples, then with smaller steps
import os,sys,time,json; T='/home/user/pmrun2/train'; sys.path[:0]=[T,'/home/user/pmrun2',os.environ.get('VERIFIER','/home/user/verifier')]
import numpy as np, jax, jax.numpy as jnp; jax.config.update('jax_enable_x64',True)
from qrec_verify import continuum as CT
from model import *
from engine import Engine
import glob
run,sc=sys.argv[1:3]; R=f'/home/user/pmrun2/{run}/'; card=json.load(open(R+sc)); n,nup=114,57
inst=json.load(open('/home/user/pmrun2/inst/114b1.json') if os.path.exists('/home/user/pmrun2/inst/114b1.json') else open('/home/user/inst/114b1.json'))
p={k:np.asarray(v) for k,v in np.load(R+'params.npz').items()}
c=make_cfg(nup=nup,ndn=n-nup,layers=sum(k.startswith('ws') for k in p),K=p['u'].shape[1],npw=p['pw'].shape[0],H=p['b0'].size,rs=1.0)
E=Engine(c,p,'double'); lp=lambda x:E.run(p,x,0)[:2]
fs=sorted(glob.glob(R+sc+'.blocks/smp_*.npz')); B=CT.HEG['block']; xs=np.stack([np.load(f)['x'] for f in fs],1); print('samples',xs.shape,'block',B)
comp=[xs[:,i:i+B][:,::max(1,B//4)] for i in range(0,xs.shape[1],B)]; X=CT.spread_pick(CT._spread(comp),256)
_,_,_,l,g=E.energy(p,X); t=np.asarray(l+g)
import state
f0=state.build(inst); one=jax.jit(lambda Y:jax.lax.map(lambda y:tuple(q[0] for q in f0(p,y[None])),Y))
def fd(x,h):
    d=x.size; Y=np.concatenate([x[None],x+h*np.eye(d),x-h*np.eye(d)]); a,b=(np.asarray(v) for v in one(jnp.asarray(Y))); r=a[1:]*a[0]*np.exp(b[1:]-b[0]); return -.5*(r-1).sum()/h**2
i,k=np.triu_indices(n,1); L=c.L*c.rs; H=1e-4*np.sqrt(np.pi)*c.rs
z=X.reshape(-1,n,2); z=z[:,i]-z[:,k]; z-=L*np.round(z/L); q=np.hypot(z[...,0],z[...,1]); q[:,(i<nup)==(k<nup)]=9; m=q.min(1); o=np.argsort(m); t0=time.time()
print('closest pairs of opposite spin',m[o[:6]]); print('verifier:',next(g['detail'] for g in card['physics_gates'] if g['name']=='kinetic_paths'))
for j in list(o[:3])+[o[100]]: print(f'pair {m[j]:.5f} T {t[j]:.4f}; finite step - T:',' '.join(f'{s:g}h {fd(X[j],s*H)-t[j]:+.5f}' for s in (2,1,.5,.25)),f'({time.time()-t0:.0f} s)',flush=True)
