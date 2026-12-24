# energy of the packaged 58/50 state and its difference to the refitted one, from refit samples resampled by the exact weight ratio.
# python pack_is.py RUN THIN NRES PART NPART ; parts run side by side and are joined by pack_join.py
import sys,glob,types,time;sys.path[:0]=['/home/user/work','/home/user/r58/k','/home/user/r58/ver'];import os;os.chdir('/home/user/work')
import numpy as np,core,eg,jax,jax.numpy as jnp
from qrec_verify import continuum as C
run,thin,nres,part,npart=sys.argv[1],*map(int,sys.argv[2:]);K='/mnt/project-files/heg2d-58b50/58b50/';t=time.time()
inst,f,par=core.load('square_58_P_29_29_50');g=eg.load('58b50');eg.coefs(g,'58b50',K+'final.npz');lp=jax.jit(lambda y:f(par,y)[1])
Z=[np.load(q) for q in sorted(glob.glob(f'/home/user/r58/runs/58b50/{run}/b*.npz'))][part::npart];X=np.concatenate([z['X'][::thin] for z in Z]).reshape(-1,116).astype(float);E=np.concatenate([z['E'][::thin] for z in Z]).ravel()
v=[g.logpsi(x) for x in X];a=np.array([q[0] for q in v]);Y=np.array([q[1] for q in v]);b=np.concatenate([np.asarray(lp(jnp.asarray(Y[i:i+256]))) for i in range(0,len(Y),256)])
d=2*(b-a);w=np.exp(d-d.max());p=w/w.sum();print(part,'samples',len(d),'ESS',(1/(p@p)).round(0),'largest share',p.max().round(4),f'{time.time()-t:.0f}s',flush=True)
u=(np.random.default_rng(part).random()+np.arange(nres))/nres;ix=np.searchsorted(np.cumsum(p),u).clip(0,len(p)-1);uq,ct=np.unique(ix,return_counts=True)
cell=C.make_cell(2,'square',29,29,50.);ew=C.Ewald.build(cell.A);el=jax.jit(C.local_energy_parts_fn(types.SimpleNamespace(apply=lambda v,x:f(v,x)),par,cell,ew,'fdpsi'));e=[]
for i in range(0,len(uq),8):
    q=Y[uq[i:i+8]];m=len(q);q=np.concatenate([q,np.repeat(q[-1:],8-m,0)]);e.append(np.real(np.asarray(el(jnp.asarray(q))[0])).ravel()[:m]*1e6/58)
e=np.concatenate(e);np.savez(f'/home/user/r58/pack_{run}_{part}.npz',e=e,ct=ct,d=d,E=E);m=(ct@e)/ct.sum();print(part,'unique',len(uq),'E packaged',m.round(2),'+-',(np.sqrt((ct**2)@(e-m)**2)/ct.sum()).round(2),f'{time.time()-t:.0f}s',flush=True)
