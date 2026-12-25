import os,sys; sys.path[:0]=['/home/user/verifier','/home/user/entry']
import numpy as np,jax,jax.numpy as jnp; jax.config.update('jax_enable_x64',True)
import dense,state
from qrec_verify import molecule as MO
import inspect
cell,cf,par=sys.argv[1:4]; g=dense.gas(cell); s=dict(np.load(cf)); X=dense.warm(g,s,512,9,.15,8); f=state.build(dict(model='HEG2D',lattice='square',params=dict(N_up=g.n//2,N_dn=g.n//2,rs=g.rs,twist='Gamma'))); P=dict(np.load(par))
lp=lambda x:(lambda r:r[1]+jnp.log(r[0]+0j))(f(P,x))
r={}
for m in ('fwdlap','fdpsi'): k=jax.jit(MO.kinetic_parts_batched(lp,2*g.n,m)); r[m]=np.concatenate([np.asarray(k(jnp.asarray(X[i:i+64]))[0]).real for i in range(0,512,64)])
d=r['fwdlap']-r['fdpsi']; x=X.reshape(-1,g.n,2); i,k=np.triu_indices(g.n,1); z=x[:,i]-x[:,k]; z-=g.L*np.round(z/g.L); q=np.hypot(z[...,0],z[...,1]); o=np.argsort(-abs(d)); sm=(i<g.n//2)==(k<g.n//2)
for j in o[:8]: print('gap %.2e kinetic %.1f closest pair %.4f opposite %.4f'%(d[j],r['fwdlap'][j],q[j].min(),q[j][~sm].min()))
print('mean gap',d.mean(),'without the 8 worst',np.delete(d,o[:8]).mean(),'median abs',np.median(abs(d)))
