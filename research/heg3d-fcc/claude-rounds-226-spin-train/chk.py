# the trained state in the double engine, the strict build and packaged JAX x64: log|psi|, sign, energy on 4 settled and 4 random positions
import sys,json,numpy as np
kind,rs=sys.argv[1],int(sys.argv[2]); root='/home/claude/'+('rnew' if kind=='rnew' else 'rold')+'/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
n=226; inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=113,N_dn=113,rs=rs,twist='Gamma')); p=dict(np.load(f'q/states/fcc_226_P_113_113_{rs}/params.npz')); A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3)
x=np.concatenate([np.load(f't{rs}.npz')['x'][:4],(np.random.default_rng(62944).random((4,n,3))@A).reshape(4,-1)])
if kind=='jax':
    import jax; jax.config.update('jax_enable_x64',True); import state; s,l=jax.jit(state.build(inst))(p,x); np.savez(f'runs/chk_jax_{rs}.npz',la=np.asarray(l),sg=np.asarray(s))
else: E=Engine(inst,p,'double'); l,s,_,_=E.run(p,x); np.savez(f'runs/chk_{kind}_{rs}.npz',la=l,sg=s,e=E.energy(p,x)[0]/n*1e6)
if kind=='rnew':
    j,o,w=[np.load(f'runs/chk_{k}_{rs}.npz') for k in ('jax','rold','rnew')]; print(rs,'max |dlog| old-JAX %.1e strict-JAX %.1e, signs equal %s, energy old-strict %.1e uHa/e on settled positions'%(abs(o['la']-j['la']).max(),abs(w['la']-j['la']).max(),(o['sg']==j['sg']).all(),abs(o['e']-w['e'])[:4].max()))
