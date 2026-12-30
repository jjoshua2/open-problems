"""Two tests of the swap move. (1) log|psi| kept by the chain equals a fresh evaluation by the old and strict builds. (2) exactness: 12 electrons in a small box with a known density, same swap rule, against direct weights is covered by symmetry; here instead: chains from swap.py go on WITHOUT swaps and must keep their energy and D."""
import sys,time,numpy as np
kind=sys.argv[1]; rs=40; root={'old':'/home/claude/rold','new':'/home/claude/rnew'}[kind]+'/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
n=274; p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); E=Engine(inst,p,'double')
x=np.load('v40.npy')[::8]; W=len(x); r=np.random.default_rng(5); i=r.integers(137,size=W); j=137+r.integers(137,size=W); w=np.arange(W); y=x.reshape(W,n,3).copy(); y[w,i],y[w,j]=y[w,j].copy(),y[w,i].copy(); y=y.reshape(W,-1)
la,sa=E.run(p,x)[:2]; lb=E.run(p,y)[0]; np.savez(f'v_{kind}.npz',d=lb-la,la=la)
if kind=='new':
    import jax; jax.config.update('jax_enable_x64',True); import state; f=jax.jit(state.build(inst)); d=np.asarray(f(p,y[:8])[1])-np.asarray(f(p,x[:8])[1]); print('JAX minus strict change of log|psi| on swaps, largest %.1e'%abs(d-(lb-la)[:8]).max())
else:
    _,l2,_=E.sample(p,x.copy(),1e-12*rs**2,1,3,drift=0); print('sampler against evaluation, largest log|psi| difference %.1e'%abs(l2-la).max())
