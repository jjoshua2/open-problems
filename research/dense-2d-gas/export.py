# python3 export.py CELL COEF OUT.npz : write a coefficient file as the entry's checkpoint, and check the entry against the kernels
import sys, numpy as np, dense, eg
def pack(g,s):
    c=s['c']; Lc=g.Lc; e=eg.etascale(g); return dict(u=np.stack([c[1:9],c[9:17]]),eta=s['eta']/e*np.ones((2,1)),charge=c[17:25],spin=c[25:33],three=c[eg.NL:],wave=s['bf'][:16].reshape(2,8),bound=s['bf'][16:])
if __name__=='__main__':
    import jax; jax.config.update('jax_enable_x64',True); sys.path.insert(0,'.'); import state
    cell,cf,out=sys.argv[1:4]; g=dense.gas(cell); s=dict(np.load(cf)); assert not s['c'][33:eg.NL][[0,1,2]].any() and not s['c'][37:eg.NL].any(); q=pack(g,s); np.savez(out,**q)
    f=state.build(dict(model='HEG2D',lattice='square',params=dict(N_up=g.n//2,N_dn=g.n//2,rs=g.rs,twist='Gamma'))); X=dense.warm(g,s,2,3,.15,8); dense.use(g,s); m=g.measure(X); e,l=g.energy(m,s['c']); a=np.array(f(q,X)[1]); print('log psi spread',np.ptp(a-l),'offset',(a-l).mean())
    F=lambda x:f(q,x[None])[1][0]; 
    def ke(x): gr=jax.grad(F)(x); return -.5*(jax.numpy.trace(jax.hessian(F)(x))+gr@gr)
    k=np.array([ke(x) for x in X])*1e6/g.n; k2=e-1e6/g.n*m['V']; print('kinetic rel diff',abs(k/k2-1).max())
