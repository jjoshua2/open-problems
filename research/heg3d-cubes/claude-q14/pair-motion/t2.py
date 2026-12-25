# local energy of the C++ engine against the verifier's own on 4 configurations: python t2.py CELL STATEFILE RANGES
import sys; A=sys.argv; sys.argv=['x','/tmp/x',A[1],A[2],A[3],'1']; exec(open('/home/claude/pa3/pvscore.py').read().split("if __name__")[0].replace('__file__','"/home/claude/pa3/pvscore.py"'))
Ls=float(C.cell_from_instance(I).A[0,0]); x=np.random.default_rng(3).uniform(0,Ls,(4,3*n)); la=np.zeros(4); a=np.zeros(4); lib.metro(4,P(x),P(la),100,D(.1*Ls/n**(1/3)),0,ctypes.c_uint64(1),P(a)); o=measure(x); par={k:jnp.asarray(v) for k,v in np.load(H+f'/qmbl-heg3d-pair-amplitude/weights/{cell_}/params.npz').items()}
ce=C.cell_from_instance(I); e=np.concatenate([np.stack([np.real(np.asarray(v)) for v in C.local_energy_parts_fn(M(state.build(I)),par,ce,C.Ewald.build(ce.A),'revrev')(jnp.asarray(x[i:i+1]))]) for i in range(4)],1).T
print(cell_,'largest relative difference: energy, Laplacian part, gradient part',np.abs(o[:,:3]/e-1).max(0),'energies',e[:,0]/n)
