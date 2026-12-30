# python probe.py old|new CELL... : log|psi|, sign and local energy of the frozen rounds states on fixed rows (4 uniform, 4 stored walkers of the plain state where we have them). One build per process.
import sys,json,time,numpy as np
kind,names=sys.argv[1],sys.argv[2:]; import os; root=os.environ.get('ROUNDS') or {'old':'/home/claude/rold','new':'/home/claude/rnew'}[kind]+'/qmbl-gas-rounds-spin'
sys.path[:0]=[root+'/train',root]
from engine import Engine
S=os.environ.get('RQ','/home/claude/rq/research/heg3d-fcc/claude-q15-rounds')+'/states/'
for nm in names:
    _,N,_,u,d,rs=nm.split('_'); u,d,rs=int(u),int(d),int(rs); inst=dict(model='HEG3D',lattice='fcc',n_sites=int(N),boundary='P',params=dict(N_up=u,N_dn=d,rs=rs,twist='Gamma')); p=dict(np.load(S+nm+'/params.npz')); E=Engine(inst,p,'double')
    x=[(np.random.default_rng(62942).random((4,u+d,3))*E.cell.box*rs).reshape(4,-1)]
    try: x.append(np.load(f'/home/claude/q15/runs/h{N}_{rs}.npz')['X'][:4])
    except Exception: pass
    x=np.concatenate(x); t=time.time(); la,sg,_,_=E.run(p,x); e,l2,s2,lap,g2=E.energy(p,x); out=dict(x=x,la=la,sg=sg,e=e,l2=l2,lap=lap,g2=g2)
    if kind=='new':
        import jax; jax.config.update('jax_enable_x64',True); import state; s,l=jax.jit(state.build(inst))(p,x); out.update(jl=np.asarray(l),js=np.asarray(s))
    np.savez(f'runs/p_{kind}_{nm}.npz',**out); print(kind,nm,f'{time.time()-t:.1f}s',flush=True)
