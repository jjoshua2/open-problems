# rescore.py RS : strict double build against the old build's saved energies on banked equilibrium positions (every fourth walker of each bank)
import sys,time,numpy as np
root='/home/claude/rnew/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs=int(sys.argv[1]); inst=dict(model='HEG3D',lattice='fcc',n_sites=274,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz'))
b=np.load(f'runs/fresh_{rs}.ck.npz')['bank']; q=b[:,::4].reshape(-1,b.shape[-1]); x,e=q[:,:-1].copy(),q[:,-1]; E=Engine(inst,p,'double'); t=time.time(); s=E.energy(p,x)[0]/274*1e6; d=s-e
r=f'rs {rs} strict minus old on {len(x)} equilibrium positions: mean {d.mean():.1e} largest {abs(d).max():.1e} uHa/e, t {time.time()-t:.0f}'; print(r); open('rescore.txt','a').write(r+'\n')
