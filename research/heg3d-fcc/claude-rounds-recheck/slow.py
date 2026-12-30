import sys,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=3)
root='/home/claude/rnew/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
for rs in (40,30,60,80):
    z=np.load(f'runs/fresh_{rs}.ck.npz'); e=z['e']; T,W=e.shape; d=e-e.mean(); v=(d**2).mean(); ac=[(d[:-k]*d[k:]).mean()/v for k in (1,2,4,8,16)]; h=T//2
    print('rs',rs,'T',T,'autocorr of energy at 1,2,4,8,16 passes',np.array(ac).round(3),'| corr of walker means, first against second half %.2f'%np.corrcoef(e[:h].mean(0),e[h:].mean(0))[0,1],flush=True)
for rs in (40,30):
    inst=dict(model='HEG3D',lattice='fcc',n_sites=274,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); E=Engine(inst,p,'double'); x=np.load(f'runs/fresh_{rs}.ck.npz')['x'][[0,94]]
    r=np.random.default_rng(1); y=[x]
    for s in range(3): y.append((x.reshape(2,-1,3)+r.random(3)*rs*6).reshape(2,-1))
    y.append(-x); y.append(np.concatenate([x[:,411:],x[:,:411]],1)); q=np.concatenate(y); en,l=E.energy(p,q)[:2]; en=(en/274*1e6).reshape(-1,2); l=np.asarray(l).reshape(-1,2)
    print('rs',rs,'rows: same, shifted x3, inverted, spins swapped\n energy change',(en-en[0]).T,'\n log|psi| change',(l-l[0]).T,flush=True)
