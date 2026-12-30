import sys,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=2)
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs=int(sys.argv[1]); inst=dict(model='HEG3D',lattice='fcc',n_sites=274,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); E=Engine(inst,p,'double')
z=np.load(f'runs/fresh_{rs}.ck.npz'); x,b=z['x'],z['b']; st=np.abs(b[-1]-b[-2])<1e-6; ok=~st
la,sg,gr,_=E.run(p,x,1); gr=np.asarray(gr).reshape(len(x),-1)
print('rs',rs,'frozen',np.where(st)[0],'| log|psi| moving: median %.1f sd %.1f min %.1f max %.1f'%(np.median(la[ok]),la[ok].std(),la[ok].min(),la[ok].max()),'| |grad|*rs moving median %.1f'%(np.median(np.linalg.norm(gr[ok],axis=1))*rs))
for w in np.where(st)[0]: g=np.linalg.norm(gr[w].reshape(-1,3),axis=1)*rs; print('  frozen',w,'log|psi| - median %.1f'%(la[w]-np.median(la[ok])),'|grad|*rs %.1f largest one-electron %.1f'%(np.linalg.norm(g),g.max()),'E',b[-1][w].round(0))
y=x[st]; t0=la[st]
for tau in (1e-7,1e-6,1e-5,1e-4,6e-4): 
    q,l,a=E.sample(p,y,tau*rs**2,40,7,drift=0); print('  plain moves tau/rs2 %.0e acceptance %.2f, change of log|psi|'%(tau,a),(l-t0),flush=True)
